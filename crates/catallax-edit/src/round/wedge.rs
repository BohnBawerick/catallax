//! What a round or a bevel may change.
//!
//! A strip takes away, or fills, the wedge between itself and the two faces
//! beside its edge. Everything else of the body stays as it was: what stands
//! on those faces, what lies behind them, every face the strip does not reach.
//! The step that puts the strips in decides what goes by walking the boundary,
//! and a walk can go too far. So the body is compared with the one before, by
//! its boundary alone: a point of an old face that the new body lacks, and a
//! point of a new face that the old body lacks, must lie in the wedge of a
//! chosen edge ([`Wedge::holds`]). Two valid bodies whose boundaries agree
//! outside a region agree outside it.
//!
//! That rule sees what a step changes too much, and not what it leaves: a body
//! handed back as it was differs nowhere. So the body is also asked for each
//! chosen edge, which must be gone ([`Sharp`]).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use crate::close::{ROUND_JOINT, WEDGE_ON};
use catallax_numbers::{Decider, Refusal};

use crate::geom::{Curve, Surface, V, dist, dot};
use crate::round::strip::Wedge;
use crate::solid::{Place, Read, Solid, refuse};

/// A place on an edge that a strip is to replace: the point, the way each of
/// the edge's two faces looks there, and how far the edge may be off them.
#[derive(Clone, Copy)]
pub struct Sharp {
    at: V,
    looks: [V; 2],
    tol: f64,
}

impl Sharp {
    /// Three places along an edge, clear of its ends.
    pub fn of(read: &Read<'_>, edge: usize) -> Vec<Self> {
        let [(a, _), (b, _)] = read.users[edge][..] else {
            return Vec::new();
        };
        let e = &read.solid.edges()[edge];
        [0.25, 0.5, 0.75]
            .into_iter()
            .map(|share| {
                let at = e
                    .curve
                    .point(e.range[0] + share * (e.range[1] - e.range[0]));
                Self {
                    at,
                    looks: [read.normal(a, at), read.normal(b, at)],
                    tol: e.tol,
                }
            })
            .collect()
    }

    /// Whether a body still has the edge here: an edge through the place
    /// between two faces that look the two ways the chosen edge's faces did.
    ///
    /// A strip moves the boundary off the edge, so its own borders are no
    /// nearer than the strip is wide. Where a strip is narrower than the edge
    /// is loose, a border does come this near; but one of its two faces is the
    /// strip, which looks neither way: a round looks between the two at its
    /// middle, and a bevel everywhere. A quarter of the angle between the two
    /// faces tells them apart whatever the size of the strip.
    fn stays(&self, read: &Read<'_>) -> bool {
        let solid = read.solid;
        let near = self.tol + 1e-7;
        let apart = dist(self.looks[0], self.looks[1]);
        let like =
            |face: usize, k: usize| dist(read.normal(face, self.at), self.looks[k]) < 0.25 * apart;
        (0..solid.faces().len())
            .filter(|face| read.boxes[*face].grown(near).holds(self.at))
            .flat_map(|face| solid.faces()[face].loops.iter().flatten())
            .any(|u| {
                let [(a, _), (b, _)] = read.users[u.edge][..] else {
                    return false;
                };
                read.chords[u.edge]
                    .bounds
                    .grown(near + solid.edges()[u.edge].tol)
                    .holds(self.at)
                    && read.nearest_on(u.edge, self.at).gap <= near + solid.edges()[u.edge].tol
                    && ((like(a, 0) && like(b, 1)) || (like(a, 1) && like(b, 0)))
            })
    }
}

/// The points a face is read at: some inside it, and the middle of each edge.
/// An edge may be as far off its face as its tolerance, so the middle is taken
/// on the face's surface.
fn points(read: &Read<'_>, face: usize) -> Vec<V> {
    let solid = read.solid;
    let surface = &solid.faces()[face].surface;
    let mut out = read.points_in(face);
    out.truncate(4);
    let uses = solid.faces()[face].loops.iter().flatten();
    out.extend(uses.map(|u| {
        let e = &solid.edges()[u.edge];
        surface.point(surface.foot(e.curve.point(e.middle()), None).uv)
    }));
    out
}

/// A face as it is written down: its surface, the side it faces, and each of
/// its edges with the way it is gone along.
pub(crate) type Mark = (*const Surface, bool, Vec<(*const Curve, [u64; 2], bool)>);

pub(crate) fn mark(solid: &Solid, face: usize) -> Mark {
    let f = &solid.faces()[face];
    let mut uses: Vec<_> = f
        .loops
        .iter()
        .flatten()
        .map(|u| {
            let e = &solid.edges()[u.edge];
            (Arc::as_ptr(&e.curve), e.range.map(f64::to_bits), u.forward)
        })
        .collect();
    uses.sort_unstable();
    (Arc::as_ptr(&f.surface), f.same, uses)
}

/// What is asked of a body whose chosen edges were replaced.
#[derive(Default)]
pub struct Asked {
    /// Where the body may differ from the one before.
    pub wedges: Vec<Wedge>,
    /// Places on the edges that are to be gone.
    pub sharp: Vec<Sharp>,
}

/// Refuses a body that differs from the one before outside the wedges of the
/// chosen edges, or that still has one of those edges.
///
/// A face that both bodies have, on the same surface with the same edges, is
/// not read: most faces of a part are far from the edge. Every other face is
/// read at its points.
pub fn judge(
    before: &Solid,
    after: &Solid,
    Asked { wedges, sharp }: &Asked,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let reads = [Read::new(before, dec)?, Read::new(after, dec)?];
    for place in sharp {
        dec.charge_work(2 + after.faces().len() as u64 / 64)?;
        if place.stays(&reads[1]) {
            let p = place.at;
            return Err(refuse(
                "tolerant.check",
                format!(
                    "the round or bevel leaves its chosen edge as it was near ({:.4}, {:.4}, {:.4})",
                    p[0], p[1], p[2]
                ),
            ));
        }
    }
    drop(reads);
    let within = |x: V| wedges.iter().any(|wedge| wedge.holds(x, ROUND_JOINT));
    let Some((side, x)) = differs(before, after, &within, dec)? else {
        return Ok(());
    };
    let what = if side == 0 {
        "takes away a face"
    } else {
        "puts a face"
    };
    Err(refuse(
        "tolerant.check",
        format!(
            "the round or bevel {what} near ({:.4}, {:.4}, {:.4}), outside the \
             wedge between its strip and the faces beside its edge",
            x[0], x[1], x[2]
        ),
    ))
}

/// A point of a face of either body that is on no face of the other, looking
/// the same way, and that no step was allowed to change: whether it is of the
/// first body or the second, and where.
pub fn differs(
    before: &Solid,
    after: &Solid,
    within: &dyn Fn(V) -> bool,
    dec: &mut Decider,
) -> Result<Option<(usize, V)>, Refusal> {
    let reads = [Read::new(before, dec)?, Read::new(after, dec)?];
    let marks = [before, after].map(|solid| -> BTreeSet<Mark> {
        (0..solid.faces().len()).map(|f| mark(solid, f)).collect()
    });
    for k in 0..2 {
        let (from, to) = (&reads[k], &reads[1 - k]);
        // The other body's faces by their surface: a face that stays keeps it.
        let mut by: BTreeMap<*const Surface, Vec<usize>> = BTreeMap::new();
        for (g, face) in to.solid.faces().iter().enumerate() {
            by.entry(Arc::as_ptr(&face.surface)).or_default().push(g);
        }
        for (f, face) in from.solid.faces().iter().enumerate() {
            if marks[1 - k].contains(&mark(from.solid, f)) {
                continue;
            }
            let all = points(from, f);
            dec.charge_work(4 * (1 + all.len() as u64))?;
            for x in all {
                let out = from.normal(f, x);
                let on = |g: usize| {
                    let face = &to.solid.faces()[g];
                    // Past the end of its surface a face goes on to its own edges, as far
                    // as they are off it. It is written with a longer surface there.
                    let edges = face.loops.iter().flatten();
                    let loose = edges
                        .map(|u| to.solid.edges()[u.edge].tol)
                        .fold(0.0, f64::max);
                    if !to.boxes[g].grown(WEDGE_ON + loose).holds(x) {
                        return false;
                    }
                    let foot = face.surface.foot(x, None);
                    foot.signed.abs()
                        <= if foot.border {
                            WEDGE_ON + loose
                        } else {
                            WEDGE_ON
                        }
                        && to.beside(g, x, WEDGE_ON) != Place::Out
                        && dot(to.normal(g, x), out) > 0.5
                };
                let same = by.get(&Arc::as_ptr(&face.surface));
                if same.is_some_and(|faces| faces.iter().any(|g| on(*g)))
                    || (0..to.solid.faces().len()).any(on)
                    || within(x)
                {
                    continue;
                }
                return Ok(Some((k, x)));
            }
            to.charge(dec)?;
            from.charge(dec)?;
        }
    }
    Ok(None)
}
