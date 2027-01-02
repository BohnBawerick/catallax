//! What the editing engine reads off a solid as a whole: its lumps, the loop round a face
//! and the surface that a face is written on.

use catallax_numbers::{Decider, Refusal};

use crate::close::CLEAR;
use crate::geom::{Bounds, Curve, Frame, Profile, Surface, V, add, along, cross, mul};
use crate::solid::{Read, Solid, Use, refuse};

/// The arc of a turned face's profile as it is written: on the turn of its
/// curve that starts from zero, where the curve closes and the arc is less
/// than the whole of it. A reader that takes an arc to have two ends takes no
/// other turn of the curve for it, and the ends it reads start from zero.
fn arc_turn(curve: &Curve, range: [f64; 2]) -> [f64; 2] {
    match curve.period() {
        Some(turn) if range[1] - range[0] < turn * (1.0 - 1e-9) => {
            let start = range[0].rem_euclid(turn);
            [start, start + (range[1] - range[0])]
        }
        _ => range,
    }
}

/// A cone's frame with the half angle positive, and with a radius at its
/// origin that is not negative.
fn cone_frame(f: &Frame, r: f64, slope: f64) -> (Frame, f64, f64) {
    if slope >= 0.0 && r >= 0.0 {
        return (*f, r, slope);
    }
    if r >= 0.0 {
        // Turned over about its x direction: the angle and height reverse.
        let turned = Frame {
            y: mul(f.y, -1.0),
            z: mul(f.z, -1.0),
            ..*f
        };
        return (turned, r, -slope);
    }
    let moved = Frame {
        o: along(f.o, f.z, -r / slope),
        ..*f
    };
    cone_frame(&moved, 0.0, slope)
}

/// A face's surface as it is written. A ball's poles stand away from the
/// face's edges, where their u/v curves would turn too fast to follow, and
/// off the face where it leaves two opposite points free, unless the face is
/// cut along a seam.
pub fn surface_of(solid: &Solid, face: usize) -> Surface {
    framed_at(solid, face, CLEAR)
}

/// [`surface_of`] with the least sine that a ball's pole must keep from the face's edges given by the caller.
pub fn framed_at(solid: &Solid, face: usize, least: f64) -> Surface {
    let f = &solid.faces()[face];
    let uses: Vec<Use> = f.loops.iter().flatten().copied().collect();
    let seam = uses
        .iter()
        .enumerate()
        .any(|(i, u)| uses[..i].iter().any(|v| v.edge == u.edge));
    if seam {
        return as_written(&f.surface);
    }
    let points: Vec<V> = uses
        .iter()
        .flat_map(|u| {
            let e = &solid.edges()[u.edge];
            (0..=48).map(|k| {
                e.curve
                    .point(e.range[0] + (e.range[1] - e.range[0]) * f64::from(k) / 48.0)
            })
        })
        .collect();
    let away = f.surface.away_from(&points);
    // Poles that are clear of the edges may still be on the face, with a
    // boundary that winds round one. Where there are two opposite points
    // the face is not on, the poles go there.
    if matches!(away, Surface::Sphere { .. })
        && !uses.is_empty()
        && !crate::outline::clear_of_poles(solid, face, &away)
    {
        let framed = crate::outline::framed(solid, face, &points, CLEAR).or_else(|| {
            (least < CLEAR)
                .then(|| crate::outline::framed(solid, face, &points, least))
                .flatten()
        });
        if let Some(framed) = framed {
            return framed;
        }
    }
    as_written(&away)
}

/// The surface as it is written: a cone may have been turned over, an arc is on the first
/// turn of its curve, and a torus that reaches its own axis is its outer sheet, an arc
/// turned round it.
fn as_written(s: &Surface) -> Surface {
    match s {
        Surface::Cone { f, r, slope } => {
            let (f, r, slope) = cone_frame(f, *r, *slope);
            Surface::Cone { f, r, slope }
        }
        Surface::Revolution { curve, f, range } => Surface::Revolution {
            range: arc_turn(curve, *range),
            curve: curve.clone(),
            f: *f,
        },
        Surface::Torus { f, major, minor } if minor >= major => {
            let half = libm::acos(-major / minor);
            let (s, c) = libm::sincos(half);
            let x = add(mul(f.x, c), mul(f.z, -s));
            let y = add(mul(f.x, s), mul(f.z, c));
            Surface::Revolution {
                curve: Profile::from(Curve::circle(
                    Frame {
                        o: along(f.o, f.x, *major),
                        x,
                        y,
                        z: cross(x, y),
                    },
                    *minor,
                )),
                f: *f,
                range: [0.0, 2.0 * half],
            }
        }
        _ => s.clone(),
    }
}

/// Each lump of a solid by itself, with its voids.
pub(crate) fn parts(solid: &Solid, dec: &mut Decider) -> Result<Vec<Solid>, Refusal> {
    let shells = solid.shells();
    if shells.len() == 1 {
        return Ok(vec![solid.clone()]);
    }
    let lumps = lumps(solid, &shells, dec)?;
    Ok(lumps
        .into_iter()
        .map(|(outer, voids)| {
            let mut part = Solid::of(
                solid.vertices().to_vec(),
                solid.edges().to_vec(),
                std::iter::once(outer)
                    .chain(voids)
                    .flat_map(|shell| &shells[shell])
                    .map(|face| solid.faces()[*face].clone())
                    .collect(),
            );
            part.compact();
            part
        })
        .collect())
}

/// The first line through a point of one shell that crosses another, or `own`, itself,
/// cleanly.
fn through(
    read: &Read<'_>,
    faces: &[usize],
    shell: &[usize],
    own: bool,
    dec: &mut Decider,
) -> Result<Vec<crate::solid::Pass>, Refusal> {
    // One point is mostly enough, and finding those of a face is work.
    for p in faces.iter().flat_map(|face| read.points_in(*face)) {
        for dir in crate::solid::rays() {
            let of = shell.iter().copied();
            let passes = read.passes_of(of, p, dir, f64::NEG_INFINITY, dec)?;
            // A shell that touches this one here says nothing of it, nor
            // does a line that slips through a joint of a loose one.
            if let Some(passes) = passes
                && crate::solid::depth(&passes, f64::NEG_INFINITY) == 0
                && (own && !passes.is_empty()
                    || !own && passes.iter().all(|pass| pass.t.abs() > 1e-5))
            {
                return Ok(passes);
            }
        }
    }
    Err(refuse(
        "tolerant.void",
        "no line crosses a shell of the body cleanly, so its inside is not known",
    ))
}

/// The shells as separate solids: each outer shell with the voids in it.
///
/// A line through a shell tells all there is to know of it: the shell is a void
/// where the line leaves it into material, and lies in every other shell the
/// line is inside of. A void belongs to the innermost outer shell round it, the
/// one that itself lies in all the others. Only shells of one body are asked,
/// because bodies may run into each other.
pub fn lumps(
    solid: &Solid,
    shells: &[Vec<usize>],
    dec: &mut Decider,
) -> Result<Vec<(usize, Vec<usize>)>, Refusal> {
    let read = Read::new(solid, dec)?;
    let body = |shell: usize| solid.faces()[shells[shell][0]].body;
    let boxes: Vec<Bounds> = shells
        .iter()
        .map(|faces| {
            let mut own = Bounds::EMPTY;
            for face in faces {
                own.join(&read.boxes[*face]);
            }
            own
        })
        .collect();
    let mut voids = vec![false; shells.len()];
    let mut within: Vec<Vec<usize>> = vec![Vec::new(); shells.len()];
    for (i, faces) in shells.iter().enumerate() {
        let mut cross = |shell: usize| through(&read, faces, &shells[shell], shell == i, dec);
        voids[i] = cross(i)?.last().is_some_and(|last| last.lean < 0.0);
        for j in 0..shells.len() {
            if j != i
                && body(j) == body(i)
                && boxes[j].meets(&boxes[i])
                && crate::solid::depth(&cross(j)?, 0.0) != 0
            {
                within[i].push(j);
            }
        }
    }
    // One line says where one point of a shell is. The whole shell is there
    // when it does not run through the other one: a closed boundary parts
    // space in two (the Jordan-Brouwer theorem), and a connected shell that
    // does not cross it is on one side.
    for i in 0..shells.len() {
        for j in i + 1..shells.len() {
            if body(i) != body(j) || !boxes[i].meets(&boxes[j]) {
                continue;
            }
            for &a in &shells[i] {
                for &b in &shells[j] {
                    if !read.boxes[a].meets(&read.boxes[b]) {
                        continue;
                    }
                    // The surfaces may touch far from both faces, and what they
                    // share there need not be found.
                    if crate::meet::apart::clear(&read, [a, b], dec)? {
                        continue;
                    }
                    if let Some(p) = crate::cut::boolean::through(&read, [a, b], &read.bounds, dec)?
                    {
                        return Err(refuse(
                            "tolerant.void",
                            format!(
                                "two shells of the body run through each other near ({:.4}, {:.4}, {:.4})",
                                p[0], p[1], p[2]
                            ),
                        ));
                    }
                }
            }
        }
    }
    let mut out: Vec<(usize, Vec<usize>)> = (0..shells.len())
        .filter(|i| !voids[*i])
        .map(|i| (i, Vec::new()))
        .collect();
    for i in (0..shells.len()).filter(|i| voids[*i]) {
        let round: Vec<usize> = within[i].iter().copied().filter(|j| !voids[*j]).collect();
        if round.is_empty() {
            return Err(refuse("tolerant.void", "a hollow lies outside the body"));
        }
        let inmost = round.iter().find(|j| {
            round
                .iter()
                .all(|other| other == *j || within[**j].contains(other))
        });
        let home = inmost.ok_or_else(|| {
            refuse(
                "tolerant.void",
                "a hollow lies in two bodies that run into each other",
            )
        })?;
        out.iter_mut()
            .find(|(outer, _)| outer == home)
            .expect("an outer shell")
            .1
            .push(i);
    }
    Ok(out)
}

/// The loop round the outside of a face, where one is. Bands and closed
/// faces have none.
pub(crate) fn outer_loop(solid: &Solid, face: usize) -> Option<usize> {
    let f = &solid.faces()[face];
    if f.loops.len() + f.points.len() == 1 && !f.loops.is_empty() {
        return Some(0);
    }
    let frame = f.surface.plane_frame()?;
    let mut best: Option<(f64, usize)> = None;
    for (k, row) in f.loops.iter().enumerate() {
        // The area each loop holds, as its curves give it: a hole nearly as
        // large as its face, and cut into more edges, must not come out the
        // larger.
        let area = solid.held(row, frame).abs();
        if best.is_none_or(|b| area > b.0) {
            best = Some((area, k));
        }
    }
    best.map(|b| b.1)
}

/// Whether a surface is a cylinder, a cone, a ball or a ring.
pub fn is_round(surface: &Surface) -> bool {
    matches!(
        surface,
        Surface::Cylinder { .. }
            | Surface::Cone { .. }
            | Surface::Sphere { .. }
            | Surface::Torus { .. }
    )
}
