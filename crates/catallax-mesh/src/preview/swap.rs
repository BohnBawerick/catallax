//! Turns the sides of a face's triangles that lie under its surface.
//!
//! The triangulation joins the points that are nearest to each other in the chart.
//! Near a pole the chart is far wider than the face, and there the nearest points of
//! the chart are not those of the face. Two triangles then meet in a side that cuts
//! through a hollow of their own making: a ball gets dents, though all its points lie
//! on it. Of the two ways to split four points in two triangles, one runs nearer to
//! the surface, and this takes that one. On a ball it ends at the convex body of the
//! points.
//!
//! Points on a line that bends out of the surface, as the border of a cut does, can also
//! make a triangle that stands on its edge. The side under it is turned too.
use std::collections::{HashMap, HashSet};

use catallax_numbers::{Decider, Refusal};

use super::{
    chart::SAME_MM,
    imported::{SurfaceSamples, cross, dot, norm, sub},
    region::optional,
};

type P = [f64; 3];
type Uv = [f64; 2];

/// A corner of a drawn triangle.
#[derive(Clone, Copy, Default)]
pub(super) struct Corner {
    /// Its point of the mesh.
    pub mesh: usize,
    /// The surface's own point there.
    pub at: P,
    /// A place of the chart beside it, on the triangle that it was first a corner of.
    pub beside: Uv,
    /// Whether the surface has one normal there, whichever side it is come to from.
    pub smooth: bool,
}

/// A drawn triangle.
pub(super) struct Piece {
    pub corners: [Corner; 3],
    /// Of each side, from the corner of the same number on, whether it is to stay.
    pub stays: [bool; 3],
}

/// The part of a side at either end where a side across it does not count as across.
const END: f64 = 1e-6;

/// How much of the way between two sides that cross tells which is nearer.
const SURE: f64 = 1.0 / 64.0;

/// The cosine of the angle from which on a triangle counts as tipped off the surface.
const TIPPED: f64 = 0.5;

/// The way out of a triangle, as long as twice its area.
fn out([a, b, c]: [P; 3]) -> P {
    cross(sub(b, a), sub(c, a))
}

/// The cosine of the angle between two ways, 0 where one has no length.
fn cosine(one: P, two: P) -> f64 {
    let cosine = dot(one, two) / (norm(one) * norm(two));
    if cosine.is_finite() { cosine } else { 0.0 }
}

/// How far the surface runs over a side at a part of it: the cubic that leaves the side at
/// one end and comes back to it at the other, each with the slope that the surface has
/// there. `along` is how much of the side goes the way into the surface at each end.
///
/// A wall can bend more at one end than at the other, or to the other hand. With one bend
/// for all of it, sides were turned that then ran right across the bow.
fn bow([from, to]: [f64; 2], part: f64) -> f64 {
    (to * part - from * (1.0 - part)) * part * (1.0 - part)
}

/// The cosine of the angle between a triangle and the surface at its corners, each given
/// with the way into the surface there.
fn facing(corners: [(Corner, P); 3]) -> f64 {
    let into = std::array::from_fn(|i| corners.iter().map(|(_, way)| way[i]).sum());
    -cosine(out(corners.map(|(corner, _)| corner.at)), into)
}

fn ends(a: usize, b: usize) -> [usize; 2] {
    [a.min(b), a.max(b)]
}

/// Turns sides until none can be turned nearer to the surface. `taken` tells which
/// sides the body has elsewhere.
pub(super) fn swap_sides(
    pieces: &mut [Piece],
    chart: &impl SurfaceSamples,
    taken: impl Fn([usize; 2]) -> bool,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    dec.charge_traversal(pieces.len() as u64)?;
    // Where each side is: in which pieces, and which of their sides.
    let mut sides: HashMap<[usize; 2], Vec<(usize, usize)>> =
        HashMap::with_capacity(pieces.len() * 2);
    let mut waiting = Vec::with_capacity(pieces.len() * 2);
    for (at, piece) in pieces.iter().enumerate() {
        for (side, k) in piece.sides() {
            let places = sides.entry(side).or_default();
            places.push((at, k));
            if places.len() == 2 {
                waiting.push(side);
            }
        }
    }
    let mut normals = HashMap::new();
    // A side that was turned away does not come back, so this ends.
    let mut gone = HashSet::new();
    while let Some(side) = waiting.pop() {
        let Some(&[(one, i), (two, j)]) = sides.get(&side).map(Vec::as_slice) else {
            continue;
        };
        if pieces[one].stays[i] || pieces[two].stays[j] {
            continue;
        }
        let [a, b, c] = [0, 1, 2].map(|k| pieces[one].corners[(i + k) % 3]);
        let d = pieces[two].corners[(j + 2) % 3];
        let across = ends(c.mesh, d.mesh);
        if c.mesh == d.mesh
            || pieces[two].corners[j].mesh != b.mesh
            || gone.contains(&across)
            || sides.get(&across).is_some_and(|places| !places.is_empty())
            || taken(across)
        {
            continue;
        }
        // Three points of the boundary in a row make no triangle where there was none. Where
        // the face runs out flat on its neighbour, it would lie in the neighbour itself.
        let outer = |from: Corner, to: Corner| {
            sides
                .get(&ends(from.mesh, to.mesh))
                .is_some_and(|places| places.len() == 1)
        };
        let row = |ends: [Corner; 2], tips: [Corner; 2]| {
            tips.iter()
                .any(|tip| outer(ends[0], *tip) && outer(*tip, ends[1]))
        };
        if row([c, d], [a, b]) && !row([a, b], [c, d]) {
            continue;
        }
        let crossing = Crossing::of([[a, b], [c, d]].map(|side| side.map(|end| end.at)))
            .filter(|crossing| crossing.rise.abs() > SAME_MM);
        let [one_out, two_out] =
            [[a, b, c], [b, a, d]].map(|corners| out(corners.map(|corner| corner.at)));
        let bent = cosine(one_out, two_out) < TIPPED;
        if crossing.is_none() && !bent {
            continue;
        }
        let mut ways = [[[0.0; 3]; 2]; 2];
        for (ends, way) in [[a, b], [c, d]].into_iter().zip(&mut ways) {
            let mut turned = [[0.0; 3]; 2];
            for (turned, end) in turned.iter_mut().zip(ends) {
                let known = normals.get(&end.mesh).filter(|_| end.smooth);
                let normal = match known {
                    Some(normal) => *normal,
                    None => {
                        dec.charge_traversal(1)?;
                        let normal = optional(chart.normal(end.beside, dec))?;
                        *normals.entry(end.mesh).insert_entry(normal).get()
                    }
                };
                // The triangles go round to the left in the chart, so the way that the
                // crossing is seen is against its normal. Which of the two a normal is
                // nearer to does not tell: across half a tube they are square to it.
                // Without a normal the sides are left as they are.
                *turned = normal.map_or([f64::NAN; 3], |normal| {
                    let long = norm(normal);
                    normal.map(|x| -x / long)
                });
            }
            *way = turned;
        }
        // The surface runs over the one side by what it runs over the other and the way
        // between the two. The nearer one is the one on the hand that the surface is on.
        let nearer = crossing.is_some_and(|crossing| {
            let over: f64 = ([[a, b], [c, d]].iter().zip(&ways).zip(crossing.parts))
                .map(|((ends, way), part)| {
                    bow(way.map(|way| dot(way, sub(ends[1].at, ends[0].at))), part)
                })
                .sum();
            over * crossing.rise.signum() > crossing.rise.abs() * SURE
        });
        // Along a line that lies in the surface, points of three rows are as good as in one
        // line. The triangle between them can stand on its edge however near its sides are.
        let [[at_a, at_b], [at_c, at_d]] = ways;
        let [a, b, c, d] = [(a, at_a), (b, at_b), (c, at_c), (d, at_d)];
        let least = |[one, two]: [[(Corner, P); 3]; 2]| facing(one).min(facing(two));
        let before = least([[a, b, c], [b, a, d]]);
        let after = least([[c, a, d], [d, b, c]]);
        // Two triangles that lean to opposite hands can fold over each other while each is
        // still near enough to the surface. On the inner side of a ring the straight ways
        // over the surface would lead there.
        let apart = |[one, two]: [[(Corner, P); 3]; 2]| {
            let [one, two] = [one, two].map(|triangle| out(triangle.map(|(corner, _)| corner.at)));
            cosine(one, two)
        };
        let folds = apart([[c, a, d], [d, b, c]]) < apart([[a, b, c], [b, a, d]]).min(0.0);
        let stood = bent && before < TIPPED && after > TIPPED;
        if !stood && (!nearer || after < before.min(TIPPED) || folds) {
            continue;
        }
        let [a, b, c, d] = [a, b, c, d].map(|(corner, _)| corner);
        gone.insert(side);
        sides.remove(&side);
        for at in [one, two] {
            for (own, _) in pieces[at].sides() {
                if let Some(places) = sides.get_mut(&own) {
                    places.retain(|(piece, _)| *piece != at);
                }
            }
        }
        let [first, second] =
            [(one, i), (two, j)].map(|(at, side)| [1, 2].map(|k| pieces[at].stays[(side + k) % 3]));
        pieces[one] = Piece {
            corners: [c, a, d],
            stays: [first[1], second[0], false],
        };
        pieces[two] = Piece {
            corners: [d, b, c],
            stays: [second[1], first[0], false],
        };
        for at in [one, two] {
            for (own, k) in pieces[at].sides() {
                sides.entry(own).or_default().push((at, k));
                if own != across {
                    waiting.push(own);
                }
            }
        }
    }
    Ok(())
}

impl Piece {
    /// Its sides by their ends, each with its number.
    fn sides(&self) -> [([usize; 2], usize); 3] {
        [0, 1, 2].map(|k| {
            let [from, to] = [k, (k + 1) % 3].map(|k| self.corners[k].mesh);
            (ends(from, to), k)
        })
    }
}

/// Two sides that cross, seen square to both.
struct Crossing {
    /// Where they cross, as a part of each.
    parts: [f64; 2],
    /// How far the second is over the first there.
    rise: f64,
}

impl Crossing {
    fn of([[a, b], [c, d]]: [[P; 2]; 2]) -> Option<Self> {
        let [one, two] = [sub(b, a), sub(d, c)];
        let out = cross(one, two);
        let square = dot(out, out);
        let between = sub(c, a);
        let parts = [two, one].map(|other| dot(cross(between, other), out) / square);
        if !parts.iter().all(|part| *part > END && *part < 1.0 - END) {
            return None;
        }
        let long = square.sqrt();
        Some(Self {
            parts,
            rise: dot(between, out) / long,
        })
    }
}
