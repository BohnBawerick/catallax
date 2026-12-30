//! Turns the sides of a face's triangles that lie under its surface.
//!
//! The triangulation joins the points that are nearest to each other in the chart.
//! Near a pole the chart is far wider than the face, and there the nearest points of
//! the chart are not those of the face. Two triangles then meet in a side that cuts
//! through a hollow of their own making: a ball gets dents, though all its points lie
//! on it. Of the two ways to split four points in two triangles, one runs nearer to
//! the surface, and this takes that one. On a ball it ends at the convex body of the
//! points.
use std::collections::{HashMap, HashSet};

use catallax_numbers::{Decider, Refusal};

use super::{
    chart::SAME_MM,
    imported::{Poles, SurfaceSamples, cross, dot, sub},
};

type P = [f64; 3];
type Uv = [f64; 2];

/// A drawn triangle.
pub(super) struct Piece {
    /// Its corners, each by its point of the mesh, its place in the chart and the
    /// surface's own point there.
    pub corners: [(usize, Uv, P); 3],
    /// Of each side, from the corner of the same number on: the surface's point at
    /// the middle, or `None` where the side is to stay.
    pub middles: [Option<P>; 3],
}

/// The part of a side at either end where a side across it does not count as across.
const END: f64 = 1e-6;

/// How much of the way between two sides that cross tells which is nearer. The middle of
/// a side can lie over a corner of the other, where the two are the same.
const SURE: f64 = 1.0 / 64.0;

fn ends(a: usize, b: usize) -> [usize; 2] {
    [a.min(b), a.max(b)]
}

/// Where a side is among the pieces: which, and which of its sides.
type Places = Vec<(usize, usize)>;

/// Turns sides until none can be turned nearer to the surface. `taken` tells which
/// sides the body has elsewhere.
pub(super) fn swap_sides(
    pieces: &mut [Piece],
    chart: &impl SurfaceSamples,
    (bounds, poles): ([Uv; 2], &Poles),
    taken: impl Fn([usize; 2]) -> bool,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    dec.charge_traversal(pieces.len() as u64)?;
    let mut sides: HashMap<[usize; 2], Places> = HashMap::with_capacity(pieces.len() * 2);
    let mut waiting = Vec::with_capacity(pieces.len() * 2);
    for (at, piece) in pieces.iter().enumerate() {
        for k in 0..3 {
            let side = ends(piece.corners[k].0, piece.corners[(k + 1) % 3].0);
            let places = sides.entry(side).or_default();
            places.push((at, k));
            if places.len() == 2 {
                waiting.push(side);
            }
        }
    }
    // A side that was turned away does not come back, so this ends.
    let mut gone = HashSet::new();
    while let Some(side) = waiting.pop() {
        let Some(&[(one, i), (two, j)]) = sides.get(&side).map(Vec::as_slice) else {
            continue;
        };
        let (Some(middle), Some(_)) = (pieces[one].middles[i], pieces[two].middles[j]) else {
            continue;
        };
        let [a, b, c] = [0, 1, 2].map(|k| pieces[one].corners[(i + k) % 3]);
        let mut d = pieces[two].corners[(j + 2) % 3];
        let across = ends(c.0, d.0);
        if c.0 == d.0
            || pieces[two].corners[j].0 != b.0
            || gone.contains(&across)
            || sides.get(&across).is_some_and(|places| !places.is_empty())
            || taken(across)
        {
            continue;
        }
        let Some(cross) = Crossing::of([[a.2, b.2], [c.2, d.2]]) else {
            continue;
        };
        let gain = cross.gain(middle);
        let least = cross.rise.abs() * SURE;
        if cross.rise.abs() <= SAME_MM || gain < -least {
            continue;
        }
        // The other triangle may have its corners on another turn of the chart.
        let [same, other] = if poles.contains_key(&a.0) {
            [b, pieces[two].corners[j]]
        } else {
            [a, pieces[two].corners[(j + 1) % 3]]
        };
        if poles.contains_key(&same.0) {
            continue;
        }
        for axis in 0..2 {
            d.1[axis] += same.1[axis] - other.1[axis];
        }
        let mut uv = poles.halfway([(c.0, c.1), (d.0, d.1)]);
        for axis in 0..2 {
            let by = same.1[axis] - other.1[axis];
            if uv[axis] < bounds[0][axis] || uv[axis] > bounds[1][axis] {
                uv[axis] -= by;
            }
        }
        dec.charge_traversal(1)?;
        let new = chart.position(uv, dec)?;
        if gain + cross.gain(new) <= least {
            continue;
        }
        gone.insert(side);
        sides.remove(&side);
        // What the sides around the two keep.
        let around = [
            pieces[one].middles[(i + 1) % 3],
            pieces[one].middles[(i + 2) % 3],
            pieces[two].middles[(j + 1) % 3],
            pieces[two].middles[(j + 2) % 3],
        ];
        for at in [one, two] {
            for k in 0..3 {
                let own = ends(pieces[at].corners[k].0, pieces[at].corners[(k + 1) % 3].0);
                if let Some(places) = sides.get_mut(&own) {
                    places.retain(|(piece, _)| *piece != at);
                }
            }
        }
        pieces[one] = Piece {
            corners: [c, a, d],
            middles: [around[1], around[2], Some(new)],
        };
        pieces[two] = Piece {
            corners: [d, b, c],
            middles: [around[3], around[0], Some(new)],
        };
        for at in [one, two] {
            for k in 0..3 {
                let own = ends(pieces[at].corners[k].0, pieces[at].corners[(k + 1) % 3].0);
                sides.entry(own).or_default().push((at, k));
                if own != across {
                    waiting.push(own);
                }
            }
        }
    }
    Ok(())
}

/// Two sides that cross, seen square to both.
struct Crossing {
    /// The ends of the first side, then of the second.
    ends: [[P; 2]; 2],
    out: P,
    /// How far the second is over the first where they cross.
    rise: f64,
}

impl Crossing {
    fn of(ends: [[P; 2]; 2]) -> Option<Self> {
        let [one, two] = ends.map(|[from, to]| sub(to, from));
        let out = cross(one, two);
        let square = dot(out, out);
        let between = sub(ends[1][0], ends[0][0]);
        let parts = [two, one].map(|other| dot(cross(between, other), out) / square);
        if !parts.iter().all(|part| *part > END && *part < 1.0 - END) {
            return None;
        }
        let long = square.sqrt();
        Some(Self {
            ends,
            out: out.map(|x| x / long),
            rise: dot(between, out) / long,
        })
    }

    /// How much nearer a point of the surface is to the two triangles at the second side
    /// than to the two at the first.
    fn gain(&self, point: P) -> f64 {
        let [first, second] = self.ends;
        self.off(point, first, second) - self.off(point, second, first)
    }

    /// How far a point is over or under the two triangles that meet in a side.
    fn off(&self, point: P, [a, b]: [P; 2], corners: [P; 2]) -> f64 {
        let along = cross(self.out, sub(b, a));
        let hand = |at: P| dot(along, sub(at, a));
        let near = usize::from(hand(point) * hand(corners[0]) < 0.0);
        let normal = cross(sub(b, a), sub(corners[near], a));
        (dot(sub(point, a), normal) / dot(self.out, normal)).abs()
    }
}
