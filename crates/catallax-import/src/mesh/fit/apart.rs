//! How far a face and the mesh it stands for are apart, both ways.
//!
//! A point of the mesh can be near a face that bulges away from the mesh beside it, over a
//! groove for one. So points of the face are measured against the mesh as well. Points that
//! are picked beforehand miss the top of a bulge by a little; from the farthest of them the
//! search goes on uphill.

use super::linalg::{V, add, mul, norm, sub};
use super::patch::FreeFormSurface;
use super::seams::places;
use super::segment::{Region, Shape};
use super::surface::FittedSurface;
use crate::mesh::bvh::Bvh;
use crate::mesh::{fast_box_distance, fast_triangle_distance_sq};

/// How many of the farthest places the search goes uphill from.
const PEAKS: usize = 12;
/// A place as far as this share of the farthest may lie below a higher top.
const BELOW: f64 = 0.7;

/// The distance of a point from the mesh, and the triangle it is nearest to. `start` is a
/// triangle near it.
pub(super) fn nearest(shape: &Shape, tree: &Bvh, p: V, start: Option<u32>) -> (f64, u32) {
    let square = |t: u32| {
        let [a, b, c] = shape.corners(t);
        fast_triangle_distance_sq(p, a, b, c)
    };
    let mut best = start.map_or((f64::INFINITY, 0), |t| (square(t), t));
    tree.nearest(
        |b| fast_box_distance(b, &p),
        |t| {
            let d = square(t);
            if d < best.0 {
                best = (d, t);
            }
            Some(best.0)
        },
    );
    (best.0.sqrt(), best.1)
}

/// Places with how far off they are, and their triangles.
#[derive(Default)]
struct Peaks {
    most: f64,
    list: Vec<(f64, u32, [f64; 2])>,
}

impl Peaks {
    fn see(&mut self, off: f64, t: u32, at: [f64; 2]) {
        self.most = self.most.max(off);
        if off < BELOW * self.most {
            return;
        }
        match self.list.last_mut().filter(|last| last.1 == t) {
            Some(last) if last.0 >= off => {}
            Some(last) => *last = (off, t, at),
            None => self.list.push((off, t, at)),
        }
        if self.list.len() > 4_096 {
            self.list
                .sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
            self.list.truncate(1_024);
        }
    }

    /// The farthest of them, each on a hill of its own as far as the triangles tell.
    fn tops(mut self, shape: &Shape) -> Vec<(f64, u32, [f64; 2])> {
        let most = self.most;
        self.list.retain(|p| p.0 >= BELOW * most);
        self.list
            .sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
        let mut tops: Vec<(f64, u32, [f64; 2])> = Vec::new();
        for peak in self.list {
            let own = shape.mesh.triangles()[peak.1 as usize];
            let beside = |t: u32| {
                let other = shape.mesh.triangles()[t as usize];
                own.iter().any(|v| other.contains(v))
            };
            if !tops.iter().any(|top| beside(top.1)) {
                tops.push(peak);
            }
            if tops.len() == PEAKS {
                break;
            }
        }
        tops
    }
}

impl Peaks {
    /// The highest top that the distances of points of the mesh lead to.
    fn highest(self, shape: &Shape, off: impl Fn(V, f64) -> f64) -> f64 {
        let most = self.most;
        let tops = self.tops(shape).into_iter().map(|(far, t, at)| {
            let corners = shape.corners(t);
            uphill((far, at), 0.25, |[s, r]| {
                (s >= 0.0 && r >= 0.0 && s + r <= 1.0).then(|| off(on(corners, [s, r]), 0.0))
            })
        });
        tops.fold(most, f64::max)
    }
}

/// The highest value that steps of up to `side` lead to from a place.
fn uphill(
    (mut best, mut at): (f64, [f64; 2]),
    side: f64,
    value: impl Fn([f64; 2]) -> Option<f64>,
) -> f64 {
    const WAYS: [[f64; 2]; 8] = [
        [1.0, 0.0],
        [0.0, 1.0],
        [-1.0, 0.0],
        [0.0, -1.0],
        [0.7, 0.7],
        [-0.7, 0.7],
        [-0.7, -0.7],
        [0.7, -0.7],
    ];
    let mut step = side;
    for _ in 0..64 {
        if step < 2e-3 * side {
            break;
        }
        let next = WAYS
            .iter()
            .filter_map(|way| {
                let to = [at[0] + step * way[0], at[1] + step * way[1]];
                Some((value(to)?, to))
            })
            .max_by(|a, b| a.0.total_cmp(&b.0));
        match next {
            Some((higher, to)) if higher > best => (best, at) = (higher, to),
            _ => step *= 0.5,
        }
    }
    best
}

/// The largest distance between a region's face and its triangles, both ways.
pub(super) fn apart(shape: &Shape, tree: &Bvh, region: &Region) -> f64 {
    let FittedSurface::FreeForm(face) = &region.surface else {
        // The nearest points of these run over the whole face as a point runs over the mesh.
        let mut peaks = Peaks::default();
        for &t in &region.triangles {
            shape.triangle_peak(t, &region.surface, |off, at| peaks.see(off, t, at));
        }
        let off = |p: V, _| region.surface.distance(p).abs();
        return peaks.highest(shape, off);
    };
    let out = from_mesh(shape, &region.triangles, face);
    out.max(from_face(shape, tree, &region.triangles, face, out))
}

/// The place of a point of a triangle, by its shares of two of the sides.
fn on([a, b, c]: [V; 3], [s, r]: [f64; 2]) -> V {
    add(a, add(mul(sub(b, a), s), mul(sub(c, a), r)))
}

/// How far the mesh is from the face, looked for in every one of its spans: a few points of
/// a long triangle say nothing of what is between them.
fn from_mesh(shape: &Shape, triangles: &[u32], face: &FreeFormSurface) -> f64 {
    const GRID: usize = 4;
    let frame = face.frame();
    let mut peaks = Peaks::default();
    for &t in triangles {
        let corners = shape.corners(t);
        let mut see = |at: [f64; 2]| {
            let least = BELOW * peaks.most;
            peaks.see(face.away(on(corners, at), least), t, at);
        };
        for i in 0..=GRID {
            for j in 0..=GRID - i {
                see([i, j].map(|k| k as f64 / GRID as f64));
            }
        }
        let [a, b, c] = corners.map(|p| frame.local(p)).map(|[x, y, _]| [x, y]);
        let [u, v] = [b, c].map(|p| [p[0] - a[0], p[1] - a[1]]);
        let twice = u[0] * v[1] - u[1] * v[0];
        for at in places(&|range| face.narrowest(range), &[[a, b, c]]) {
            let d = [at[0] - a[0], at[1] - a[1]];
            let share = [d[0] * v[1] - d[1] * v[0], u[0] * d[1] - u[1] * d[0]].map(|x| x / twice);
            // One that stands upright has no place over the plane.
            if share.iter().all(|x| x.is_finite()) {
                see(share);
            }
        }
    }
    peaks.highest(shape, |p, least| face.away(p, least))
}

/// Whether a place lies in a triangle of the plane or on its border.
fn holds(corners: [[f64; 2]; 3], at: [f64; 2]) -> bool {
    let turn = |i: usize| {
        let (a, b) = (corners[i], corners[(i + 1) % 3]);
        (b[0] - a[0]) * (at[1] - a[1]) - (b[1] - a[1]) * (at[0] - a[0])
    };
    let turns = [turn(0), turn(1), turn(2)];
    turns.iter().all(|x| *x >= 0.0) || turns.iter().all(|x| *x <= 0.0)
}

/// How far the face is from the mesh, where that may be more than is known.
fn from_face(
    shape: &Shape,
    tree: &Bvh,
    triangles: &[u32],
    face: &FreeFormSurface,
    known: f64,
) -> f64 {
    let frame = face.frame();
    let over = |at: [f64; 2]| frame.world([at[0], at[1], face.height(at)]);
    let mut peaks = Peaks {
        most: known,
        ..Peaks::default()
    };
    for &t in triangles {
        let corners = shape.corners(t);
        let flat = corners.map(|p| frame.local(p)).map(|[x, y, _]| [x, y]);
        let between = |i: usize| {
            let j = (i + 1) % 3;
            [0, 1].map(|k| 0.5 * (flat[i][k] + flat[j][k]))
        };
        let own = places(&|range| face.narrowest(range), &[flat]);
        for at in own.into_iter().chain(flat).chain((0..3).map(between)) {
            let p = over(at);
            let [a, b, c] = corners;
            // Its own triangle is near, and mostly near enough to say that it is not far off.
            if fast_triangle_distance_sq(p, a, b, c) >= (BELOW * peaks.most).powi(2) {
                let (off, _) = nearest(shape, tree, p, Some(t));
                peaks.see(off, t, at);
            }
        }
    }
    let most = peaks.list.iter().map(|p| p.0).fold(0.0, f64::max);
    let tops = peaks.tops(shape).into_iter().map(|(off, t, at)| {
        let [a, b, c] = shape.corners(t);
        let side = norm(sub(b, a)).max(norm(sub(c, b))).max(norm(sub(a, c)));
        // Past its borders the surface runs on, and is no part of the face.
        let own = shape.mesh.triangles()[t as usize];
        let about: Vec<[[f64; 2]; 3]> = triangles
            .iter()
            .filter(|&&u| {
                own.iter()
                    .any(|v| shape.mesh.triangles()[u as usize].contains(v))
            })
            .map(|&u| {
                shape
                    .corners(u)
                    .map(|p| frame.local(p))
                    .map(|[x, y, _]| [x, y])
            })
            .collect();
        uphill((off, at), 0.5 * side, |to| {
            let over_one = about.iter().any(|corners| holds(*corners, to));
            over_one.then(|| nearest(shape, tree, over(to), Some(t)).0)
        })
    });
    tops.fold(most, f64::max)
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use catallax_numbers::{Decider, Rational};

    use super::super::patch::{Frame, Goal, Sample};
    use super::*;
    use crate::mesh::ClosedMesh;

    /// A block of 80 by 10 mm whose top is at 0, two triangles to a side.
    fn block() -> ClosedMesh {
        let mut text = String::new();
        for z in [-10, 0] {
            for [x, y] in [[0, 0], [80, 0], [80, 10], [0, 10]] {
                text += &format!("v {x} {y} {z}\n");
            }
        }
        for [a, b, c, d] in [
            [5, 6, 7, 8],
            [4, 3, 2, 1],
            [1, 2, 6, 5],
            [2, 3, 7, 6],
            [3, 4, 8, 7],
            [4, 1, 5, 8],
        ] {
            text += &format!("f {a} {b} {c}\nf {a} {c} {d}\n");
        }
        ClosedMesh::read(text.as_bytes(), &Rational::one(), &mut Decider::default()).unwrap()
    }

    /// The face with these heights, and the triangles of the block's top.
    fn face(shape: &Shape, height: impl Fn(f64, f64) -> f64) -> (FreeFormSurface, Vec<u32>) {
        let frame = Frame {
            origin: [0.0; 3],
            axes: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        };
        let samples: Vec<Sample> = (0..=320)
            .flat_map(|i| (0..=40).map(move |j| [f64::from(i) / 4.0, f64::from(j) / 4.0]))
            .map(|[x, y]| Sample {
                at: [x, y, height(x, y)],
                weight: 1.0,
                beyond: false,
            })
            .collect();
        let goal = Goal {
            near: 1e-3,
            enough: 0.0,
            tied: 1e-4,
            edge: 0.25,
            turn: 1e-3,
            usual: f64::INFINITY,
        };
        let dec = &mut Decider::default();
        let surface = FreeFormSurface::fit(frame, [&samples; 2], &[], None, goal, dec);
        let top = (0..12).filter(|&t| shape.normals[t as usize][2] > 0.5);
        (surface.unwrap().unwrap(), top.collect())
    }

    /// A wave that is nought at each of the few points that a long triangle used to be
    /// measured at.
    #[test]
    fn a_ripple_between_the_ends_of_a_long_triangle_is_found() {
        let mesh = block();
        let shape = Shape::new(&mesh, 0.5).unwrap();
        let ripple = |x: f64, _| 0.1 * libm::sin(x * std::f64::consts::PI / 5.0);
        let (surface, top) = face(&shape, ripple);
        let most = from_mesh(&shape, &top, &surface);
        assert!((0.0995..0.1005).contains(&most), "{most}");
        let whole = FittedSurface::FreeForm(Arc::new(surface));
        for t in top {
            assert!(shape.triangle_deviation(t, &whole) < 0.01);
        }
    }

    /// From the mesh the side of a steep bump is near. Its top is far from the mesh.
    #[test]
    fn a_bump_of_the_face_is_measured_to_its_top() {
        let mesh = block();
        let shape = Shape::new(&mesh, 0.5).unwrap();
        let bump =
            |x: f64, y: f64| 3.0 * libm::exp(-((x - 33.3).powi(2) + (y - 4.1).powi(2)) / 2.0);
        let (surface, triangles) = face(&shape, bump);
        let from = from_mesh(&shape, &triangles, &surface);
        assert!((0.8..2.5).contains(&from), "{from}");
        let surface = FittedSurface::FreeForm(Arc::new(surface));
        let region = Region::new(triangles, surface);
        let most = apart(&shape, &super::super::back::tree(&shape), &region);
        assert!((2.998..3.003).contains(&most), "{most}");
    }
}
