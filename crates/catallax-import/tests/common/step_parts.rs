//! Small solids written as STEP, each with one curve or surface left to the
//! test.
#![allow(dead_code)]

use crate::step_file::{DOWN, File, P, X, Y, Z};

/// A plate 4 by 3 by 1 whose front follows `curve` from (0, 0) to (4, 0), at
/// the height it is given. The front is the curve swept upwards.
pub fn plate(curve: impl Fn(&mut File, f64) -> usize) -> Vec<u8> {
    plate_along(|f, z| (curve(f, z), true))
}
/// [`plate`] of a curve that may run from (4, 0) to (0, 0) instead, which the
/// senses of its edges and of the front then say.
pub fn plate_along(curve: impl Fn(&mut File, f64) -> (usize, bool)) -> Vec<u8> {
    plate_with(curve, |f, front| {
        let up = f.direction(Z);
        let up = f.add(format!("VECTOR('',#{up},1.)"));
        let surface = f.add(format!(
            "SURFACE_OF_LINEAR_EXTRUSION('',#{},#{up})",
            front.0
        ));
        (surface, front.1)
    })
}
/// [`plate_along`] with a front surface of its own and its face's sense, from
/// the curve at the bottom.
pub fn plate_with(
    curve: impl Fn(&mut File, f64) -> (usize, bool),
    front: impl Fn(&mut File, (usize, bool)) -> (usize, bool),
) -> Vec<u8> {
    let mut f = File::default();
    let corners = [[0., 0.], [4., 0.], [4., 3.], [0., 3.]];
    let at = |z: f64| corners.map(|[x, y]| -> P { [x, y, z] });
    let (low, high) = (at(0.), at(1.));
    let [a, b] = [low, high].map(|ring| ring.map(|p| f.vertex(p)));
    let fronts = [0., 1.].map(|z| curve(&mut f, z));
    let mut rings = [[0; 4]; 2];
    for (ring, (points, ids)) in [(low, a), (high, b)].into_iter().enumerate() {
        let (curve, forward) = fronts[ring];
        rings[ring][0] = f.edge_along(ids[0], ids[1], curve, forward);
        for i in 1..4 {
            let j = (i + 1) % 4;
            rings[ring][i] = f.segment((ids[i], points[i]), (ids[j], points[j]));
        }
    }
    let posts: Vec<usize> = (0..4)
        .map(|i| f.segment((a[i], low[i]), (b[i], high[i])))
        .collect();
    let (front, same) = front(&mut f, fronts[0]);
    let sides = [
        front,
        f.on("PLANE", [corners3(1), X, Y], ""),
        f.on("PLANE", [corners3(2), Y, X], ""),
        f.on("PLANE", [corners3(3), [-1., 0., 0.], Y], ""),
    ];
    let mut faces: Vec<usize> = (0..4)
        .map(|i| {
            let ring = vec![
                (rings[0][i], true),
                (posts[(i + 1) % 4], true),
                (rings[1][i], false),
                (posts[i], false),
            ];
            f.face(sides[i], &[ring], i > 0 || same)
        })
        .collect();
    let bottom = f.on("PLANE", [[0.; 3], DOWN, X], "");
    let top = f.on("PLANE", [[0., 0., 1.], Z, X], "");
    let ring = (0..4).map(|i| (rings[0][3 - i], false)).collect();
    faces.push(f.face(bottom, &[ring], true));
    let ring = (0..4).map(|i| (rings[1][i], true)).collect();
    faces.push(f.face(top, &[ring], true));
    f.solid(&faces)
}
pub fn corners3(index: usize) -> P {
    [[0., 0., 0.], [4., 0., 0.], [4., 3., 0.], [0., 3., 0.]][index]
}

/// A block 4 by 3 whose top is `top`, with its corners at these heights.
pub fn block(heights: [f64; 4], top: impl Fn(&mut File) -> usize) -> Vec<u8> {
    block_with(heights, |f| (top(f), true))
}
/// [`block`] with the sense of its top.
pub fn block_with(heights: [f64; 4], top: impl Fn(&mut File) -> (usize, bool)) -> Vec<u8> {
    let mut f = File::default();
    let low: [P; 4] = [0, 1, 2, 3].map(corners3);
    let high: [P; 4] = [0, 1, 2, 3].map(|i| [low[i][0], low[i][1], heights[i]]);
    let [a, b] = [low, high].map(|ring| ring.map(|p| f.vertex(p)));
    let mut ring = |points: [P; 4], ids: [usize; 4]| {
        [0, 1, 2, 3].map(|i| {
            let j = (i + 1) % 4;
            f.segment((ids[i], points[i]), (ids[j], points[j]))
        })
    };
    let rings = [ring(low, a), ring(high, b)];
    let posts = [0, 1, 2, 3].map(|i| f.segment((a[i], low[i]), (b[i], high[i])));
    let outward: [P; 4] = [[0., -1., 0.], X, Y, [-1., 0., 0.]];
    let mut faces: Vec<usize> = (0..4)
        .map(|i| {
            let side = f.on("PLANE", [low[i], outward[i], Z], "");
            let ring = vec![
                (rings[0][i], true),
                (posts[(i + 1) % 4], true),
                (rings[1][i], false),
                (posts[i], false),
            ];
            f.face(side, &[ring], true)
        })
        .collect();
    let bottom = f.on("PLANE", [[0.; 3], DOWN, X], "");
    let under = (0..4).map(|i| (rings[0][3 - i], false)).collect();
    faces.push(f.face(bottom, &[under], true));
    let (top, same) = top(&mut f);
    let over = (0..4).map(|i| (rings[1][i], true)).collect();
    faces.push(f.face(top, &[over], same));
    f.solid(&faces)
}

/// A solid between two flats at `-z` and `z`, turned about the z axis, with
/// rims of one radius and `wall` for its side.
pub fn drum(z: f64, radii: [f64; 2], wall: impl Fn(&mut File) -> usize) -> Vec<u8> {
    drum_with(z, radii, File::rim, |f| (wall(f), true))
}
/// [`drum`] with its rims' edges, from their height and radius, and the sense
/// of its side.
pub fn drum_with(
    z: f64,
    radii: [f64; 2],
    rim: impl Fn(&mut File, f64, f64) -> usize,
    wall: impl Fn(&mut File) -> (usize, bool),
) -> Vec<u8> {
    let mut f = File::default();
    let [low, high] = [(-z, radii[0]), (z, radii[1])].map(|(z, radius)| rim(&mut f, z, radius));
    let (wall, same) = wall(&mut f);
    let bottom = f.on("PLANE", [[0., 0., -z], DOWN, X], "");
    let top = f.on("PLANE", [[0., 0., z], Z, X], "");
    let faces = [
        f.face(wall, &[vec![(low, true)], vec![(high, false)]], same),
        f.face(bottom, &[vec![(low, false)]], true),
        f.face(top, &[vec![(high, true)]], true),
    ];
    f.solid(&faces)
}
