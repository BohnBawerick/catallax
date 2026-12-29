//! Whether two faces that share nothing pass through each other.

use catallax_numbers::{Decider, Refusal};
use catallax_shapes::binary64::vector::{V, along, cross, dot, length, sub, unit};

use crate::lines::Skin;
use crate::pieces::{Shape, apart, halves, longer, middle, tile};
use crate::validity::Wall;

/// Where two faces that share nothing meet inside both, and what binary64 loses
/// there: the distance found. `None` where they keep clear.
pub(crate) fn meeting(
    walls: [&Wall<'_>; 2],
    tiles: [&Shape; 2],
    reach: f64,
    looked: &mut u64,
    dec: &Decider,
) -> Result<Option<(f64, f64)>, Refusal> {
    const DEEPEST: u32 = 12;
    let mut open = vec![(tiles[0].clone(), tiles[1].clone(), 0)];
    while let Some((one, two, depth)) = open.pop() {
        *looked += 8;
        dec.check_deadline_if_set()?;
        if apart(&one, &two, reach) {
            continue;
        }
        let shapes = [one, two];
        let rects = [0, 1].map(|i| match &shapes[i] {
            Shape::Tile { uv, .. } => *uv,
            _ => [[0.0; 2]; 2],
        });
        if (0..2).any(|i| walls[i].region.misses(rects[i])) {
            continue;
        }
        *looked += 16;
        if let Some((places, gap)) = together(walls, rects) {
            let p = walls[0].region.surface.point(places[0]);
            let lost = walls[0].region.surface.rounding(p) + walls[1].region.surface.rounding(p);
            let inside = (0..2).all(|i| {
                let wide = rects[i].map(|[low, high]| 0.5 * (high - low));
                (0..2).all(|k| (places[i][k] - middle(rects[i])[k]).abs() <= 2.0 * wide[k])
                    && walls[i].place(places[i], walls[i].room) == Some(true)
            });
            if inside && gap <= reach + 16.0 * lost {
                return Ok(Some((gap, lost)));
            }
        }
        if depth == DEEPEST {
            continue;
        }
        // The larger one in halves.
        let size = |shape: &Shape| match shape {
            Shape::Tile { extent, .. } => {
                (extent[0][1] - extent[0][0]).max(extent[1][1] - extent[1][0])
            }
            _ => 0.0,
        };
        let split = usize::from(size(&shapes[1]) > size(&shapes[0]));
        let point = |uv: [f64; 2]| walls[split].region.surface.point(uv);
        for half in halves(rects[split], longer(&point, rects[split])) {
            let half = tile(&point, half).0;
            let mut pair = shapes.clone();
            pair[split] = half;
            let [one, two] = pair;
            open.push((one, two, depth + 1));
        }
    }
    Ok(None)
}

/// Steps from the middles of two tiles to where their surfaces meet: each time to
/// the nearest place on both planes that touch there.
fn together(walls: [&Wall<'_>; 2], rects: [[[f64; 2]; 2]; 2]) -> Option<([[f64; 2]; 2], f64)> {
    let surfaces = walls.map(|wall| wall.region.surface);
    let mut places = rects.map(middle);
    let ends = [0, 1].map(|i| surfaces[i].point(places[i]));
    let mut p: V = std::array::from_fn(|k| 0.5 * (ends[0][k] + ends[1][k]));
    let mut gap = f64::INFINITY;
    for _ in 0..12 {
        let mut feet = [([0.0; 3], [0.0; 3]); 2];
        for i in 0..2 {
            let foot = surfaces[i].foot_from(places[i], p, || true)?;
            places[i] = foot.uv;
            feet[i] = (foot.p, unit(cross(foot.d[0], foot.d[1]))?);
        }
        let now = length(sub(feet[0].0, feet[1].0));
        if now <= 1e-14 * (1.0 + length(p)) || now >= gap * (1.0 - 1e-6) && now < 1e-9 {
            return Some((places, now));
        }
        gap = now;
        let [n, m] = [feet[0].1, feet[1].1];
        let c = dot(n, m);
        let size = 1.0 - c * c;
        let away = [dot(sub(feet[0].0, p), n), dot(sub(feet[1].0, p), m)];
        if size > 1e-6 {
            let [a, b] = [
                (away[0] - c * away[1]) / size,
                (away[1] - c * away[0]) / size,
            ];
            p = along(along(p, n, a), m, b);
        } else {
            // Side by side: halfway between them.
            p = std::array::from_fn(|k| 0.5 * (feet[0].0[k] + feet[1].0[k]));
        }
    }
    Some((places, gap))
}
