//! Whether two hulls of points are apart.

use crate::float_vector::{V, add, cross, dot, scaled, sub, unit};

/// The point of a segment or a triangle nearest the origin, and which of its
/// corners it lies between.
fn nearest(points: &[V]) -> (V, Vec<usize>) {
    if let [p, q] = points {
        let along = sub(*q, *p);
        let t = -dot(*p, along) / dot(along, along).max(f64::MIN_POSITIVE);
        return if t <= 0.0 {
            (*p, vec![0])
        } else if t >= 1.0 {
            (*q, vec![1])
        } else {
            (add(*p, scaled(along, t)), vec![0, 1])
        };
    }
    let [p, q, r] = points else {
        return (points[0], vec![0]);
    };
    let normal = cross(sub(*q, *p), sub(*r, *p));
    let square = dot(normal, normal);
    let inside = square > 0.0
        && [(p, q), (q, r), (r, p)]
            .iter()
            .all(|(a, b)| dot(normal, cross(**a, **b)) > 0.0);
    if inside {
        return (scaled(normal, dot(normal, *p) / square), vec![0, 1, 2]);
    }
    [[0, 1], [1, 2], [2, 0]]
        .into_iter()
        .map(|side| {
            let (at, own) = nearest(&side.map(|i| points[i]));
            (at, own.into_iter().map(|i| side[i]).collect::<Vec<_>>())
        })
        .min_by(|(a, _), (b, _)| dot(*a, *a).total_cmp(&dot(*b, *b)))
        .expect("three sides")
}

/// Whether a plane has the points of `a` on one side and those of `b` on the
/// other, more than `room` apart, or else the last way that was tried. This walks to the difference of the two
/// hulls that is nearest the origin (E. Gilbert, D. Johnson and S. Keerthi,
/// "A fast procedure for computing the distance between complex objects in
/// three-dimensional space", 1988), from the direction `guess`.
pub(crate) fn hulls_apart(a: &[V], b: &[V], guess: V, room: f64) -> Result<(), V> {
    const STEPS: usize = 24;
    let furthest = |points: &[V], way: V| {
        *points
            .iter()
            .max_by(|p, q| dot(**p, way).total_cmp(&dot(**q, way)))
            .expect("a part has points")
    };
    let mut at = guess;
    let mut way = [0.0, 0.0, 1.0];
    let mut corners: Vec<V> = Vec::with_capacity(4);
    for _ in 0..STEPS {
        let Some(next_way) = unit(at) else {
            return Err(way);
        };
        way = next_way;
        let next = sub(furthest(a, scaled(way, -1.0)), furthest(b, way));
        // Every difference is at least this far along the way.
        if dot(next, way) > room {
            return Ok(());
        }
        if corners.contains(&next) {
            return Err(way);
        }
        corners.push(next);
        let (found, kept) = if let [p, q, r, s] = corners[..] {
            // The corner that came last is on every side that can be nearer.
            let sides = [[p, q, s], [q, r, s], [r, p, s]];
            let of = [[0, 1, 3], [1, 2, 3], [2, 0, 3]];
            let turned = dot(cross(sub(q, p), sub(r, p)), sub(s, p));
            let within = turned != 0.0
                && [(p, q, r, s), (q, r, s, p), (r, s, p, q), (s, p, q, r)]
                    .iter()
                    .all(|(a, b, c, d)| {
                        let normal = cross(sub(*b, *a), sub(*c, *a));
                        dot(normal, sub(*d, *a)) * -dot(normal, *a) > 0.0
                    });
            if within {
                return Err(way);
            }
            sides
                .iter()
                .zip(of)
                .map(|(side, of)| {
                    let (at, own) = nearest(side);
                    (at, own.into_iter().map(|i| of[i]).collect::<Vec<_>>())
                })
                .min_by(|(a, _), (b, _)| dot(*a, *a).total_cmp(&dot(*b, *b)))
                .expect("three sides")
        } else {
            nearest(&corners)
        };
        corners = kept.into_iter().map(|i| corners[i]).collect();
        at = found;
    }
    Err(way)
}
