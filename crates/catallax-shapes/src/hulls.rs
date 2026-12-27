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
/// other, more than `room` apart, or else the last way that was tried. The
/// walk starts from the direction `guess`.
pub(crate) fn hulls_apart(a: &[V], b: &[V], guess: V, room: f64) -> Result<(), V> {
    let furthest = |points: &[V], way: V| {
        *points
            .iter()
            .max_by(|p, q| dot(**p, way).total_cmp(&dot(**q, way)))
            .expect("a part has points")
    };
    let nearest = |way: V| sub(furthest(a, scaled(way, -1.0)), furthest(b, way));
    clear_of_origin(nearest, guess, |_, reach| reach > room).map(|_| ())
}

/// Whether a plane shows that every point of the hull of `a` is more than
/// `distance` from every point of the hull of `b`. `false` says nothing.
pub fn clear_by(a: &[[f64; 3]], b: &[[f64; 3]], distance: f64) -> bool {
    let (Some(p), Some(q)) = (a.first(), b.first()) else {
        return false;
    };
    // What the products of a direction with these points may lose.
    let size = a
        .iter()
        .chain(b)
        .flatten()
        .fold(0.0f64, |m, x| m.max(x.abs()));
    hulls_apart(a, b, sub(*p, *q), distance + 1e-14 * size).is_ok()
}

/// A direction in which every point of a hull is ahead, or else the last way
/// that was tried. `least` gives the point of the hull with the least product
/// with a direction, and `holds` says whether that product settles it.
///
/// This walks to the point of the hull that is nearest the origin (E. Gilbert,
/// D. Johnson and S. Keerthi, "A fast procedure for computing the distance
/// between complex objects in three-dimensional space", 1988).
pub(crate) fn clear_of_origin(
    least: impl Fn(V) -> V,
    guess: V,
    holds: impl Fn(V, f64) -> bool,
) -> Result<V, V> {
    const STEPS: usize = 32;
    let mut at = guess;
    let mut way = [0.0, 0.0, 1.0];
    let mut corners: Vec<V> = Vec::with_capacity(4);
    for _ in 0..STEPS {
        let Some(next_way) = unit(at) else {
            return Err(way);
        };
        way = next_way;
        let next = least(way);
        // Every point of the hull is at least this far along the way.
        if holds(way, dot(next, way)) {
            return Ok(way);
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
