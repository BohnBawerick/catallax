//! Whether the derivatives of a surface part are never parallel, whatever
//! means of them are taken.
//!
//! Take a map from a rectangle and go from one of its points to another, first
//! along u and then along v. The way in space is the sum of a mean of the
//! derivatives by u and a mean of those by v, each times a distance. If no such
//! means are ever parallel, the sum is zero only for one point and itself: the
//! map reaches no point twice. If one direction has a positive product with
//! the cross product of every pair, they never are, and the map followed by
//! the projection along that direction reaches no point twice either.
//!
//! The derivatives of a polynomial spline are means of its control
//! differences, so the control differences decide. Their lengths do not
//! matter, and neither does a linear map of the whole part: a thin wall is
//! settled by as few parts as a thick one of the same shape.

use crate::even::Even;
use crate::float_vector::{V, add, cross, dot, length, scaled, unit};
use crate::hulls::clear_of_origin;

/// The least product of two unit vectors, or of three, that counts as
/// positive. Forming one takes fewer than twenty roundings, of 1.1e-16 each.
const LEAST: f64 = 1e-14;

/// A vector and how far rounding may have moved it.
pub(crate) type Rounded = (V, f64);

/// The pair whose cross product has the least part along `normal`, as a part of
/// its two lengths and less what rounding may take. It is no more than zero if
/// any pair's is.
fn least(along: &[Rounded], across: &[Rounded], normal: V) -> Option<(f64, V)> {
    // Square to the normal, a vector along has every vector across to its left
    // or fails. So it has a mean of them there too, and "ahead" is square to
    // that mean: a vector along that is not ahead fails with the mean.
    let mean = across.iter().fold([0.0; 3], |sum, (v, _)| add(sum, *v));
    let mean = scaled(mean, 1.0 / across.len() as f64);
    let ahead = unit(cross(mean, normal))?;
    let left = cross(normal, ahead);
    let forward = |v: &V| dot(ahead, *v);
    let behind = along
        .iter()
        .min_by(|(a, _), (b, _)| forward(a).total_cmp(&forward(b)))?;
    let own = along.iter().map(|(_, noise)| *noise).fold(0.0, f64::max);
    if forward(&behind.0) <= LEAST + own {
        let area = cross(behind.0, mean);
        return Some((dot(normal, area).min(0.0), area));
    }
    // Every other vector along is then, square to the normal, a sum of
    // positive parts of the two furthest aside, so those decide.
    let aside = |v: &V| dot(left, *v) / forward(v);
    let mut ends = [along[0].0; 2];
    for (v, _) in along {
        if aside(v) < aside(&ends[0]) {
            ends[0] = *v;
        }
        if aside(v) > aside(&ends[1]) {
            ends[1] = *v;
        }
    }
    let mut worst = (f64::INFINITY, [0.0; 3]);
    for end in ends {
        for (v, noise) in across {
            let area = cross(end, *v);
            let room = dot(normal, area) - own - noise;
            if room < worst.0 {
                worst = (room, area);
            }
        }
    }
    Some(worst)
}

/// A direction that has a positive product with the cross product of every
/// vector along and every vector across, where there is one.
///
/// Those cross products and their means are a hull that has to be clear of the
/// origin. A linear map of the vectors maps the hull, so the walk to its
/// nearest point is done where the vectors point every way alike, and the
/// direction is checked on the vectors as they are.
pub(crate) fn common_side(along: &[Rounded], across: &[Rounded]) -> Option<V> {
    // Unit vectors, each with what rounding may have turned it by.
    let units = |set: &[Rounded]| -> Option<Vec<Rounded>> {
        set.iter()
            .map(|(v, noise)| {
                let long = length(*v);
                (long > 4.0 * noise && long.is_finite())
                    .then(|| (scaled(*v, 1.0 / long), noise / long))
            })
            .collect()
    };
    let (along, across) = (units(along)?, units(across)?);
    let both = || along.iter().chain(&across);
    let grain = both().map(|(_, noise)| *noise).fold(0.0, f64::max);
    let even = Even::of(both().map(|(v, _)| *v), grain)?;
    let mapped = |set: &[Rounded]| -> Option<Vec<Rounded>> {
        set.iter()
            .map(|(v, _)| Some((unit(even.apply(*v))?, 0.0)))
            .collect()
    };
    let (a, b) = (mapped(&along)?, mapped(&across)?);
    let middle = |set: &[Rounded]| set.iter().fold([0.0; 3], |sum, (v, _)| add(sum, *v));
    let as_they_are = |way: V| -> Option<V> {
        let normal = unit(even.normal(way))?;
        let (room, _) = least(&along, &across, normal)?;
        (room > LEAST).then_some(normal)
    };
    let way = clear_of_origin(
        |way| least(&a, &b, way).map_or([0.0; 3], |(_, area)| area),
        cross(middle(&a), middle(&b)),
        |way, reach| reach > 0.0 && as_they_are(way).is_some(),
    )
    .ok()?;
    as_they_are(way)
}
