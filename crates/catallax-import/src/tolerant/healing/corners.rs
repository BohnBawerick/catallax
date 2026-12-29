//! Corners put where flats meet.
//!
//! A file can write a corner off the flats it is a corner of, by less than a body
//! may take for a gap. The flats say where it is, and stay: three of them meet in
//! one point.
//! Kept as written, the corner is in every result made from the body, and a saved
//! copy has the gap again.

use super::*;
use crate::exact::{cross, dot, sub};

/// A corner this near its flats is off by rounding, in millimetres.
const ROUNDING: f64 = 1e-6;

/// Moves each corner that only flats meet in to where they meet. A corner stays
/// when it would go further than the body's limit, when its flats have no one
/// point in common, or when one of its edges does not run through that point.
pub(super) fn place(
    body: &mut TolerantBody,
    plan: &mut Plan,
    dec: &mut Decider,
) -> Result<(), Error> {
    let mut at = vec![(Vec::new(), Vec::new()); body.vertices.len()];
    for (index, face) in body.shells.iter().flat_map(|s| &s.faces).enumerate() {
        for usage in face.loops.iter().flat_map(|bound| &bound.edges) {
            dec.charge_work(1)?;
            for vertex in body.edges[usage.edge].vertices {
                let (faces, edges) = &mut at[vertex];
                if faces.last().is_none_or(|(last, _)| *last != index) {
                    faces.push((index, &face.surface));
                }
                edges.push(&body.edges[usage.edge].curve);
            }
        }
    }
    let cap = &body.options.maximum_mm;
    let mut places = Vec::new();
    for (vertex, (faces, edges)) in at.iter().enumerate() {
        let written = &body.vertices[vertex].source.point;
        let flats: Option<Vec<_>> = faces
            .iter()
            .map(|(_, surface)| match surface {
                Surface::Plane(at) => Some(at),
                _ => None,
            })
            .collect();
        let Some(flats) = flats.filter(|flats| flats.iter().any(|flat| off(written, flat))) else {
            continue;
        };
        dec.charge_work(27)?;
        let through = |place: &Vec3| {
            edges.iter().all(|curve| match curve {
                Curve::Line(origin, along) => {
                    let across = cross(&sub(place, origin), along);
                    let far = dot(&across, &across).to_f64_nearest();
                    far <= ROUNDING * ROUNDING * dot(along, along).to_f64_nearest()
                }
                _ => false,
            })
        };
        let Some(place) = meeting(&flats).filter(through) else {
            continue;
        };
        let squared = distance_squared(&place, written, dec)?;
        if squared <= cap * cap {
            places.push((vertex, place, distance_upper(&squared, cap, dec)?));
        }
    }
    for (vertex, place, moved) in places {
        let source = &mut body.vertices[vertex].source;
        source.point = place;
        plan.changes.push(HealingChange::CornerPlaced {
            body: body.name.clone(),
            vertex: source.name.clone(),
            distance_upper_mm: moved.to_string(),
        });
    }
    Ok(())
}

/// Whether a corner is off a flat by more than rounding.
fn off(corner: &Vec3, flat: &Placement) -> bool {
    let [corner, origin, axis] =
        [corner, &flat.origin, &flat.axis].map(|v| v.each_ref().map(Rational::to_f64_nearest));
    let sum = |of: &dyn Fn(usize) -> f64| (0..3).map(of).sum::<f64>();
    let miss = sum(&|i| axis[i] * (corner[i] - origin[i]));
    miss.abs() > ROUNDING * sum(&|i| axis[i] * axis[i]).sqrt()
}

/// The one point that three or more flats have in common.
fn meeting(flats: &[&Placement]) -> Option<Vec3> {
    let at: Vec<_> = flats
        .iter()
        .map(|flat| (&flat.axis, dot(&flat.axis, &flat.origin)))
        .collect();
    let count = at.len();
    let mut threes = (0..count)
        .flat_map(|i| (i + 1..count).flat_map(move |j| (j + 1..count).map(move |k| [i, j, k])));
    let place = threes.find_map(|three| {
        let [(a, at), (b, bt), (c, ct)] = three.map(|i| &at[i]);
        let ab = cross(a, b);
        let volume = dot(&ab, c);
        if volume.is_zero() {
            return None;
        }
        let [bc, ca] = [cross(b, c), cross(c, a)];
        Some(std::array::from_fn(|k| {
            &(&(&(at * &bc[k]) + &(bt * &ca[k])) + &(ct * &ab[k])) / &volume
        }))
    })?;
    at.iter()
        .all(|(axis, at)| dot(axis, &place) == *at)
        .then_some(place)
}
