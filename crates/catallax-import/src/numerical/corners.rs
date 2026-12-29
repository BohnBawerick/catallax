//! Corners put where flats meet.
//!
//! A file can write a corner off the flats it is a corner of, by more than an
//! exact body may be moved and less than an import may measure. The flats say
//! where it is: three of them meet in one point. Kept as written, the corner is
//! in every result made from the body, and a saved copy has the gap again.
//! Nothing here makes the body exact: it stays one within a tolerance.

use std::collections::BTreeMap;

use catallax_numbers::{Decider, Rational, Sign};

use super::ImportError;
use crate::exact::{cross, dot, sub};
use crate::{Curve, Face, FaceTolerance, OrientedEdge, Solid, StepFile, Surface, Vec3, Vertex};

/// A corner this near its flats is off by rounding, and the exact build has the
/// say over it. In millimetres.
fn rounding() -> Rational {
    Rational::from_ratio(1, 1_000_000).expect("nonzero")
}

/// The file with each corner that only flats meet in where they meet, and how far
/// that took each face. `None` when no corner moves. A corner stays when it would
/// go further than `limit`, or when its flats have no one point in common.
pub(super) fn settle(
    file: &StepFile,
    limit: &Rational,
    dec: &mut Decider,
) -> Result<Option<(StepFile, Vec<FaceTolerance>)>, ImportError> {
    let mut settled = file.clone();
    let mut moved = Vec::new();
    for solid in &mut settled.solids {
        moved.extend(settle_solid(solid, limit, dec)?);
    }
    Ok((!moved.is_empty()).then_some((settled, moved)))
}

fn edges(face: &Face) -> impl Iterator<Item = &OrientedEdge> {
    face.loops.iter().flat_map(|bound| &bound.edges)
}

fn settle_solid(
    solid: &mut Solid,
    limit: &Rational,
    dec: &mut Decider,
) -> Result<Vec<FaceTolerance>, ImportError> {
    let mut corners = BTreeMap::<&str, (&Vec3, Vec<usize>)>::new();
    for (index, face) in solid.faces.iter().enumerate() {
        for edge in edges(face) {
            dec.charge_work(1)?;
            for vertex in [&edge.start, &edge.end] {
                let (_, faces) = (corners.entry(&vertex.name)).or_insert((&vertex.point, vec![]));
                if faces.last() != Some(&index) {
                    faces.push(index);
                }
            }
        }
    }
    let mut places = BTreeMap::<String, (Vec3, Rational)>::new();
    for (name, (written, faces)) in corners {
        dec.charge_work(faces.len() as u64)?;
        let flats: Option<Vec<_>> = faces
            .iter()
            .map(|&face| match &solid.faces[face].surface {
                Surface::Plane(at) => Some((&at.axis, dot(&at.axis, &at.origin))),
                _ => None,
            })
            .collect();
        let Some(flats) = flats.filter(|flats| off(written, flats)) else {
            continue;
        };
        dec.charge_work(27)?;
        if let Some(place) = meeting(&flats) {
            let step = sub(&place, written);
            let squared = dot(&step, &step);
            if squared <= limit * limit {
                places.insert(name.to_owned(), (place, squared));
            }
        }
    }
    if places.is_empty() {
        return Ok(Vec::new());
    }
    let place = |vertex: &mut Vertex| match places.get(&vertex.name) {
        Some((place, _)) => {
            vertex.point = place.clone();
            true
        }
        None => false,
    };
    let feature = crate::build::fit::feature(&solid.faces);
    let mut moved = Vec::new();
    for face in &mut solid.faces {
        let furthest = edges(face)
            .flat_map(|edge| [&edge.start, &edge.end])
            .filter_map(|vertex| places.get(&vertex.name))
            .map(|(_, squared)| squared)
            .max();
        let Some(furthest) = furthest else {
            continue;
        };
        moved.push(FaceTolerance {
            solid: solid.name.clone(),
            face: face.name.clone(),
            deviation_lower_mm: "0".into(),
            deviation_upper_mm: crate::build::fit::decimal(furthest.to_f64_nearest().sqrt()),
            approved_tolerance_mm: limit.to_string(),
            feature_size_squared_mm2: feature.clone(),
        });
        for edge in face.loops.iter_mut().flat_map(|bound| &mut bound.edges) {
            let ends = [place(&mut edge.start), place(&mut edge.end)];
            if ends != [false; 2]
                && let Curve::Line(origin, direction) = &mut edge.curve
            {
                let along = sub(&edge.end.point, &edge.start.point);
                let runs = dot(&along, direction).sign();
                *origin = edge.start.point.clone();
                *direction = match runs {
                    Sign::Negative => along.map(|value| -value),
                    _ => along,
                };
            }
        }
    }
    Ok(moved)
}

/// Whether a corner is off one of its flats by more than rounding.
fn off(corner: &Vec3, flats: &[(&Vec3, Rational)]) -> bool {
    let limit = rounding();
    flats.iter().any(|(axis, at)| {
        let miss = &dot(axis, corner) - at;
        &miss * &miss > &(&limit * &limit) * &dot(axis, axis)
    })
}

/// The one point that three or more flats have in common.
fn meeting(flats: &[(&Vec3, Rational)]) -> Option<Vec3> {
    let mut found = None;
    'three: for (i, (a, at)) in flats.iter().enumerate() {
        for (j, (b, bt)) in flats.iter().enumerate().skip(i + 1) {
            let line = cross(a, b);
            for (c, ct) in &flats[j + 1..] {
                let volume = dot(&line, c);
                if volume.is_zero() {
                    continue;
                }
                let [bc, ca] = [cross(b, c), cross(c, a)];
                found = Some(std::array::from_fn(|k| {
                    &(&(&(at * &bc[k]) + &(bt * &ca[k])) + &(ct * &line[k])) / &volume
                }));
                break 'three;
            }
        }
    }
    found.filter(|place| flats.iter().all(|(axis, at)| &dot(axis, place) == at))
}
