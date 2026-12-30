//! Corners put where flats meet.
//!
//! A file can write a corner off the flats it is a corner of, by less than a body
//! may take for a gap. The flats say where it is, and stay: three of them meet in
//! one point.
//! Kept as written, the corner is in every result made from the body, and a saved
//! copy has the gap again.
//!
//! A file that writes its directions to a few digits has flats that lean from where
//! its corners are, and lines that lean from both. A flat then misses its own corners,
//! and a cut level with it finds the corners on one side of the cut and the flat on the
//! other. So the lines go with the corners: an edge of two flats is where they meet, and
//! that is the line between its two corners.
//!
//! Which of the two the part has, the corner or its flats, the file does not say. So a
//! corner keeps how far it went, each face the most of its corners, and the weight, a
//! saved copy and every result say it. It is no gap: the flats and their edges meet
//! exactly now, and nothing that is told by a gap is told by it.

use catallax_numbers::Sign;

use super::*;
use crate::exact::{cross, dot, sub};
use crate::tolerant::TolerantEdge;

/// A corner this near its flats is off by rounding, in millimetres.
const ROUNDING: f64 = 1e-6;

/// Moves each corner that only flats meet in to where they meet, and draws anew each
/// of its edges whose line misses that place. A corner stays when it would go further
/// than the body's limit, when its flats have no one point in common, when one of its
/// edges is not straight or has its line further away than that limit, or when an edge
/// is so short that the move would turn it round.
pub(super) fn place(
    body: &mut TolerantBody,
    plan: &mut Plan,
    dec: &mut Decider,
) -> Result<(), Error> {
    let mut at = vec![(Vec::new(), true); body.vertices.len()];
    for (index, face) in body.shells.iter().flat_map(|s| &s.faces).enumerate() {
        for usage in face.loops.iter().flat_map(|bound| &bound.edges) {
            dec.charge_work(1)?;
            let edge = &body.edges[usage.edge];
            for vertex in edge.vertices {
                let (faces, straight) = &mut at[vertex];
                if faces.last().is_none_or(|(last, _)| *last != index) {
                    faces.push((index, &face.surface));
                }
                *straight &= matches!(edge.curve, Curve::Line(..));
            }
        }
    }
    let limit = body.options.maximum_mm.to_f64_nearest();
    let mut places = BTreeMap::new();
    for (vertex, (faces, straight)) in at.iter().enumerate() {
        let written = &body.vertices[vertex].source.point;
        let flats: Option<Vec<_>> = faces
            .iter()
            .map(|(_, surface)| match surface {
                Surface::Plane(at) => Some(at),
                _ => None,
            })
            .collect();
        let Some(flats) =
            flats.filter(|flats| *straight && flats.iter().any(|flat| off(written, flat)))
        else {
            continue;
        };
        dec.charge_work(27)?;
        let Some(place) = meeting(&flats).and_then(|place| plain(&place)) else {
            continue;
        };
        let moved = distance(&place, written);
        if moved <= limit {
            let moved = Rational::from_f64_exact(moved).expect("a finite distance");
            places.insert(vertex, (place, moved));
        }
    }
    // An edge that the moves would turn round, or leave without length, or whose line
    // is too far away, keeps its corners. Then its neighbours are asked again.
    let ends = |places: &BTreeMap<usize, (Vec3, Rational)>, [from, to]: [usize; 2]| {
        [from, to].map(|vertex| match places.get(&vertex) {
            Some((place, _)) => place.clone(),
            None => body.vertices[vertex].source.point.clone(),
        })
    };
    let moves = |places: &BTreeMap<usize, (Vec3, Rational)>, edge: &TolerantEdge| {
        edge.vertices.iter().any(|end| places.contains_key(end))
    };
    // Whether a line passes a place by more than so many millimetres.
    let misses = |curve: &Curve, place: &Vec3, by: f64| {
        let Curve::Line(origin, along) = curve else {
            return true;
        };
        let across = cross(&sub(place, origin), along);
        let far = dot(&across, &across).to_f64_nearest();
        far > by * by * dot(along, along).to_f64_nearest()
    };
    loop {
        let mut kept = Vec::new();
        for edge in body.edges.iter().filter(|edge| moves(&places, edge)) {
            dec.charge_work(4)?;
            let [from, to] = ends(&places, edge.vertices);
            let [first, last] = edge.vertices.map(|v| &body.vertices[v].source.point);
            let turned = dot(&sub(&to, &from), &sub(last, first)).sign() != Sign::Positive;
            if turned || [&from, &to].map(|end| misses(&edge.curve, end, limit)) != [false; 2] {
                kept.extend(edge.vertices);
            }
        }
        if kept.is_empty() {
            break;
        }
        places.retain(|vertex, _| !kept.contains(vertex));
    }
    let mut lines = Vec::new();
    for (index, edge) in body.edges.iter().enumerate() {
        if !moves(&places, edge) {
            continue;
        }
        let [from, to] = ends(&places, edge.vertices);
        if [&from, &to].map(|end| misses(&edge.curve, end, ROUNDING)) != [false; 2] {
            let way = sub(&to, &from);
            let way = if edge.curve_same_sense {
                way
            } else {
                way.map(|value| -value)
            };
            lines.push((index, Curve::Line(from, way)));
        }
    }
    for (index, line) in lines {
        let edge = &mut body.edges[index];
        edge.curve = line;
        edge.redrawn = true;
        // It counts along the file's line.
        edge.source_range = None;
    }
    for (vertex, (place, moved)) in places {
        body.vertices[vertex].moved_mm = moved.clone();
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

/// The nearest place in binary64. Where three flats with short directions meet is a
/// fraction of some hundred digits, and each step on the body would pay for them: to say
/// how far fifty corners went took more than opening a file may take. A body whose corner
/// was moved is known no better than it moved, so nothing asks for the digits.
fn plain(place: &Vec3) -> Option<Vec3> {
    let [x, y, z] = place
        .each_ref()
        .map(|value| Rational::from_f64_exact(value.to_f64_nearest()));
    Some([x?, y?, z?])
}

/// How far two places are apart at most, with what binary64 loses in it.
fn distance(a: &Vec3, b: &Vec3) -> f64 {
    let [a, b] = [a, b].map(|p| p.each_ref().map(Rational::to_f64_nearest));
    let far = (0..3).fold(0.0, |far, i| libm::hypot(far, a[i] - b[i]));
    let size = a.iter().chain(&b).fold(far, |most, x| most.max(x.abs()));
    far + 8.0 * f64::EPSILON * size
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
