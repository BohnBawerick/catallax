//! Corners put on the pole of a ball or the tip of a cone.
//!
//! A piece cut out of a ball by flats through its axis has two edges that meet at the
//! pole. A file that writes its directions to a few digits has their corner a little
//! beside the pole, and each edge passes the pole by a little else. Then the edges come to
//! the corner by angles that say nothing about the part: whether the pole is in the face is
//! chance, and a reader that works in the parameters of the ball sees the two edges cross.
//!
//! So the corner is put where the surface says that it closes, and the edges that end there
//! are drawn to it: an arc of a great circle along the meridian, a line straight. The file
//! is off by as much itself, and the corner keeps how far it went.
//!
//! **A corner can be meant to be there.** A flat that cuts a cone 0.01 mm beside its tip
//! has corners as near. Its edges meet in them, and come to them by one angle.

use std::sync::Arc;

use super::*;
use crate::geometry_source::Topology;
use crate::tolerant::TolerantEdge;
use crate::tolerant::plain::{Meter, PlainCurve, PlainReader, PlainSurface};
use catallax_shapes::binary64::vector::{
    V as V3, add, cross, dot, length as norm, scaled, sub, unit,
};

/// How near a corner is to the pole where it was meant to be on it, against the length of
/// the shorter of its edges: directions of three digits.
const MEANT: f64 = 0.01;

/// How far two edges that part at a corner miss each other there, against how far the
/// corner is from the pole. A corner cut 0.03 mm beside it can be 0.003 mm loose, and is
/// none of these.
const PART: f64 = 1.0 / 3.0;

/// How near two edges come to the pole for both to go through it, against how far the
/// corner is from it.
const THROUGH: f64 = 0.02;

/// A corner this near to a pole is on it, in millimetres.
const ON_IT: f64 = 1e-10;

/// A corner this near to a pole is put on it however its edges meet, in millimetres. No
/// part has a feature of that size, and edges that miss each other can meet by chance.
const NOTHING: f64 = 1e-5;

/// Where a corner is put, and the centre and radius of the ball whose pole that is.
struct Spot {
    place: V3,
    ball: Option<(V3, f64)>,
}

/// Puts the corners of a body on the poles they were meant for, and names the edges drawn
/// anew.
pub(crate) fn settle_corners(
    body: &mut TolerantBody,
    reader: &mut PlainReader<'_>,
    dec: &mut Decider,
) -> Result<Vec<String>, Error> {
    let mut spots: BTreeMap<usize, Spot> = BTreeMap::new();
    for face in body.shells.iter().flat_map(|shell| &shell.faces) {
        let mut surface = None;
        for boundary in &face.loops {
            let count = boundary.edges.len();
            for (at, own) in boundary.edges.iter().enumerate() {
                let next = &boundary.edges[(at + 1) % count];
                let corner = body.edges[own.edge].vertices[usize::from(own.forward)];
                if own.edge == next.edge
                    || body.edges[next.edge].vertices[usize::from(!next.forward)] != corner
                    || spots.contains_key(&corner)
                {
                    continue;
                }
                let surface = match &surface {
                    Some(surface) => surface,
                    None => surface.insert(carrier(&face.name, reader, dec)?),
                };
                let Some(surface) = surface.as_deref() else {
                    break;
                };
                let edges = [own.edge, next.edge].map(|edge| &body.edges[edge]);
                if let Some(spot) = meant(body, corner, edges, surface, reader, dec)? {
                    spots.insert(corner, spot);
                }
            }
        }
    }
    // An edge that cannot be drawn to its new end keeps its corners. Then its neighbours are
    // asked again.
    let drawn = loop {
        let mut kept = Vec::new();
        let mut drawn = Vec::new();
        for (index, edge) in body.edges.iter().enumerate() {
            if !edge.vertices.iter().any(|end| spots.contains_key(end)) {
                continue;
            }
            match draw(body, edge, &spots, reader, dec)? {
                Some(curve) => drawn.push((index, curve)),
                None => kept.extend(edge.vertices),
            }
        }
        if kept.is_empty() {
            break drawn;
        }
        spots.retain(|corner, _| !kept.contains(corner));
    };
    let mut names = Vec::new();
    for (index, curve) in drawn {
        let edge = &mut body.edges[index];
        edge.curve = curve;
        edge.curve_same_sense = true;
        edge.redrawn = true;
        // It counts along the file's curve.
        edge.source_range = None;
        names.push(edge.name.clone());
    }
    for (corner, spot) in spots {
        let moved = norm(sub(place(body, corner), spot.place));
        let vertex = &mut body.vertices[corner];
        if let (Some(place), Some(moved)) = (exact(spot.place), Rational::from_f64_exact(moved)) {
            vertex.source.point = place;
            vertex.moved_mm = vertex.moved_mm.clone().max(moved);
        }
    }
    Ok(names)
}

fn carrier(
    face: &str,
    reader: &mut PlainReader<'_>,
    dec: &mut Decider,
) -> Result<Option<Arc<PlainSurface>>, Error> {
    let Some(entity) = (face.strip_prefix('#')).and_then(|id| id.parse().ok()) else {
        return Ok(None);
    };
    match reader.source().topology(entity, dec)? {
        Topology::Face {
            surface: Some(surface),
            ..
        } => reader.surface(surface, dec),
        _ => Ok(None),
    }
}

/// The curve that an edge is on.
fn followed(
    edge: &TolerantEdge,
    reader: &mut PlainReader<'_>,
    dec: &mut Decider,
) -> Result<Option<Arc<PlainCurve>>, Error> {
    match edge.source_curve(reader.source(), dec)? {
        Some(entity) => reader.curve(entity, dec),
        None => Ok(PlainCurve::recognized(&edge.curve).map(Arc::new)),
    }
}

/// The pole that a corner of two edges of a face was meant for.
fn meant(
    body: &TolerantBody,
    corner: usize,
    edges: [&TolerantEdge; 2],
    surface: &PlainSurface,
    reader: &mut PlainReader<'_>,
    dec: &mut Decider,
) -> Result<Option<Spot>, Error> {
    let at = place(body, corner);
    let spot = match (surface.pole(at), surface.tip()) {
        (Some((centre, radius, place)), _) => Spot {
            place,
            ball: Some((centre, radius)),
        },
        (None, Some(place)) => Spot { place, ball: None },
        (None, None) => return Ok(None),
    };
    let off = norm(sub(at, spot.place));
    let short = edges.map(|edge| {
        let [a, b] = edge.vertices.map(|end| place(body, end));
        norm(sub(b, a))
    });
    let Some(way) = surface.axis() else {
        return Ok(None);
    };
    if off <= ON_IT || off > MEANT * short[0].min(short[1]) {
        return Ok(None);
    }
    // Where each edge passes the axis beside the corner.
    let mut beside = [[0.0; 3]; 2];
    for (own, edge) in beside.iter_mut().zip(edges) {
        let Some(curve) = followed(edge, reader, dec)? else {
            return Ok(None);
        };
        let meter = &mut Meter::default();
        let t = curve.project(at, meter);
        let out = sub(curve.point(t, meter).0, spot.place);
        meter.charge(dec)?;
        *own = sub(out, scaled(way, dot(out, way)));
    }
    let [a, b] = beside;
    // Edges that both go through the pole say it too, however little they miss each other.
    let through = norm(a).max(norm(b)) <= THROUGH * off;
    let part = off <= NOTHING || through || norm(sub(a, b)) > PART * off;
    Ok(part.then_some(spot))
}

/// The curve of an edge drawn to where its corners are put: the line or the meridian that
/// the edge follows but for what its corners are off by.
fn draw(
    body: &TolerantBody,
    edge: &TolerantEdge,
    spots: &BTreeMap<usize, Spot>,
    reader: &mut PlainReader<'_>,
    dec: &mut Decider,
) -> Result<Option<Curve>, Error> {
    let Some(curve) = followed(edge, reader, dec)? else {
        return Ok(None);
    };
    let old = edge.vertices.map(|end| place(body, end));
    let own = edge.vertices.map(|end| spots.get(&end));
    let new = [0, 1].map(|k| own[k].map_or(old[k], |spot| spot.place));
    let off = norm(sub(new[0], old[0])).max(norm(sub(new[1], old[1])));
    let meter = &mut Meter::default();
    let [first, mut last] = old.map(|end| curve.project(end, meter));
    if let Some(period) = curve.period() {
        let onward = edge.curve_same_sense != curve.runs_back();
        if onward && last <= first {
            last += period;
        } else if !onward && last >= first {
            last -= period;
        }
    }
    let middle = curve.point(0.5 * (first + last), meter).0;
    meter.charge(dec)?;
    let near = |p: V3| norm(sub(p, middle)) <= 4.0 * off;
    // The line of a file can be further off its own corners than they are off the pole.
    if matches!(edge.curve, Curve::Line(..)) || near(scaled(add(new[0], new[1]), 0.5)) {
        let [Some(from), Some(to)] = new.map(exact) else {
            return Ok(None);
        };
        let way = crate::exact::sub(&to, &from);
        return Ok((!crate::exact::is_zero(&way)).then_some(Curve::Line(from, way)));
    }
    let Some((centre, radius)) = own.into_iter().flatten().find_map(|spot| spot.ball) else {
        return Ok(None);
    };
    Ok(meridian(centre, radius, new, middle, near))
}

/// The arc of a great circle from one place of a ball to another by the side of a third.
fn meridian(
    centre: V3,
    radius: f64,
    ends: [V3; 2],
    middle: V3,
    near: impl Fn(V3) -> bool,
) -> Option<Curve> {
    let [from, to] = ends.map(|end| sub(end, centre));
    let across = sub(middle, centre);
    let axis = unit(add(cross(from, across), cross(across, to)))?;
    let start = unit(from)?;
    let side = cross(axis, start);
    let turn = std::f64::consts::TAU;
    let round = libm::fmod(libm::atan2(dot(to, side), dot(to, start)) + turn, turn);
    let (s, c) = libm::sincos(0.5 * round);
    let own = scaled(add(scaled(start, c), scaled(side, s)), radius);
    if !near(add(centre, own)) {
        return None;
    }
    // Its plane holds both ends, or the middle where they are across from each other. In
    // exact numbers, as a circle has to be right-angled.
    let flat = cross(from, to);
    let origin = exact(centre)?;
    let [from, to] = [ends[0], ends[1]].map(|end| Some(crate::exact::sub(&exact(end)?, &origin)));
    let (from, to) = (from?, to?);
    let axis = if norm(flat) <= 1e-3 * radius * radius {
        crate::exact::cross(&from, &exact(across)?)
    } else if dot(flat, axis) > 0.0 {
        crate::exact::cross(&from, &to)
    } else {
        crate::exact::cross(&to, &from)
    };
    let arc = Placement {
        axis,
        origin,
        ref_dir: from,
    };
    Some(Curve::Circle(arc, Rational::from_f64_exact(radius)?))
}

fn place(body: &TolerantBody, corner: usize) -> V3 {
    let point = &body.vertices[corner].source.point;
    point.each_ref().map(Rational::to_f64_nearest)
}

fn exact(place: V3) -> Option<Vec3> {
    let [x, y, z] = place.map(Rational::from_f64_exact);
    Some([x?, y?, z?])
}
