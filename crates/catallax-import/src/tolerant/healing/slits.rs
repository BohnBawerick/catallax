//! Seams that end beside the point where their surface closes.
//!
//! A program that needs a ball or a cone cut open draws a seam on it, from the rim to
//! the pole or the tip. The seam is no edge of the part: the face lies on both sides of
//! it, and it ends in a corner that nothing else has. A file that writes its directions
//! to a few digits has the seam end a little beside the pole. Then the face is no longer
//! open there. It has a slit that stops short of the pole, and the pole is inside it.
//!
//! No reader that works in the parameters of the surface can follow that boundary, and
//! the slit says nothing about the part. So the seam is drawn anew, to the place where
//! the surface says that it closes: straight to the tip of a cone, and along the
//! meridian to the pole of a ball. A hole across the seam leaves it in pieces. Each
//! piece that ends beside a pole is drawn so, and the others stay.

use super::*;
use crate::geometry_source::Topology;
use crate::tolerant::plain::PlainReader;

/// How near a seam's end is to the axis where it was meant to be on it, against the
/// size of the ball or the other end on the cone: directions of three digits. One that
/// ends further away is a real slit.
const MEANT: f64 = 0.01;

/// Puts the loose seams of a body right, and names them.
pub(crate) fn settle_loose_seams(
    body: &mut TolerantBody,
    reader: &mut PlainReader<'_>,
    dec: &mut Decider,
) -> Result<Vec<String>, Error> {
    let mut users: Vec<Vec<usize>> = vec![Vec::new(); body.vertices.len()];
    for usage in uses(body) {
        dec.charge_work(1)?;
        for vertex in body.edges[usage.edge].vertices {
            if !users[vertex].contains(&usage.edge) {
                users[vertex].push(usage.edge);
            }
        }
    }
    let mut settled = Vec::new();
    for shell in 0..body.shells.len() {
        for face in 0..body.shells[shell].faces.len() {
            for boundary in 0..body.shells[shell].faces[face].loops.len() {
                let own = &body.shells[shell].faces[face];
                let edges = &own.loops[boundary].edges;
                let count = edges.len();
                // Out and back again, with more of the boundary beside it.
                let loose: Vec<[usize; 3]> = (0..count)
                    .filter(|_| count > 2)
                    .filter_map(|out| {
                        let (there, back) = (&edges[out], &edges[(out + 1) % count]);
                        let ends = body.edges[there.edge].vertices;
                        let end = ends[usize::from(there.forward)];
                        let start = ends[usize::from(!there.forward)];
                        (there.edge == back.edge
                            && there.forward != back.forward
                            && start != end
                            && users[end].as_slice() == [there.edge])
                        .then_some([there.edge, start, end])
                    })
                    .collect();
                if loose.is_empty() {
                    continue;
                }
                let entity = (own.name.strip_prefix('#')).and_then(|id| id.parse().ok());
                let surface = match entity {
                    Some(entity) => match reader.source().topology(entity, dec)? {
                        Topology::Face {
                            surface: Some(surface),
                            ..
                        } => reader.surface(surface, dec)?,
                        _ => None,
                    },
                    None => None,
                };
                let Some(surface) = surface else { continue };
                for [index, start, end] in loose {
                    dec.charge_work(1)?;
                    let place = |vertex: usize| -> [f64; 3] {
                        let point = &body.vertices[vertex].source.point;
                        point.each_ref().map(Rational::to_f64_nearest)
                    };
                    let [Some(rim), Some(off)] =
                        [start, end].map(|vertex| surface.arm(place(vertex)))
                    else {
                        continue;
                    };
                    let pole = surface.pole(place(end));
                    let size = pole.map_or(rim, |(_, radius, _)| radius);
                    if surface.on_axis(place(end)) || off > MEANT * size || off > 0.5 * rim {
                        continue;
                    }
                    let from = body.vertices[start].source.point.clone();
                    let edge = &body.edges[index];
                    let drawn = match (pole, surface.tip(), &edge.curve) {
                        (Some((centre, radius, pole)), ..) => {
                            let (Some(centre), Some(pole), Some(radius)) =
                                (exact(centre), exact(pole), Rational::from_f64_exact(radius))
                            else {
                                continue;
                            };
                            let out = crate::exact::sub(&from, &centre);
                            let up = crate::exact::sub(&pole, &centre);
                            let arc = Placement {
                                axis: crate::exact::cross(&out, &up),
                                origin: centre,
                                ref_dir: out,
                            };
                            Some((Curve::Circle(arc, radius), pole))
                        }
                        (None, Some(tip), Curve::Line(..)) => exact(tip).map(|tip| {
                            let way = crate::exact::sub(&tip, &from);
                            let forward = edge.vertices[0] == start;
                            let first = if forward { &from } else { &tip };
                            (Curve::Line(first.clone(), way), tip)
                        }),
                        _ => None,
                    };
                    let Some((curve, closes)) = drawn else {
                        continue;
                    };
                    body.vertices[end].source.point = closes;
                    let edge = &mut body.edges[index];
                    // It goes from the start to the pole, whichever way the edge does.
                    edge.curve = curve;
                    edge.curve_same_sense = edge.vertices[0] == start;
                    edge.redrawn = true;
                    // It counts along the file's curve.
                    edge.source_range = None;
                    settled.push(edge.name.clone());
                }
            }
        }
    }
    Ok(settled)
}

fn exact(place: [f64; 3]) -> Option<Vec3> {
    let [x, y, z] = place.map(Rational::from_f64_exact);
    Some([x?, y?, z?])
}

fn uses(body: &TolerantBody) -> impl Iterator<Item = &TolerantUse> {
    let faces = body.shells.iter().flat_map(|shell| &shell.faces);
    faces.flat_map(|face| face.loops.iter().flat_map(|bound| &bound.edges))
}
