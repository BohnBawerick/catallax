//! Seams that end beside the point where their surface closes.
//!
//! A program that needs a ball or a cone cut open draws a seam on it, from the rim to
//! the pole or the tip. The seam is no edge of the part: the face lies on both sides of
//! it, and it ends in a corner that nothing else has. A file that writes its directions
//! to a few digits has the seam end a little beside the pole. Then the face is no longer
//! open there. It has a slit that stops short of the pole, and the pole is inside it.
//!
//! No reader that works in the parameters of the surface can follow that boundary, and
//! the slit says nothing about the part.
//!
//! The tip of a cone is a corner of the part, and the surface says where it is. So a
//! straight seam is drawn anew, from the rim to the tip. The pole of a ball is a place
//! like any other. There the seam is dropped: the face is the same set of points without
//! it, and whoever needs the face open cuts it where the surface closes.

use super::*;
use crate::geometry_source::Topology;
use crate::tolerant::plain::PlainReader;

/// How near a seam's end is to the axis, against its other end, where it was meant to
/// be on it: directions of three digits. One that ends further away is a real slit.
const MEANT: f64 = 0.01;

/// What was done with a loose seam.
pub(crate) enum Loose {
    /// It goes to the tip now.
    Redrawn(String),
    Dropped(String),
}

/// Puts the loose seams of a body right, and names them.
pub(crate) fn settle_loose_seams(
    body: &mut TolerantBody,
    reader: &mut PlainReader<'_>,
    dec: &mut Decider,
) -> Result<Vec<Loose>, Error> {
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
                let found = (0..count).filter(|_| count > 2).find_map(|out| {
                    let (there, back) = (&edges[out], &edges[(out + 1) % count]);
                    let ends = body.edges[there.edge].vertices;
                    let end = ends[usize::from(there.forward)];
                    let start = ends[usize::from(!there.forward)];
                    (there.edge == back.edge
                        && there.forward != back.forward
                        && start != end
                        && users[end].as_slice() == [there.edge])
                    .then_some((out, start, end))
                });
                let Some((out, start, end)) = found else {
                    continue;
                };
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
                let place = |vertex: usize| -> [f64; 3] {
                    let point = &body.vertices[vertex].source.point;
                    point.each_ref().map(Rational::to_f64_nearest)
                };
                let Some(surface) = surface.filter(|surface| {
                    let arms = [start, end].map(|vertex| surface.arm(place(vertex)));
                    !surface.on_axis(place(end))
                        && matches!(arms, [Some(rim), Some(tip)] if tip <= MEANT * rim)
                }) else {
                    continue;
                };
                let index = edges[out].edge;
                let name = body.edges[index].name.clone();
                let tip = surface.tip().map(|tip| tip.map(Rational::from_f64_exact));
                if let (Some([Some(x), Some(y), Some(z)]), Curve::Line(..)) =
                    (tip, &body.edges[index].curve)
                {
                    body.vertices[end].source.point = [x, y, z];
                    let edge = &mut body.edges[index];
                    let ends = edge.vertices.map(|v| &body.vertices[v].source.point);
                    let way = crate::exact::sub(ends[1], ends[0]);
                    let way = if edge.curve_same_sense {
                        way
                    } else {
                        way.map(|value| -value)
                    };
                    edge.curve = Curve::Line(ends[0].clone(), way);
                    edge.redrawn = true;
                    // It counts along the file's line.
                    edge.source_range = None;
                    settled.push(Loose::Redrawn(name));
                    continue;
                }
                // Only a ball is cut open again where it is written.
                if !surface.is_ball() {
                    continue;
                }
                let own = &mut body.shells[shell].faces[face].loops[boundary].edges;
                settled.push(Loose::Dropped(name));
                // The rest of the boundary starts where the seam left it.
                own.rotate_left(out);
                own.drain(..2);
            }
        }
    }
    Ok(settled)
}

fn uses(body: &TolerantBody) -> impl Iterator<Item = &TolerantUse> {
    let faces = body.shells.iter().flat_map(|shell| &shell.faces);
    faces.flat_map(|face| face.loops.iter().flat_map(|bound| &bound.edges))
}
