//! The retained numerical fit, drawn face by face within the chord target.
use std::{cell::RefCell, collections::BTreeSet};

use catallax_numbers::{Decider, Rational, Refusal, refund_on_refusal};
use catallax_shapes::Curve;
use catallax_topology::{BodyId, BodyKind, EdgeId, FaceId, Model, numerical::NumericalBody};

use super::{
    imported::{Node, SurfaceSamples, push},
    looking_out,
    places::Places,
    region::{Limits, Region, bends, control, draw, draw_other, failure},
    shell::settle,
    sides::Shared,
    turning::{Closure, Corners, Turning, closes, note_edge},
};
use crate::float::{
    DisplayDescription, DisplayEdge, DisplayEdgeUse, DisplayFace, DisplayOptions, describe_body,
    describe_readable_numerical, evaluate::Projector,
};
use crate::{PreviewEdge, PreviewFace, PreviewMesh, PreviewOptions, Triangle};

type P = [f64; 3];
type Uv = [f64; 2];

/// Times the edges may be sampled twice as finely for a face whose boundary
/// bends in its chart or crosses itself there.
const EDGE_ROUNDS: i32 = 6;

/// Times the chords of straight edges may be split where they bend in a chart.
const BEND_ROUNDS: usize = 24;

/// A described surface, sampled in the body's own coordinates. A sample is a
/// few dozen products; the cells, triangles and chords that ask for them are
/// what is charged.
struct Carrier<'a> {
    projector: RefCell<Projector<'a>>,
    origin: P,
    /// Where a turn starts along each axis that closes without saying so, and
    /// its width.
    seams: Limits,
}
impl Carrier<'_> {
    fn wrap(&self, mut uv: Uv) -> Uv {
        for (value, seam) in uv.iter_mut().zip(self.seams) {
            if let Some([low, width]) = seam
                && !(low..=low + width).contains(value)
            {
                *value = low + (*value - low).rem_euclid(width);
            }
        }
        self.projector.borrow().canonical(uv)
    }
}
impl SurfaceSamples for Carrier<'_> {
    fn position(&self, uv: Uv, _: &mut Decider) -> Result<P, Refusal> {
        let uv = self.wrap(uv);
        let point = self.projector.borrow_mut().position(uv);
        Ok(std::array::from_fn(|axis| point[axis] + self.origin[axis]))
    }
    fn normal(&self, uv: Uv, _: &mut Decider) -> Result<P, Refusal> {
        let uv = self.wrap(uv);
        let (_, [u, v]) = self.projector.borrow_mut().jet(uv);
        Ok(crate::float::evaluate::cross(u, v))
    }
    fn corners(&self, axis: usize) -> Vec<f64> {
        self.projector.borrow().corners(axis)
    }
}

/// Draws the body at the chord target, or at the finest of a few coarser
/// targets the caller's limits reach.
pub(super) fn preview(
    body: &NumericalBody,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<PreviewMesh<String, String>, Refusal> {
    let mut limit = None;
    for scale in [1, 4, 16, 64] {
        dec.check_deadline()?;
        let coarser = PreviewOptions {
            chord_tolerance: &options.chord_tolerance * &Rational::from(scale),
            ..options.clone()
        };
        match refund_on_refusal(|| within(body, &coarser, dec)) {
            Ok(mesh) if body.kind() == BodyKind::Solid => return looking_out(mesh, &coarser),
            Ok(mesh) => return Ok(mesh),
            Err(reason) if limited(&reason) => {
                limit.get_or_insert(reason);
            }
            Err(reason) => return Err(reason),
        }
    }
    dec.check_deadline()?;
    Err(limit.unwrap_or_else(|| failure("body has no drawable target")))
}

/// Draws an exact body whose edges touch or cross as chords, each face by its own chart.
///
/// The exact drawing splits chords that meet until they part. Those of edges that do
/// touch never part, as where a corner of a hole lies on an edge with no corner there.
/// Here the face is cut open at the places where they meet.
pub(super) fn of_exact(
    model: &Model,
    body: BodyId,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<PreviewMesh, Refusal> {
    let read = DisplayOptions {
        chord_tolerance: options.chord_tolerance.to_f64_nearest() * 0.125,
        max_edge_points: options.max_vertices,
    };
    let DisplayDescription {
        version,
        origin,
        edges,
        faces,
    } = describe_body(model, body, &read)?;
    let edge_ids: Vec<EdgeId> = edges.iter().map(|edge| edge.edge).collect();
    let face_ids: Vec<FaceId> = faces.iter().map(|face| face.face).collect();
    let described = DisplayDescription {
        version,
        origin,
        edges: edges
            .into_iter()
            .enumerate()
            .map(|(index, edge)| DisplayEdge {
                edge: index.to_string(),
                points: edge.points,
            })
            .collect(),
        faces: faces
            .into_iter()
            .enumerate()
            .map(|(index, face)| DisplayFace {
                face: index.to_string(),
                reversed: face.reversed,
                surface: face.surface,
                bounds: face.bounds,
                periods: face.periods,
                loops: face.loops,
            })
            .collect(),
    };
    let mesh = pass(&described, (None, 0.0), options, dec)?
        .ok_or_else(|| failure("a drawing that may ask for nothing asked for finer edges"))?;
    let own = |name: &str| name.parse::<usize>().unwrap_or(usize::MAX);
    let face_of = |name: &str| {
        let id = face_ids.get(own(name)).copied();
        id.ok_or_else(|| failure("a drawn face has no number"))
    };
    Ok(PreviewMesh {
        positions: mesh.positions,
        triangles: mesh
            .triangles
            .into_iter()
            .map(|triangle| {
                Ok(Triangle {
                    vertices: triangle.vertices,
                    face: face_of(&triangle.face)?,
                })
            })
            .collect::<Result<_, Refusal>>()?,
        faces: mesh
            .faces
            .into_iter()
            .map(|face| {
                Ok(PreviewFace {
                    face: face_of(&face.face)?,
                    triangles: face.triangles,
                })
            })
            .collect::<Result<_, Refusal>>()?,
        edges: edge_ids
            .into_iter()
            .zip(mesh.edges)
            .map(|(edge, drawn)| PreviewEdge {
                edge,
                vertices: drawn.vertices,
            })
            .collect(),
        omitted: Vec::new(),
    })
}

fn limited(reason: &Refusal) -> bool {
    control(reason) || reason.code == "mesh.display-description"
}

/// What a drawing lacks of its edges.
#[derive(Default)]
pub(super) struct Asked {
    /// Whether the curved ones have to be sampled more finely.
    finer: bool,
    /// Chords that bend away from their edge on a face: the edge, and its points at the
    /// two ends.
    chords: Vec<(usize, [usize; 2])>,
}

fn within(
    body: &NumericalBody,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<PreviewMesh<String, String>, Refusal> {
    let def = body.definition();
    let count = def.edges.len();
    let straight = straight_with_trims(body);
    let mut splits: Vec<Vec<f64>> = vec![Vec::new(); count];
    let (mut fineness, mut round) = (0, 0);
    loop {
        dec.charge_traversal(count as u64)?;
        let mut unread = Vec::new();
        let description = describe_readable_numerical(
            body,
            &DisplayOptions {
                // An eighth of the target, as every other sampled edge: a
                // straight-walled face takes no other points.
                chord_tolerance: options.chord_tolerance.to_f64_nearest() * 0.125
                    / f64::from(1 << (2 * fineness)),
                max_edge_points: options.max_vertices.saturating_add(count.saturating_mul(2)),
            },
            &splits,
            &mut unread,
        )?;
        if let Some((_, reason)) = unread.into_iter().next() {
            return Err(reason);
        }
        let tolerance = body.tolerances().largest_mm().to_f64_nearest();
        let mut asked = Asked::default();
        let open = fineness < EDGE_ROUNDS && round < BEND_ROUNDS;
        let asks = (open.then_some(&mut asked), tolerance);
        if let Some(mesh) = pass(&description, asks, options, dec)? {
            return Ok(mesh);
        }
        round += 1;
        let before = splits.clone();
        for (edge, points) in asked.chords {
            // A curved edge gets points as it is sampled more finely, and a straight
            // one whose trims have no curve of their own is straight on its faces.
            if !straight[edge] {
                asked.finer = true;
                continue;
            }
            let known = &before[edge];
            let place = |at: usize| match at {
                0 => 0.0,
                at => known.get(at - 1).copied().unwrap_or(1.0),
            };
            let [from, to] = points.map(place);
            splits[edge].push((from + to) * 0.5);
        }
        for row in &mut splits {
            row.sort_by(f64::total_cmp);
            row.dedup_by(|a, b| a.total_cmp(b).is_eq());
        }
        fineness += i32::from(asked.finer);
    }
}

/// Which edges are straight and have a trim with a curve of its own.
fn straight_with_trims(body: &NumericalBody) -> Vec<bool> {
    let def = body.definition();
    let trims = body.native_trims().iter();
    let trims: BTreeSet<_> = trims
        .map(|trim| (trim.face.as_str(), trim.boundary, trim.use_index))
        .collect();
    let mut found = vec![false; def.edges.len()];
    for face in &def.faces {
        for (boundary, row) in face.loops.iter().enumerate() {
            for (at, usage) in row.iter().enumerate() {
                found[usage.edge] |= matches!(def.edges[usage.edge].curve, Curve::Line(_))
                    && trims.contains(&(face.key.as_str(), boundary, at));
            }
        }
    }
    found
}

/// One drawing over the description's edges, or `None` where it may ask for more
/// points of them and a face does.
pub(super) fn pass(
    description: &DisplayDescription<String, String>,
    (mut asked, tolerance): (Option<&mut Asked>, f64),
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<Option<PreviewMesh<String, String>>, Refusal> {
    let mut mesh = PreviewMesh::default();
    let ends = description
        .edges
        .iter()
        .flat_map(|edge| [edge.points.first(), edge.points.last()])
        .flatten();
    let mut places = Places::of(
        ends.map(|point| std::array::from_fn(|axis| point[axis] + description.origin[axis])),
    );
    let mut corners = Corners::new();
    let mut rows = Vec::with_capacity(description.edges.len());
    for edge in &description.edges {
        dec.charge_traversal(edge.points.len() as u64)?;
        let count = edge.points.len();
        let mut row = Vec::with_capacity(count);
        for (i, point) in edge.points.iter().enumerate() {
            let position = std::array::from_fn(|axis| point[axis] + description.origin[axis]);
            // Edges share the points their ends have in common.
            row.push(if i == 0 || i + 1 == count {
                places.corner(position, &mut mesh, options)?
            } else {
                push(&mut mesh, position, options)?
            });
        }
        note_edge(&mut corners, &row, &mesh.positions, tolerance);
        mesh.edges.push(PreviewEdge {
            edge: edge.edge.clone(),
            vertices: row.clone(),
        });
        rows.push(row);
    }
    let mut sides = Shared::of(&mesh);
    let chord = options.chord_tolerance.to_f64_nearest();
    let mut carriers = Vec::with_capacity(description.faces.len());
    for face in &description.faces {
        let projector = Projector::new(&face.surface, None)
            .ok_or_else(|| failure(format!("face {} has no evaluator", face.face)))?;
        let limits: Limits = std::array::from_fn(|axis| {
            projector.domain[axis].filter(|_| face.periods[axis].is_none())
        });
        let mut carrier = Carrier {
            projector: RefCell::new(projector),
            origin: description.origin,
            seams: [None; 2],
        };
        let mut periods = face.periods;
        for axis in 0..2 {
            if let Some([low, high]) = limits[axis]
                && closes(&carrier, (axis, limits), tolerance, dec)?
            {
                carrier.seams[axis] = Some([low, high - low]);
                periods[axis] = Some(high - low);
            }
        }
        carriers.push((carrier, (periods, limits)));
    }
    let mut faces = Vec::with_capacity(description.faces.len());
    for (face, (carrier, charts)) in description.faces.iter().zip(&carriers) {
        dec.check_deadline()?;
        let mut uses = face.loops.iter().flat_map(|trim| &trim.uses);
        let near = uses.find_map(|usage| Some(usage.samples.first()?.uv));
        let near = near.unwrap_or(face.bounds.map(|[low, _]| low));
        let loops = face.loops.iter().map(|trim| {
            let uses = trim.uses.iter().map(|usage| {
                let row = &rows[usage.edge];
                let points = usage.samples.iter();
                let points = points.map(|sample| mesh.positions[row[sample.point]]);
                (usage.edge, points.collect())
            });
            uses.collect()
        });
        let closure = Closure::of(*charts, tolerance, near).with_loops(loops);
        let surface = Turning {
            carrier,
            closure: &closure,
        };
        let mut boundaries = Vec::new();
        for trim in &face.loops {
            // A band's two rims can come as one loop, which then breaks off
            // between them.
            let ends = |usage: &DisplayEdgeUse| {
                let row = &rows[usage.edge];
                [usage.samples.first(), usage.samples.last()].map(|sample| Some(row[sample?.point]))
            };
            for uses in trim.uses.chunk_by(|a, b| ends(a)[1] == ends(b)[0]) {
                boundaries.push(boundary(uses, &rows, charts.0)?);
                let Some(asked) = asked.as_deref_mut() else {
                    continue;
                };
                for usage in uses {
                    for pair in usage.samples.windows(2) {
                        let ends = [pair[0].point, pair[1].point];
                        if rows[usage.edge][ends[0]] == rows[usage.edge][ends[1]] {
                            continue;
                        }
                        let uv = [pair[0].uv, pair[1].uv];
                        let row = &rows[usage.edge];
                        let at_corner = ends.map(|end| corners.get(&row[end]).copied());
                        if bends(&surface, (uv, at_corner), chord, dec)?.is_some() {
                            asked.chords.push((usage.edge, ends));
                        }
                    }
                }
            }
        }
        let region = Region {
            name: &face.face,
            same_sense: !face.reversed,
            natural: boundaries.is_empty().then_some(face.bounds),
            boundaries,
            vertex: None,
            closure,
            corners: &corners,
        };
        faces.push((region, carrier));
    }
    if asked.as_ref().is_some_and(|asked| !asked.chords.is_empty()) {
        return Ok(None);
    }
    let mut drawn = Vec::with_capacity(faces.len());
    for (region, carrier) in &faces {
        let found = draw(
            region,
            *carrier,
            (false, &mut sides),
            |_, _| {
                let asks = asked.as_deref_mut();
                Ok(asks.map(|asked| asked.finer = true).is_some())
            },
            &mut mesh,
            options,
            dec,
        )
        .map_err(|mut reason| {
            reason.detail = format!("face {}: {}", region.name, reason.detail);
            reason
        })?;
        if asked.as_ref().is_some_and(|asked| asked.finer) {
            return Ok(None);
        }
        drawn.extend(found);
    }
    let mut other = |face: usize, mesh: &mut PreviewMesh<String, String>, dec: &mut Decider| {
        let (region, carrier) = &faces[face];
        draw_other(region, *carrier, &mut sides, mesh, options, dec)
    };
    let solid = 0..drawn.len();
    settle(&mut mesh, &drawn, &[solid], &mut other, dec)?;
    dec.check_deadline()?;
    Ok(Some(mesh))
}

/// A boundary's nodes from a point back to the same point. Each use starts on
/// the turn its predecessor ended on.
fn boundary(
    uses: &[DisplayEdgeUse],
    rows: &[Vec<usize>],
    periods: [Option<f64>; 2],
) -> Result<Vec<Node>, Refusal> {
    let mut nodes: Vec<Node> = Vec::new();
    for usage in uses {
        let mut shift = [0.0; 2];
        for (i, sample) in usage.samples.iter().enumerate() {
            let mesh = rows[usage.edge][sample.point];
            if i == 0
                && let Some(last) = nodes.last()
            {
                if last.mesh != mesh {
                    return Err(failure("numerical trim loop is not connected"));
                }
                for axis in 0..2 {
                    if let Some(period) = periods[axis] {
                        shift[axis] = ((last.uv[axis] - sample.uv[axis]) / period).round() * period;
                    }
                }
            }
            let uv: Uv = std::array::from_fn(|axis| sample.uv[axis] + shift[axis]);
            if nodes.last().is_some_and(|last| {
                last.mesh == mesh && (0..2).all(|axis| (last.uv[axis] - uv[axis]).abs() <= 1e-9)
            }) {
                continue;
            }
            nodes.push(Node { uv, mesh });
        }
    }
    if nodes.len() < 4 || nodes[0].mesh != nodes[nodes.len() - 1].mesh {
        return Err(failure("numerical trim loop is not closed"));
    }
    Ok(nodes)
}
