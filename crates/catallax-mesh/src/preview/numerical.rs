//! The retained numerical fit, drawn face by face within the chord target.
use std::{cell::RefCell, collections::BTreeMap};

use catallax_numbers::{Decider, Rational, Refusal, refund_on_refusal};
use catallax_topology::{BodyKind, numerical::NumericalBody};

use super::{
    imported::{Node, SurfaceSamples, push},
    looking_out,
    region::{Limits, Region, bends, control, draw, draw_other, failure},
    shell::settle,
    sides::Shared,
    turning::{Closure, Corners, Turning, closes},
};
use crate::float::{
    DisplayDescription, DisplayEdgeUse, DisplayOptions, describe_numerical_body,
    evaluate::Projector,
};
use crate::{PreviewEdge, PreviewMesh, PreviewOptions};

type P = [f64; 3];
type Uv = [f64; 2];

/// Times the edges may be sampled twice as finely for a face whose boundary
/// bends in its chart or crosses itself there.
const EDGE_ROUNDS: i32 = 6;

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

fn limited(reason: &Refusal) -> bool {
    control(reason) || reason.code == "mesh.display-description"
}

fn within(
    body: &NumericalBody,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<PreviewMesh<String, String>, Refusal> {
    let count = body.definition().edges.len();
    for round in 0..=EDGE_ROUNDS {
        dec.charge_traversal(count as u64)?;
        let description = describe_numerical_body(
            body,
            &DisplayOptions {
                // An eighth of the target, as every other sampled edge: a
                // straight-walled face takes no other points.
                chord_tolerance: options.chord_tolerance.to_f64_nearest() * 0.125
                    / f64::from(1 << (2 * round)),
                max_edge_points: options.max_vertices.saturating_add(count.saturating_mul(2)),
            },
        )?;
        let tolerance = body.tolerances().largest_mm().to_f64_nearest();
        let finer = round < EDGE_ROUNDS;
        if let Some(mesh) = pass(&description, (finer, tolerance), options, dec)? {
            return Ok(mesh);
        }
    }
    unreachable!("the last round asks for no finer edges")
}

/// One drawing over the description's edges, or `None` where `finer` is
/// allowed and a face needs its edges sampled more finely.
pub(super) fn pass(
    description: &DisplayDescription<String, String>,
    (finer, tolerance): (bool, f64),
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<Option<PreviewMesh<String, String>>, Refusal> {
    let mut mesh = PreviewMesh::default();
    let mut vertices = BTreeMap::new();
    let mut rows = Vec::with_capacity(description.edges.len());
    for edge in &description.edges {
        dec.charge_traversal(edge.points.len() as u64)?;
        let count = edge.points.len();
        let mut row = Vec::with_capacity(count);
        for (i, point) in edge.points.iter().enumerate() {
            let position = std::array::from_fn(|axis| point[axis] + description.origin[axis]);
            // Edges share the points their ends have in common.
            row.push(if i == 0 || i + 1 == count {
                let key = point.map(f64::to_bits);
                match vertices.get(&key) {
                    Some(&index) => index,
                    None => {
                        let index = push(&mut mesh, position, options)?;
                        vertices.insert(key, index);
                        index
                    }
                }
            } else {
                push(&mut mesh, position, options)?
            });
        }
        mesh.edges.push(PreviewEdge {
            edge: edge.edge.clone(),
            vertices: row.clone(),
        });
        rows.push(row);
    }
    let corners: Corners = vertices.into_values().map(|at| (at, tolerance)).collect();
    let mut sides = Shared::of(&mesh);
    let chord = options.chord_tolerance.to_f64_nearest();
    let mut wanted = false;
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
                let nodes = boundary(uses, &rows, charts.0)?;
                if finer {
                    for pair in nodes.windows(2).filter(|pair| pair[0].mesh != pair[1].mesh) {
                        wanted |= bends(&surface, [pair[0].uv, pair[1].uv], chord, dec)?;
                    }
                }
                boundaries.push(nodes);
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
    if wanted {
        return Ok(None);
    }
    let mut drawn = Vec::with_capacity(faces.len());
    for (region, carrier) in &faces {
        let found = draw(
            region,
            *carrier,
            (false, &mut sides),
            |_, _| {
                wanted |= finer;
                Ok(finer)
            },
            &mut mesh,
            options,
            dec,
        )
        .map_err(|mut reason| {
            reason.detail = format!("face {}: {}", region.name, reason.detail);
            reason
        })?;
        if wanted {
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
