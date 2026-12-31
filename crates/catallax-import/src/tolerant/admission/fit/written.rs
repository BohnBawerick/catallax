//! The check of a file its own writer has just written.

use super::*;
use crate::geometry_source::{Curve as SourceCurve, Geometry, ParsedStep};
use crate::tolerant::admission::Written;
use crate::tolerant::native::{NativeUvCurve, PAST_BORDER, placed};

/// Checks that a body can be taken as it was written, under the tolerance its file
/// records for all of it. Nothing is measured.
///
/// Every use of an edge on a curved face has a u/v curve in the file. A use with none,
/// one whose u/v curve leaves its surface, and an edge that runs past the interval of
/// its u/v curve by more than the recorded tolerance are refused.
pub(in super::super) fn check_written_body(
    context: &mut Context<'_>,
    body: &mut TolerantBody,
    written: &Written,
    recorded_mm: &Rational,
    dec: &mut Decider,
) -> Result<TolerantCounts, Error> {
    context.stage = NativeStage::ManifoldIncidence;
    let counts = manifold(body, dec)?;
    context.stage = NativeStage::CurveFit;
    let mut meter = Meter::default();
    let vertices = vertex_points(body)?;
    let active = active_edges(body);
    let mut edges = Vec::with_capacity(body.edges.len());
    for (index, is_active) in active.iter().enumerate() {
        let read = is_active.then(|| {
            let known = id(&body.edges[index].name).and_then(|entity| written.edges.get(&entity));
            match known {
                Some((range, points)) => {
                    let curve = context.reader.curve_of(&body.edges[index], dec)?;
                    let curve = curve.ok_or_else(|| unread(&body.edges[index].name, "curve"))?;
                    let points = std::iter::zip(0.., points).map(|(station, &point_mm)| {
                        let uncertainty_mm = 8.0 * f64::EPSILON * norm(point_mm);
                        let t = sample_station(*range, station, STATIONS);
                        (t, sample((point_mm, uncertainty_mm)))
                    });
                    Ok(Edge {
                        curve,
                        points: points.collect(),
                    })
                }
                None => edge(&mut context.reader, body, index, &vertices, &mut meter, dec),
            }
        });
        edges.push(read.transpose()?);
    }
    let recorded_mm = recorded_mm.clone().max(body.options.initial_mm.clone());
    let recorded = recorded_mm.to_f64_nearest();
    context.stage = NativeStage::SurfaceFit;
    for face in body.shells.iter().flat_map(|shell| &shell.faces) {
        dec.check_deadline()?;
        let entity = surface_entity(&context.reader, face, dec)?;
        let surface = surface_of(&mut context.reader, face, entity, dec)?
            .ok_or_else(|| unread(&face.name, "surface"))?;
        if face.loops.iter().all(|boundary| boundary.edges.is_empty()) {
            let entity = entity.ok_or_else(|| unread(&face.name, "closed face"))?;
            closes_alone(context, entity, &surface, recorded, &mut Width(0.0), dec)?;
            continue;
        }
        // The coordinates of a plane are those of the points themselves.
        if matches!(face.surface, Surface::Plane(_)) {
            continue;
        }
        let closes = surface.closes(&mut meter);
        meter.charge(dec)?;
        let mut repeated = std::collections::BTreeMap::<usize, usize>::new();
        for usage in face.loops.iter().flat_map(|boundary| &boundary.edges) {
            let edge = edges[usage.edge].as_ref().expect("active source edge");
            let parsed = context.reader.source();
            let curve = body.edges[usage.edge].source_curve(parsed, dec)?;
            let associated = match (curve, entity) {
                (Some(curve), Some(surface)) => pcurves(parsed, curve, surface, dec)?,
                _ => Vec::new(),
            };
            let occurrence = repeated.entry(usage.edge).or_default();
            let pcurve = associated.get(*occurrence % associated.len().max(1));
            *occurrence += 1;
            let Some(pcurve) = pcurve else {
                return Err(refused("the written file has no u/v curve for an edge use"));
            };
            let on_face = match written.pcurves.get(pcurve) {
                Some(places) => places.clone(),
                None => read_places(parsed, *pcurve, context.angles, edge, recorded, dec)?,
            };
            dec.charge_work(on_face.len() as u64)?;
            if !on_face.iter().all(|uv| has_place(&surface, closes, *uv)) {
                return Err(refused("a written u/v curve leaves its surface"));
            }
        }
    }
    context.stage = NativeStage::ToleranceGrowth;
    for (edge, _) in std::iter::zip(&mut body.edges, active).filter(|(_, active)| *active) {
        edge.tolerance_mm = recorded_mm.clone();
    }
    for vertex in &mut body.vertices {
        vertex.tolerance_mm = recorded_mm.clone();
    }
    body.options.maximum_mm = body.options.maximum_mm.clone().max(recorded_mm.clone());
    body.maximum_attained_mm = recorded_mm;
    Ok(counts)
}

fn refused(detail: &str) -> Error {
    invalid("import.tolerant-inconsistent-trace", detail)
}

/// The places of an edge's stations on its u/v curve.
///
/// The ends of the edge were placed on its 3D curve from the vertices, and a vertex is
/// held to its edge's end only within the tolerance. So the edge may run that far past
/// the interval of its u/v curve, and no farther. The chord to the next station gives
/// the edge's speed there.
fn read_places(
    parsed: &ParsedStep,
    pcurve: u64,
    angles: &AngleUnit,
    edge: &Edge,
    tolerance: f64,
    dec: &mut Decider,
) -> Result<Vec<[f64; 2]>, Error> {
    let curve = NativeUvCurve::from_source(parsed, pcurve, angles.clone(), dec)?;
    let points = &edge.points;
    let mut places = Vec::with_capacity(points.len());
    for (index, (t, there)) in points.iter().enumerate() {
        let (uv, moved) = curve.sample_nearest(*t, dec)?;
        if moved > 0.0 {
            let (beside, point) = &points[if index == 0 { 1 } else { index - 1 }];
            let step = (beside - t).abs();
            let chord = norm(subtract(point.point_mm, there.point_mm));
            if step <= 0.0 || moved * chord > tolerance * step {
                return Err(refused(
                    "an edge runs past the interval of its u/v curve by more than the recorded tolerance",
                ));
            }
        }
        places.push(uv);
    }
    Ok(places)
}

/// Whether the surface has a place, which an edge along a border may be past by no more
/// than its fit. A spline that closes ends where it starts, and a number past either
/// end is counted on from the other.
fn has_place(surface: &PlainSurface, closes: [bool; 2], uv: [f64; 2]) -> bool {
    let (limits, turns) = (surface.limits(), surface.turns());
    (0..2).all(|axis| {
        let Some([low, high]) = limits[axis] else {
            return uv[axis].is_finite();
        };
        let turn = turns[axis].or(closes[axis].then_some(high - low));
        let held = rules::held(uv[axis], [low, high]);
        placed(uv[axis], limits[axis], turn, PAST_BORDER).is_some()
            || (held - uv[axis]).abs() <= 1e-7 * (1.0 + uv[axis].abs())
    })
}

/// The u/v curves a surface curve has on one surface.
fn pcurves(
    parsed: &ParsedStep,
    mut curve: u64,
    surface: u64,
    dec: &mut Decider,
) -> Result<Vec<u64>, Error> {
    for _ in 0..=rules::NESTED {
        match parsed.geometry(curve, dec)? {
            Geometry::Curve(SourceCurve::SurfaceCurve(parent, associated, _, _)) => {
                let mut result = Vec::new();
                for entity in associated {
                    if let Geometry::Curve(SourceCurve::Pcurve(basis, _)) =
                        parsed.geometry(entity, dec)?
                        && basis == surface
                    {
                        result.push(entity);
                    }
                }
                if !result.is_empty() {
                    return Ok(result);
                }
                curve = parent;
            }
            _ => return Ok(Vec::new()),
        }
    }
    Err(invalid(
        "import.tolerant-broken-reference",
        "cyclic source surface-curve association",
    ))
}
