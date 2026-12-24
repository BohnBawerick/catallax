//! The last pass over a body: every edge read in binary64 and nothing rebuilt.
//!
//! The passes before it enclose each sample, read the gap rule on each u/v
//! curve and rebuild traces to the starting tolerance. A file of a few
//! thousand edges can spend the whole allowance on that, or on the exact
//! attempts before it, and its body would then stay a set of surfaces. This
//! pass needs a small part of the allowance ([`super::super::plain_work`]),
//! which the opening keeps back for it.
//!
//! It checks the same discrete topology and the same 17 stations on every
//! edge use. At each station it takes the surface point nearest to the edge,
//! or the one at the file's u/v curve where every station of that curve is
//! within the import cap. The distance found, with what binary64 loses there,
//! goes into the tolerances of the edge, its vertices and the face, as the
//! measured passes put theirs.

use super::*;
use crate::tolerant::plain::{Meter, PlainCurve, PlainReader, PlainSurface};

struct Edge {
    source_curve: Option<u64>,
    curve: Arc<PlainCurve>,
    points: Vec<(f64, NativeSample)>,
}

fn unread(name: &str, what: &str) -> Error {
    invalid(
        "import.tolerant-broken-reference",
        format!("{name}: the last pass has no binary64 form for this {what}"),
    )
}

/// A gap no tolerance may stand for: over what a caller may opt in to.
fn covered(gap: f64, place: &str) -> Result<f64, Error> {
    if gap <= n::tolerance::import_opt_in_limit_mm().to_f64_nearest() {
        Ok(gap)
    } else {
        Err(invalid(
            "import.tolerant-fit",
            format!("{place} lies {gap:.3e} mm off its carrier"),
        ))
    }
}

fn gap(a: NativeSample, b: NativeSample) -> f64 {
    norm(subtract(a.point_mm, b.point_mm)) + a.uncertainty_mm + b.uncertainty_mm
}

fn sample((point_mm, uncertainty_mm): ([f64; 3], f64)) -> NativeSample {
    NativeSample {
        point_mm,
        uncertainty_mm,
    }
}

fn edge(
    reader: &mut PlainReader<'_>,
    body: &TolerantBody,
    index: usize,
    vertices: &[NativeSample],
    meter: &mut Meter,
    dec: &mut Decider,
) -> Result<Edge, Error> {
    let edge = &body.edges[index];
    let source_curve = match id(&edge.name) {
        Some(entity) => match reader.source().topology(entity, dec)? {
            Topology::Edge { curve, .. } => curve,
            _ => None,
        },
        None => None,
    };
    let curve = match (source_curve, &edge.curve) {
        (Some(entity), _) => reader.curve(entity, dec)?,
        (None, Curve::Line(origin, direction)) => {
            PlainCurve::line(point(origin)?.point_mm, point(direction)?.point_mm).map(Arc::new)
        }
        _ => None,
    }
    .ok_or_else(|| unread(&edge.name, "curve"))?;
    let ends = edge
        .vertices
        .map(|vertex| curve.project(vertices[vertex].point_mm, meter));
    let closed = edge.vertices[0] == edge.vertices[1];
    let range = match &edge.source_range {
        Some(range) => range.each_ref().map(Rational::to_f64_nearest),
        None => curve
            .finite_range(ends, edge.curve_same_sense, closed, meter)
            .ok_or_else(|| unread(&edge.name, "closed curve"))?,
    };
    let points = (0..=STATIONS)
        .map(|station| {
            let t = sample_station(range, station, STATIONS);
            (t, sample(curve.point(t, meter)))
        })
        .collect();
    meter.charge(dec)?;
    Ok(Edge {
        source_curve,
        curve,
        points,
    })
}

/// The file's u/v curve at every station, where each is within the cap.
fn written(
    surface: &PlainSurface,
    file: &PlainCurve,
    edge: &Edge,
    forward: bool,
    mut previous: Option<[f64; 2]>,
    meter: &mut Meter,
) -> Option<Vec<([f64; 2], NativeSample)>> {
    let cap = crate::gap::auto_cap().to_f64_nearest();
    (0..=STATIONS)
        .map(|station| {
            let (t, target) = edge.points[if forward { station } else { STATIONS - station }];
            let ([u, v, _], _) = file.point(t, meter);
            let uv = surface.align([u, v], previous);
            let found = sample(surface.point(uv, meter));
            previous = Some(uv);
            (gap(found, target) <= cap).then_some((uv, found))
        })
        .collect()
}

/// The nearest point of the surface at every station. Where the edge ends on
/// the axis of the surface any angle is u, and the station beside it says
/// which one the edge has there.
fn nearest(
    surface: &PlainSurface,
    edge: &Edge,
    forward: bool,
    previous: Option<[f64; 2]>,
    meter: &mut Meter,
) -> Vec<([f64; 2], NativeSample)> {
    let mut seed = previous;
    let mut held: f64 = 0.0;
    let mut found: Vec<([f64; 2], NativeSample)> = (0..=STATIONS)
        .map(|station| {
            let (_, target) = edge.points[if forward { station } else { STATIONS - station }];
            let nearest = surface.project(target.point_mm, seed, held, meter);
            let there = sample((nearest.point, surface.rounding(nearest.point)));
            held = held.max(norm(subtract(there.point_mm, target.point_mm)));
            seed = Some(nearest.uv);
            (nearest.uv, there)
        })
        .collect();
    for (at, beside) in [(0, 1), (STATIONS, STATIONS - 1)] {
        if surface.on_axis(found[at].1.point_mm) && !surface.on_axis(found[beside].1.point_mm) {
            found[at].0[0] = found[beside].0[0];
        }
    }
    found
}

/// Closes a loop that runs through the axis of its surface. Each use starts on
/// the sheet the one before it ended on, but at the axis it may start on any:
/// a loop round a sphere comes down the seam to the pole and goes back up it a
/// turn away. `through` says which uses start on the axis. The uses after the
/// first of them move by the turns the loop is off by, and
/// [`poles::insert`] then puts an edge in the gap at the axis.
fn close_at_axis(trims: &mut [NativeTrim], through: &[bool], period: f64) {
    let Some(after) = (1..trims.len()).find(|&index| through[index]) else {
        return;
    };
    let start = trims[0].samples[0].surface.parameters[0];
    let end = trims[trims.len() - 1].samples[STATIONS].surface.parameters[0];
    let turns = ((end - start) / period).round();
    if turns != 0.0 && !through[0] {
        for sample in trims[after..].iter_mut().flat_map(|trim| &mut trim.samples) {
            sample.surface.parameters[0] -= turns * period;
        }
    }
}

/// [`super::check_body`] for the last pass.
pub(in super::super) fn check_body(
    context: &mut Context<'_>,
    reader: &mut PlainReader<'_>,
    body: &mut TolerantBody,
    evidence: &mut TolerantEvidence,
    dec: &mut Decider,
) -> Result<TolerantCounts, Error> {
    context.stage = super::super::NativeStage::ManifoldIncidence;
    let counts = manifold(body, dec)?;
    context.stage = super::super::NativeStage::CurveFit;
    let mut meter = Meter::default();
    let mut tolerances = Tolerances::of(body)?;
    let vertices = tolerances.points.clone();
    let mut edges = Vec::with_capacity(body.edges.len());
    for index in 0..body.edges.len() {
        if !tolerances.active[index] {
            edges.push(None);
            continue;
        }
        let read = edge(reader, body, index, &vertices, &mut meter, dec)?;
        let name = &body.edges[index].name;
        let accumulator = &mut tolerances.edges[index];
        for (_, sample) in &read.points {
            accumulator.measure(sample.uncertainty_mm)?;
        }
        for (end, vertex) in [0, STATIONS].into_iter().zip(body.edges[index].vertices) {
            let residual = covered(gap(read.points[end].1, vertices[vertex]), name)?;
            accumulator.measure(residual)?;
            tolerances.vertices[vertex].measure(residual)?;
        }
        evidence.sampled_checks.push(SampledCheck {
            body: body.name.clone(),
            scope: name.clone(),
            check: "edge.binary64-endpoint-fit-and-finite-samples",
            samples: STATIONS + 3,
            maximum_residual_mm: accumulator.residual,
            converged: STATIONS + 3,
        });
        edges.push(Some(read));
    }
    context.stage = super::super::NativeStage::SurfaceFit;
    let mut pole_faces = std::collections::BTreeSet::new();
    for face in body.shells.iter().flat_map(|shell| &shell.faces) {
        dec.check_deadline()?;
        let entity = match id(&face.name) {
            Some(entity) => match reader.source().topology(entity, dec)? {
                Topology::Face { surface, .. } => surface,
                _ => None,
            },
            None => None,
        };
        let surface = match (entity, &face.surface) {
            (Some(entity), _) => reader.surface(entity, dec)?,
            (None, Surface::Plane(plane)) => PlainSurface::plane(
                point(&plane.origin)?.point_mm,
                point(&plane.axis)?.point_mm,
                point(&plane.ref_dir)?.point_mm,
            )
            .map(Arc::new),
            _ => None,
        }
        .ok_or_else(|| unread(&face.name, "surface"))?;
        let mut tolerance = Accumulator::new(body.options.initial_mm.to_f64_nearest());
        let mut fit_residual: f64 = 0.0;
        let mut sample_count = 0;
        let mut repeated = BTreeMap::<usize, usize>::new();
        for (boundary_index, boundary) in face.loops.iter().enumerate() {
            if let Some(vertex) = boundary.vertex {
                let target = vertices[vertex];
                let found = surface.project(target.point_mm, None, 0.0, &mut meter);
                let found = sample((found.point, surface.rounding(found.point)));
                let residual = covered(gap(found, target), &face.name)?;
                tolerance.measure(found.uncertainty_mm)?;
                tolerances.vertices[vertex].measure(residual)?;
                fit_residual = fit_residual.max(residual);
                sample_count += 1;
            }
            let mut previous: Option<[f64; 2]> = None;
            let first_trim = evidence.native_trims.len();
            let mut through = Vec::with_capacity(boundary.edges.len());
            for (use_index, usage) in boundary.edges.iter().enumerate() {
                let edge = edges[usage.edge].as_ref().expect("active source edge");
                let associated = match (edge.source_curve, entity) {
                    (Some(curve), Some(surface)) => pcurves(context, curve, surface, dec)?,
                    _ => Vec::new(),
                };
                let occurrence = repeated.entry(usage.edge).or_default();
                let file = associated
                    .get(*occurrence % associated.len().max(1))
                    .copied();
                *occurrence += 1;
                let copy = file
                    .map(|entity| reader.uv_curve(entity, dec))
                    .transpose()?
                    .flatten()
                    .and_then(|curve| {
                        written(&surface, &curve, edge, usage.forward, previous, &mut meter)
                    });
                let source_pcurve = file.filter(|_| copy.is_some());
                let found = copy.unwrap_or_else(|| {
                    nearest(&surface, edge, usage.forward, previous, &mut meter)
                });
                previous = found.last().map(|(uv, _)| *uv);
                through.push(surface.on_axis(found[0].1.point_mm));
                let scope = &body.edges[usage.edge].name;
                let mut samples = Vec::with_capacity(STATIONS + 1);
                for (station, (uv, there)) in found.into_iter().enumerate() {
                    let index = if usage.forward {
                        station
                    } else {
                        STATIONS - station
                    };
                    let (t, target) = edge.points[index];
                    let residual = covered(gap(there, target), scope)?;
                    tolerance.measure(there.uncertainty_mm)?;
                    tolerances.edges[usage.edge].measure(residual + tolerance.tolerance)?;
                    fit_residual = fit_residual.max(residual);
                    let end = match index {
                        0 => Some(0),
                        STATIONS => Some(1),
                        _ => None,
                    };
                    let vertex_residual_mm = end
                        .map(|end| {
                            let vertex = body.edges[usage.edge].vertices[end];
                            let residual = gap(there, vertices[vertex]);
                            tolerances.vertices[vertex].measure(residual)?;
                            Ok::<_, Error>(residual)
                        })
                        .transpose()?;
                    samples.push(UvSample {
                        fraction: station as f64 / STATIONS as f64,
                        curve: NativeLocation {
                            chart: edge.curve.chart(t),
                            parameters: [t, 0.0],
                        },
                        surface: NativeLocation {
                            chart: surface.chart(uv),
                            parameters: uv,
                        },
                        residual_mm: residual,
                        vertex_residual_mm,
                        converged: true,
                    });
                }
                sample_count += samples.len();
                evidence.native_trims.push(NativeTrim {
                    body: body.name.clone(),
                    face: face.name.clone(),
                    boundary: boundary_index,
                    use_index,
                    edge: scope.clone(),
                    forward: usage.forward,
                    source_pcurve,
                    samples,
                    reconstructed: false,
                    projected: None,
                    reparametrised: None,
                });
            }
            if through.contains(&true) {
                pole_faces.insert(face.name.clone());
                if let Some(period) = surface.periods()[0] {
                    close_at_axis(&mut evidence.native_trims[first_trim..], &through, period);
                }
            }
        }
        meter.charge(dec)?;
        if face.loops.iter().all(|boundary| boundary.edges.is_empty()) {
            let entity = entity.ok_or_else(|| unread(&face.name, "closed face"))?;
            let native = context.surface(entity, dec)?;
            let (samples, bounds) =
                closed_surface_samples(context, entity, &native, &mut tolerance, dec)?;
            evidence.native_domains.push(super::super::NativeDomain {
                body: body.name.clone(),
                face: face.name.clone(),
                bounds,
            });
            sample_count += samples;
        }
        evidence.sampled_checks.push(SampledCheck {
            body: body.name.clone(),
            scope: face.name.clone(),
            check: "face.binary64-uv-sampled-fit",
            samples: sample_count,
            maximum_residual_mm: fit_residual.max(tolerance.residual),
            converged: sample_count,
        });
        evidence
            .tolerances
            .push(tolerance.record(&body.name, "face", &face.name));
        tolerances.raise(face, tolerance.tolerance);
    }
    evidence.warnings.push(NativeWarning {
        body: Some(body.name.clone()),
        scope: "body".into(),
        code: "binary64-pass",
        detail: "The measured passes did not finish this body in the work allowed. Its edges were compared with its faces in binary64 at 17 points each.".into(),
    });
    tolerances.commit(context, body, evidence, &pole_faces, counts, dec)
}
