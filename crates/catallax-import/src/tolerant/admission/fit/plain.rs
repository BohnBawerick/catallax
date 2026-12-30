//! The first pass over a body: its topology, and every edge against its faces
//! in binary64.
//!
//! What this costs grows with the edges and not with their shape
//! ([`crate::tolerant::plain`]), so an opening can have a tolerant solid for
//! every body before it spends anything on proofs. The measured passes compile
//! a chart for each knot span and enclose each sample. On a file of a few
//! thousand edges they can spend a whole allowance and leave no solid.
//!
//! The checks are theirs: the same discrete topology, the same 17 stations on
//! every edge use, and the widest gap between them
//! ([`crate::tolerant::plain::widest`]). The distances, with what binary64
//! loses in them, are the tolerances of the edge, its vertices and the face. A file's own u/v curves are not read, so none is kept
//! unmeasured (decision Q9): every trace comes from the 3D curve.

use super::*;
use crate::tolerant::gaps::{EdgeGap, Gap};
use crate::tolerant::plain::{Meter, Place, PlainCurve, PlainReader, PlainSurface, Widest, widest};

struct Edge {
    curve: Arc<PlainCurve>,
    points: Vec<(f64, NativeSample)>,
}

fn unread(name: &str, what: &str) -> Error {
    invalid(
        "import.tolerant-broken-reference",
        format!("{name}: the plain pass has no form for this {what}"),
    )
}

/// The distance of two points, with what binary64 lost in both. Any width is
/// a tolerance: how far a body's own edges are off its faces is for the reader
/// of the body to judge, and the body says it.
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
    let curve = reader
        .curve_of(edge, dec)?
        .ok_or_else(|| unread(&edge.name, "curve"))?;
    let ends = edge
        .vertices
        .map(|vertex| curve.project(vertices[vertex].point_mm, meter));
    meter.charge(dec)?;
    let closed = edge.vertices[0] == edge.vertices[1];
    let range = match &edge.source_range {
        Some(range) => range.each_ref().map(Rational::to_f64_nearest),
        None => curve.finite_range(ends, edge.curve_same_sense, closed, meter),
    };
    let points = (0..=STATIONS)
        .map(|station| {
            let t = sample_station(range, station, STATIONS);
            (t, sample(curve.point(t, meter)))
        })
        .collect();
    meter.charge(dec)?;
    Ok(Edge { curve, points })
}

/// The face's surface, by its source entity or as the plane of a polygon.
fn surface_of(
    reader: &mut PlainReader<'_>,
    face: &super::super::super::TolerantFace,
    entity: Option<u64>,
    dec: &mut Decider,
) -> Result<Option<Arc<PlainSurface>>, Error> {
    Ok(match (entity, &face.surface) {
        (Some(entity), _) => reader.surface(entity, dec)?,
        (None, Surface::Plane(plane)) => PlainSurface::plane(
            point(&plane.origin)?.point_mm,
            point(&plane.axis)?.point_mm,
            point(&plane.ref_dir)?.point_mm,
        )
        .map(Arc::new),
        _ => None,
    })
}

/// The widest gap of a use the measured pass fitted, between its stations.
/// `None` where the plain reader has no form for the edge or the face.
pub(super) fn between_stations(
    reader: &mut PlainReader<'_>,
    face: &super::super::super::TolerantFace,
    entity: Option<u64>,
    edge: &EdgeSamples,
    samples: &[UvSample],
    floor: f64,
    dec: &mut Decider,
) -> Result<Option<Widest>, Error> {
    let curve = match &edge.carrier {
        PhysicalCurve::Native(_) => match edge.source_curve {
            Some(curve) => reader.curve(curve, dec)?,
            None => None,
        },
        PhysicalCurve::Line { origin, direction } => {
            PlainCurve::line(*origin, *direction).map(Arc::new)
        }
        PhysicalCurve::Point(_) => return Ok(Some(Widest::default())),
    };
    let (Some(curve), Some(surface)) = (curve, surface_of(reader, face, entity, dec)?) else {
        return Ok(None);
    };
    let places: Vec<Place> = samples
        .iter()
        .map(|sample| Place {
            t: sample.curve.parameters[0],
            uv: sample.surface.parameters,
            gap: sample.residual_mm,
        })
        .collect();
    let mut meter = Meter::default();
    let found = widest(&curve, &surface, &places, floor, &mut meter);
    meter.charge(dec)?;
    Ok(Some(found))
}

/// One edge use on its face: the surface's nearest point to each station.
struct Trace {
    uv: Vec<[f64; 2]>,
    points: Vec<NativeSample>,
    /// The edge is a side of the surface, so nothing between the stations can
    /// be open.
    side: bool,
}

/// Follows the edge along the surface, each station's search starting from the
/// one before it and the first from `previous`, where the last use ended. An
/// edge that is a side of the surface is read off it ([`PlainSurface::side`]).
///
/// On a surface that closes without a period one point has two places, at
/// either limit. There the search goes outwards from the middle of the edge,
/// which is on the seam only if the edge runs along it, and `previous` does
/// not count. Where the edge ends on the axis of the surface any angle is u,
/// and the station beside it says which one the edge has there.
fn trace(
    surface: &PlainSurface,
    edge: &Edge,
    forward: bool,
    previous: Option<[f64; 2]>,
    meter: &mut Meter,
) -> Trace {
    let closes = surface.closes(meter).contains(&true);
    let along = |station: usize| if forward { station } else { STATIONS - station };
    if !closes && let Some(side) = surface.side(&edge.curve, meter) {
        let uv: Option<Vec<_>> = (0..=STATIONS)
            .map(|station| side.uv(edge.points[along(station)].0))
            .collect();
        if let Some(uv) = uv {
            let points = (0..=STATIONS)
                .map(|station| {
                    let point = edge.points[along(station)].1.point_mm;
                    sample((point, surface.rounding(point)))
                })
                .collect();
            return Trace {
                uv,
                points,
                side: true,
            };
        }
    }
    let start = if closes { STATIONS / 2 } else { 0 };
    let mut place = |station: usize, seed: Option<[f64; 2]>| {
        let (_, target) = edge.points[along(station)];
        let nearest = surface.project(target.point_mm, seed, meter);
        let there = sample((nearest.point, surface.rounding(nearest.point)));
        (nearest.uv, there)
    };
    let mut found = vec![place(start, previous.filter(|_| start == 0))];
    for station in start + 1..=STATIONS {
        let seed = found.last().map(|(uv, _)| *uv);
        found.push(place(station, seed));
    }
    let mut before = Vec::with_capacity(STATIONS + 1);
    let mut seed = found[0].0;
    for station in (0..start).rev() {
        let placed = place(station, Some(seed));
        seed = placed.0;
        before.push(placed);
    }
    before.reverse();
    before.extend(found);
    let (mut uv, points): (Vec<_>, Vec<_>) = before.into_iter().unzip();
    straighten(surface, &mut uv, &points);
    for (at, beside) in [(0, 1), (STATIONS, STATIONS - 1)] {
        if surface.on_axis(points[at].point_mm) && !surface.on_axis(points[beside].point_mm) {
            uv[at][0] = uv[beside][0];
        }
    }
    Trace {
        uv,
        points,
        side: false,
    }
}

/// Gives stations the angle of one beside them where they cannot tell the two
/// apart, starting from the station that knows its own best. Near the axis of
/// a surface a point says little of its angle, and an edge that runs straight
/// to a pole would arrive askew.
fn straighten(surface: &PlainSurface, uv: &mut [[f64; 2]], points: &[NativeSample]) {
    let widths: Vec<f64> = points
        .iter()
        .map(|point| surface.turn_width(point.point_mm).unwrap_or(0.0))
        .collect();
    let known = |&at: &usize| widths[at] > 0.0;
    let Some(best) = (0..uv.len())
        .filter(known)
        .min_by(|&a, &b| widths[a].total_cmp(&widths[b]))
    else {
        return;
    };
    let mut carry = |stations: &mut dyn Iterator<Item = usize>| {
        let mut from = best;
        for at in stations.filter(known) {
            if (uv[at][0] - uv[from][0]).abs() <= widths[at] + widths[from] {
                uv[at][0] = uv[from][0];
            } else {
                from = at;
            }
        }
    };
    carry(&mut (best + 1..points.len()));
    carry(&mut (0..best).rev());
}

/// Puts a loop's traces on one sheet of the surface, so that each starts where
/// the one before it ends. Returns whether the loop meets the surface's axis.
///
/// A trace along the seam of a surface that closes takes the side its
/// neighbours reach. A periodic parameter moves by whole turns to continue.
/// Where the loop passes through the axis, u jumps from the angle it arrives
/// at to the one it leaves by, along a side of the parameter rectangle that is
/// all one point. The face lies to the left of its loop, so the jump runs
/// forwards in u along the lower side and backwards along the upper one.
/// `leftwards` is `false` where the loop is written the other way round.
fn join(
    surface: &PlainSurface,
    (traces, edges): (&mut [Trace], &[usize]),
    leftwards: bool,
    meter: &mut Meter,
) -> bool {
    let count = traces.len();
    let closes = surface.closes(meter);
    for axis in (0..2).filter(|&axis| closes[axis]) {
        let seam: Vec<_> = traces
            .iter()
            .map(|trace| surface.on_seam(axis, &trace.uv))
            .collect();
        let Some(first) = seam.iter().position(Option::is_none) else {
            continue;
        };
        let mut sides = vec![None; count];
        for index in (1..count).map(|step| (first + step) % count) {
            let Some(limits) = seam[index] else { continue };
            let end = traces[(index + count - 1) % count].uv[STATIONS][axis];
            let near = usize::from((limits[1] - end).abs() < (end - limits[0]).abs());
            // A loop that comes back along the seam has the face between the two, so
            // they are on either side of it. At a pole the way back starts from where
            // the way out ended, and only this tells them apart.
            let twin = (0..count).find(|other| edges[*other] == edges[index] && *other != index);
            let side = twin
                .and_then(|other| sides[other])
                .map_or(near, |other: usize| 1 - other);
            sides[index] = Some(side);
            for uv in &mut traces[index].uv {
                uv[axis] = limits[side];
            }
        }
    }
    for (axis, period) in surface.periods().into_iter().enumerate() {
        let Some(period) = period else { continue };
        for index in 0..count {
            let start = traces[index].uv[0][axis];
            let turns = if index == 0 {
                -(start / period + 1e-12).floor()
            } else {
                let last = &traces[index - 1];
                let end = last.uv[STATIONS][axis];
                if axis == 0 && surface.on_axis(last.points[STATIONS].point_mm) {
                    let lower = last.uv[STATIONS - 1][1] > last.uv[STATIONS][1];
                    poles::turns(end, start, period, lower == leftwards, rules::ONE_POINT)
                } else {
                    ((end - start) / period).round()
                }
            };
            for uv in &mut traces[index].uv {
                uv[axis] += turns * period;
            }
        }
    }
    traces
        .iter()
        .any(|trace| surface.on_axis(trace.points[0].point_mm))
}

/// [`super::check_body`] for the plain pass, with each edge's gaps.
pub(in super::super) fn check_body(
    context: &mut Context<'_>,
    body: &mut TolerantBody,
    evidence: &mut TolerantEvidence,
    dec: &mut Decider,
) -> Result<(TolerantCounts, Vec<EdgeGap>), Error> {
    context.stage = super::super::NativeStage::ManifoldIncidence;
    let counts = manifold(body, dec)?;
    context.stage = super::super::NativeStage::CurveFit;
    let mut meter = Meter::default();
    let mut tolerances = Tolerances::of(body)?;
    let vertices = tolerances.points.clone();
    let mut edges = Vec::with_capacity(body.edges.len());
    let mut gaps: Vec<EdgeGap> = (body.edges.iter())
        .map(|edge| EdgeGap::unmeasured(&edge.name))
        .collect();
    for index in 0..body.edges.len() {
        if !tolerances.active[index] {
            edges.push(None);
            continue;
        }
        let read = edge(&mut context.reader, body, index, &vertices, &mut meter, dec)?;
        let name = &body.edges[index].name;
        let accumulator = &mut tolerances.edges[index];
        for (_, sample) in &read.points {
            accumulator.measure(sample.uncertainty_mm)?;
        }
        for (end, vertex) in [0, STATIONS].into_iter().zip(body.edges[index].vertices) {
            let residual = gap(read.points[end].1, vertices[vertex]);
            gaps[index].ends(Gap {
                gap_mm: residual,
                at_mm: vertices[vertex].point_mm,
            });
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
    let mut measured = 0;
    for face in body.shells.iter().flat_map(|shell| &shell.faces) {
        dec.check_deadline()?;
        let entity = match id(&face.name) {
            Some(entity) => match context.reader.source().topology(entity, dec)? {
                Topology::Face { surface, .. } => surface,
                _ => None,
            },
            None => None,
        };
        let surface = surface_of(&mut context.reader, face, entity, dec)?
            .ok_or_else(|| unread(&face.name, "surface"))?;
        let mut tolerance = Accumulator::new(body.options.initial_mm.to_f64_nearest());
        let mut fit_residual: f64 = 0.0;
        let mut sample_count = 0;
        for (boundary_index, boundary) in face.loops.iter().enumerate() {
            if let Some(vertex) = boundary.vertex {
                let target = vertices[vertex];
                let found = surface.project(target.point_mm, None, &mut meter);
                meter.charge(dec)?;
                let found = sample((found.point, surface.rounding(found.point)));
                let residual = gap(found, target);
                tolerance.measure(found.uncertainty_mm)?;
                tolerances.vertices[vertex].measure(residual)?;
                fit_residual = fit_residual.max(residual);
                sample_count += 1;
            }
            let mut previous: Option<[f64; 2]> = None;
            let mut traces = Vec::with_capacity(boundary.edges.len());
            for usage in &boundary.edges {
                let edge = edges[usage.edge].as_ref().expect("active source edge");
                let trace = trace(&surface, edge, usage.forward, previous, &mut meter);
                // What was not paid for is not measured.
                meter.charge(dec)?;
                previous = trace.uv.last().copied();
                traces.push(trace);
            }
            let leftwards = boundary.orientation == (face.same_sense != surface.faces_back());
            let used: Vec<usize> = boundary.edges.iter().map(|usage| usage.edge).collect();
            if join(&surface, (&mut traces, &used), leftwards, &mut meter) {
                pole_faces.insert(face.name.clone());
            }
            for (use_index, (usage, trace)) in std::iter::zip(&boundary.edges, traces).enumerate() {
                let edge = edges[usage.edge].as_ref().expect("active source edge");
                let scope = &body.edges[usage.edge].name;
                let mut samples = Vec::with_capacity(STATIONS + 1);
                let mut places = Vec::with_capacity(STATIONS + 1);
                let side = trace.side;
                for (station, (uv, there)) in std::iter::zip(trace.uv, trace.points).enumerate() {
                    let index = if usage.forward {
                        station
                    } else {
                        STATIONS - station
                    };
                    let (t, target) = edge.points[index];
                    let residual = gap(there, target);
                    places.push(Place {
                        t,
                        uv,
                        gap: residual,
                    });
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
                            gaps[usage.edge].ends(Gap {
                                gap_mm: residual,
                                at_mm: vertices[vertex].point_mm,
                            });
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
                let widest = if side {
                    Widest::of(&places)
                } else {
                    widest(
                        &edge.curve,
                        &surface,
                        &places,
                        body.options.initial_mm.to_f64_nearest(),
                        &mut meter,
                    )
                };
                meter.charge(dec)?;
                let residual = widest.gap;
                gaps[usage.edge].meets(
                    &face.name,
                    Gap {
                        gap_mm: residual,
                        at_mm: edge.curve.point(widest.t, &mut meter).0,
                    },
                );
                tolerances.edges[usage.edge].measure(residual + tolerance.tolerance)?;
                fit_residual = fit_residual.max(residual);
                tolerances.edges[usage.edge].samples += widest.places;
                measured += samples.len() + widest.places;
                sample_count += samples.len() + widest.places;
                evidence.native_trims.push(NativeTrim {
                    body: body.name.clone(),
                    face: face.name.clone(),
                    boundary: boundary_index,
                    use_index,
                    edge: scope.clone(),
                    forward: usage.forward,
                    source_pcurve: None,
                    samples,
                    reconstructed: false,
                    projected: None,
                    reparametrised: None,
                });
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
        detail: format!(
            "The tolerances are the widest gaps measured, at {measured} points of the body's edges. Nothing is proved between the points."
        ),
    });
    let counts = tolerances.commit(context, body, evidence, Some(&pole_faces), counts, dec)?;
    // The poles are edges of the body from here on, and have no length to measure.
    let poles = body.edges[gaps.len()..].iter();
    gaps.extend(poles.map(|edge| EdgeGap::unmeasured(&edge.name)));
    Ok((counts, gaps))
}
