//! The pass over a body that finds its tolerances: its topology, and every edge
//! against its faces in binary64.
//!
//! What this costs grows with the edges and not with their shape
//! ([`crate::tolerant::plain`]), so an opening can have a tolerant solid for
//! every body before it spends anything on proofs.
//!
//! Every edge use is looked at in 17 stations, and then at the widest gap between
//! them ([`crate::tolerant::plain::widest`]). The distances, with what binary64
//! loses in them, are the tolerances of the edge, its vertices and the face. A
//! file's own u/v curves are not read: every trace comes from the 3D curve.

use std::sync::Arc;

use catallax_numbers::{Decider, Rational};

use super::{Error, NativeStage, TolerantBody, TolerantCounts, invalid};
use crate::Surface;
use crate::geometry_source::{AngleUnit, Topology, rules};
use crate::tolerant::TolerantFace;
use crate::tolerant::gaps::{EdgeGap, Gap};
use crate::tolerant::native::{NativeSample, sample_station, turn};
use crate::tolerant::plain::{Meter, Place, PlainCurve, PlainReader, PlainSurface, Widest, widest};

mod written;
pub(super) use written::check_written_body;

pub(super) const STATIONS: usize = 16;

/// What the bodies of one file are read with.
pub(super) struct Context<'a> {
    pub(super) reader: PlainReader<'a>,
    angles: &'a AngleUnit,
    pub(super) stage: NativeStage,
}
impl<'a> Context<'a> {
    pub(super) fn new(reader: PlainReader<'a>, angles: &'a AngleUnit) -> Self {
        Self {
            reader,
            angles,
            stage: NativeStage::BodyBuild,
        }
    }
}

/// The widest gap of one entity, with what binary64 lost in it.
#[derive(Clone, Copy)]
struct Width(f64);
impl Width {
    fn cover(&mut self, gap: f64) -> Result<(), Error> {
        if !gap.is_finite() || gap < 0.0 {
            return Err(invalid(
                "import.tolerant-broken-geometry",
                "non-finite local fit measurement",
            ));
        }
        self.0 = self.0.max(gap * (1.0 + 16.0 * f64::EPSILON));
        Ok(())
    }
}

/// What the pass over a body has measured, entity by entity.
struct Tolerances {
    points: Vec<NativeSample>,
    vertices: Vec<Width>,
    edges: Vec<Width>,
    /// The edges some face uses.
    active: Vec<bool>,
    /// The widest of the faces. One without edges has nothing else to show it.
    faces: Width,
    /// What the file records for all of it.
    recorded: Option<(Rational, f64)>,
}

impl Tolerances {
    /// The tolerances the body came with, and nowhere less than the file records.
    fn of(body: &TolerantBody, recorded: Option<&Rational>) -> Result<Self, Error> {
        let recorded = recorded.map(|recorded| (recorded.clone(), recorded.to_f64_nearest()));
        let floor = recorded.as_ref().map_or(0.0, |(_, floor)| *floor);
        let start = |own: &Rational| Width(own.to_f64_nearest().max(floor));
        let points = vertex_points(body)?;
        let mut vertices: Vec<_> = (body.vertices.iter())
            .map(|vertex| start(vertex.tolerance_mm()))
            .collect();
        for (width, sample) in vertices.iter_mut().zip(&points) {
            width.cover(sample.uncertainty_mm)?;
        }
        Ok(Self {
            points,
            vertices,
            edges: (body.edges.iter())
                .map(|edge| start(edge.tolerance_mm()))
                .collect(),
            active: active_edges(body),
            faces: Width(floor),
            recorded,
        })
    }

    /// What a face starts with, which every gap on it is counted on top of: nothing
    /// where the file records a tolerance, as that holds all of it.
    fn face(&self, body: &TolerantBody) -> Width {
        Width(match self.recorded {
            Some(_) => 0.0,
            None => body.options.initial_mm.to_f64_nearest(),
        })
    }

    /// An edge or vertex is at least as loose as the faces it bounds.
    fn raise(&mut self, face: &TolerantFace, Width(width): Width) {
        self.faces.0 = self.faces.0.max(width);
        for boundary in &face.loops {
            if let Some(vertex) = boundary.vertex {
                self.vertices[vertex].0 = self.vertices[vertex].0.max(width);
            }
            for usage in &boundary.edges {
                self.edges[usage.edge].0 = self.edges[usage.edge].0.max(width);
            }
        }
    }

    /// Gives what was measured to the body.
    fn commit(mut self, body: &mut TolerantBody) -> Result<(), Error> {
        let mut attained = self.faces.0;
        let recorded = self.recorded;
        // What the file records stays as it is written there.
        let exact = |Width(width)| match &recorded {
            Some((recorded, floor)) if width <= *floor => Ok(recorded.clone()),
            _ => Rational::from_f64_exact(width).ok_or_else(|| {
                invalid(
                    "import.tolerant-broken-geometry",
                    "non-finite measured tolerance",
                )
            }),
        };
        for (edge, width) in std::iter::zip(&mut body.edges, self.edges)
            .zip(self.active)
            .filter_map(|(edge, active)| active.then_some(edge))
        {
            for vertex in edge.vertices {
                self.vertices[vertex].0 = self.vertices[vertex].0.max(width.0);
            }
            edge.tolerance_mm = exact(width)?;
        }
        for (vertex, width) in std::iter::zip(&mut body.vertices, self.vertices) {
            attained = attained.max(width.0);
            vertex.tolerance_mm = exact(width)?;
        }
        body.maximum_attained_mm = exact(Width(attained))?;
        body.options.maximum_mm =
            (body.options.maximum_mm.clone()).max(body.maximum_attained_mm.clone());
        Ok(())
    }
}

/// The edges some face of the body uses.
fn active_edges(body: &TolerantBody) -> Vec<bool> {
    let mut active = vec![false; body.edges.len()];
    let faces = body.shells.iter().flat_map(|shell| &shell.faces);
    for usage in faces
        .flat_map(|face| &face.loops)
        .flat_map(|row| &row.edges)
    {
        active[usage.edge] = true;
    }
    active
}

fn vertex_points(body: &TolerantBody) -> Result<Vec<NativeSample>, Error> {
    (body.vertices.iter())
        .map(|vertex| point(&vertex.source.point))
        .collect()
}

fn id(name: &str) -> Option<u64> {
    name.strip_prefix('#')?.parse().ok()
}
fn point(point: &crate::Vec3) -> Result<NativeSample, Error> {
    let coordinates = point.each_ref().map(Rational::to_f64_nearest);
    if coordinates.iter().any(|value| !value.is_finite()) {
        return Err(invalid(
            "import.tolerant-broken-geometry",
            "non-finite source vertex",
        ));
    }
    Ok(NativeSample {
        point_mm: coordinates,
        uncertainty_mm: coordinates
            .iter()
            .map(|x| 8.0 * f64::EPSILON * x.abs())
            .sum(),
    })
}
fn subtract(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|axis| a[axis] - b[axis])
}
fn norm(a: [f64; 3]) -> f64 {
    libm::hypot(libm::hypot(a[0], a[1]), a[2])
}

struct Edge {
    curve: Arc<PlainCurve>,
    points: Vec<(f64, NativeSample)>,
}

fn unread(name: &str, what: &str) -> Error {
    invalid(
        "import.tolerant-broken-reference",
        format!("{name}: this reader has no form for its {what}"),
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
    let points: Vec<_> = (0..=STATIONS)
        .map(|station| {
            let t = sample_station(range, station, STATIONS);
            (t, sample(curve.point(t, meter)))
        })
        .collect();
    meter.charge(dec)?;
    if closed && gap(points[0].1, points[STATIONS].1) > body.options.initial_mm.to_f64_nearest() {
        return Err(invalid(
            "import.tolerant-broken-topology",
            format!("{}: its curve ends away from the one corner", edge.name),
        ));
    }
    Ok(Edge { curve, points })
}

/// The surface entity of a face, where the file has one.
fn surface_entity(
    reader: &PlainReader<'_>,
    face: &TolerantFace,
    dec: &mut Decider,
) -> Result<Option<u64>, Error> {
    let Some(entity) = id(&face.name) else {
        return Ok(None);
    };
    Ok(match reader.source().topology(entity, dec)? {
        Topology::Face { surface, .. } => surface,
        _ => None,
    })
}

/// The face's surface, by its source entity or as the plane of a polygon.
fn surface_of(
    reader: &mut PlainReader<'_>,
    face: &TolerantFace,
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

/// A trace along the seam of a surface that closes takes the side its neighbours in
/// the loop reach.
fn take_sides(surface: &PlainSurface, traces: &mut [Trace], edges: &[usize], meter: &mut Meter) {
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
}

/// Finds the tolerances of a body, and the gaps of each edge. `recorded` is the
/// tolerance the file gives all of it, where the body is as the file has it: a gap
/// wider than that is a tolerance of its own.
pub(super) fn check_body(
    context: &mut Context<'_>,
    body: &mut TolerantBody,
    recorded: Option<&Rational>,
    dec: &mut Decider,
) -> Result<(TolerantCounts, Vec<EdgeGap>), Error> {
    context.stage = NativeStage::ManifoldIncidence;
    let counts = manifold(body, dec)?;
    context.stage = NativeStage::CurveFit;
    let mut meter = Meter::default();
    let mut tolerances = Tolerances::of(body, recorded)?;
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
        let width = &mut tolerances.edges[index];
        for (_, sample) in &read.points {
            width.cover(sample.uncertainty_mm)?;
        }
        for (end, vertex) in [0, STATIONS].into_iter().zip(body.edges[index].vertices) {
            let residual = gap(read.points[end].1, vertices[vertex]);
            gaps[index].ends(Gap {
                gap_mm: residual,
                at_mm: vertices[vertex].point_mm,
            });
            width.cover(residual)?;
            tolerances.vertices[vertex].cover(residual)?;
        }
        edges.push(Some(read));
    }
    context.stage = NativeStage::SurfaceFit;
    let initial = body.options.initial_mm.to_f64_nearest();
    for face in body.shells.iter().flat_map(|shell| &shell.faces) {
        dec.check_deadline()?;
        let entity = surface_entity(&context.reader, face, dec)?;
        let surface = surface_of(&mut context.reader, face, entity, dec)?
            .ok_or_else(|| unread(&face.name, "surface"))?;
        let mut width = tolerances.face(body);
        for boundary in &face.loops {
            if let Some(vertex) = boundary.vertex {
                let target = vertices[vertex];
                let found = surface.project(target.point_mm, None, &mut meter);
                meter.charge(dec)?;
                let found = sample((found.point, surface.rounding(found.point)));
                width.cover(found.uncertainty_mm)?;
                tolerances.vertices[vertex].cover(gap(found, target))?;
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
            let used: Vec<usize> = boundary.edges.iter().map(|usage| usage.edge).collect();
            take_sides(&surface, &mut traces, &used, &mut meter);
            for (usage, trace) in std::iter::zip(&boundary.edges, traces) {
                let edge = edges[usage.edge].as_ref().expect("active source edge");
                let mut places = Vec::with_capacity(STATIONS + 1);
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
                    width.cover(there.uncertainty_mm)?;
                    tolerances.edges[usage.edge].cover(residual + width.0)?;
                    let end = match index {
                        0 => 0,
                        STATIONS => 1,
                        _ => continue,
                    };
                    let vertex = body.edges[usage.edge].vertices[end];
                    let residual = gap(there, vertices[vertex]);
                    gaps[usage.edge].ends(Gap {
                        gap_mm: residual,
                        at_mm: vertices[vertex].point_mm,
                    });
                    tolerances.vertices[vertex].cover(residual)?;
                }
                let widest = if trace.side {
                    Widest::of(&places)
                } else {
                    widest(&edge.curve, &surface, &places, initial, &mut meter)
                };
                meter.charge(dec)?;
                gaps[usage.edge].meets(
                    &face.name,
                    Gap {
                        gap_mm: widest.gap,
                        at_mm: edge.curve.point(widest.t, &mut meter).0,
                    },
                );
                tolerances.edges[usage.edge].cover(widest.gap + width.0)?;
            }
        }
        meter.charge(dec)?;
        if face.loops.iter().all(|boundary| boundary.edges.is_empty()) {
            let entity = entity.ok_or_else(|| unread(&face.name, "closed face"))?;
            let near = initial.max(tolerances.faces.0);
            closes_alone(context, entity, &surface, near, &mut width, dec)?;
        }
        tolerances.raise(face, width);
    }
    context.stage = NativeStage::ToleranceGrowth;
    tolerances.commit(body)?;
    Ok((counts, gaps))
}

/// Whether a face without edges is closed by its surface alone, over all the surface
/// has, or over the part of a ring the file asks for. Two points nearer than `near`
/// are one.
fn closes_alone(
    context: &Context<'_>,
    entity: u64,
    surface: &PlainSurface,
    near: f64,
    width: &mut Width,
    dec: &mut Decider,
) -> Result<(), Error> {
    use crate::geometry_source::Surface as SourceSurface;
    let turn = turn(context.angles);
    // What a parameter the charts do not limit runs over.
    let (carrier, _) = context
        .reader
        .source()
        .surface_inside(entity, |_| true, dec)?;
    let natural: [Option<[f64; 2]>; 2] = match carrier {
        SourceSurface::Sphere(..) => [Some([0.0, turn]), Some([-turn / 4.0, turn / 4.0])],
        SourceSurface::Torus(_, major, minor, part) => {
            let radii = rules::ring_radii(&major, &minor);
            let tube = rules::ring_tube(radii.each_ref().map(Rational::to_f64_nearest), part);
            let angle = turn / std::f64::consts::TAU;
            [
                Some([0.0, turn]),
                Some(tube.map_or([0.0, turn], |tube| tube.map(|end| end * angle))),
            ]
        }
        SourceSurface::Cylinder(..) | SourceSurface::Cone(..) | SourceSurface::Revolution(..) => {
            [Some([0.0, turn]), None]
        }
        _ => [None; 2],
    };
    let mut limits = [[0.0; 2]; 2];
    for (axis, range) in limits.iter_mut().enumerate() {
        *range = surface.limits()[axis].or(natural[axis]).ok_or_else(|| {
            invalid(
                "import.tolerant-broken-topology",
                "edgeless face has an unbounded nonangular parameter",
            )
        })?;
    }
    let mut meter = Meter::default();
    for axis in 0..2 {
        let mut rims = [
            Vec::with_capacity(STATIONS + 1),
            Vec::with_capacity(STATIONS + 1),
        ];
        for station in 0..=STATIONS {
            for side in 0..2 {
                let mut parameters = [0.0; 2];
                parameters[axis] = limits[axis][side];
                parameters[1 - axis] = sample_station(limits[1 - axis], station, STATIONS);
                let at = surface.point(parameters, &mut meter);
                let at = sample((at, surface.rounding(at)));
                width.cover(at.uncertainty_mm)?;
                rims[side].push(at);
            }
        }
        meter.charge(dec)?;
        let seam = rims[0]
            .iter()
            .zip(&rims[1])
            .map(|(a, b)| gap(*a, *b))
            .fold(0.0, f64::max);
        let collapsed = rims
            .iter()
            .all(|rim| rim.iter().all(|sample| gap(*sample, rim[0]) <= near));
        if seam <= near {
            width.cover(seam)?;
        } else if !collapsed {
            return Err(invalid(
                "import.tolerant-broken-topology",
                "edgeless face has an unmatched, noncollapsed native surface boundary",
            ));
        }
    }
    Ok(())
}

/// Counts a body, and refuses edges and corners no solid or sheet can have. Every
/// edge of a solid is used twice, in opposite directions. A body its source
/// declares no solid may have edges used once, its boundary.
fn manifold(body: &TolerantBody, dec: &mut Decider) -> Result<TolerantCounts, Error> {
    let mut closed = true;
    let mut active_edges = vec![false; body.edges.len()];
    let mut active_vertices = vec![false; body.vertices.len()];
    let mut face_count = 0;
    for shell in &body.shells {
        let mut uses = vec![Vec::new(); body.edges.len()];
        for (face_index, face) in shell.faces.iter().enumerate() {
            face_count += 1;
            for boundary in &face.loops {
                if let Some(vertex) = boundary.vertex {
                    active_vertices[vertex] = true;
                }
                for usage in &boundary.edges {
                    dec.charge_work(1)?;
                    active_edges[usage.edge] = true;
                    uses[usage.edge].push((face_index, usage.forward == boundary.orientation));
                    for vertex in body.edges[usage.edge].vertices {
                        active_vertices[vertex] = true;
                    }
                }
            }
        }
        if shell.faces.is_empty() {
            return Err(invalid(
                "import.tolerant-non-manifold",
                "source shell has no faces",
            ));
        }
        let mut open = false;
        for (edge, usage) in uses.iter().enumerate() {
            if usage.is_empty() {
                continue;
            }
            if usage.len() == 1 && !body.declared_solid {
                open = true;
                continue;
            }
            if usage.len() != 2 || usage[0].1 == usage[1].1 {
                return Err(invalid(
                    "import.tolerant-non-manifold",
                    format!(
                        "{} has {} non-opposite shell uses",
                        body.edges[edge].name,
                        usage.len()
                    ),
                ));
            }
        }
        closed &= !open;
        if open {
            // Parts of a sheet may touch at a corner.
            continue;
        }
        let mut vertex_edges = vec![Vec::new(); body.vertices.len()];
        for (edge_index, usage) in uses.iter().enumerate() {
            if !usage.is_empty() {
                for vertex in body.edges[edge_index].vertices {
                    vertex_edges[vertex].push(edge_index);
                }
            }
        }
        let (mut adjacent, mut visited, mut queue) = (Vec::new(), Vec::new(), Vec::new());
        for incident in vertex_edges {
            if incident.is_empty() {
                continue;
            }
            adjacent.clear();
            visited.clear();
            queue.clear();
            for &edge in &incident {
                for &(face, _) in &uses[edge] {
                    if !adjacent.contains(&face) {
                        adjacent.push(face);
                    }
                }
            }
            queue.push(adjacent[0]);
            while let Some(face) = queue.pop() {
                if visited.contains(&face) {
                    continue;
                }
                visited.push(face);
                for &edge in &incident {
                    if uses[edge].iter().any(|&(value, _)| value == face) {
                        for &(other, _) in &uses[edge] {
                            if !visited.contains(&other) {
                                queue.push(other);
                            }
                        }
                    }
                }
            }
            if visited.len() != adjacent.len() {
                return Err(invalid(
                    "import.tolerant-non-manifold",
                    "source vertex has disconnected face fans",
                ));
            }
        }
    }
    Ok(TolerantCounts {
        faces: face_count,
        edges: active_edges.into_iter().filter(|active| *active).count(),
        vertices: active_vertices.into_iter().filter(|active| *active).count(),
        shells: body.shells.len(),
        closed,
    })
}
