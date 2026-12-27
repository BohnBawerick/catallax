//! Display sampling of admitted native carriers. No exact Model is fabricated.
//!
//! The carriers are sampled in binary64 through their display variants: the
//! preview takes thousands of samples per face and claims no bound on any of
//! them, and an enclosing evaluation of each costs a body's whole allowance.
use std::{
    collections::{BTreeMap, BTreeSet, btree_map::Entry},
    io::Write,
};

use catallax_import::{
    Curve, Placement, Surface,
    geometry_source::Topology,
    tolerant::{
        TolerantBody, TolerantFace, TolerantUse,
        admission::{NativeTrim, TolerantImport},
        native::{DisplayCurve, DisplaySurface, NativeLocation, NativeSurface},
    },
};
use catallax_numbers::{Decider, Rational, Refusal, refund_on_refusal};

use super::{
    PreviewOmission,
    imported::{Node, SourceChart, SurfaceSamples, push},
    region::{
        Limits, Region, TURN_DEPTH, bends, control, distance, draw, draw_other, failure,
        fewest_chords, follows, optional, turns_far,
    },
    shell::settle,
    turning::{Closure, Turning, closes},
};
use crate::float::evaluate::{dot, scale, sub, unit};
use crate::skin::{Reach, Skin, SkinFace, SkinUse, Wall, fitted};
use crate::{PreviewEdge, PreviewMesh, PreviewOptions};

type P = [f64; 3];
type Uv = [f64; 2];
fn source_error(error: catallax_import::tolerant::Error) -> Refusal {
    match error {
        catallax_import::tolerant::Error::Numerical(error) => error,
        other => failure(format!("{other:?}")),
    }
}
fn point(value: &[Rational; 3]) -> Result<P, Refusal> {
    let point = value.each_ref().map(Rational::to_f64_nearest);
    if point.iter().all(|coordinate| coordinate.is_finite()) {
        Ok(point)
    } else {
        Err(failure("vertex exceeds binary64 range"))
    }
}

/// A retained native surface, made for display, with what closes its chart.
pub(super) struct NativeChart {
    surface: Box<DisplaySurface>,
    /// For each parameter axis along which the surface closes on itself,
    /// whether it declares a period or not, where a turn starts and its width.
    seams: Limits,
    /// The finite limits of its charts.
    pub limits: Limits,
    /// Whether the surface's normal is against that of its u and v.
    pub faces_back: bool,
}
impl NativeChart {
    /// Makes a surface for the display of a face whose edges and vertices the
    /// body records to a tolerance.
    pub(super) fn new(
        source: &NativeSurface,
        tolerance: f64,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let limits = [limits(source, 0), limits(source, 1)];
        let mut chart = Self {
            surface: Box::new(source.for_display(dec).map_err(source_error)?),
            seams: [None; 2],
            limits,
            faces_back: source.faces_back(),
        };
        let mut seams = [None; 2];
        for (axis, seam) in seams.iter_mut().enumerate() {
            *seam = match (source.periods()[axis], limits[axis]) {
                (Some(period), range) => Some([range.map_or(0.0, |[low, _]| low), period]),
                (None, Some([low, high])) if closes(&chart, (axis, limits), tolerance, dec)? => {
                    Some([low, high - low])
                }
                _ => None,
            };
        }
        chart.seams = seams;
        Ok(chart)
    }
    pub(super) fn periods(&self) -> [Option<f64>; 2] {
        self.seams.map(|seam| seam.map(|[_, width]| width))
    }
    /// A parameter past either end of a closed axis is read one turn back, and
    /// one past an open end by rounding alone at that end. Parameters inside the
    /// axis are left exactly as they are.
    fn wrap(&self, mut uv: Uv) -> Uv {
        for ((value, seam), limits) in uv.iter_mut().zip(self.seams).zip(self.limits) {
            if let Some([low, width]) = seam {
                if !(low..=low + width).contains(value) {
                    *value = low + (*value - low).rem_euclid(width);
                }
            } else if let Some([low, high]) = limits {
                let slack = 1e-12 * (high - low + low.abs());
                if (low - slack..=high + slack).contains(value) {
                    *value = value.clamp(low, high);
                }
            }
        }
        uv
    }
    /// A trim's place as a search can start from it. A trim runs on past the seam
    /// of a surface that closes without saying so, and the surface does not.
    fn start(&self, place: NativeLocation) -> NativeLocation {
        let wrapped = self.wrap(place.parameters);
        if wrapped.map(f64::to_bits) == place.parameters.map(f64::to_bits) {
            return place;
        }
        self.surface.location(wrapped).unwrap_or(place)
    }
    /// The parameters of a point of the surface, and how far off it is.
    pub(super) fn project(
        &self,
        point: P,
        near: Option<Uv>,
        dec: &mut Decider,
    ) -> Result<(Uv, f64), Refusal> {
        let seed = near.and_then(|uv| self.surface.location(self.wrap(uv)).ok());
        let found = self
            .surface
            .project(point, seed, dec)
            .map_err(source_error)?;
        Ok((found.location.parameters, found.residual_mm))
    }
}
impl SurfaceSamples for NativeChart {
    fn position(&self, uv: Uv, dec: &mut Decider) -> Result<P, Refusal> {
        let location = self.surface.location(self.wrap(uv)).map_err(source_error)?;
        self.surface
            .sample(location, dec)
            .map(|sample| sample.point_mm)
            .map_err(source_error)
    }
    fn normal(&self, uv: Uv, dec: &mut Decider) -> Result<P, Refusal> {
        let location = self.surface.location(self.wrap(uv)).map_err(source_error)?;
        self.surface
            .sampled_normal(location, dec)
            .map_err(source_error)?
            .ok_or_else(|| failure("native sampled normal collapsed"))
    }
}

/// A face's surface: retained as the file has it, or made from what it says.
enum Carrier {
    Native(NativeChart),
    Inferred(SourceChart),
}
impl Carrier {
    fn charts(&self) -> ([Option<f64>; 2], Limits) {
        match self {
            Self::Native(chart) => (chart.periods(), chart.limits),
            Self::Inferred(chart) => (chart.periods(), chart.limits()),
        }
    }
    fn faces_back(&self) -> bool {
        match self {
            Self::Native(chart) => chart.faces_back,
            Self::Inferred(chart) => chart.faces_back(),
        }
    }
    /// The parameters of a point, sought from a place near it, and how far off
    /// the surface it is. A surface made from what the file says is not sought.
    fn near(&self, point: P, near: Uv, dec: &mut Decider) -> Result<Option<(Uv, f64)>, Refusal> {
        match self {
            Self::Native(chart) => optional(chart.project(point, Some(near), dec)),
            Self::Inferred(_) => Ok(None),
        }
    }
}
impl SurfaceSamples for Carrier {
    fn position(&self, uv: Uv, dec: &mut Decider) -> Result<P, Refusal> {
        match self {
            Self::Native(chart) => chart.position(uv, dec),
            Self::Inferred(chart) => SurfaceSamples::position(chart, uv, dec),
        }
    }
    fn normal(&self, uv: Uv, dec: &mut Decider) -> Result<P, Refusal> {
        match self {
            Self::Native(chart) => chart.normal(uv, dec),
            Self::Inferred(chart) => SurfaceSamples::normal(chart, uv, dec),
        }
    }
}

enum EdgeCarrier {
    /// The retained native curve, made for display, and its end parameters.
    Native(Box<DisplayCurve>, [f64; 2]),
    Line([P; 2]),
}
impl EdgeCarrier {
    /// The retained curve of an edge that is not straight.
    fn of(
        import: &TolerantImport,
        edge: &str,
        trim: &NativeTrim,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let curve = match topology(import, edge, dec)? {
            Some(Topology::Edge {
                curve: Some(curve), ..
            }) => import.native_curve(curve),
            _ => None,
        }
        .ok_or_else(|| failure("active edge has no retained native carrier"))?
        .for_display(dec)
        .map(Box::new)
        .map_err(source_error)?;
        let first = trim.samples.first().unwrap().curve.parameters[0];
        let last = trim.samples.last().unwrap().curve.parameters[0];
        Ok(Self::Native(
            curve,
            if trim.forward {
                [first, last]
            } else {
                [last, first]
            },
        ))
    }

    fn sample(&self, fraction: f64, dec: &mut Decider) -> Result<P, Refusal> {
        match self {
            Self::Native(curve, range) => {
                let parameter = range[0] + fraction * (range[1] - range[0]);
                curve
                    .sample(curve.location(parameter).map_err(source_error)?, dec)
                    .map(|sample| sample.point_mm)
                    .map_err(source_error)
            }
            Self::Line(ends) => Ok(std::array::from_fn(|axis| {
                ends[0][axis] + fraction * (ends[1][axis] - ends[0][axis])
            })),
        }
    }
}

/// What the source file says of an edge or face, by its name in the body.
fn topology(
    import: &TolerantImport,
    name: &str,
    dec: &mut Decider,
) -> Result<Option<Topology>, Refusal> {
    name.strip_prefix('#')
        .and_then(|name| name.parse().ok())
        .map(|entity| import.parsed_source().topology(entity, dec))
        .transpose()
        .map_err(|error| failure(format!("{error:?}")))
}

/// A face's surface as the file has it, if the body still uses that.
fn face_surface<'a>(
    import: &'a TolerantImport,
    face: &TolerantFace,
    dec: &mut Decider,
) -> Result<Option<&'a NativeSurface>, Refusal> {
    Ok(match topology(import, &face.name, dec)? {
        Some(Topology::Face {
            surface: Some(surface),
            ..
        }) => import.native_surface(surface),
        _ => None,
    })
}

/// The most the body records for a face's own edges and vertices.
fn recorded_tolerance(body: &TolerantBody, face: &TolerantFace) -> f64 {
    face.loops
        .iter()
        .flat_map(|boundary| &boundary.edges)
        .map(|usage| &body.edges()[usage.edge])
        .flat_map(|edge| {
            let ends = edge
                .vertices
                .map(|vertex| body.vertices()[vertex].tolerance_mm());
            ends.into_iter().chain([edge.tolerance_mm()])
        })
        .map(Rational::to_f64_nearest)
        .fold(0.0, f64::max)
}

/// A surface whose normal at a point needs no parameters.
enum Plain {
    Plane(P),
    /// A cylinder or cone.
    Round(Wall),
    Sphere(P),
    /// Its centre, axis and larger radius.
    Torus(P, P, f64),
}
impl Plain {
    fn of(surface: &Surface) -> Option<Self> {
        let axis = |place: &Placement| unit(point(&place.axis).ok()?);
        let round = |place: &Placement, radius: &Rational, slope: f64| {
            Some(Self::Round(Wall {
                point: point(&place.origin).ok()?,
                axis: axis(place)?,
                radius: radius.to_f64_nearest(),
                slope,
            }))
        };
        match surface {
            Surface::Plane(place) => axis(place).map(Self::Plane),
            Surface::Cylinder(place, radius) => round(place, radius, 0.0),
            Surface::Cone45(place, radius) => round(place, radius, 1.0),
            Surface::Cone(place, radius, angle) => {
                let written = angle.value.to_f64_nearest();
                let angle = if angle.degrees {
                    written.to_radians()
                } else {
                    written
                };
                round(place, radius, libm::tan(angle))
            }
            Surface::Sphere(place, _) => Some(Self::Sphere(point(&place.origin).ok()?)),
            Surface::Torus(place, major, _) | Surface::TorusSheet(place, major, _) => {
                Some(Self::Torus(
                    point(&place.origin).ok()?,
                    axis(place)?,
                    major.to_f64_nearest(),
                ))
            }
            Surface::Retained(_) | Surface::BSpline(_) => None,
        }
    }

    fn wall(&self) -> Option<Wall> {
        match self {
            Self::Round(wall) => Some(*wall),
            _ => None,
        }
    }

    /// The normal of the surface itself, away from its axis or centre.
    fn normal(&self, place: P) -> Option<P> {
        match self {
            Self::Plane(normal) => Some(*normal),
            Self::Round(wall) => {
                let off = unit(wall.split(place).1)?;
                Some(sub(off, scale(wall.axis, wall.slope)))
            }
            Self::Sphere(centre) => Some(sub(place, *centre)),
            Self::Torus(centre, axis, major) => {
                let from = sub(place, *centre);
                let level = sub(from, scale(*axis, dot(from, *axis)));
                Some(sub(from, scale(unit(level)?, *major)))
            }
        }
    }
}

/// A face's surface, ready to be asked for normals out of the material.
struct Side {
    plain: Option<Plain>,
    /// The surface itself where it is not a plain one.
    carrier: Option<Carrier>,
    /// One, or minus one where the face looks against its surface.
    turn: f64,
    /// Whether it is a cylinder or cone, or looks like one between its edges.
    round: bool,
}
impl Side {
    fn of(
        import: &TolerantImport,
        face: &TolerantFace,
        trims: &FaceTrims<'_>,
        recorded: f64,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let plain = Plain::of(&face.surface);
        let carrier = match (&plain, face_surface(import, face, dec)?) {
            (Some(_), _) => None,
            (None, Some(source)) => Some(Carrier::Native(NativeChart::new(source, recorded, dec)?)),
            (None, None) => Some(Carrier::Inferred(SourceChart::new(&face.surface, dec)?)),
        };
        let against = carrier.as_ref().is_some_and(Carrier::faces_back);
        let mut side = Self {
            round: plain.as_ref().is_some_and(|plain| plain.wall().is_some()),
            plain,
            carrier,
            turn: if face.same_sense == against {
                -1.0
            } else {
                1.0
            },
        };
        if side.carrier.is_some() {
            let mut reach = Reach::default();
            for boundary in 0..face.loops.len() {
                let rows = trims.get(&(face.name.as_str(), boundary));
                for sample in rows.into_iter().flatten().flat_map(|trim| &trim.samples) {
                    reach.take(sample.surface.parameters);
                }
            }
            side.round = Wall::through(&side.inner(reach, dec)?).is_some();
        }
        Ok(side)
    }

    fn outward(&self, normal: Option<P>) -> P {
        normal
            .and_then(unit)
            .map_or([0.0; 3], |normal| scale(normal, self.turn))
    }

    /// A few places of the surface between a face's edges, with the normals.
    fn inner(&self, reach: Reach, dec: &mut Decider) -> Result<Vec<(P, P)>, Refusal> {
        let mut inner = Vec::new();
        let Some(carrier) = &self.carrier else {
            return Ok(inner);
        };
        for uv in reach.inner() {
            if let Some(place) = optional(carrier.position(uv, dec))?
                && let Some(normal) = optional(carrier.normal(uv, dec))?
            {
                inner.push((place, self.outward(Some(normal))));
            }
        }
        Ok(inner)
    }
}

/// The boundary of a body for [`crate::skin`]: the points of its edges, and
/// the surfaces' own normals where the recorded trims put those points.
pub(crate) fn tolerant_skin(
    import: &TolerantImport,
    index: usize,
    dec: &mut Decider,
) -> Result<Skin<String>, Refusal> {
    let body = import
        .bodies()
        .get(index)
        .ok_or_else(|| failure("body index is out of range"))?
        .definition();
    import.compile_carriers(index, dec).map_err(source_error)?;
    let (first_trim, face_trims) = body_trims(import, body.name());
    // The points are the curve's own at any spacing. This one keeps the turns.
    let options = PreviewOptions {
        chord_tolerance: Rational::parse("2/5").expect("constant"),
        ..PreviewOptions::default()
    };
    let mut rows = Vec::with_capacity(body.edges().len());
    for edge in body.edges() {
        let row = |dec: &mut Decider| -> Result<Vec<(f64, P)>, Refusal> {
            if edge.degenerate {
                return Ok(Vec::new());
            }
            if matches!(edge.curve, Curve::Line(..)) {
                let [a, b] = edge
                    .vertices
                    .map(|v| point(&body.vertices()[v].source.point));
                let line = EdgeCarrier::Line([a?, b?]);
                return (0..=4_u32)
                    .map(|i| f64::from(i) / 4.0)
                    .map(|fraction| Ok((fraction, line.sample(fraction, dec)?)))
                    .collect();
            }
            let trim = first_trim
                .get(edge.name.as_str())
                .ok_or_else(|| failure("native trim evidence is missing"))?;
            let carrier = EdgeCarrier::of(import, &edge.name, trim, dec)?;
            edge_samples(&carrier, 8, &options, dec)
        };
        rows.push(optional(row(dec))?.unwrap_or_default());
    }
    let mut skin = Skin {
        origin: [0.0; 3],
        edges: rows
            .iter()
            .map(|row| row.iter().map(|(_, point)| *point).collect())
            .collect(),
        faces: Vec::new(),
        unread: Vec::new(),
    };
    let faces: Vec<&TolerantFace> = body
        .shells()
        .iter()
        .flat_map(|shell| &shell.faces)
        .collect();
    let mut sides = Vec::with_capacity(faces.len());
    let mut beside_wall = vec![false; rows.len()];
    for face in &faces {
        let recorded = recorded_tolerance(body, face);
        let side = optional(Side::of(import, face, &face_trims, recorded, dec))?;
        if side.as_ref().is_some_and(|side| side.round) {
            for usage in face.loops.iter().flat_map(|boundary| &boundary.edges) {
                beside_wall[usage.edge] = true;
            }
        }
        sides.push(side.map(|side| (side, recorded)));
    }
    for (face, side) in faces.into_iter().zip(sides) {
        let Some((side, recorded)) = side else {
            skin.unread.push(face.name.clone());
            continue;
        };
        let Side { plain, carrier, .. } = &side;
        // Finding a point on a spline is dear, and only a round wall and the
        // faces beside one are ever asked for their normals.
        let asked = plain.is_some()
            || face
                .loops
                .iter()
                .flat_map(|boundary| &boundary.edges)
                .any(|usage| beside_wall[usage.edge]);
        let read = |dec: &mut Decider| -> Result<SkinFace<String>, Refusal> {
            let outward = |normal: Option<P>| side.outward(normal);
            let mut reach = Reach::default();
            let mut uses = Vec::new();
            for (boundary_index, boundary) in face.loops.iter().enumerate() {
                let trims = face_trims.get(&(face.name.as_str(), boundary_index));
                for (index, usage) in boundary.edges.iter().enumerate() {
                    let edge = &body.edges()[usage.edge];
                    if edge.degenerate {
                        continue;
                    }
                    let row = &rows[usage.edge];
                    if row.is_empty() {
                        return Err(failure(format!("edge {} has no points", edge.name)));
                    }
                    let mut normals = Vec::with_capacity(row.len());
                    let mut last = None;
                    for &(fraction, place) in row {
                        if !asked {
                            normals.push([0.0; 3]);
                            continue;
                        }
                        let Some(carrier) = carrier else {
                            normals.push(outward(plain.as_ref().and_then(|p| p.normal(place))));
                            continue;
                        };
                        let trim = trims
                            .and_then(|trims| trims.get(index))
                            .ok_or_else(|| failure("native trim evidence is missing"))?;
                        let along = if usage.forward {
                            fraction
                        } else {
                            1.0 - fraction
                        };
                        let seed = trim_seed(trim, along, carrier.charts().0).parameters;
                        let uv = carrier.near(place, last.unwrap_or(seed), dec)?;
                        let uv = match (uv, last) {
                            (Some((uv, off)), Some(_)) if off > 0.01 + recorded => {
                                let other = carrier.near(place, seed, dec)?;
                                other
                                    .filter(|(_, least)| *least < off)
                                    .map_or(uv, |(uv, _)| uv)
                            }
                            (Some((uv, _)), _) => uv,
                            (None, _) => seed,
                        };
                        last = Some(uv);
                        reach.take(uv);
                        normals.push(outward(optional(carrier.normal(uv, dec))?));
                    }
                    uses.push(SkinUse {
                        edge: usage.edge,
                        forward: usage.forward == boundary.orientation,
                        normals,
                    });
                }
            }
            let wall = match (plain, carrier) {
                (Some(plain), _) => plain.wall(),
                (None, Some(_)) if side.round => {
                    fitted(&skin.edges, &uses, side.inner(reach, dec)?)
                }
                _ => None,
            };
            Ok(SkinFace {
                face: face.name.clone(),
                wall,
                uses,
            })
        };
        match optional(read(dec))? {
            Some(read) => skin.faces.push(read),
            None => skin.unread.push(face.name.clone()),
        }
    }
    Ok(skin)
}

/// Samples an edge until its chords follow the curve within an eighth of the
/// chord target, at `pieces` chords or more, each sample by its fraction along
/// the edge. A straight-walled face takes no other points, so its edges alone
/// say how closely it is drawn.
/// The miss is measured between the curve's own points. An edge's end
/// vertices may lie off the curve by the tolerance recorded for them, which
/// no subdivision removes and which says nothing about the chords between.
fn edge_samples(
    carrier: &EdgeCarrier,
    pieces: u32,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<Vec<(f64, P)>, Refusal> {
    let target = options.chord_tolerance.to_f64_nearest() * 0.125;
    let points = [
        carrier.sample(0.0, dec)?,
        carrier.sample(0.5, dec)?,
        carrier.sample(1.0, dec)?,
    ];
    let mut output = vec![(0.0, points[0])];
    let mut stack = vec![(0.0, 1.0, points, 0)];
    while let Some((a, b, [first, actual, last], depth)) = stack.pop() {
        dec.charge_work(1)?;
        let mid = (a + b) * 0.5;
        let quarters = [
            carrier.sample((a + mid) * 0.5, dec)?,
            carrier.sample((mid + b) * 0.5, dec)?,
        ];
        let ends = [first, last];
        let coarse = depth < TURN_DEPTH && turns_far(ends, actual, quarters);
        if 1 << depth >= pieces && !coarse && follows(ends, actual, quarters, target) {
            if output.len() > options.max_vertices {
                return Err(Refusal::new(
                    "mesh.preview-resource-limit",
                    "import preview reached max_vertices",
                ));
            }
            output.push((b, last));
        } else {
            if depth == 24 || mid <= a || mid >= b {
                return Err(failure("edge subdivision reached its sampling limit"));
            }
            stack.push((mid, b, [actual, quarters[1], last], depth + 1));
            stack.push((a, mid, [first, quarters[0], actual], depth + 1));
        }
    }
    Ok(output)
}

/// The place nearest a point among a grid of a surface's own points, where its
/// chart is bounded or turns: a start for a search that others led astray.
fn nearest_place(
    source: &NativeSurface,
    surface: &DisplaySurface,
    target: P,
    dec: &mut Decider,
) -> Result<Option<NativeLocation>, Refusal> {
    const STEPS: u32 = 24;
    // An axis with neither is a line's length, or an angle the chart does not
    // say it turns by, as a trimmed circle's is: one turn holds all of those.
    let [u, v] = [0, 1].map(|axis| {
        let turn = source.periods()[axis].unwrap_or(source.angular_period());
        limits(source, axis).unwrap_or([0.0, turn])
    });
    let mut best: Option<(f64, NativeLocation)> = None;
    for i in 0..=STEPS {
        for j in 0..=STEPS {
            let at = |[low, high]: [f64; 2], step: u32| {
                low + (high - low) * f64::from(step) / f64::from(STEPS)
            };
            let Ok(location) = surface.location([at(u, i), at(v, j)]) else {
                continue;
            };
            let sample = optional(surface.sample(location, dec).map_err(source_error))?;
            if let Some(sample) = sample {
                let away = distance(sample.point_mm, target);
                if best.is_none_or(|(least, _)| away < least) {
                    best = Some((away, location));
                }
            }
        }
    }
    Ok(best.map(|(_, location)| location))
}

/// Where the evidence puts a trim at a fraction of its edge. Two stations a trim
/// has on either side of a seam are taken the short way, over it.
fn trim_seed(trim: &NativeTrim, fraction: f64, periods: [Option<f64>; 2]) -> NativeLocation {
    let next = trim
        .samples
        .partition_point(|sample| sample.fraction < fraction)
        .min(trim.samples.len() - 1)
        .max(1);
    let first = next - 1;
    let width = trim.samples[next].fraction - trim.samples[first].fraction;
    let weight = ((fraction - trim.samples[first].fraction) / width).clamp(0.0, 1.0);
    let a = trim.samples[first].surface;
    let b = trim.samples[next].surface;
    NativeLocation {
        chart: a.chart,
        parameters: std::array::from_fn(|axis| {
            let mut step = b.parameters[axis] - a.parameters[axis];
            if let Some(period) = periods[axis] {
                step -= (step / period).round() * period;
            }
            a.parameters[axis] + weight * step
        }),
    }
}

/// The finite limits of a native surface's charts along one axis.
fn limits(source: &NativeSurface, axis: usize) -> Option<[f64; 2]> {
    let mut range: Option<[f64; 2]> = None;
    for chart in 0..source.chart_count() {
        let [Some(low), Some(high)] = &source.domain(chart)[axis] else {
            return None;
        };
        let [low, high] = [low, high].map(catallax_numbers::Rational::to_f64_nearest);
        range = Some(range.map_or([low, high], |[a, b]| [a.min(low), b.max(high)]));
    }
    range.filter(|[low, high]| low < high)
}

/// Whether every edge loop of a face runs out along its edges and straight
/// back over the same parameter trace, as a face does whose two edges
/// admission welded into one. Such a face has no area at any sampling. Two
/// uses of one seam edge, a period apart, do not cancel.
fn encloses_nothing(face: &TolerantFace, trims: &FaceTrims<'_>) -> bool {
    let same_trace = |a: &NativeTrim, b: &NativeTrim| {
        a.samples.len() >= 2
            && b.samples.len() >= 2
            && (0..=8).all(|station| {
                let fraction = f64::from(station) / 8.0;
                let [p, q] = [
                    trim_seed(a, fraction, [None; 2]),
                    trim_seed(b, 1.0 - fraction, [None; 2]),
                ];
                (0..2).all(|i| {
                    (p.parameters[i] - q.parameters[i]).abs()
                        <= 1e-9 * (1.0 + p.parameters[i].abs())
                })
            })
    };
    let mut edge_loops = 0;
    for (boundary_index, boundary) in face.loops.iter().enumerate() {
        if boundary.edges.is_empty() {
            continue;
        }
        edge_loops += 1;
        let Some(rows) = trims.get(&(face.name.as_str(), boundary_index)) else {
            return false;
        };
        if rows.len() != boundary.edges.len() {
            return false;
        }
        let cancels = |a: (&TolerantUse, &NativeTrim), b: (&TolerantUse, &NativeTrim)| {
            a.0.edge == b.0.edge && a.0.forward != b.0.forward && same_trace(a.1, b.1)
        };
        let mut open = Vec::new();
        for use_and_trim in boundary.edges.iter().zip(rows.iter().copied()) {
            if open.last().is_some_and(|&last| cancels(last, use_and_trim)) {
                open.pop();
            } else {
                open.push(use_and_trim);
            }
        }
        while open.len() >= 2 && cancels(open[0], *open.last().unwrap()) {
            open.pop();
            open.remove(0);
        }
        if !open.is_empty() {
            return false;
        }
    }
    edge_loops > 0
}

/// Source trims of each face boundary, in use order.
type FaceTrims<'a> = BTreeMap<(&'a str, usize), Vec<&'a NativeTrim>>;

/// Each drawn edge's samples: fraction along the edge and mesh point.
type EdgeRows<'a> = BTreeMap<&'a str, Vec<(f64, usize)>>;

/// A face left out of its body's display because it has no area. A face
/// drawn from its carrier's natural domain is never one.
fn sliver(import: &TolerantImport, body: &str, face: &TolerantFace, trims: &FaceTrims<'_>) -> bool {
    !import
        .evidence()
        .native_domains
        .iter()
        .any(|domain| domain.body == body && domain.face == face.name)
        && encloses_nothing(face, trims)
}

/// The trim chords, as the mesh indices at their ends, that cross or touch
/// another trim chord in the parameter plane.
fn crossing_chords(loops: &[Vec<Node>], dec: &mut Decider) -> Result<Vec<[usize; 2]>, Refusal> {
    let mut chords = Vec::new();
    for ring in loops {
        for i in 0..ring.len() {
            let [a, b] = [ring[i], ring[(i + 1) % ring.len()]];
            if a.mesh != b.mesh || a.uv.map(f64::to_bits) != b.uv.map(f64::to_bits) {
                chords.push([a, b]);
            }
        }
    }
    let span = |c: &[Node; 2]| [c[0].uv[0].min(c[1].uv[0]), c[0].uv[0].max(c[1].uv[0])];
    chords.sort_by(|a, b| span(a)[0].total_cmp(&span(b)[0]));
    let orient =
        |a: Uv, b: Uv, c: Uv| (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
    let within = |a: Uv, b: Uv, c: Uv| {
        (a[0].min(b[0])..=a[0].max(b[0])).contains(&c[0])
            && (a[1].min(b[1])..=a[1].max(b[1])).contains(&c[1])
    };
    let mut crossing = BTreeSet::new();
    let mut tests = 0u64;
    for (i, p) in chords.iter().enumerate() {
        let reach = span(p)[1];
        for q in chords[i + 1..].iter().take_while(|q| span(q)[0] <= reach) {
            tests += 1;
            let shared = |n: &Node| {
                q.iter()
                    .any(|m| m.mesh == n.mesh && m.uv.map(f64::to_bits) == n.uv.map(f64::to_bits))
            };
            if p.iter().any(shared) {
                continue;
            }
            let [p0, p1, q0, q1] = [p[0].uv, p[1].uv, q[0].uv, q[1].uv];
            let d = [
                orient(q0, q1, p0),
                orient(q0, q1, p1),
                orient(p0, p1, q0),
                orient(p0, p1, q1),
            ];
            let proper = d[0] * d[1] < 0.0 && d[2] * d[3] < 0.0;
            let touching = (d[0] == 0.0 && within(q0, q1, p0))
                || (d[1] == 0.0 && within(q0, q1, p1))
                || (d[2] == 0.0 && within(p0, p1, q0))
                || (d[3] == 0.0 && within(p0, p1, q1));
            if proper || touching {
                for chord in [p, q] {
                    let [a, b] = [chord[0].mesh, chord[1].mesh];
                    crossing.insert([a.min(b), a.max(b)]);
                }
            }
        }
    }
    dec.charge_traversal(tests + chords.len() as u64)?;
    Ok(crossing.into_iter().collect())
}

/// Asks for the source curve's own point halfway along every chord of a
/// curved edge that crosses another trim chord, by edge and fraction. A
/// shared edge gains the same samples in every face that uses it.
fn request_splits(
    loops: &[Vec<Node>],
    rows: &EdgeRows<'_>,
    curved: &BTreeSet<&str>,
    requests: &mut BTreeMap<String, Vec<f64>>,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let mut chords = BTreeMap::new();
    for (name, row) in rows.iter().filter(|(name, _)| curved.contains(*name)) {
        for pair in row.windows(2) {
            let [a, b] = [pair[0].1, pair[1].1];
            chords
                .entry([a.min(b), a.max(b)])
                .or_insert((*name, (pair[0].0 + pair[1].0) * 0.5));
        }
    }
    for chord in crossing_chords(loops, dec)? {
        if let Some((name, middle)) = chords.get(&chord) {
            requests
                .entry((*name).to_owned())
                .or_default()
                .push(*middle);
        }
    }
    Ok(())
}

/// Notes what a body's display has to do without, unless the caller's limit is
/// the reason.
fn omit(
    omitted: &mut Vec<PreviewOmission<String, String>>,
    omission: PreviewOmission<String, String>,
) -> Result<(), Refusal> {
    if control(omission.reason()) {
        return Err(omission.into_reason());
    }
    omitted.push(omission);
    Ok(())
}

/// Preview one admitted native definition in its source-body coordinates.
/// Assembly placement remains in the source document, not in this body-local
/// preview. The returned triangles have no watertightness or deviation claim.
/// If a retained trim cannot be drawn, returns the usable faces and shared
/// edges, and names each face and edge it left out, with the reason, in
/// [`PreviewMesh::omitted`]. Draw the edges even when `triangles` is
/// empty: some admitted bodies have a visible boundary but no drawable face.
/// This preview never certifies a body.
///
/// A face whose every boundary runs out along its edges and back over the
/// same trace has no area. It is left out of the face set and named there too.
pub fn preview_tolerant_body(
    import: &TolerantImport,
    index: usize,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<PreviewMesh<String, String>, Refusal> {
    super::validate(options)?;
    if index >= import.bodies().len() {
        return Err(failure("body index is out of range"));
    }
    let mut preview = preview_body(import, index, options, dec)?;
    let body = import.bodies()[index].definition();
    let (_, trims) = body_trims(import, body.name());
    for face in body.shells().iter().flat_map(|shell| &shell.faces) {
        if sliver(import, body.name(), face, &trims) {
            preview.omitted.push(PreviewOmission::Face {
                face: face.name.clone(),
                reason: Refusal::new(
                    "mesh.preview-face-without-area",
                    "its boundary runs out and back along one trace",
                ),
            });
        }
    }
    Ok(preview)
}

/// Draws the body at the chord target, or where the caller's limits do not
/// reach that far, at the finest of a few coarser targets they do reach. Every
/// pass measures its triangles against its own target, and a face it cannot
/// cover once is left out with the reason.
fn preview_body(
    import: &TolerantImport,
    index: usize,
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
        let drawn = refund_on_refusal(|| build(import, index, &coarser, dec));
        let mut mesh = match drawn {
            Ok(mesh) => mesh,
            Err(reason) => {
                limit.get_or_insert(reason);
                continue;
            }
        };
        if mesh.triangles.is_empty()
            && !mesh.edges.iter().any(|edge| {
                edge.vertices
                    .windows(2)
                    .any(|pair| distance(mesh.positions[pair[0]], mesh.positions[pair[1]]) > 0.0)
            })
            && let Some(omitted) = mesh.omitted.pop()
        {
            return Err(omitted.into_reason());
        }
        if let Some(reason) = &limit {
            let _ = writeln!(
                std::io::stderr().lock(),
                "native preview drawn at {scale} times the chord target: {}: {}",
                reason.code,
                reason.detail,
            );
        }
        return Ok(mesh);
    }
    dec.check_deadline()?;
    Err(limit.unwrap_or_else(|| failure("body has no drawable target")))
}

/// A body's source trims: the first for each edge, and each face boundary's
/// in use order.
fn body_trims<'a>(
    import: &'a TolerantImport,
    body: &str,
) -> (BTreeMap<&'a str, &'a NativeTrim>, FaceTrims<'a>) {
    let mut first_trim = BTreeMap::new();
    let mut face_trims = FaceTrims::new();
    for trim in import
        .evidence()
        .native_trims
        .iter()
        .filter(|trim| trim.body == body)
    {
        first_trim.entry(trim.edge.as_str()).or_insert(trim);
        face_trims
            .entry((&trim.face, trim.boundary))
            .or_default()
            .push(trim);
    }
    for trims in face_trims.values_mut() {
        trims.sort_by_key(|trim| trim.use_index);
    }
    (first_trim, face_trims)
}

/// Rounds of chord splitting a pass may spend on its trims.
const SPLIT_ROUNDS: usize = 8;

/// Builds the body's display, without what it cannot draw. It first splits
/// trim chords that cross, and those that bend away from their edge on a
/// face's carrier: each round adds the source curve's own midpoint to every
/// such chord of a shared edge and builds again, until no chord is left or
/// none can be split.
fn build(
    import: &TolerantImport,
    index: usize,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<PreviewMesh<String, String>, Refusal> {
    let mut kept = Kept::default();
    let mut round = 0;
    loop {
        let mut requests = BTreeMap::new();
        let splitting = round < SPLIT_ROUNDS;
        let mesh = build_once(
            import,
            index,
            options,
            (&mut kept, splitting.then_some(&mut requests)),
            dec,
        )?;
        let mut added = false;
        for (edge, fractions) in requests {
            let row = kept.refined.entry(edge).or_default();
            for fraction in fractions {
                let at = row.partition_point(|f| *f < fraction);
                if row
                    .get(at)
                    .is_none_or(|f| f.to_bits() != fraction.to_bits())
                {
                    row.insert(at, fraction);
                    added = true;
                }
            }
        }
        if !added {
            return Ok(mesh);
        }
        round += 1;
    }
}

/// What one round of splitting leaves to the next. Only the chords split in
/// between ask for new samples.
#[derive(Default)]
struct Kept {
    /// Extra edge samples, by edge.
    refined: BTreeMap<String, Vec<f64>>,
    /// Each edge's samples, by its place in the body.
    rows: BTreeMap<usize, Vec<(f64, P)>>,
    /// Each face's carrier and what closes it, by its place in the body.
    carriers: BTreeMap<usize, (Carrier, Closure)>,
    /// Where an edge's sample lies on a face: by face, boundary, use and
    /// fraction.
    places: BTreeMap<(usize, usize, usize, u64), Uv>,
    /// The trim chords that follow their edge on a face's carrier: by face,
    /// boundary, use and the fractions at their ends.
    straight: BTreeSet<((usize, usize, usize), [u64; 2])>,
}

/// What earlier rounds left, and where a round may ask for more samples.
type Splits<'a> = (&'a mut Kept, Option<&'a mut BTreeMap<String, Vec<f64>>>);

fn build_once(
    import: &TolerantImport,
    index: usize,
    options: &PreviewOptions,
    (kept, mut requests): Splits<'_>,
    dec: &mut Decider,
) -> Result<PreviewMesh<String, String>, Refusal> {
    let body = import.bodies()[index].definition();
    import.compile_carriers(index, dec).map_err(source_error)?;
    let (first_trim, face_trims) = body_trims(import, body.name());
    let mut mesh = PreviewMesh::default();
    let mut omitted = Vec::new();
    let vertices = body
        .vertices()
        .iter()
        .map(|vertex| push(&mut mesh, point(&vertex.source.point)?, options))
        .collect::<Result<Vec<_>, _>>()?;
    let mut pieces = vec![1; body.edges().len()];
    for boundary in body
        .shells()
        .iter()
        .flat_map(|shell| &shell.faces)
        .flat_map(|face| &face.loops)
    {
        for usage in &boundary.edges {
            let fewest = fewest_chords(boundary.edges.len());
            pieces[usage.edge] = pieces[usage.edge].max(fewest);
        }
    }
    let mut edges = BTreeMap::new();
    for (index, edge) in body.edges().iter().enumerate() {
        let Some(trim) = first_trim.get(edge.name.as_str()) else {
            continue;
        };
        let ends = edge.vertices.map(|vertex| vertices[vertex]);
        let straight = edge.degenerate || matches!(edge.curve, Curve::Line(..));
        let wanted = kept.refined.get(edge.name.as_str());
        let row = kept.rows.entry(index).or_default();
        let mut sample = |dec: &mut Decider| {
            let missing: Vec<f64> = wanted
                .into_iter()
                .flatten()
                .copied()
                .filter(|fraction| {
                    let at = row.partition_point(|(f, _)| f < fraction);
                    row.get(at)
                        .is_none_or(|(f, _)| f.to_bits() != fraction.to_bits())
                })
                .collect();
            if !row.is_empty() && missing.is_empty() {
                return Ok(());
            }
            let carrier = if straight {
                EdgeCarrier::Line(ends.map(|index| mesh.positions[index]))
            } else {
                EdgeCarrier::of(import, &edge.name, trim, dec)?
            };
            if row.is_empty() {
                let pieces = if straight { 1 } else { pieces[index] };
                *row = edge_samples(&carrier, pieces, options, dec)?;
            }
            // Points of the source curve itself where a chord was split.
            for fraction in missing {
                let at = row.partition_point(|(f, _)| *f < fraction);
                if row
                    .get(at)
                    .is_none_or(|(f, _)| f.to_bits() != fraction.to_bits())
                {
                    row.insert(at, (fraction, carrier.sample(fraction, dec)?));
                }
            }
            Ok(())
        };
        if let Err(reason) = sample(dec) {
            let edge = edge.name.clone();
            omit(&mut omitted, PreviewOmission::Edge { edge, reason })?;
            row.clear();
            continue;
        }
        // The edge ends at its shared vertices, not at the curve's own ends.
        let inner = row.len() - 1;
        let mut samples = vec![(0.0, ends[0])];
        for &(fraction, point) in &row[1..inner] {
            samples.push((fraction, push(&mut mesh, point, options)?));
        }
        samples.push((1.0, ends[1]));
        mesh.edges.push(PreviewEdge {
            edge: edge.name.clone(),
            vertices: samples.iter().map(|(_, index)| *index).collect(),
        });
        edges.insert(edge.name.as_str(), samples);
    }
    // Only a curved edge's own points can move its chords; a straight
    // edge's chord is the edge.
    let curved: BTreeSet<&str> = body
        .edges()
        .iter()
        .filter(|edge| requests.is_some() && !edge.degenerate)
        .filter(|edge| !matches!(edge.curve, Curve::Line(..)))
        .map(|edge| edge.name.as_str())
        .collect();
    let mut drawn = Vec::new();
    // The boundary of each drawn face whose surface has another part for it.
    let mut regions: BTreeMap<usize, (Region<'_>, usize)> = BTreeMap::new();
    let faces = body.shells().iter().flat_map(|shell| &shell.faces);
    for (face_index, face) in faces.enumerate() {
        if sliver(import, body.name(), face, &face_trims) {
            continue;
        }
        let start = (mesh.positions.len(), mesh.triangles.len(), mesh.faces.len());
        let mut face_mesh = |mesh: &mut PreviewMesh<String, String>, dec: &mut Decider| {
            let collapsed_vertices = face
                .loops
                .iter()
                .flat_map(|boundary| &boundary.edges)
                .map(|usage| &body.edges()[usage.edge])
                .filter(|edge| edge.degenerate)
                .flat_map(|edge| edge.vertices.map(|vertex| vertices[vertex]))
                .collect::<BTreeSet<_>>();
            let surface = face_surface(import, face, dec)?;
            let chord = options.chord_tolerance.to_f64_nearest();
            // What the body records for the face's own edges and vertices.
            let recorded = recorded_tolerance(body, face);
            let natural = import
                .evidence()
                .native_domains
                .iter()
                .find(|domain| domain.body == body.name() && domain.face == face.name);
            let (carrier, closure) = match kept.carriers.entry(face_index) {
                Entry::Occupied(entry) => entry.into_mut(),
                Entry::Vacant(entry) => {
                    let carrier = match surface {
                        Some(source) => Carrier::Native(NativeChart::new(source, recorded, dec)?),
                        None => Carrier::Inferred(SourceChart::new(&face.surface, dec)?),
                    };
                    let near = natural.map(|domain| domain.bounds.map(|[low, _]| low));
                    let near = near.or_else(|| {
                        let mut trims = (0..face.loops.len())
                            .filter_map(|boundary| face_trims.get(&(face.name.as_str(), boundary)));
                        let seed = trims.find_map(|trims| trims.first()?.samples.first());
                        Some(seed?.surface.parameters)
                    });
                    let near = near.unwrap_or_default();
                    let closure = Closure::of(carrier.charts(), recorded, near);
                    entry.insert((carrier, closure))
                }
            };
            let (carrier, closure) = (&*carrier, &*closure);
            let surface_of_face = Turning { carrier, closure };
            let periods = closure.periods;
            let mut boundaries = Vec::new();
            for (boundary_index, boundary) in face.loops.iter().enumerate() {
                if boundary.edges.is_empty() {
                    continue;
                }
                let trim_rows = face_trims
                    .get(&(face.name.as_str(), boundary_index))
                    .ok_or_else(|| failure("native trim evidence is missing"))?;
                let mut nodes: Vec<Node> = Vec::new();
                // One look over the whole face for each boundary.
                let mut scanned = false;
                for offset in 0..boundary.edges.len() {
                    let usage_index = if boundary.orientation {
                        offset
                    } else {
                        boundary.edges.len() - 1 - offset
                    };
                    let usage = &boundary.edges[usage_index];
                    let trim = trim_rows[usage_index];
                    let edge = &body.edges()[usage.edge];
                    let row = edges.get(edge.name.as_str()).ok_or_else(|| {
                        failure(format!("shared edge {} has no preview samples", edge.name))
                    })?;
                    // What the body records for this edge and the vertices it
                    // was made to end at, on top of the face's own chord target.
                    let recorded = edge
                        .vertices
                        .iter()
                        .map(|vertex| body.vertices()[*vertex].tolerance_mm())
                        .fold(edge.tolerance_mm(), |most, each| most.max(each))
                        .to_f64_nearest();
                    let reach = options.chord_tolerance.to_f64_nearest() + recorded;
                    let mut before: Option<(f64, Uv)> = None;
                    for offset in 0..row.len() {
                        let (fraction, index) = row[if usage.forward == boundary.orientation {
                            offset
                        } else {
                            row.len() - 1 - offset
                        }];
                        let collapsed = collapsed_vertices.contains(&index);
                        if !collapsed
                            && let Some(node) = nodes.last()
                            && node.mesh == index
                        {
                            before = Some((fraction, node.uv));
                            continue;
                        }
                        let seed = trim_seed(
                            trim,
                            if usage.forward {
                                fraction
                            } else {
                                1.0 - fraction
                            },
                            periods,
                        );
                        let place = (face_index, boundary_index, usage_index, fraction.to_bits());
                        let known = kept.places.get(&place).copied();
                        let mut uv = match (carrier, known) {
                            (_, Some(uv)) => uv,
                            (
                                Carrier::Native(
                                    chart @ NativeChart {
                                        surface: display, ..
                                    },
                                ),
                                None,
                            ) => {
                                let target = mesh.positions[index];
                                let project = |start, dec: &mut Decider| {
                                    display.project(target, start, dec).map_err(source_error)
                                };
                                let mut projection = project(Some(chart.start(seed)), dec)?;
                                // The evidence keeps the start of a search that
                                // failed. The node before this one, or the
                                // nearest of a grid, can still lead to the point.
                                if projection.residual_mm > chord {
                                    let near = nodes.last().map_or(seed.parameters, |node| node.uv);
                                    let previous = nodes.last().and_then(|node| {
                                        display.location(chart.wrap(node.uv)).ok()
                                    });
                                    if previous.is_some() {
                                        let other = project(previous, dec)?;
                                        if other.residual_mm < projection.residual_mm {
                                            projection = other;
                                        }
                                    }
                                    if projection.residual_mm > chord
                                        && !scanned
                                        && let Some(source) = surface
                                    {
                                        scanned = true;
                                        let start = nearest_place(source, display, target, dec)?;
                                        let other = project(start, dec)?;
                                        if other.residual_mm < projection.residual_mm {
                                            projection = other;
                                        }
                                    }
                                    projection.location.parameters = display
                                        .align_parameters(projection.location.parameters, near);
                                }
                                // The face's triangles are measured on its carrier,
                                // so a boundary sample's own miss is checked here,
                                // once, against what the body admits for it.
                                if projection.residual_mm > reach {
                                    return Err(failure(format!(
                                        "a sample of edge {} is {:e} mm from face {}, past the {recorded:e} mm recorded for the edge",
                                        edge.name, projection.residual_mm, face.name
                                    )));
                                }
                                projection.location.parameters
                            }
                            _ => seed.parameters,
                        };
                        kept.places.insert(place, uv);
                        // The record has so few samples along a thread that they
                        // can skip a turn. A trim runs on without a jump from
                        // one node to the next, but at a pole, whose own turn
                        // the drawing finds.
                        if let Some(previous) = nodes.last() {
                            for (axis, period) in periods.iter().enumerate() {
                                if let Some(period) = *period {
                                    let expected = previous.uv[axis];
                                    uv[axis] += ((expected - uv[axis]) / period).round() * period;
                                }
                            }
                        }
                        if nodes.last().is_some_and(|node| {
                            node.mesh == index
                                && (node.uv[0] - uv[0]).hypot(node.uv[1] - uv[1]) <= 1e-8
                        }) {
                            continue;
                        }
                        // A chord straight in space can bend on the carrier: the
                        // face would then end off its edge, and triangles pile
                        // up between the two. Both faces take the split.
                        if let (false, Some(requests), Some((start, from))) =
                            (edge.degenerate, requests.as_deref_mut(), before)
                        {
                            let at_use = (face_index, boundary_index, usage_index);
                            let span = (at_use, [start, fraction].map(f64::to_bits));
                            // Later rounds ask only about the chords they split.
                            if !kept.straight.contains(&span) {
                                if bends(&surface_of_face, [from, uv], chord, dec)? {
                                    requests
                                        .entry(edge.name.clone())
                                        .or_default()
                                        .push((start + fraction) * 0.5);
                                } else {
                                    kept.straight.insert(span);
                                }
                            }
                        }
                        before = Some((fraction, uv));
                        nodes.push(Node { uv, mesh: index });
                    }
                }
                if nodes.len() < 4 || nodes[0].mesh != nodes.last().unwrap().mesh {
                    return Err(failure("native trim loop is not closed"));
                }
                let first = nodes[0];
                let last = *nodes.last().unwrap();
                let first_usage = &boundary.edges[if boundary.orientation {
                    0
                } else {
                    boundary.edges.len() - 1
                }];
                let vertex = body.edges()[first_usage.edge].vertices
                    [usize::from(first_usage.forward != boundary.orientation)];
                let tolerance = body.vertices()[vertex].tolerance_mm().to_f64_nearest();
                for endpoint in [first, last] {
                    if distance(
                        carrier.position(endpoint.uv, dec)?,
                        mesh.positions[first.mesh],
                    ) > tolerance
                    {
                        return Err(failure(
                            "native UV closure exceeds its measured vertex tolerance",
                        ));
                    }
                }
                boundaries.push(nodes);
            }
            // Every face is built again with the splits asked for so far.
            if requests.as_ref().is_some_and(|asked| !asked.is_empty()) {
                return Ok(None);
            }
            let mut poles = face.loops.iter().filter_map(|boundary| boundary.vertex);
            let vertex = poles.next().filter(|_| poles.next().is_none()).map(|i| {
                (
                    vertices[i],
                    body.vertices()[i].tolerance_mm().to_f64_nearest(),
                )
            });
            let region = Region {
                name: &face.name,
                // Against the surface's u and v, which its boundaries are in.
                same_sense: face.same_sense != carrier.faces_back(),
                boundaries,
                vertex,
                natural: natural.map(|domain| domain.bounds),
                closure: closure.clone(),
            };
            let found = draw(
                &region,
                carrier,
                false,
                |loops, dec| {
                    let Some(requests) = requests.as_deref_mut() else {
                        return Ok(false);
                    };
                    request_splits(loops, &edges, &curved, requests, dec)?;
                    Ok(!requests.is_empty())
                },
                mesh,
                options,
                dec,
            )?;
            Ok(found.map(|found| (found, region)))
        };
        match face_mesh(&mut mesh, dec) {
            Ok(None) => {}
            Ok(Some((face, region))) => {
                if face.choice {
                    regions.insert(drawn.len(), (region, face_index));
                }
                drawn.push(face);
            }
            Err(reason) => {
                let face = face.name.clone();
                omit(&mut omitted, PreviewOmission::Face { face, reason })?;
                mesh.positions.truncate(start.0);
                mesh.triangles.truncate(start.1);
                mesh.faces.truncate(start.2);
            }
        }
    }
    // A pass that asked for finer edges is not the one shown.
    if requests.is_none_or(|asked| asked.is_empty()) {
        let carriers = &kept.carriers;
        let mut other = |face: usize, mesh: &mut PreviewMesh<String, String>, dec: &mut Decider| {
            let (region, at) = &regions[&face];
            draw_other(region, &carriers[at].0, mesh, options, dec)
        };
        let solid = 0..drawn.len();
        settle(&mut mesh, &drawn, &[solid], &mut other, dec)?;
    }
    mesh.omitted = omitted;
    dec.check_deadline()?;
    Ok(mesh)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Two straight degree-one splines between the same two vertices, 1.5 um
    /// apart, which admission welds into one edge.
    const WELDED_DIGON: &str = "ISO-10303-21;
HEADER;
FILE_DESCRIPTION(('welded digon'),'2;1');
FILE_NAME('digon.step','',(''),(''),'','','');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));
ENDSEC;
DATA;
#1=CARTESIAN_POINT('',(1.,2.,0.));
#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#5=PLANE('',#4);
#6=CARTESIAN_POINT('',(1.,2.,0.));
#7=CARTESIAN_POINT('',(1.2,2.01,0.));
#8=VERTEX_POINT('',#6);
#9=VERTEX_POINT('',#7);
#10=B_SPLINE_CURVE_WITH_KNOTS('',1,(#6,#7),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.);
#11=CARTESIAN_POINT('',(1.2,2.0115,0.));
#12=CARTESIAN_POINT('',(1.,2.0015,0.));
#13=B_SPLINE_CURVE_WITH_KNOTS('',1,(#11,#12),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.);
#14=EDGE_CURVE('',#8,#9,#10,.T.);
#15=EDGE_CURVE('',#9,#8,#13,.T.);
#16=ORIENTED_EDGE('',*,*,#14,.T.);
#17=ORIENTED_EDGE('',*,*,#15,.T.);
#18=EDGE_LOOP('',(#16,#17));
#19=FACE_BOUND('',#18,.T.);
#20=FACE_SURFACE('',(#19),#5,.T.);
#21=CLOSED_SHELL('',(#20));
#22=SHELL_BASED_SURFACE_MODEL('',(#21));
#23=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );
#24=( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#23)) REPRESENTATION_CONTEXT('','') );
#25=MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(#22),#24);
ENDSEC;
END-ISO-10303-21;";

    #[test]
    fn a_welded_digon_is_left_out_rather_than_refused() {
        let source = WELDED_DIGON.as_bytes();
        let import = catallax_import::tolerant::admission::import_step(
            source,
            &catallax_import::sha256_hex(source),
            Default::default(),
            &mut Decider::default(),
        )
        .unwrap();
        let body = import.bodies()[0].definition();
        let (_, trims) = body_trims(&import, body.name());
        let [face] = body.shells()[0].faces.as_slice() else {
            panic!("one face");
        };
        let [boundary] = face.loops.as_slice() else {
            panic!("one boundary");
        };
        // Admission made the two source edges one, used out and back.
        assert_eq!(boundary.edges.len(), 2);
        assert_eq!(boundary.edges[0].edge, boundary.edges[1].edge);
        assert!(sliver(&import, body.name(), face, &trims));
        // The first pass draws the body: its edge and no face.
        let mesh = build(
            &import,
            0,
            &PreviewOptions::default(),
            &mut Decider::default(),
        )
        .unwrap();
        assert!(mesh.omitted.is_empty());
        assert!(mesh.faces.is_empty() && mesh.triangles.is_empty());
        assert_eq!(mesh.edges.len(), 1);
    }
}
