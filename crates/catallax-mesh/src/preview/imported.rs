// SPDX-FileCopyrightText: Copyright (c) 2026 NVIDIA CORPORATION & AFFILIATES.
// SPDX-License-Identifier: Apache-2.0
// Modified for Catallax: immutable exact source data, explicit rectangle stack,
// caller-owned work/cancellation and vertex limits, existing interval evaluator,
// shared STEP edge samples, and PreviewMesh only. No geometric proof is claimed.
// Rectangle subdivision adapted from rust-brep
// crates/kernel/src/tess_subdivide_mesh.rs, ST_TessSubdivideSrf,
// commit 4c83df59d777ccfcb14f441b1c8d984d1b5d93ab.
//! Unproved preview of imported source geometry. STEP entity names remain pick
//! keys; no fictitious certified Model or SplineSupport is constructed.

use crate::{PreviewEdge, PreviewFace, PreviewMesh, PreviewOptions, Triangle, chart};
use catallax_import::{
    Curve, Face, OrientedEdge, Placement, StepFile, Surface, read_step_with_decider, sha256_hex,
};
use catallax_numbers::{Decider, Rational, Real, Refusal};
use catallax_shapes::{
    BSplineCurve, BSplineSurface, Cone, Cylinder, Plane, Point3, Sphere, Surface as GeomSurface,
    Torus, TorusSheet, Vector3,
};
use spade::{
    CdtEdge, ConstrainedDelaunayTriangulation, HasPosition, Point2, PositionInTriangulation,
    Triangulation,
    handles::{DirectedEdgeHandle, FaceHandle, InnerTag, VertexHandle},
};
use std::collections::{BTreeMap, BTreeSet, HashSet};

type P = [f64; 3];
type Uv = [f64; 2];
const BITS: u32 = 128;

/// A source-file preview, not a validated solid or certified display mesh.
#[derive(Clone, Debug)]
pub struct StepPreview {
    /// SHA-256 of the original file, not of rounded preview coordinates.
    pub source_sha256: String,
    /// Retained exact source definitions and file entity identities.
    pub source: StepFile,
    /// Unproved triangles and shared edges keyed by STEP entity name.
    pub mesh: PreviewMesh<String, String>,
}

fn failure(detail: impl Into<String>) -> Refusal {
    Refusal::new("mesh.import-preview-unresolved", detail)
}
fn dot(a: P, b: P) -> f64 {
    (0..3).map(|i| a[i] * b[i]).sum()
}
fn sub(a: P, b: P) -> P {
    std::array::from_fn(|i| a[i] - b[i])
}
fn cross(a: P, b: P) -> P {
    std::array::from_fn(|i| a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3])
}
fn norm(a: P) -> f64 {
    dot(a, a).sqrt()
}
fn real_point(p: &[Rational; 3]) -> Point3 {
    Point3::new(
        p[0].clone().into(),
        p[1].clone().into(),
        p[2].clone().into(),
    )
}
fn vector(p: &[Rational; 3]) -> Vector3 {
    Vector3::new(
        p[0].clone().into(),
        p[1].clone().into(),
        p[2].clone().into(),
    )
}
fn point(p: &[Rational; 3]) -> Result<P, Refusal> {
    let p = p.each_ref().map(Rational::to_f64_nearest);
    if p.iter().all(|v| v.is_finite()) {
        Ok(p)
    } else {
        Err(failure("source coordinates exceed binary64 preview range"))
    }
}
fn q(t: f64) -> Result<Rational, Refusal> {
    Rational::from_f64_exact(t).ok_or_else(|| failure("nonfinite preview parameter"))
}
fn parameter(t: f64, domain: [&Rational; 2]) -> Result<Rational, Refusal> {
    let fraction = q(t)?;
    Ok(domain[0] + &(&fraction * &(domain[1] - domain[0])))
}
fn normalized(p: &Placement) -> Result<[P; 3], Refusal> {
    let z = point(&p.axis)?;
    let x = point(&p.ref_dir)?;
    let (nz, nx) = (norm(z), norm(x));
    if nz == 0.0 || nx == 0.0 || !nz.is_finite() || !nx.is_finite() {
        return Err(failure("source frame is not finite"));
    }
    let (x, z) = (x.map(|v| v / nx), z.map(|v| v / nz));
    Ok([x, cross(z, x), z])
}

// Spline charts use normalized parameters, transformed back to exact source
// knots before evaluation. Non-binary decimal endpoints therefore stay inside
// their exact finite domains even when their binary64 rounding points outward.
pub(super) enum SourceChart {
    Analytic(Box<chart::Chart>),
    Spline(BSplineSurface),
}
impl SourceChart {
    pub(super) fn new(surface: &Surface, dec: &mut Decider) -> Result<Self, Refusal> {
        let geometry = match surface {
            Surface::Retained(_) => {
                return Err(failure(
                    "retained surface requires source-chart preview mapping",
                ));
            }
            Surface::BSpline(s) => return Ok(Self::Spline(s.geometry.to_surface(dec)?)),
            Surface::Plane(p) => GeomSurface::Plane(Plane {
                origin: real_point(&p.origin),
                normal: vector(&p.axis),
                ref_dir: vector(&p.ref_dir),
            }),
            Surface::Cylinder(p, r) => GeomSurface::Cylinder(Cylinder {
                origin: real_point(&p.origin),
                axis: vector(&p.axis),
                radius_sq: (r * r).into(),
                ref_dir: vector(&p.ref_dir),
            }),
            Surface::Sphere(p, r) => GeomSurface::Sphere(Sphere {
                center: real_point(&p.origin),
                axis: vector(&p.axis),
                radius: r.clone().into(),
                ref_dir: vector(&p.ref_dir),
            }),
            Surface::Torus(p, a, b) => GeomSurface::Torus(Torus {
                center: real_point(&p.origin),
                axis: vector(&p.axis),
                major: a.clone().into(),
                minor: b.clone().into(),
                ref_dir: vector(&p.ref_dir),
            }),
            Surface::TorusSheet(p, a, b) => GeomSurface::TorusSheet(TorusSheet {
                center: real_point(&p.origin),
                axis: vector(&p.axis),
                major: a.clone().into(),
                minor: b.clone().into(),
                ref_dir: vector(&p.ref_dir),
            }),
            Surface::Cone(p, r, angle) => {
                // The declared cone, previewed without proof. tan of the written
                // angle is irrational, and for most decimal degree angles its
                // exact algebraic form is far too large, so the slope is the
                // midpoint of a 256-bit enclosure.
                let mut a = catallax_numbers::Ball::from_rational(&angle.value, 256);
                if angle.degrees {
                    a = a
                        * catallax_numbers::Ball::pi(256)
                        * catallax_numbers::Ball::from_rational(
                            &Rational::from_ratio(1, 180).expect("nonzero"),
                            256,
                        );
                }
                let tan = a
                    .sin()
                    .checked_div(&a.cos())
                    .ok_or_else(|| failure("cone semi-angle tangent is not enclosed"))?;
                let slope = Real::from_rational(tan.mid());
                let axis = vector(&p.axis);
                let distance =
                    &(&Real::from_rational(r.clone()) / &slope) / &axis.norm_squared().sqrt();
                GeomSurface::Cone(Cone {
                    apex: real_point(&p.origin).plus(&axis.scaled(&(-distance))),
                    axis,
                    slope,
                    ref_dir: vector(&p.ref_dir),
                })
            }
            Surface::Cone45(p, r) => {
                let axis = vector(&p.axis);
                let distance = &Real::from_rational(r.clone()) / &axis.norm_squared().sqrt();
                GeomSurface::Cone(Cone {
                    apex: real_point(&p.origin).plus(&axis.scaled(&(-distance))),
                    axis,
                    slope: Real::one(),
                    ref_dir: vector(&p.ref_dir),
                })
            }
        };
        Ok(Self::Analytic(Box::new(chart::Chart::new(&geometry, dec)?)))
    }
    pub(super) fn periodic(&self) -> [bool; 2] {
        match self {
            Self::Analytic(c) => c.periodic,
            Self::Spline(_) => [false; 2],
        }
    }
    fn position(&self, uv: Uv, dec: &Decider) -> Result<P, Refusal> {
        dec.check_deadline()?;
        match self {
            Self::Analytic(c) => c.preview_position(c.canonical(uv), dec),
            Self::Spline(s) => {
                let d = s.domain();
                let u = parameter(uv[0], d[0])?;
                let v = parameter(uv[1], d[1])?;
                chart::position(&s.evaluate_box([&u, &u], [&v, &v], BITS, dec)?)
            }
        }
    }
    fn normal(&self, uv: Uv, dec: &Decider) -> Result<P, Refusal> {
        match self {
            Self::Analytic(c) => c
                .filtered_normal(c.canonical(uv))
                .map(|(n, _)| n.map(|v| v.mid()))
                .ok_or_else(|| failure("preview normal unavailable")),
            Self::Spline(s) => {
                let d = s.domain();
                let u = parameter(uv[0], d[0])?;
                let v = parameter(uv[1], d[1])?;
                let jet = s.jet_box([&u, &u], [&v, &v], BITS, dec)?;
                Ok(cross(
                    chart::position(&jet.first[0])?,
                    chart::position(&jet.first[1])?,
                ))
            }
        }
    }
    fn project(
        &self,
        p: P,
        previous: Option<Uv>,
        tolerance: f64,
        dec: &Decider,
    ) -> Result<Uv, Refusal> {
        let Self::Spline(s) = self else {
            let Self::Analytic(c) = self else {
                unreachable!()
            };
            let uv = c.project(p);
            return if uv.iter().all(|v| v.is_finite()) {
                Ok(uv)
            } else {
                Err(failure("source chart projection is not finite"))
            };
        };
        let domain = s.domain();
        let scale = domain.map(|d| (d[1] - d[0]).to_f64_nearest());
        let seeds = previous
            .into_iter()
            .chain((0..3).flat_map(|i| (0..3).map(move |j| [i as f64 * 0.5, j as f64 * 0.5])));
        for mut uv in seeds {
            for _ in 0..24 {
                dec.check_deadline()?;
                let u = parameter(uv[0], domain[0])?;
                let v = parameter(uv[1], domain[1])?;
                let jet = s.jet_box([&u, &u], [&v, &v], BITS, dec)?;
                let residual = sub(p, chart::position(&jet.value)?);
                if norm(residual) <= tolerance {
                    return Ok(uv);
                }
                let a = chart::position(&jet.first[0])?.map(|x| x * scale[0]);
                let b = chart::position(&jet.first[1])?.map(|x| x * scale[1]);
                let (aa, ab, bb) = (dot(a, a), dot(a, b), dot(b, b));
                let det = aa * bb - ab * ab;
                if !det.is_finite() || det <= 0.0 {
                    break;
                }
                let (ra, rb) = (dot(residual, a), dot(residual, b));
                let step = [(ra * bb - rb * ab) / det, (rb * aa - ra * ab) / det];
                let next = std::array::from_fn(|i| (uv[i] + step[i]).clamp(0.0, 1.0));
                // Parameter identity detects stagnation, not geometric equality.
                if chart::key(next) == chart::key(uv) {
                    break;
                }
                uv = next;
            }
        }
        Err(failure(
            "spline trim projection did not converge within the preview work limit",
        ))
    }
}

enum EdgeCurve {
    Line(P, P),
    Circle {
        center: P,
        axes: [P; 3],
        radii: [f64; 2],
    },
    Spline(BSplineCurve),
}
impl EdgeCurve {
    fn new(edge: &OrientedEdge, dec: &mut Decider) -> Result<Self, Refusal> {
        Ok(match &edge.curve {
            Curve::Retained(_) | Curve::Hyperbola(..) => {
                return Err(failure(
                    "retained curve requires source-chart preview mapping",
                ));
            }
            Curve::Line(origin, direction) => {
                let origin = point(origin)?;
                let direction = point(direction)?;
                let length = dot(direction, direction);
                if length == 0.0 || !length.is_finite() {
                    return Err(failure("source line direction is outside preview range"));
                }
                let project = |p: &[Rational; 3]| -> Result<P, Refusal> {
                    let parameter = dot(sub(point(p)?, origin), direction) / length;
                    Ok(std::array::from_fn(|i| {
                        origin[i] + parameter * direction[i]
                    }))
                };
                Self::Line(project(&edge.start.point)?, project(&edge.end.point)?)
            }
            Curve::Circle(p, r) => Self::Circle {
                center: point(&p.origin)?,
                axes: normalized(p)?,
                radii: [r.to_f64_nearest(); 2],
            },
            Curve::Ellipse(p, a, b) => Self::Circle {
                center: point(&p.origin)?,
                axes: normalized(p)?,
                radii: [a.to_f64_nearest(), b.to_f64_nearest()],
            },
            Curve::BSpline(c) => Self::Spline(c.geometry.to_curve(dec)?),
        })
    }
    fn closed(&self) -> bool {
        match self {
            Self::Circle { .. } => true,
            Self::Line(..) => false,
            Self::Spline(s) => {
                s.control(0).rational_components()
                    == s.control(s.control_count() - 1).rational_components()
            }
        }
    }
    fn value(&self, t: f64, dec: &Decider) -> Result<P, Refusal> {
        dec.check_deadline()?;
        let t = if self.closed() { t - t.floor() } else { t };
        match self {
            Self::Line(a, b) => Ok(std::array::from_fn(|i| a[i] + (b[i] - a[i]) * t)),
            Self::Circle {
                center,
                axes,
                radii,
            } => {
                let (s, c) = (t * std::f64::consts::TAU).sin_cos();
                Ok(std::array::from_fn(|i| {
                    center[i] + axes[0][i] * radii[0] * c + axes[1][i] * radii[1] * s
                }))
            }
            Self::Spline(s) => {
                let t = parameter(t, s.domain())?;
                chart::position(&s.evaluate_box([&t, &t], BITS, dec)?)
            }
        }
    }
    fn locate(&self, p: P, tolerance: f64, dec: &Decider) -> Result<f64, Refusal> {
        if let Self::Circle {
            center,
            axes,
            radii,
        } = self
        {
            let d = sub(p, *center);
            return Ok(
                (dot(d, axes[1]) / radii[1]).atan2(dot(d, axes[0]) / radii[0])
                    / std::f64::consts::TAU,
            );
        }
        let Self::Spline(s) = self else {
            return Err(failure("line endpoint parameters are explicit"));
        };
        let mut best: Option<(f64, f64)> = None;
        for i in 0..=16 {
            let t = i as f64 / 16.0;
            let error = norm(sub(self.value(t, dec)?, p));
            if !error.is_finite() {
                return Err(failure("edge endpoint seed is outside preview range"));
            }
            if best.is_none_or(|(e, _)| error < e) {
                best = Some((error, t));
            }
        }
        let mut t = best.expect("seventeen endpoint seeds").1;
        let domain = s.domain();
        let scale = (domain[1] - domain[0]).to_f64_nearest();
        for _ in 0..32 {
            let u = parameter(t, domain)?;
            let jet = s.jet_box([&u, &u], BITS, dec)?;
            let residual = sub(chart::position(&jet.value)?, p);
            if norm(residual) <= tolerance {
                return Ok(t);
            }
            let tangent = chart::position(&jet.first)?.map(|v| v * scale);
            let length = dot(tangent, tangent);
            if length == 0.0 || !length.is_finite() {
                break;
            }
            let next = (t - dot(residual, tangent) / length).clamp(0.0, 1.0);
            if next.to_bits() == t.to_bits() {
                break;
            }
            t = next;
        }
        Err(failure("edge endpoint projection did not converge"))
    }
}

pub(super) fn push(
    mesh: &mut PreviewMesh<String, String>,
    p: P,
    options: &PreviewOptions,
) -> Result<usize, Refusal> {
    if mesh.positions.len() >= options.max_vertices {
        return Err(Refusal::new(
            "mesh.preview-resource-limit",
            "import preview reached max_vertices",
        ));
    }
    if !p.iter().all(|x| x.is_finite()) {
        return Err(failure("nonfinite preview sample"));
    }
    let index = mesh.positions.len();
    mesh.positions.push(p);
    Ok(index)
}

struct Segment {
    range: [f64; 2],
    ends: [usize; 2],
    depth: u32,
}

fn edge_segment(
    curve: &EdgeCurve,
    segment: Segment,
    indices: &mut Vec<usize>,
    mesh: &mut PreviewMesh<String, String>,
    options: &PreviewOptions,
    dec: &Decider,
) -> Result<(), Refusal> {
    let Segment { range, ends, depth } = segment;
    dec.check_deadline()?;
    let p = [0.25, 0.5, 0.75].map(|f| curve.value(range[0] + f * (range[1] - range[0]), dec));
    let [a, b, c] = p;
    let p = [a?, b?, c?];
    let a = mesh.positions[ends[0]];
    let b = mesh.positions[ends[1]];
    let target = options.chord_tolerance.to_f64_nearest() * 0.125;
    let small = p.iter().enumerate().all(|(j, p)| {
        let fraction = (j + 1) as f64 * 0.25;
        let chord = std::array::from_fn(|i| a[i] + fraction * (b[i] - a[i]));
        norm(sub(*p, chord)) <= target
    });
    if small {
        indices.push(ends[1]);
        return Ok(());
    }
    if depth >= 24 {
        return Err(failure("edge preview subdivision limit reached"));
    }
    let middle = push(mesh, p[1], options)?;
    let mid = (range[0] + range[1]) * 0.5;
    edge_segment(
        curve,
        Segment {
            range: [range[0], mid],
            ends: [ends[0], middle],
            depth: depth + 1,
        },
        indices,
        mesh,
        options,
        dec,
    )?;
    edge_segment(
        curve,
        Segment {
            range: [mid, range[1]],
            ends: [middle, ends[1]],
            depth: depth + 1,
        },
        indices,
        mesh,
        options,
        dec,
    )
}

#[derive(Clone, Copy)]
pub(super) struct Node {
    pub(super) uv: Uv,
    pub(super) mesh: usize,
}
impl HasPosition for Node {
    type Scalar = f64;
    fn position(&self) -> Point2<f64> {
        Point2::new(self.uv[0], self.uv[1])
    }
}
pub(super) type Cdt = ConstrainedDelaunayTriangulation<Node>;

pub(super) fn inside(uv: Uv, loops: &[Vec<Node>]) -> bool {
    let mut inside = false;
    for lp in loops {
        for i in 0..lp.len() {
            inside ^= crosses(uv, [lp[i].uv, lp[(i + 1) % lp.len()].uv]);
        }
    }
    inside
}

/// Trim chords by the rows of the chart they cross, so that [`inside`] reads
/// only those near a point's own height.
struct Crossings {
    low: f64,
    scale: f64,
    rows: Vec<Vec<[Uv; 2]>>,
}
impl Crossings {
    fn of(loops: &[Vec<Node>]) -> Self {
        let heights = || loops.iter().flatten().map(|node| node.uv[1]);
        let low = heights().fold(f64::INFINITY, f64::min);
        let high = heights().fold(f64::NEG_INFINITY, f64::max);
        let count = heights().count().clamp(1, 256);
        let mut crossings = Self {
            low,
            scale: count as f64 / (high - low),
            rows: vec![Vec::new(); count],
        };
        for ring in loops {
            for i in 0..ring.len() {
                let [a, b] = [ring[i].uv, ring[(i + 1) % ring.len()].uv];
                let rows = crossings.row(a[1].min(b[1]))..=crossings.row(a[1].max(b[1]));
                for row in rows {
                    crossings.rows[row].push([a, b]);
                }
            }
        }
        crossings
    }
    fn row(&self, height: f64) -> usize {
        // Rounds the same way for a point as for the chords beside it.
        (((height - self.low) * self.scale) as usize).min(self.rows.len() - 1)
    }
    /// What [`inside`] answers.
    fn inside(&self, uv: Uv) -> bool {
        self.rows[self.row(uv[1])]
            .iter()
            .filter(|chord| crosses(uv, **chord))
            .count()
            % 2
            == 1
    }
}

/// Whether a chord crosses the ray from a point along the first parameter.
fn crosses(uv: Uv, [a, b]: [Uv; 2]) -> bool {
    (a[1] > uv[1]) != (b[1] > uv[1])
        && uv[0] < a[0] + (uv[1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1])
}

pub(super) fn insert(
    cdt: &mut Cdt,
    node: Node,
) -> Result<spade::handles::FixedVertexHandle, Refusal> {
    match cdt.locate(node.position()) {
        PositionInTriangulation::OnVertex(handle) => {
            return if cdt.vertex(handle).data().mesh == node.mesh {
                Ok(handle)
            } else {
                Err(failure(
                    "distinct source trim vertices share a chart position",
                ))
            };
        }
        PositionInTriangulation::OnEdge(edge) if cdt.directed_edge(edge).is_constraint_edge() => {
            return Err(failure(
                "source trim vertex would split an existing constraint",
            ));
        }
        _ => {}
    }
    cdt.insert(node)
        .map_err(|e| failure(format!("source chart triangulation: {e}")))
}

fn seed(
    cdt: &mut Cdt,
    uv: Uv,
    position: P,
    mesh: &mut PreviewMesh<String, String>,
    options: &PreviewOptions,
) -> Result<(), Refusal> {
    // Ray parity alone does not distinguish trim boundaries from the interior.
    // Face-local samples must neither replace shared nodes nor split constraints.
    match cdt.locate(Point2::new(uv[0], uv[1])) {
        PositionInTriangulation::OnVertex(_) => return Ok(()),
        PositionInTriangulation::OnEdge(edge) if cdt.directed_edge(edge).is_constraint_edge() => {
            return Ok(());
        }
        _ => {}
    }
    let index = push(mesh, position, options)?;
    cdt.insert(Node { uv, mesh: index })
        .map(|_| ())
        .map_err(|e| failure(format!("source chart triangulation: {e}")))
}

pub(super) trait SurfaceSamples {
    /// Whether the chart is scaled so that its own proportions, not lengths
    /// in space, say which cells are too long.
    const EVEN: bool = false;
    /// How far a side may run along each axis. Round a full turn, two points
    /// joined both ways would be one side in space for two in the chart.
    fn reach(&self) -> Uv {
        [f64::INFINITY; 2]
    }
    fn position(&self, uv: Uv, dec: &mut Decider) -> Result<P, Refusal>;
    fn normal(&self, uv: Uv, dec: &mut Decider) -> Result<P, Refusal>;
}
impl SurfaceSamples for SourceChart {
    fn position(&self, uv: Uv, dec: &mut Decider) -> Result<P, Refusal> {
        SourceChart::position(self, uv, dec)
    }
    fn normal(&self, uv: Uv, dec: &mut Decider) -> Result<P, Refusal> {
        SourceChart::normal(self, uv, dec)
    }
}

// Donor rectangle stack and midpoint bisection, without mutable knot rescaling
// or legacy status/sentinel arrays. Flatness samples are preview heuristics.
pub(super) fn seed_rectangles<C: SurfaceSamples>(
    chart: &C,
    bounds: [Uv; 2],
    loops: &[Vec<Node>],
    cdt: &mut Cdt,
    mesh: &mut PreviewMesh<String, String>,
    (options, target): (&PreviewOptions, f64),
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let trims = Crossings::of(loops);
    // The last fields say that a cell lies in one that had to be halved for
    // bending, and which of its corners and middles the cells before it took.
    let mut stack = vec![(bounds, 0u32, false, [[None; 3]; 3])];
    let mut seeded = HashSet::new();
    while let Some(([lo, hi], depth, curved, mut known)) = stack.pop() {
        dec.check_deadline()?;
        let mid: Uv = std::array::from_fn(|i| (lo[i] + hi[i]) * 0.5);
        for (j, row) in known.iter_mut().enumerate() {
            for (i, place) in row.iter_mut().enumerate() {
                if place.is_none() {
                    let at = [lo, mid, hi];
                    *place = Some(chart.position([at[i][0], at[j][1]], dec)?);
                }
            }
        }
        let places = known.map(|row| row.map(|place| place.unwrap_or_default()));
        let corners = [places[0][0], places[0][2], places[2][2], places[2][0]];
        let actual = places[1][1];
        let [a, b, c, d] = corners;
        let mut error = if C::EVEN {
            // Either diagonal may cut the cell in two triangles.
            let across = |halves: [[P; 3]; 2]| {
                let [one, other] = halves.map(|half| off_triangle(actual, half));
                one.min(other)
            };
            across([[a, b, c], [a, c, d]]).max(across([[b, c, d], [b, d, a]]))
        } else {
            let linear = std::array::from_fn(|i| corners.iter().map(|p| p[i] * 0.25).sum());
            norm(sub(actual, linear))
        };
        // How far each pair of opposite sides bows, by the axis they run along.
        let mut bow = [0.0f64; 2];
        for (middle, ends, along) in [
            (places[0][1], [0, 1], 0),
            (places[1][2], [1, 2], 1),
            (places[2][1], [3, 2], 0),
            (places[1][0], [0, 3], 1),
        ] {
            let ends = ends.map(|end| corners[end]);
            let side = if C::EVEN {
                off_chord(middle, ends)
            } else {
                let linear = std::array::from_fn(|i| (ends[0][i] + ends[1][i]) * 0.5);
                norm(sub(middle, linear))
            };
            bow[along] = bow[along].max(side);
            error = error.max(side);
        }
        // One cell for a whole face still gets its middle: a corner drawn off a
        // flat face by the body's tolerance then tilts only the part beside it.
        let whole = error <= target && depth == 0;
        if (!C::EVEN || whole) && trims.inside(mid) {
            seed(cdt, mid, actual, mesh, options)?;
        }
        let bent = error > target;
        // Sides along each axis, in space. Parameter extents cannot compare
        // the axes: on a cylinder one is in radians, the other in millimetres.
        let length = |a: usize, b: usize| norm(sub(corners[a], corners[b]));
        let sides = [
            length(0, 1).max(length(3, 2)),
            length(0, 3).max(length(1, 2)),
        ];
        // A bent cell is halved along the axis it bends along, since halving
        // its length never straightens an arc; one that only twists, along its
        // longer side. A flat cell of a curved surface is halved while it is
        // far longer than wide, so the seeds do not all fall on one line and
        // leave the triangulation to fill a long face from its boundary.
        let bows =
            |axis: usize| bent && bow[axis] > bow[1 - axis] && (!C::EVEN || bow[axis] > target);
        let axis = if bows(0) {
            0
        } else if bows(1) {
            1
        } else if bent {
            usize::from(sides[1] > sides[0])
        } else if C::EVEN {
            let sides = [hi[0] - lo[0], hi[1] - lo[1]];
            if !curved || sides[0].max(sides[1]) <= 8.0 * sides[0].min(sides[1]) {
                // The corners of the cells left whole make rows and columns,
                // which join up in triangles as good as the cells are.
                let ends = [lo, hi];
                for (uv, point) in [(0, 0), (1, 0), (1, 1), (0, 1)]
                    .map(|(i, j)| [ends[i][0], ends[j][1]])
                    .into_iter()
                    .zip(corners)
                {
                    let within =
                        |axis: usize| bounds[0][axis] < uv[axis] && uv[axis] < bounds[1][axis];
                    let key = chart::key(uv);
                    if within(0) && within(1) && !seeded.contains(&key) && trims.inside(uv) {
                        seeded.insert(key);
                        seed(cdt, uv, point, mesh, options)?;
                    }
                }
                continue;
            }
            usize::from(sides[1] > sides[0])
        } else if curved && sides[0].max(sides[1]) > 8.0 * sides[0].min(sides[1]) {
            usize::from(sides[1] > sides[0])
        } else {
            continue;
        };
        if depth >= 24 || !(lo[0] < mid[0] && mid[0] < hi[0] && lo[1] < mid[1] && mid[1] < hi[1]) {
            return Err(failure("surface preview subdivision limit reached"));
        }
        let mut a = hi;
        let mut b = lo;
        a[axis] = mid[axis];
        b[axis] = mid[axis];
        // A half has two of this cell's rows of places at its ends.
        let half = |from: usize| {
            let mut half = [[None; 3]; 3];
            for across in 0..3 {
                for (end, along) in [(0, from), (2, from + 1)] {
                    if axis == 0 {
                        half[across][end] = known[across][along];
                    } else {
                        half[end][across] = known[along][across];
                    }
                }
            }
            half
        };
        stack.push(([b, hi], depth + 1, curved || bent, half(1)));
        stack.push(([lo, a], depth + 1, curved || bent, half(0)));
    }
    Ok(())
}

fn face_mesh(
    face: &Face,
    shared: &BTreeMap<&str, usize>,
    mesh: &mut PreviewMesh<String, String>,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let chart = SourceChart::new(&face.surface, dec)?;
    let mut loops = Vec::new();
    let projection_target = options.chord_tolerance.to_f64_nearest() * 0.01;
    for lp in &face.loops {
        let mut nodes = Vec::new();
        for index in 0..lp.edges.len() {
            let edge = &lp.edges[if lp.orientation {
                index
            } else {
                lp.edges.len() - 1 - index
            }];
            let indices = &mesh.edges[shared[edge.edge.as_str()]].vertices;
            let forward = edge.forward == lp.orientation;
            let first = if forward {
                indices[0]
            } else {
                indices[indices.len() - 1]
            };
            if let Some(previous) = nodes.last() {
                let previous: &Node = previous;
                if previous.mesh != first {
                    return Err(failure("source trim edges do not form a connected loop"));
                }
                nodes.pop();
            }
            for offset in 0..indices.len() {
                let index = indices[if forward {
                    offset
                } else {
                    indices.len() - 1 - offset
                }];
                let previous = nodes.last().map(|n: &Node| n.uv);
                let mut uv =
                    chart.project(mesh.positions[index], previous, projection_target, dec)?;
                if let Some(before) = previous {
                    uv = chart::align(uv, before, chart.periodic());
                }
                nodes.push(Node { uv, mesh: index });
            }
        }
        if nodes.len() < 4 || nodes.first().map(|n| n.mesh) != nodes.last().map(|n| n.mesh) {
            return Err(failure("source trim loop is not closed"));
        }
        let last = nodes.pop().unwrap();
        if norm([
            last.uv[0] - nodes[0].uv[0],
            last.uv[1] - nodes[0].uv[1],
            0.0,
        ]) > 1e-8
        {
            return Err(failure(
                "periodic source trim requires an explicit seam chart",
            ));
        }
        loops.push(nodes);
    }
    if loops.is_empty() {
        return Err(failure("source face has no finite trimming loop"));
    }
    let mut bounds = [loops[0][0].uv; 2];
    for node in loops.iter().flatten() {
        let [lo, hi] = &mut bounds;
        for ((lo, hi), p) in lo.iter_mut().zip(hi).zip(node.uv) {
            *lo = (*lo).min(p);
            *hi = (*hi).max(p);
        }
    }
    let mut cdt = Cdt::new();
    for lp in &loops {
        for i in 0..lp.len() {
            dec.check_deadline()?;
            let a = insert(&mut cdt, lp[i])?;
            let b = insert(&mut cdt, lp[(i + 1) % lp.len()])?;
            if a == b || !cdt.can_add_constraint(a, b) {
                return Err(failure("crossing or collapsed source trim constraints"));
            }
            cdt.add_constraint(a, b);
        }
    }
    let chord = options.chord_tolerance.to_f64_nearest();
    seed_rectangles(
        &chart,
        bounds,
        &loops,
        &mut cdt,
        mesh,
        (options, chord * 0.5),
        dec,
    )?;
    finish_face(
        FaceOutput {
            name: &face.name,
            same_sense: face.same_sense,
            skip_collapsed: false,
            off_carrier_nodes: false,
            by_crossing: false,
            target: chord,
        },
        &chart,
        cdt,
        &loops,
        mesh,
        options,
        dec,
    )
}

/// Whether a triangle's own normal is too poorly known to compare with the
/// carrier's.
///
/// Its corners are placed within the chord target. A triangle so low over its
/// longest side that moving a corner by that much tilts it past the angular
/// bound has no normal worth comparing, and inside that height nothing it
/// does can show. Such slivers line every curved trim and fill the taper
/// where two trims meet at a shallow angle, and no interior point cures them.
/// A bound of 45 degrees or more allows no triangle higher than the chord
/// target to count as one. `doubled_area` is the length of the cross product
/// of two sides.
fn sliver(doubled_area: f64, longest: f64, chord: f64, angle: Option<f64>) -> bool {
    let tilt = match angle {
        Some(angle) if angle > 0.0 && angle < std::f64::consts::FRAC_PI_4 => angle.tan(),
        _ => 1.0,
    };
    doubled_area * tilt <= chord * longest
}

/// Whether a triangle needs another point inside it.
///
/// A sample off the carrier by more than the chord target is a miss whatever
/// the triangle's size: short sides do not bound how far the carrier bulges
/// between them, so the triangle is refined until the miss is gone, or the
/// face is refused when the refinement limit comes first. A normal turned
/// past the angular bound asks for nothing finer than the chord target.
fn needs_point(off_carrier: bool, turned: bool, longest: f64, chord: f64) -> bool {
    off_carrier || (turned && longest > chord)
}

/// How far a point is from a segment.
pub(super) fn off_chord(point: P, [a, b]: [P; 2]) -> f64 {
    let along = sub(b, a);
    let length = dot(along, along);
    let t = if length > 0.0 {
        (dot(sub(point, a), along) / length).clamp(0.0, 1.0)
    } else {
        0.0
    };
    norm(sub(
        point,
        std::array::from_fn(|axis| a[axis] + t * along[axis]),
    ))
}

/// How far a point is from a triangle.
fn off_triangle(point: P, [a, b, c]: [P; 3]) -> f64 {
    let normal = cross(sub(b, a), sub(c, a));
    let within = [[a, b], [b, c], [c, a]]
        .into_iter()
        .all(|[a, b]| dot(cross(sub(b, a), sub(point, a)), normal) >= 0.0);
    if within && norm(normal) > 0.0 {
        (dot(sub(point, a), normal) / norm(normal)).abs()
    } else {
        off_chord(point, [a, b])
            .min(off_chord(point, [b, c]))
            .min(off_chord(point, [c, a]))
    }
}

/// What a face's drawn triangles cover, against the carrier under them.
#[derive(Clone, Copy, Default)]
struct Cover {
    /// The triangles' area, by the carrier's own points at their corners. A
    /// corner drawn off the carrier is off it by the body's own tolerance,
    /// which is no gap or overlap in what the triangles cover.
    sampled: f64,
    carrier: f64,
    /// The area a chord target's miss along every triangle can account for.
    allowed: f64,
}
impl Cover {
    /// One triangle by its drawn corners, the carrier's points at the same
    /// parameters and at the middles of its sides. The four triangles those
    /// points make follow the carrier twice as closely as the one drawn. A
    /// triangle that faces away from them is folded over its neighbours, unless
    /// it is no higher than the chord target and its corners' own distance
    /// from the carrier can make it.
    fn of(drawn: [P; 3], carried: [P; 3], middles: [P; 3], chord: f64) -> Result<Self, Refusal> {
        let doubled = |[a, b, c]: [P; 3]| cross(sub(b, a), sub(c, a));
        let normal = doubled(drawn);
        let longest = (0..3)
            .map(|i| norm(sub(drawn[(i + 1) % 3], drawn[i])))
            .fold(0.0, f64::max);
        let mut facing = [0.0; 3];
        let mut carrier = 0.0;
        for part in [
            [carried[0], middles[0], middles[2]],
            [middles[0], carried[1], middles[1]],
            [middles[2], middles[1], carried[2]],
            middles,
        ] {
            let part = doubled(part);
            facing = std::array::from_fn(|i| facing[i] + part[i]);
            carrier += norm(part) * 0.5;
        }
        let off = (0..3)
            .map(|i| norm(sub(drawn[i], carried[i])))
            .fold(0.0, f64::max);
        if dot(normal, facing) < 0.0 && norm(normal) > (chord + off) * longest {
            return Err(failure("a drawn triangle is folded over the face"));
        }
        Ok(Self {
            sampled: norm(doubled(carried)) * 0.5,
            carrier,
            allowed: chord * longest,
        })
    }

    fn add(&mut self, other: Self) {
        self.sampled += other.sampled;
        self.carrier += other.carrier;
        self.allowed += other.allowed;
    }

    fn check(&self) -> Result<(), Refusal> {
        if (self.sampled - self.carrier).abs() <= self.allowed {
            Ok(())
        } else {
            Err(failure(format!(
                "the triangles cover {} mm2 where the face has {} mm2",
                self.sampled, self.carrier
            )))
        }
    }
}

pub(super) struct FaceOutput<'a> {
    pub name: &'a str,
    pub same_sense: bool,
    pub skip_collapsed: bool,
    /// Whether the trims' crossings tell the inside, or its coordinates.
    pub by_crossing: bool,
    /// How far a triangle may miss the carrier, in millimetres.
    pub target: f64,
    /// The nodes may lie off the carrier, by the tolerance their vertex or
    /// edge was admitted with. The chord and angle targets are then measured
    /// on the triangle of the carrier's own points at the nodes' parameters:
    /// they ask how well the triangulation samples the carrier. A node's own
    /// offset is the body's recorded tolerance, which no refinement removes,
    /// and against the drawn corners a triangle at such a node would miss the
    /// carrier however small it became.
    pub off_carrier_nodes: bool,
}

/// What a triangle was found to be. It stays so for as long as it stands, and
/// most outlive many rounds of refinement.
#[derive(Clone, Copy)]
enum Found {
    /// Off the face, or with no area to draw.
    Nothing,
    /// Wants a point at a place.
    Coarse(Uv),
    Drawn([usize; 3], Cover),
}

/// How a face's triangles are judged against its chart.
struct Judge<'a, C> {
    output: &'a FaceOutput<'a>,
    chart: &'a C,
    chord: f64,
    angle: Option<f64>,
    /// The carrier's point at each node, by the node's place in the
    /// triangulation.
    carried: Vec<Option<P>>,
    /// The carrier's point halfway along each side, with the side's nodes: the
    /// triangles on both hands ask for it.
    middles: Vec<Option<([usize; 2], P)>>,
}

impl<C: SurfaceSamples> Judge<'_, C> {
    fn carried(
        &mut self,
        node: VertexHandle<'_, Node, (), CdtEdge<()>, ()>,
        dec: &mut Decider,
    ) -> Result<P, Refusal> {
        let at = node.index();
        if self.carried.len() <= at {
            self.carried.resize(at + 1, None);
        }
        Ok(match self.carried[at] {
            Some(point) => point,
            None => *self.carried[at].insert(self.chart.position(node.data().uv, dec)?),
        })
    }

    fn middle(
        &mut self,
        side: DirectedEdgeHandle<'_, Node, (), CdtEdge<()>, ()>,
        dec: &mut Decider,
    ) -> Result<P, Refusal> {
        let ends = [side.from(), side.to()];
        let [a, b] = ends.map(|end| end.index());
        let key = [a.min(b), a.max(b)];
        let at = side.as_undirected().index();
        if self.middles.len() <= at {
            self.middles.resize(at + 1, None);
        }
        if let Some((known, point)) = self.middles[at]
            && known == key
        {
            return Ok(point);
        }
        let [a, b] = ends.map(|end| end.data().uv);
        let uv = std::array::from_fn(|axis| a[axis] * 0.5 + b[axis] * 0.5);
        let point = self.chart.position(uv, dec)?;
        self.middles[at] = Some((key, point));
        Ok(point)
    }

    fn find(
        &mut self,
        triangle: FaceHandle<'_, InnerTag, Node, (), CdtEdge<()>, ()>,
        mesh: &PreviewMesh<String, String>,
        dec: &mut Decider,
    ) -> Result<Found, Refusal> {
        let off_carrier_nodes = self.output.off_carrier_nodes;
        let (chart, chord, angle) = (self.chart, self.chord, self.angle);
        let target = self.output.target;
        let handles = triangle.vertices();
        let nodes = handles.map(|v| *v.data());
        let center = std::array::from_fn(|i| nodes.iter().map(|n| n.uv[i] / 3.0).sum());
        let drawn = nodes.map(|n| mesh.positions[n.mesh]);
        let mut p = drawn;
        if off_carrier_nodes {
            for (point, handle) in p.iter_mut().zip(handles) {
                *point = self.carried(handle, dec)?;
            }
        }
        let normal = cross(sub(p[1], p[0]), sub(p[2], p[0]));
        // What is drawn must have an area, and so must what is measured.
        if !off_carrier_nodes
            && (norm(normal) == 0.0
                || norm(cross(sub(drawn[1], drawn[0]), sub(drawn[2], drawn[0]))) == 0.0)
        {
            if self.output.skip_collapsed {
                return Ok(Found::Nothing);
            }
            return Err(failure(
                "source preview triangle collapsed in spatial coordinates",
            ));
        }
        let longest = (0..3)
            .map(|i| norm(sub(p[(i + 1) % 3], p[i])))
            .fold(0.0, f64::max);
        let thin = sliver(norm(normal), longest, chord, angle);
        // A side on a trim is a chord of the trim's own polyline, placed
        // by the edge sampler within an eighth of the chord target and
        // shared with the face across the edge. The carrier at the middle
        // of that side's parameters is not on the trim, and where the
        // trim bends in the parameter plane it is not on the face either,
        // so it measures nothing the triangle shows.
        let sides = triangle.adjacent_edges();
        let mut off_carrier = false;
        let mut turned = false;
        let mut worst = (0.0, center);
        let mut wide = None;
        for (sample, weights) in [
            [0.5, 0.5, 0.0],
            [0.0, 0.5, 0.5],
            [0.5, 0.0, 0.5],
            [1.0 / 3.0; 3],
        ]
        .into_iter()
        .enumerate()
        {
            if sides
                .get(sample)
                .is_some_and(|side| side.is_constraint_edge())
            {
                continue;
            }
            let uv = std::array::from_fn(|i| (0..3).map(|j| weights[j] * nodes[j].uv[i]).sum());
            let linear = std::array::from_fn(|i| (0..3).map(|j| weights[j] * p[j][i]).sum());
            if sample < 3 {
                let [a, b] = [nodes[sample].uv, nodes[(sample + 1) % 3].uv];
                let reach = chart.reach();
                if (0..2).any(|i| (a[i] - b[i]).abs() > reach[i]) {
                    wide = Some(uv);
                }
            }
            let actual = match sides.get(sample) {
                Some(side) => self.middle(*side, dec)?,
                None => chart.position(uv, dec)?,
            };
            let mut miss = norm(sub(actual, linear));
            // Uneven parameters slide a sample along the triangle, which is
            // no distance from it. A slide short of the triangle's own
            // size leaves the sample near the part it stands for.
            if off_carrier_nodes && miss > target && miss <= longest * 0.25 {
                miss = off_triangle(actual, p);
                // One that slid across a side lies over the triangle there. A
                // slide as long as this one is high could lay the two over
                // each other, as beside a pole.
                if miss > target
                    && miss <= norm(normal) / longest * 0.25
                    && let Some(side) = sides.get(sample)
                    && let Some(beside) = side.rev().face().as_inner()
                {
                    let mut corners = [[0.0; 3]; 3];
                    for (corner, node) in corners.iter_mut().zip(beside.vertices()) {
                        *corner = self.carried(node, dec)?;
                    }
                    miss = miss.min(off_triangle(actual, corners));
                }
            }
            off_carrier |= miss > target;
            if miss > worst.0 {
                worst = (miss, uv);
            }
            if let Some(angle) = angle
                && !thin
            {
                let actual = chart.normal(uv, dec)?;
                let cosine = dot(normal, actual) / (norm(normal) * norm(actual));
                turned |= !cosine.is_finite() || cosine.clamp(-1.0, 1.0).acos() > angle;
            }
        }
        if let Some(next) = wide {
            return Ok(Found::Coarse(next));
        }
        if needs_point(off_carrier, turned, longest, chord) {
            // Where a face's own nodes line up along a curve, the centre of
            // a hairline triangle between them is on that line too, and no
            // number of centres shortens its long side. The sample that
            // missed most does.
            if off_carrier_nodes && off_carrier && longest < chord * 0.01 {
                return Err(failure(
                    "the surface breaks off between neighbouring points of the face",
                ));
            }
            return Ok(Found::Coarse(if off_carrier_nodes && off_carrier {
                worst.1
            } else {
                center
            }));
        }
        // Two nodes at one pole, or one seam point, draw nothing.
        if nodes[0].mesh == nodes[1].mesh
            || nodes[1].mesh == nodes[2].mesh
            || nodes[2].mesh == nodes[0].mesh
        {
            return Ok(Found::Nothing);
        }
        let mut cover = Cover::default();
        if off_carrier_nodes {
            let mut middles = [[0.0; 3]; 3];
            for (middle, side) in middles.iter_mut().zip(sides) {
                *middle = self.middle(side, dec)?;
            }
            cover = Cover::of(drawn, p, middles, chord)?;
        }
        let mut vertices = nodes.map(|n| n.mesh);
        if !self.output.same_sense {
            vertices.swap(1, 2);
        }
        let first = (0..3).min_by_key(|&i| vertices[i]).unwrap();
        vertices.rotate_left(first);
        Ok(Found::Drawn(vertices, cover))
    }
}

pub(super) fn finish_face(
    output: FaceOutput<'_>,
    chart: &impl SurfaceSamples,
    mut cdt: Cdt,
    loops: &[Vec<Node>],
    mesh: &mut PreviewMesh<String, String>,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let start = mesh.triangles.len();
    let mut judge = Judge {
        output: &output,
        chart,
        chord: options.chord_tolerance.to_f64_nearest(),
        angle: options
            .angular_deviation
            .as_ref()
            .map(Rational::to_f64_nearest),
        carried: Vec::new(),
        middles: Vec::new(),
    };
    // What was found of each triangle, by its place, with its nodes.
    let mut found: Vec<Option<([usize; 3], Found)>> = Vec::new();
    let rounds = if output.off_carrier_nodes { 256 } else { 32 };
    for _ in 0..rounds {
        let mut pending = BTreeMap::new();
        let mut triangles = Vec::new();
        let mut cover = Cover::default();
        // Crossing the trim constraints from outside tells the region apart.
        // A trim that runs straight in the chart carries rounding, so hairline
        // triangles lie between it and the chart's hull, and a test of their
        // centres against the trim's own coordinates picks a side at random.
        let labels = output
            .by_crossing
            .then(|| crate::float::trim::label_triangles(&cdt).ok())
            .flatten();
        dec.charge_traversal(cdt.num_inner_faces() as u64)?;
        found.resize(cdt.num_all_faces(), None);
        for triangle in cdt.inner_faces() {
            let at = triangle.index();
            let nodes = triangle.vertices().map(|v| v.index());
            let known = match found[at] {
                Some((known, found)) if known == nodes => found,
                _ => {
                    dec.check_deadline()?;
                    let within = match &labels {
                        Some(labels) => labels[at] == Some(true),
                        None => {
                            let nodes = triangle.vertices().map(|v| v.data().uv);
                            let center =
                                std::array::from_fn(|i| nodes.iter().map(|uv| uv[i] / 3.0).sum());
                            inside(center, loops)
                        }
                    };
                    let new = if within {
                        judge.find(triangle, mesh, dec)?
                    } else {
                        Found::Nothing
                    };
                    found[at] = Some((nodes, new));
                    new
                }
            };
            match known {
                Found::Nothing => {}
                Found::Coarse(uv) => {
                    pending.insert(chart::key(uv), uv);
                }
                Found::Drawn(vertices, share) => {
                    cover.add(share);
                    triangles.push(vertices);
                }
            }
        }
        if pending.is_empty() {
            if triangles.is_empty() {
                return Err(failure("source face has no previewable interior"));
            }
            cover.check()?;
            triangles.sort_unstable();
            mesh.triangles
                .extend(triangles.into_iter().map(|vertices| Triangle {
                    vertices,
                    face: output.name.into(),
                }));
            mesh.faces.push(PreviewFace {
                face: output.name.into(),
                triangles: start..mesh.triangles.len(),
            });
            return Ok(());
        }
        for uv in pending.into_values() {
            seed(&mut cdt, uv, chart.position(uv, dec)?, mesh, options)?;
        }
    }
    Err(failure("source triangle preview refinement limit reached"))
}

/// Reads exact STEP source data and previews every face with one shared sample
/// table per EDGE_CURVE. Output is explicitly unproved, including projection,
/// trimming, orientation and sampled flatness. Failure returns no partial mesh.
/// It never invokes solid certification or converts to a certified Mesh.
pub fn preview_step(
    bytes: &[u8],
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<StepPreview, Refusal> {
    super::validate(options)?;
    let target = options.chord_tolerance.to_f64_nearest();
    if !target.is_finite() || target <= 0.0 {
        return Err(failure("visual target is outside binary64 preview range"));
    }
    let source = read_step_with_decider(bytes, dec)
        .map_err(|e| failure(format!("STEP source refused: {e:?}")))?;
    let mut mesh = PreviewMesh::default();
    let mut shared = BTreeMap::new();
    let mut vertices = BTreeMap::new();
    let mut names = BTreeSet::new();
    for face in source.solids.iter().flat_map(|s| &s.faces) {
        if !names.insert(&face.name) {
            continue;
        }
        for edge in face.loops.iter().flat_map(|lp| &lp.edges) {
            if shared.contains_key(edge.edge.as_str()) {
                continue;
            }
            let mut ends = [0; 2];
            for (i, v) in [&edge.start, &edge.end].into_iter().enumerate() {
                ends[i] = if let Some(&index) = vertices.get(v.name.as_str()) {
                    index
                } else {
                    let index = push(&mut mesh, point(&v.point)?, options)?;
                    vertices.insert(v.name.as_str(), index);
                    index
                };
            }
            let curve = EdgeCurve::new(edge, dec)?;
            let range = if matches!(curve, EdgeCurve::Line(..)) {
                [0.0, 1.0]
            } else {
                let tolerance = options.chord_tolerance.to_f64_nearest() * 0.01;
                let a = curve.locate(mesh.positions[ends[0]], tolerance, dec)?;
                let mut b = curve.locate(mesh.positions[ends[1]], tolerance, dec)?;
                if curve.closed() {
                    if edge.curve_same_sense {
                        while b <= a {
                            b += 1.0;
                        }
                    } else {
                        while b >= a {
                            b -= 1.0;
                        }
                    }
                } else if edge.curve_same_sense != (b > a) {
                    return Err(failure(
                        "source spline edge sense contradicts its finite domain",
                    ));
                }
                [a, b]
            };
            let mut indices = vec![ends[0]];
            edge_segment(
                &curve,
                Segment {
                    range,
                    ends,
                    depth: 0,
                },
                &mut indices,
                &mut mesh,
                options,
                dec,
            )?;
            shared.insert(edge.edge.as_str(), mesh.edges.len());
            mesh.edges.push(PreviewEdge {
                edge: edge.edge.clone(),
                vertices: indices,
            });
        }
    }
    names.clear();
    for face in source.solids.iter().flat_map(|s| &s.faces) {
        if names.insert(&face.name) {
            face_mesh(face, &shared, &mut mesh, options, dec).map_err(|mut refusal| {
                refusal.detail = format!("face {}: {}", face.name, refusal.detail);
                refusal
            })?;
        }
    }
    dec.check_deadline()?;
    Ok(StepPreview {
        source_sha256: sha256_hex(bytes),
        source,
        mesh,
    })
}

#[cfg(test)]
mod refinement_tests {
    use super::{needs_point, sliver};

    #[test]
    fn a_sample_off_the_carrier_is_refined_however_short_the_sides() {
        // Sides of 5 um under a 10 um chord target, with the carrier 20 um off.
        assert!(needs_point(true, false, 0.005, 0.01));
        assert!(needs_point(true, true, 0.005, 0.01));
        // A turned normal alone asks for nothing finer than the chord target.
        assert!(!needs_point(false, true, 0.005, 0.01));
        assert!(needs_point(false, true, 0.02, 0.01));
        assert!(!needs_point(false, false, 5.0, 0.01));
    }

    #[test]
    fn only_a_triangle_the_chord_target_can_tilt_past_the_bound_is_a_sliver() {
        let chord = 0.01;
        // A triangle 1 mm long and `height` high has doubled area `height`.
        let fifteen = Some(15f64.to_radians());
        assert!(sliver(0.03, 1.0, chord, fifteen));
        assert!(!sliver(0.04, 1.0, chord, fifteen));
        // From 45 degrees on, and without a bound, only one no higher than
        // the chord target. A bound just past a right angle must not make
        // every triangle a sliver and so mute the normal test.
        for angle in [
            Some(std::f64::consts::FRAC_PI_4),
            Some(1.0),
            Some(1.6),
            Some(3.0),
            None,
        ] {
            assert!(sliver(0.01, 1.0, chord, angle), "{angle:?}");
            assert!(!sliver(0.011, 1.0, chord, angle), "{angle:?}");
            assert!(!sliver(1.0, 1.0, chord, angle), "{angle:?}");
        }
        // A bound that is no angle at all gives no sliver either.
        assert!(!sliver(0.5, 1.0, chord, Some(0.0)));
        assert!(!sliver(0.5, 1.0, chord, Some(f64::NAN)));
    }
}
