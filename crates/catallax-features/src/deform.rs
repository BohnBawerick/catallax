//! Bend and twist (roadmap 3.4): a body sent through a space warp.
//!
//! The warps are Barr's global deformations (A. H. Barr, "Global and local
//! deformations of solid primitives", SIGGRAPH 1984), in the frames SMLib
//! gives them: `SmTwistVolume` turns each plane across the axis about it in
//! proportion to its distance along the axis, and `SmBendVolume` maps the
//! planes parallel to a neutral plane onto cylinders about the bend axis, so
//! that the neutral plane keeps its lengths. RECIPE.md section 4.20 defines
//! both as recipe operations.
//!
//! SMLib keeps a warped surface procedural (`SmSrfInVolume`: the source
//! surface composed with the volume map, evaluated through the chain rule)
//! and converts it to a B-spline only where an exact one exists. Catallax has
//! no procedural carrier, so it follows OpenCASCADE's conversion of a
//! procedural surface instead (`GeomConvert_ApproxSurface`): every face's
//! warped surface and every edge's warped curve is fitted in binary64 as a
//! cubic B-spline over the source's own parameters. A face therefore keeps
//! its source u/v chart, and every trim of the source stays a valid face
//! copy of the warped edge at the same edge parameter. The topology, keys and
//! face origins carry over unchanged.
//!
//! Every fit is proved. [`fit`] encloses the distance between each fitted
//! spline and the exact warp of its source over the whole range, with
//! interval power series ([`jet`]) on the recipe's own map ([`space`]) and
//! on the source geometry ([`source`]); docs/evidence/p21-bend-twist.md has
//! the argument. The order of work, the cell-by-cell certificate with
//! subdivision and the rule that a tolerance grows only to a proved bound
//! are adapted from solidcore's `deform_brep` (docs/THIRD-PARTY.md). Every
//! edge use of the result states a proved gap bound made of those refit
//! bounds and the source use's own proved gap ([`warp`]).

use crate::numerical_embedding::nurbs;
use catallax_numbers::{Ball, Decider, NumericalCheck, Rational, Real, Refusal};
use catallax_recipe::{Axis, Number, Operation};
use catallax_shapes::{
    BSplineCurve, BSplineSurface, Curve, Point3, RationalAtlas, SplineSupport, Surface,
};
use catallax_topology::Sense;
use catallax_topology::numerical::{
    CopyRule, CopySource, CopyTag, NumericalBody, NumericalDefinition, NumericalEdge,
    NumericalFace, NumericalNativeTrim, NumericalTrim, NumericalVertex, tolerance,
};
use source::{CurveSource, SplineCurve, SurfaceSource};
use std::collections::{BTreeMap, BTreeSet};

mod fit;
mod held;
mod jet;
mod source;
mod space;

pub(crate) use held::warped;
pub(crate) use space::WarpBounds;

const BITS: u32 = 128;
type V = [f64; 3];

fn refusal(code: &'static str, detail: impl Into<String>) -> Refusal {
    Refusal::new(code, detail)
}

fn bad(detail: impl Into<String>) -> Refusal {
    refusal("deform.definition", detail)
}

fn add(a: V, b: V) -> V {
    std::array::from_fn(|i| a[i] + b[i])
}
fn sub(a: V, b: V) -> V {
    std::array::from_fn(|i| a[i] - b[i])
}
fn scale(a: V, s: f64) -> V {
    a.map(|x| x * s)
}
fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn distance(a: V, b: V) -> f64 {
    let d = sub(a, b);
    dot(d, d).sqrt()
}

fn number(n: &Number) -> f64 {
    n.value().to_f64_nearest()
}

fn unit(v: V, what: &str) -> Result<V, Refusal> {
    let length = dot(v, v).sqrt();
    if !length.is_finite() || length == 0.0 {
        return Err(bad(format!("the {what} is zero or not finite")));
    }
    Ok(scale(v, 1.0 / length))
}

/// The unit direction of an exact vector. Dividing by its largest component
/// first puts every component in [-1, 1], one of them exactly 1 or -1, so no
/// component overflows or underflows in binary64 and the direction survives
/// rounding to within a unit in the last place.
fn exact_direction(v: &[Rational; 3], what: &str) -> Result<V, Refusal> {
    let largest =
        v.iter().map(Rational::abs).fold(
            Rational::zero(),
            |largest, x| {
                if x > largest { x } else { largest }
            },
        );
    let inverse = largest
        .recip()
        .ok_or_else(|| bad(format!("the {what} is zero")))?;
    unit(v.each_ref().map(|x| (x * &inverse).to_f64_nearest()), what)
}

fn exact(value: f64) -> Result<Rational, Refusal> {
    Rational::from_f64_exact(value)
        .ok_or_else(|| refusal("deform.fit", "a warped value is not finite"))
}

fn point(p: V) -> Result<Point3, Refusal> {
    Ok(Point3::new(
        exact(p[0])?.into(),
        exact(p[1])?.into(),
        exact(p[2])?.into(),
    ))
}

fn f64_of(value: &Real, dec: &Decider) -> Result<f64, Refusal> {
    Ok(dec.enclose_at(value, BITS)?.mid().to_f64_nearest())
}

/// The largest binary64 value not above `value`.
pub(crate) fn below(value: &Rational) -> f64 {
    let x = value.to_f64_nearest();
    if Rational::from_f64_exact(x).is_some_and(|q| &q > value) {
        x.next_down()
    } else {
        x
    }
}

/// The smallest binary64 value not below `value`.
fn above(value: &Rational) -> f64 {
    let x = value.to_f64_nearest();
    if Rational::from_f64_exact(x).is_some_and(|q| &q < value) {
        x.next_up()
    } else {
        x
    }
}

/// A space warp in binary64. Both keep orientation: the twist's Jacobian
/// determinant is one, the bend's is `u / radius`, positive on its domain.
#[derive(Clone, Debug)]
pub(crate) enum Warp {
    /// `SmTwistVolume`: a point at signed distance `w` along the axis from
    /// `origin` turns by `rate * w` radians about the axis.
    Twist { origin: V, axis: V, rate: f64 },
    /// `SmBendVolume`: with `u`, `v`, `w` a point's coordinates along `mid`,
    /// `binormal` and `axis` from `origin`, the point goes to the circle of
    /// radius `u` about the axis at angle `v / radius` from `mid`.
    Bend {
        origin: V,
        axis: V,
        mid: V,
        binormal: V,
        radius: f64,
    },
}

impl Warp {
    /// The warp a bend or twist step asks for, or `None` for any other step.
    pub(crate) fn of(op: &Operation) -> Result<Option<Self>, Refusal> {
        Ok(Some(match op {
            Operation::Twist {
                axis: Axis { point, direction },
                angle,
                length,
                ..
            } => {
                if length.value().sign() != catallax_numbers::Sign::Positive {
                    return Err(bad("a twist needs a positive length"));
                }
                let rate = number(angle).to_radians() / number(length);
                if !rate.is_finite() {
                    return Err(bad("the twist rate is not finite"));
                }
                Self::Twist {
                    origin: point.0.each_ref().map(number),
                    axis: exact_direction(
                        &direction.0.each_ref().map(|n| n.value().clone()),
                        "twist axis",
                    )?,
                    rate,
                }
            }
            Operation::Bend {
                axis: Axis { point, direction },
                toward,
                radius,
                ..
            } => {
                if radius.value().sign() != catallax_numbers::Sign::Positive {
                    return Err(bad("a bend needs a positive radius"));
                }
                // Decide "along the axis" on the exact inputs: in binary64 the
                // cross-axis part of a parallel `toward` is a rounding residue,
                // which `unit` would scale up into an arbitrary direction.
                let (a, t) = (&direction.0, &toward.0);
                let parallel = (0..3).all(|i| {
                    let (j, k) = ((i + 1) % 3, (i + 2) % 3);
                    let m = |x: &Number, y: &Number| x.value() * y.value();
                    (&m(&a[j], &t[k]) - &m(&a[k], &t[j])).is_zero()
                });
                if parallel {
                    return Err(bad(
                        "the bend direction runs along the axis (or is zero); it must point across it",
                    ));
                }
                // SMLib orients the bend by its axis and a mid direction
                // orthogonal to it; `toward` gives that direction up to its
                // component along the axis. That part is taken on the exact
                // inputs as well: |a|^2 t - (a.t) a is it times |a|^2. Rounding
                // the inputs first can leave only a residue pointing anywhere,
                // as for a = (3, 5, 7) and t = (3, 5, 7.0000000000000001),
                // whose part across is along (-21, -35, 34).
                let exact = |v: &[Number; 3]| v.each_ref().map(|n| n.value().clone());
                let (a, t) = (exact(a), exact(t));
                let inner = |x: &[Rational; 3], y: &[Rational; 3]| {
                    &(&(&x[0] * &y[0]) + &(&x[1] * &y[1])) + &(&x[2] * &y[2])
                };
                let (aa, at) = (inner(&a, &a), inner(&a, &t));
                let across: [Rational; 3] =
                    std::array::from_fn(|i| &(&t[i] * &aa) - &(&a[i] * &at));
                let axis = exact_direction(&a, "bend axis")?;
                let mid = exact_direction(&across, "bend direction across the axis")?;
                // One Gram-Schmidt step removes the rounding left between the two.
                let mid = unit(
                    sub(mid, scale(axis, dot(mid, axis))),
                    "bend direction across the axis",
                )?;
                Self::Bend {
                    origin: point.0.each_ref().map(number),
                    axis,
                    mid,
                    binormal: cross(axis, mid),
                    radius: number(radius),
                }
            }
            _ => return Ok(None),
        }))
    }

    /// The warped position of `p`.
    pub(crate) fn map(&self, p: V) -> V {
        match *self {
            Self::Twist { origin, axis, rate } => {
                let d = sub(p, origin);
                let w = dot(d, axis);
                let across = sub(d, scale(axis, w));
                let (sin, cos) = libm::sincos(rate * w);
                // Rodrigues' rotation of a vector orthogonal to the axis.
                add(
                    add(origin, scale(axis, w)),
                    add(scale(across, cos), scale(cross(axis, across), sin)),
                )
            }
            Self::Bend {
                origin,
                axis,
                mid,
                binormal,
                radius,
            } => {
                let d = sub(p, origin);
                let [u, v, w] = [dot(d, mid), dot(d, binormal), dot(d, axis)];
                let (sin, cos) = libm::sincos(v / radius);
                add(
                    origin,
                    add(
                        add(scale(mid, u * cos), scale(binormal, u * sin)),
                        scale(axis, w),
                    ),
                )
            }
        }
    }

    /// SMLib's bend domain: the half-space `u > 0` on the neutral plane's
    /// side of the axis, and less than one turn along the binormal, beyond
    /// which the map folds the body onto itself (`SmBendVolume.h`, notes 1
    /// and 2). A twist is one-to-one everywhere. On a polyhedral body both
    /// coordinates are linear, so the vertices hold their extremes. A curved
    /// body is read face by face as well ([`fit::bend_extent`]).
    fn check_domain(&self, vertices: &[V]) -> Result<(), Refusal> {
        let Self::Bend {
            origin,
            mid,
            binormal,
            radius,
            ..
        } = *self
        else {
            return Ok(());
        };
        let mut v_range = [f64::INFINITY, f64::NEG_INFINITY];
        for p in vertices {
            let d = sub(*p, origin);
            let u = dot(d, mid);
            if u.is_nan() || u <= 0.0 {
                return Err(refusal(
                    "deform.bend-axis",
                    format!("the body reaches the bend axis or crosses it (distance {u:e} mm)"),
                ));
            }
            let v = dot(d, binormal);
            v_range = [v_range[0].min(v), v_range[1].max(v)];
        }
        let turn = (v_range[1] - v_range[0]) / radius;
        if !turn.is_finite() || turn >= std::f64::consts::TAU {
            return Err(refusal(
                "deform.bend-overlap",
                format!("the bent body would wrap {turn:.6} radians, a full turn or more"),
            ));
        }
        Ok(())
    }
}

fn exact_knots(knots: &[f64]) -> Result<Vec<Rational>, Refusal> {
    knots.iter().map(|k| exact(*k)).collect()
}

fn curve(knots: &[Rational], controls: &[V], dec: &mut Decider) -> Result<BSplineCurve, Refusal> {
    BSplineCurve::new(
        knots.len() - controls.len() - 1,
        knots.to_vec(),
        controls
            .iter()
            .map(|p| point(*p))
            .collect::<Result<_, _>>()?,
        vec![Real::one(); controls.len()],
        dec,
    )
}

fn surface(fit: &fit::SurfaceFit, dec: &mut Decider) -> Result<Surface, Refusal> {
    let count = [fit.controls.len(), fit.controls[0].len()];
    let degrees = std::array::from_fn(|axis| fit.knots[axis].len() - count[axis] - 1);
    let carrier = BSplineSurface::new(
        degrees,
        fit.knots.clone(),
        count,
        fit.controls
            .iter()
            .flatten()
            .map(|p| point(*p))
            .collect::<Result<_, _>>()?,
        vec![Real::one(); count[0] * count[1]],
        dec,
    )?;
    // The fitted rolling-ball strips are admitted the same way: exact span
    // coefficients, a proved regular chart cover, and one logical face.
    let [atlas] = <[_; 1]>::try_from(RationalAtlas::partition_with_polynomial_bounds(
        carrier,
        [false, false],
        dec,
    )?)
    .map_err(|_| {
        refusal(
            "deform.fit",
            "a warped face does not form one regular logical face",
        )
    })?;
    Ok(Surface::BSpline(SplineSupport::RationalAtlas(atlas)))
}

/// The edge's parameter range in ascending order.
fn ascending(edge: &NumericalEdge) -> [&Rational; 2] {
    let [t0, t1] = &edge.parameters;
    if t0 < t1 { [t0, t1] } else { [t1, t0] }
}

/// The u/v line of a source trim at the edge's own parameter: the face copy
/// the source admission measured, written as a native curve because an
/// atlas face needs one on every use.
fn uv_line(
    edge: &NumericalEdge,
    trim: &NumericalTrim,
    dec: &mut Decider,
) -> Result<BSplineCurve, Refusal> {
    let [first, second] = &trim.uv;
    let (at_start, at_end) = match trim.sense {
        Sense::Same => (first, second),
        Sense::Reversed => (second, first),
    };
    let [t0, t1] = &edge.parameters;
    let (lo, hi, a, b) = if t0 < t1 {
        (t0, t1, at_start, at_end)
    } else {
        (t1, t0, at_end, at_start)
    };
    let row =
        |uv: &[Rational; 2]| Point3::new(uv[0].clone().into(), uv[1].clone().into(), Real::zero());
    BSplineCurve::new(
        1,
        vec![lo.clone(), lo.clone(), hi.clone(), hi.clone()],
        vec![row(a), row(b)],
        vec![Real::one(), Real::one()],
        dec,
    )
}

/// The plane coordinates of a circular edge over its own parameter, the
/// angle, as a quintic through equally spaced angles. The spans double from
/// eight until the eighths of every span are within `goal` millimetres; a
/// plane's chart keeps lengths, so its parameters are millimetres. This is
/// the face copy of the use, not a proved fit: its gap is what admission
/// and the edge prover then bound.
fn circle_in_plane(
    edge: &NumericalEdge,
    circle: &CurveSource,
    plane: &SurfaceSource,
    goal: f64,
    dec: &mut Decider,
) -> Result<BSplineCurve, Refusal> {
    let [lo, hi] = ascending(edge);
    let range = [below(lo), above(hi)];
    let at = |t: f64| -> [f64; 2] {
        plane
            .plane_coordinates(circle.point(t))
            .expect("a planar source")
    };
    let mut spans = 2 * fit::FIRST_SPANS;
    loop {
        let parameters = fit::nodes(range, spans);
        dec.charge_work(parameters.len() as u64)?;
        let values: Vec<[f64; 2]> = parameters.iter().map(|t| at(*t)).collect();
        let (knots, controls) = nurbs::interpolate_quintic(&parameters, &values, dec)?;
        let checks = fit::nodes(range, spans * 8);
        dec.charge_work(checks.len() as u64)?;
        let mut error = 0.0_f64;
        for t in checks {
            let [u, v] = nurbs::evaluate(&knots, &controls, t);
            let [eu, ev] = at(t);
            error = error.max(libm::hypot(u - eu, v - ev));
        }
        if !error.is_finite() {
            return Err(refusal("deform.fit", "a circular trim is not finite"));
        }
        if error <= goal {
            return BSplineCurve::new(
                5,
                exact_knots(&knots)?,
                controls
                    .iter()
                    .map(|uv| {
                        Ok(Point3::new(
                            exact(uv[0])?.into(),
                            exact(uv[1])?.into(),
                            Real::zero(),
                        ))
                    })
                    .collect::<Result<_, Refusal>>()?,
                vec![Real::one(); controls.len()],
                dec,
            );
        }
        spans *= 2;
        if spans > fit::MAX_SPANS {
            return Err(refusal(
                "deform.fit",
                format!(
                    "a circular trim needs more than {} spans to come within {goal:e} mm in its plane",
                    fit::MAX_SPANS
                ),
            ));
        }
    }
}

/// The plane coordinates of a spline edge: the same knots and weights, with
/// every control point's plane coordinates. The plane's chart is affine, so
/// this is the spline's own image up to the rounding of the coordinates.
fn spline_in_plane(
    spline: &BSplineCurve,
    plane: &SurfaceSource,
    dec: &mut Decider,
) -> Result<BSplineCurve, Refusal> {
    dec.charge_work(spline.control_count() as u64)?;
    let controls = spline
        .controls()
        .map(|p| {
            let p = [f64_of(&p.x, dec)?, f64_of(&p.y, dec)?, f64_of(&p.z, dec)?];
            let [u, v] = plane.plane_coordinates(p).expect("a planar source");
            Ok(Point3::new(
                exact(u)?.into(),
                exact(v)?.into(),
                Real::zero(),
            ))
        })
        .collect::<Result<_, Refusal>>()?;
    BSplineCurve::new(
        spline.degree(),
        spline.knots().to_vec(),
        controls,
        spline.weights().cloned().collect(),
        dec,
    )
}

/// Bounds of an exact value: itself, or the ends of its enclosure.
fn value_bounds(value: &Real, dec: &Decider) -> Result<[Rational; 2], Refusal> {
    if let Some(value) = value.rational_ref() {
        return Ok([value.clone(), value.clone()]);
    }
    let ball = dec.enclose_at(value, BITS)?;
    Ok([ball.lo(), ball.hi()])
}

/// The box round a face's trim ends and the control points of its u/v
/// curves. A spline lies in the hull of its control points, so every face
/// copy stays in the box.
fn parameter_box(
    face: &NumericalFace,
    copies: &[Vec<UseCopy>],
    dec: &mut Decider,
) -> Result<[[Rational; 2]; 2], Refusal> {
    let mut bounds: Option<[[Rational; 2]; 2]> = None;
    let mut include = |uv: [[Rational; 2]; 2]| {
        bounds = Some(match bounds.take() {
            None => uv,
            Some(old) => std::array::from_fn(|axis| {
                [
                    old[axis][0].clone().min(uv[axis][0].clone()),
                    old[axis][1].clone().max(uv[axis][1].clone()),
                ]
            }),
        });
    };
    for uv in face.loops.iter().flatten().flat_map(|trim| &trim.uv) {
        include([
            [uv[0].clone(), uv[0].clone()],
            [uv[1].clone(), uv[1].clone()],
        ]);
    }
    for copy in copies.iter().flatten() {
        dec.charge_work(copy.curve.control_count() as u64)?;
        for p in copy.curve.controls() {
            include([value_bounds(&p.x, dec)?, value_bounds(&p.y, dec)?]);
        }
    }
    let bounds = bounds.ok_or_else(|| bad(format!("face {} has no boundary", face.key)))?;
    if bounds.iter().any(|[lo, hi]| lo >= hi) {
        return Err(bad(format!("face {} has a degenerate boundary", face.key)));
    }
    Ok(bounds)
}

/// What the refit of one bend or twist proved (RECIPE.md section 4.20).
///
/// Each number is an upper bound, in millimetres, on the distance between a
/// refitted spline and the exact warp of the source geometry at the same
/// parameters, over the whole fitted range: a face's parameter box or an
/// edge's parameter range. The source geometry is what the warp was given:
/// the exact body's surfaces and curves, or a numerical body's.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct DeformBounds {
    /// By stable face key.
    pub faces: BTreeMap<String, Rational>,
    /// By stable edge key.
    pub edges: BTreeMap<String, Rational>,
}

/// What a warp knows of the gaps of its source's edge uses.
pub(crate) struct SourceGaps<'a> {
    /// The proved gap of a source use, by the indices of its face, its loop
    /// and its place in the loop, where the source body states one. Without this the
    /// source is a body whose gaps are measured, and those of the result are too.
    pub stated: Option<&'a dyn Fn(usize, usize, usize) -> Option<Rational>>,
    /// The largest tolerance an edge of the result may store, in
    /// millimetres.
    pub cap_mm: f64,
    /// Whether the source is an exact body's embedding, whose own fits are
    /// within the fit target.
    pub exact: bool,
}

/// The proved gaps the records of a numerical body state, by face, loop and
/// use: a whole-range proof or the bound of a derived copy. A measured use
/// has none.
pub(crate) fn stated_gaps(body: &NumericalBody) -> Vec<Vec<Vec<Option<Rational>>>> {
    let records: Vec<Option<Rational>> = body
        .evidence()
        .checks()
        .iter()
        .filter_map(|check| match check {
            NumericalCheck::ProvedRange { upper_mm, .. } => Some(Some(upper_mm.clone())),
            NumericalCheck::Samples { name, samples, .. } => match name.as_str() {
                "trim.edge-surface-derived-bound"
                | "trim.numerical-pair-edge-surface-derived-bound" => Some(
                    samples
                        .iter()
                        .map(|sample| sample.distance_upper_mm.clone())
                        .max(),
                ),
                "trim.edge-surface-distance" | "trim.numerical-pair-edge-surface-distance" => {
                    Some(None)
                }
                name if name == tolerance::RECORDED_USE => Some(None),
                _ => None,
            },
            NumericalCheck::Passed { .. } => None,
        })
        .collect();
    let faces = &body.definition().faces;
    let uses: usize = faces
        .iter()
        .flat_map(|face| &face.loops)
        .map(Vec::len)
        .sum();
    // One record per use, in the order of the definition; anything else is
    // read as no statement at all.
    let mut records = if records.len() == uses {
        records.into_iter()
    } else {
        vec![None; uses].into_iter()
    };
    faces
        .iter()
        .map(|face| {
            face.loops
                .iter()
                .map(|row| row.iter().map(|_| records.next().flatten()).collect())
                .collect()
        })
        .collect()
}

/// A body that is known within a tolerance, in the tables that [`warp`] reads.
struct Held {
    definition: NumericalDefinition,
    trims: Vec<NumericalNativeTrim>,
}

/// The corners and edges of a body whose faces are still to come.
fn tables(vertices: Vec<NumericalVertex>, edges: Vec<NumericalEdge>) -> NumericalDefinition {
    NumericalDefinition {
        name: String::new(),
        vertices,
        edges,
        faces: Vec::new(),
    }
}

/// A warped definition with what its refit proved.
pub(crate) struct Warped {
    pub definition: NumericalDefinition,
    pub native_trims: Vec<NumericalNativeTrim>,
    pub sampled: BTreeSet<String>,
    pub bounds: DeformBounds,
}

/// The face copy of one edge use, and whether it is the source's own.
struct UseCopy {
    curve: BSplineCurve,
    kept: bool,
}

/// Warps an embedded body: every face and edge is refitted through the warp
/// over the source's own parameters, and every fit is proved within half of
/// `target_mm`. `bounds` is the enclosure of the same step's map as `warp`.
///
/// Every edge use of the result is a derived copy
/// ([`CopyRule::WarpRefit`]). Its bound is the edge's refit bound, plus the
/// face's, plus the gap of the source use times the warp's stretch along the
/// edge. The gap of a source use is the one the source body states, or one
/// the kernel's whole-range edge prover finds here. Where the source's gaps are
/// only measured, each use is [`CopyTag::Independent`] and the caller measures it.
pub(crate) fn warp(
    source: &NumericalDefinition,
    native_trims: &[NumericalNativeTrim],
    warp: &Warp,
    bounds: &WarpBounds,
    target_mm: f64,
    gaps: &SourceGaps<'_>,
    dec: &mut Decider,
) -> Result<Warped, Refusal> {
    // A quarter of the target for each fit's samples, as the numerical
    // embedding's fits meet a quarter of the tolerance, and half of it for
    // each proof: an edge use's gap combines the edge's fit and its face's.
    let goal = target_mm / 4.0;
    let positions: Vec<V> = source
        .vertices
        .iter()
        .map(|v| v.position.each_ref().map(Rational::to_f64_nearest))
        .collect();
    warp.check_domain(&positions)?;
    let vertices = source
        .vertices
        .iter()
        .zip(&positions)
        .map(|(v, p)| {
            let q = warp.map(*p);
            Ok(NumericalVertex {
                key: v.key.clone(),
                position: [exact(q[0])?, exact(q[1])?, exact(q[2])?],
            })
        })
        .collect::<Result<Vec<_>, Refusal>>()?;
    let mut curves = Vec::with_capacity(source.edges.len());
    for edge in &source.edges {
        dec.charge_work(1)?;
        curves.push(CurveSource::new(&edge.curve, dec)?.ok_or_else(|| {
            refusal(
                "deform.unsupported-edge",
                format!(
                    "edge {} is neither a line, a circle, an ellipse nor a spline",
                    edge.key
                ),
            )
        })?);
    }
    let retained: BTreeMap<(&str, usize, usize), &BSplineCurve> = native_trims
        .iter()
        .map(|trim| {
            (
                (trim.face.as_str(), trim.boundary, trim.use_index),
                &trim.curve,
            )
        })
        .collect();
    // Each face's source, the face copy of each of its uses, and its box.
    let mut surfaces = Vec::with_capacity(source.faces.len());
    for face in &source.faces {
        dec.charge_work(1)?;
        let carrier = SurfaceSource::new(&face.surface, dec)?;
        let mut copies = Vec::with_capacity(face.loops.len());
        for (boundary, row) in face.loops.iter().enumerate() {
            let mut uses = Vec::with_capacity(row.len());
            for (use_index, trim) in row.iter().enumerate() {
                let edge = &source.edges[trim.edge];
                uses.push(
                    if let Some(kept) = retained.get(&(face.key.as_str(), boundary, use_index)) {
                        UseCopy {
                            curve: (*kept).clone(),
                            kept: true,
                        }
                    } else if carrier.is_plane() && !curves[trim.edge].is_line() {
                        // The source's copy is the curve's projection onto
                        // the plane; the result needs it written out.
                        UseCopy {
                            curve: match &edge.curve {
                                Curve::BSpline(spline) => spline_in_plane(spline, &carrier, dec)?,
                                _ => circle_in_plane(
                                    edge,
                                    &curves[trim.edge],
                                    &carrier,
                                    goal / 8.0,
                                    dec,
                                )?,
                            },
                            kept: false,
                        }
                    } else {
                        UseCopy {
                            curve: uv_line(edge, trim, dec)?,
                            kept: true,
                        }
                    },
                );
            }
            copies.push(uses);
        }
        let hull = parameter_box(face, &copies, dec)?;
        // A binary64 box round the hull, as the first build's; a spline
        // source ends at its own domain.
        let domain = carrier.domain();
        let region: [[Rational; 2]; 2] = std::array::from_fn(|axis| {
            let [lo, hi] = &hull[axis];
            let lo = Rational::from_f64_exact(below(lo)).unwrap_or_else(|| lo.clone());
            let hi = Rational::from_f64_exact(above(hi)).unwrap_or_else(|| hi.clone());
            match &domain {
                Some(domain) => [
                    lo.max(domain[axis][0].clone()),
                    hi.min(domain[axis][1].clone()),
                ],
                None => [lo, hi],
            }
        });
        if region.iter().any(|[lo, hi]| lo >= hi) {
            return Err(bad(format!(
                "face {} has no parameter box inside its surface",
                face.key
            )));
        }
        surfaces.push((carrier, copies, region));
    }
    // The bend's domain on a curved body: the vertices above do not bound
    // its faces.
    let polyhedral = surfaces.iter().all(|(carrier, ..)| carrier.is_plane())
        && curves.iter().all(CurveSource::is_line);
    if let (false, Some(radius)) = (polyhedral, bounds.bend_radius()) {
        let mut along: Option<jet::I> = None;
        for (face, (carrier, _, region)) in source.faces.iter().zip(&surfaces) {
            match fit::bend_extent(carrier, region, bounds, dec)? {
                Ok([_, v]) => along = Some(along.map_or(v, |old| old.hull(&v))),
                Err(u) => {
                    return Err(refusal(
                        "deform.bend-axis",
                        format!(
                            "the parameter box of face {} reaches the bend axis or crosses it (distance {:e} mm)",
                            face.key,
                            u.lo()
                        ),
                    ));
                }
            }
        }
        let turn = along.map_or(0.0, |v| (jet::point(v.width()) / radius).hi());
        if !turn.is_finite() || turn >= std::f64::consts::TAU {
            return Err(refusal(
                "deform.bend-overlap",
                format!("the bent body would wrap {turn:.6} radians, a full turn or more"),
            ));
        }
    }
    let mut proved = DeformBounds::default();
    let mut edges = Vec::with_capacity(source.edges.len());
    // The refit bound of each edge and the warp's stretch along it.
    let mut edge_bounds = Vec::with_capacity(source.edges.len());
    for (edge, carrier) in source.edges.iter().zip(&curves) {
        dec.charge_work(1)?;
        let [lo, hi] = ascending(edge);
        // A line or a circle is read a rounding past its ends, as in the
        // first build; a spline ends at its own knots.
        let range = match carrier {
            CurveSource::Spline { .. } => [lo.clone(), hi.clone()],
            _ => [exact(below(lo))?, exact(above(hi))?],
        };
        let stretch = fit::curve_stretch(carrier, &range, bounds, gaps.cap_mm, dec)?;
        let fitted = fit::fit_curve(carrier, range, warp, bounds, goal, dec)?;
        proved.edges.insert(edge.key.clone(), exact(fitted.bound)?);
        edge_bounds.push((fitted.bound, stretch));
        edges.push(NumericalEdge {
            key: edge.key.clone(),
            curve: Curve::BSpline(curve(&fitted.knots, &fitted.controls, dec)?),
            vertices: edge.vertices,
            parameters: edge.parameters.clone(),
        });
    }
    let mut fits = Vec::with_capacity(source.faces.len());
    for (face, (carrier, _, region)) in source.faces.iter().zip(&surfaces) {
        dec.charge_work(1)?;
        let fitted = fit::fit_surface(carrier, region.clone(), warp, bounds, goal, dec)?;
        proved.faces.insert(face.key.clone(), exact(fitted.bound)?);
        fits.push(fitted);
    }
    // The gaps of the source's uses. A use whose copy is the source's own
    // takes the gap the source states; every other is proved here, on the
    // source's geometry with the copy the result will carry.
    let stretch = edge_bounds
        .iter()
        .map(|(_, stretch)| *stretch)
        .fold(1.0, f64::max);
    // A part in a billion is kept back for the rounding of the sums below.
    let room = (gaps.cap_mm - target_mm) / stretch * (1.0 - 1e-9);
    if !(room > 0.0 && room.is_finite()) {
        return Err(refusal(
            "deform.fit",
            format!(
                "the warp stretches the body {stretch:e} times, which leaves no room for its edge gaps under {:e} mm",
                gaps.cap_mm
            ),
        ));
    }
    let limit = if gaps.exact {
        room.min(target_mm)
    } else {
        room
    };
    let mut request = NumericalDefinition {
        name: source.name.clone(),
        vertices: source.vertices.clone(),
        edges: Vec::new(),
        faces: Vec::new(),
    };
    let mut request_trims = Vec::new();
    let mut requested: BTreeMap<usize, usize> = BTreeMap::new();
    let mut stated: Vec<Vec<Vec<Option<Rational>>>> = Vec::with_capacity(source.faces.len());
    for (index, (face, (carrier, copies, _))) in source.faces.iter().zip(&surfaces).enumerate() {
        let mut asked = Vec::new();
        let mut rows = Vec::with_capacity(face.loops.len());
        for (boundary, (row, uses)) in face.loops.iter().zip(copies).enumerate() {
            let mut known = Vec::with_capacity(row.len());
            for (use_index, (trim, copy)) in row.iter().zip(uses).enumerate() {
                dec.charge_work(1)?;
                let Some(source_gap) = gaps.stated else {
                    known.push(None);
                    continue;
                };
                let mut gap = if copy.kept {
                    source_gap(index, boundary, use_index)
                } else {
                    None
                };
                if gap.is_none() && carrier.is_chart() {
                    // An analytic face: the gap is enclosed here.
                    let edge = &source.edges[trim.edge];
                    let uv = SplineCurve::of(&copy.curve, dec)?;
                    let found = fit::use_gap(
                        &curves[trim.edge],
                        carrier,
                        &uv,
                        ascending(edge),
                        limit,
                        dec,
                    )?
                    .ok_or_else(|| {
                        refusal(
                            "deform.source",
                            format!(
                                "the gap of edge {} on face {} is not proved within {limit:e} mm",
                                edge.key, face.key
                            ),
                        )
                    })?;
                    gap = Some(exact(found)?);
                }
                if gap.is_none() {
                    let edge = *requested.entry(trim.edge).or_insert_with(|| {
                        request.edges.push(source.edges[trim.edge].clone());
                        request.edges.len() - 1
                    });
                    request_trims.push(NumericalNativeTrim {
                        face: face.key.clone(),
                        boundary: 0,
                        use_index: asked.len(),
                        edge: source.edges[trim.edge].key.clone(),
                        curve: copy.curve.clone(),
                        tag: CopyTag::Independent,
                    });
                    asked.push(NumericalTrim {
                        edge,
                        sense: trim.sense,
                        uv: trim.uv.clone(),
                        tag: CopyTag::Independent,
                    });
                }
                known.push(gap);
            }
            rows.push(known);
        }
        if !asked.is_empty() {
            request.faces.push(NumericalFace {
                key: face.key.clone(),
                surface: face.surface.clone(),
                sense: face.sense,
                loops: vec![asked],
            });
        }
        stated.push(rows);
    }
    let found: BTreeMap<String, Rational> = if request.faces.is_empty() {
        BTreeMap::new()
    } else {
        Ball::with_series_reciprocals(|| {
            catallax_topology::numerical::boolean_operand_bounds(
                &request,
                &request_trims,
                &exact(limit)?,
                dec,
            )
        })?
        .into_iter()
        .map(|(key, bound)| (key.to_owned(), bound))
        .collect()
    };
    let mut faces = Vec::with_capacity(source.faces.len());
    let mut native = Vec::new();
    let mut sampled = BTreeSet::new();
    let pieces = source.faces.iter().zip(surfaces).zip(fits).zip(stated);
    for (((face, (_, copies, _)), fitted), stated) in pieces {
        dec.charge_work(1)?;
        let mut loops = Vec::with_capacity(face.loops.len());
        let uses = face.loops.iter().zip(copies).zip(stated).enumerate();
        for (boundary, ((row, copies), stated)) in uses {
            let mut trims = Vec::with_capacity(row.len());
            for (use_index, ((trim, copy), stated)) in
                row.iter().zip(copies).zip(stated).enumerate()
            {
                let edge = &source.edges[trim.edge];
                let tag = match stated.or_else(|| found.get(&edge.key).cloned()) {
                    Some(gap) => {
                        let (edge_bound, stretch) = edge_bounds[trim.edge];
                        let bound = (jet::point(edge_bound)
                            + jet::point(fitted.bound)
                            + jet::point(stretch) * jet::rational(&gap))
                        .hi();
                        CopyTag::Derived {
                            from: CopySource::SourceUse,
                            rule: CopyRule::WarpRefit,
                            bound: exact(bound)?,
                        }
                    }
                    None if gaps.stated.is_none() => CopyTag::Independent,
                    None => {
                        return Err(refusal(
                            "deform.source",
                            format!("edge {} has no proved gap on face {}", edge.key, face.key),
                        ));
                    }
                };
                native.push(NumericalNativeTrim {
                    face: face.key.clone(),
                    boundary,
                    use_index,
                    edge: edge.key.clone(),
                    curve: copy.curve,
                    tag: tag.clone(),
                });
                trims.push(NumericalTrim {
                    edge: trim.edge,
                    sense: trim.sense,
                    uv: trim.uv.clone(),
                    tag,
                });
            }
            loops.push(trims);
        }
        sampled.insert(face.key.clone());
        faces.push(NumericalFace {
            key: face.key.clone(),
            surface: surface(&fitted, dec)?,
            sense: face.sense,
            loops,
        });
    }
    Ok(Warped {
        definition: NumericalDefinition {
            name: source.name.clone(),
            vertices,
            edges,
            faces,
        },
        native_trims: native,
        sampled,
        bounds: proved,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_shapes::{Line, Plane, Vector3};

    /// The binary64 warp and the enclosure of the same recipe step.
    fn step(warp: &str) -> (Warp, WarpBounds) {
        let recipe = catallax_recipe::Recipe::parse(&format!(
            r#"{{"format": "catallax-recipe/5", "name": "warp", "result": "warped", "steps": [
                {{"id": "stock", "op": "block", "size": ["1", "1", "1"],
                 "pose": {{"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}}}},
                {{"id": "warped", "body": "stock", {warp}}}]}}"#
        ))
        .unwrap();
        let op = &recipe.steps[1].op;
        (
            Warp::of(op).unwrap().unwrap(),
            WarpBounds::of(op).unwrap().unwrap(),
        )
    }

    const QUARTER_TWIST: &str = r#""op": "twist", "angle": "90", "length": "100",
        "axis": {"point": ["0", "0", "0"], "direction": ["0", "0", "1"]}"#;

    fn real(value: f64) -> Real {
        Rational::from_f64_exact(value).unwrap().into()
    }

    fn twist(degrees: f64, length: f64) -> Warp {
        Warp::Twist {
            origin: [0.0; 3],
            axis: [0.0, 0.0, 1.0],
            rate: degrees.to_radians() / length,
        }
    }

    fn bend(radius: f64) -> Warp {
        Warp::Bend {
            origin: [0.0; 3],
            axis: [0.0, 0.0, 1.0],
            mid: [0.0, 1.0, 0.0],
            binormal: [-1.0, 0.0, 0.0],
            radius,
        }
    }

    fn close(a: V, b: V) -> bool {
        distance(a, b) <= 1e-12 * (1.0 + dot(b, b).sqrt())
    }

    #[test]
    fn a_twist_turns_each_cross_section_and_keeps_the_axis_plane() {
        let warp = twist(90.0, 100.0);
        assert!(close(warp.map([5.0, 0.0, 0.0]), [5.0, 0.0, 0.0]));
        assert!(close(warp.map([5.0, 0.0, 100.0]), [0.0, 5.0, 100.0]));
        assert!(close(warp.map([5.0, 0.0, -100.0]), [0.0, -5.0, -100.0]));
        // SMLib: the inverse of a twist is the twist of opposite sense.
        let back = twist(-90.0, 100.0);
        let p = [3.0, -4.0, 37.0];
        assert!(close(back.map(warp.map(p)), p));
    }

    #[test]
    fn a_bend_keeps_the_neutral_plane_lengths_and_the_mid_plane() {
        let warp = bend(20.0);
        // The plane through the axis along `mid` stays put.
        assert!(close(warp.map([0.0, 7.0, 3.0]), [0.0, 7.0, 3.0]));
        // A neutral-plane point at arc length 20 * pi / 2 turns a quarter.
        let p = warp.map([-10.0 * std::f64::consts::PI, 20.0, 1.0]);
        assert!(close(p, [-20.0, 0.0, 1.0]), "{p:?}");
        assert!(warp.check_domain(&[[0.0, 1.0, 0.0]]).is_ok());
        assert_eq!(
            warp.check_domain(&[[0.0, -1.0, 0.0]]).unwrap_err().code,
            "deform.bend-axis"
        );
        let wrap = 20.0 * std::f64::consts::TAU;
        assert_eq!(
            warp.check_domain(&[[0.0, 20.0, 0.0], [-wrap, 20.0, 0.0]])
                .unwrap_err()
                .code,
            "deform.bend-overlap"
        );
    }

    /// The part of `toward` across the axis comes from the exact inputs. In
    /// binary64 both vectors below round to (3, 5, 7), whose difference is a
    /// residue near (0, 0, -1); the exact part is along (-21, -35, 34).
    #[test]
    fn a_nearly_parallel_bend_direction_keeps_its_exact_part_across() {
        let recipe = catallax_recipe::Recipe::parse(
            r#"{"format": "catallax-recipe/5", "name": "near", "result": "bent", "steps": [
                {"id": "plate", "op": "block", "size": ["1", "1", "1"],
                 "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}},
                {"id": "bent", "op": "bend", "body": "plate",
                 "axis": {"point": ["0", "0", "0"], "direction": ["3", "5", "7"]},
                 "toward": ["3", "5", "7.0000000000000001"], "radius": "20"}]}"#,
        )
        .unwrap();
        let Some(Warp::Bend {
            axis,
            mid,
            binormal,
            ..
        }) = Warp::of(&recipe.steps[1].op).unwrap()
        else {
            panic!("a bend step gives a bend");
        };
        let length = (21.0f64 * 21.0 + 35.0 * 35.0 + 34.0 * 34.0).sqrt();
        assert!(
            close(mid, [-21.0 / length, -35.0 / length, 34.0 / length]),
            "{mid:?}"
        );
        assert!(dot(mid, axis).abs() <= 1e-15);
        assert!(close(binormal, cross(axis, mid)));
        // The two frames disagree on which side of the axis (0, 0, -1) lies.
        assert!(dot([0.0, 0.0, -1.0], mid) < 0.0);
    }

    /// The largest distance between a fitted curve and the binary64 warp of
    /// its source at locations the fit never saw.
    fn curve_error(
        fitted: &fit::CurveFit,
        source: &CurveSource,
        warp: &Warp,
        range: [f64; 2],
    ) -> f64 {
        let knots: Vec<f64> = fitted.knots.iter().map(Rational::to_f64_nearest).collect();
        (0..=1000)
            .map(|i| range[0] + (range[1] - range[0]) * (i as f64 / 1000.0).powf(1.1))
            .map(|t| {
                distance(
                    nurbs::evaluate(&knots, &fitted.controls, t),
                    warp.map(source.point(t)),
                )
            })
            .fold(0.0, f64::max)
    }

    #[test]
    fn fits_double_their_spans_and_carry_a_bound_that_holds() {
        let (warp, bounds) = step(QUARTER_TWIST);
        let dec = &mut Decider::default();
        let goal = 2.5e-7;
        catallax_numbers::with_operation_budget(100_000_000, || {
            let line = Line::new(
                Point3::new(real(5.0), real(5.0), real(0.0)),
                Vector3::new(real(0.0), real(0.0), real(1.0)),
                dec,
            )
            .unwrap();
            let source = CurveSource::new(&Curve::Line(line), dec).unwrap().unwrap();
            let range = [Rational::zero(), Rational::from_i64(100)];
            let fitted = fit::fit_curve(&source, range, &warp, &bounds, goal, dec).unwrap();
            // Not-a-knot interpolation has one control per node; the helix needed more.
            assert!(
                fitted.controls.len() > fit::FIRST_SPANS + 1,
                "{}",
                fitted.controls.len()
            );
            let error = curve_error(&fitted, &source, &warp, [0.0, 100.0]);
            assert!(error <= goal, "{error:e}");
            assert!(fitted.bound <= 2.0 * goal, "{:e}", fitted.bound);
            assert!(error <= fitted.bound, "{error:e} over {:e}", fitted.bound);
            // The plane y = 5, with u along x and v along -z.
            let plane = Surface::Plane(Plane {
                origin: Point3::new(real(0.0), real(5.0), real(0.0)),
                normal: Vector3::new(real(0.0), real(1.0), real(0.0)),
                ref_dir: Vector3::new(real(1.0), real(0.0), real(0.0)),
            });
            let source = SurfaceSource::new(&plane, dec).unwrap();
            let region = [
                [Rational::from_i64(-5), Rational::from_i64(5)],
                [Rational::from_i64(-100), Rational::zero()],
            ];
            let fitted = fit::fit_surface(&source, region, &warp, &bounds, goal, dec).unwrap();
            // The twist is linear across the axis, so u keeps its first spans.
            assert_eq!(fitted.controls.len(), fit::FIRST_SPANS + 1);
            assert!(fitted.controls[0].len() > fit::FIRST_SPANS + 1);
            assert!(fitted.bound <= 2.0 * goal, "{:e}", fitted.bound);
            let knots = fitted
                .knots
                .each_ref()
                .map(|row| row.iter().map(Rational::to_f64_nearest).collect::<Vec<_>>());
            let mut error = 0.0_f64;
            for i in 0..=60 {
                for j in 0..=240 {
                    let uv = [
                        -5.0 + 10.0 * (i as f64 / 60.0).powf(0.9),
                        -100.0 * (j as f64 / 240.0).powf(1.2),
                    ];
                    let column: Vec<V> = fitted
                        .controls
                        .iter()
                        .map(|row| nurbs::evaluate(&knots[1], row, uv[1]))
                        .collect();
                    let point = nurbs::evaluate(&knots[0], &column, uv[0]);
                    error = error.max(distance(point, warp.map(source.point(uv))));
                }
            }
            assert!(error <= fitted.bound, "{error:e} over {:e}", fitted.bound);
            // The bound is the size of the error, not a loose ceiling.
            assert!(
                fitted.bound <= 8.0 * error,
                "{:e} for {error:e}",
                fitted.bound
            );
        });
    }

    /// A cubic source with a double knot (C1) gets a double knot and a C1
    /// fit, and one with a triple knot (C0) is fitted in pieces. Both proofs
    /// hold at locations the fits never saw.
    #[test]
    fn a_fit_follows_the_knots_of_a_spline_source() {
        let (warp, bounds) = step(QUARTER_TWIST);
        let dec = &mut Decider::default();
        let goal = 2.5e-7;
        let knot = |value: i64, count: usize| vec![Rational::from_i64(value); count];
        let controls = |count: usize| -> Vec<Point3> {
            (0..count)
                .map(|i| {
                    let t = i as f64;
                    Point3::new(real(3.0 + 0.5 * t), real((t * t) % 3.0), real(4.0 * t))
                })
                .collect()
        };
        catallax_numbers::with_operation_budget(100_000_000, || {
            for (inner, joins) in [(2usize, "a double knot"), (3, "a triple knot")] {
                let knots = [
                    knot(0, 4),
                    knot(1, 1),
                    knot(2, inner),
                    knot(3, 1),
                    knot(4, 4),
                ]
                .concat();
                let count = knots.len() - 4;
                let spline =
                    BSplineCurve::new(3, knots, controls(count), vec![Real::one(); count], dec)
                        .unwrap();
                let source = CurveSource::new(&Curve::BSpline(spline), dec)
                    .unwrap()
                    .unwrap();
                let range = [Rational::zero(), Rational::from_i64(4)];
                let fitted = fit::fit_curve(&source, range, &warp, &bounds, goal, dec).unwrap();
                let two = Rational::from_i64(2);
                assert_eq!(
                    fitted.knots.iter().filter(|k| **k == two).count(),
                    inner,
                    "{joins}"
                );
                let error = curve_error(&fitted, &source, &warp, [0.0, 4.0]);
                assert!(
                    error <= fitted.bound,
                    "{joins}: {error:e} over {:e}",
                    fitted.bound
                );
                assert!(fitted.bound <= 2.0 * goal, "{joins}: {:e}", fitted.bound);
            }
        });
    }
}
