//! The numerical spline face family (roadmap item P22).
//!
//! A spline face keeps its source carrier, admitted as a retained rational
//! atlas. An `OFFSET_SURFACE` whose basis is a B-spline surface, or an
//! extrusion or revolution of a B-spline curve, is read as the certified
//! bicubic offset net of that exactly read basis (`certified_offset`), and the net's
//! proved whole-face error bound is recorded as the face's deviation, as a
//! fitted cone's is. A B-spline edge keeps its source curve.
//!
//! Every edge use on a spline face gets a u/v curve at the edge's own
//! parameter: points of the edge dropped onto the carrier in binary64
//! (catallax-trace's `drop_point`), fitted by least squares at those
//! parameters (`approximate_within_at`, P12's fitter). Binary64 only
//! proposes. Numerical admission measures every edge use, end and loop again
//! under the stated tolerance, and the numerical STEP writer gives each use
//! its u/v curve as a pcurve.
//!
//! An opened file tries this family last for a body, after every exact
//! source repair. The exact chart covers are built once every u/v curve
//! fits, each offset fit and chart cover has a work cap of its own, and a
//! refused attempt gives its work back.

use catallax_numbers::Ball;
use catallax_shapes::spline_tools::{RationalSplineCurve, RationalSplineSurface};
use catallax_shapes::{BSplineCurve, Point3, RationalAtlas, SplineSupport};
use catallax_topology::numerical::{CopyTag, NumericalNativeTrim};
use catallax_trace::curve_fit::approximate_within_at;
use catallax_trace::extent::Extent2;
use catallax_trace::global_solver::SolverOperation;
use catallax_trace::spline::{
    BSplineCurve as Curve64, BSplineSurface as Surface64, ControlPoint, NO_WEIGHT,
};
use catallax_trace::surface_drop::drop_point;
use catallax_trace::vector::{Vector2, Vector3};

use super::*;
use crate::FaceTolerance;

/// The fitted offset's target, as a share of the admission tolerance: the
/// net may add at most this much to any edge gap.
const OFFSET_SHARE: i64 = 4;
/// The work one offset fit may charge before it is refused. Past this the
/// face stays outside the family, as it was before it.
const OFFSET_WORK: u64 = 100_000_000;
/// Edge samples per knot span of a B-spline edge, and on a line or circle.
const SPAN_SAMPLES: usize = 4;
const CURVE_SAMPLES: usize = 16;
/// Densities tried for a u/v curve, as multiples of the first sampling.
const DENSITIES: [usize; 4] = [1, 2, 4, 8];
/// The farthest an edge sample may lie from its face's carrier, as a share of
/// the admission tolerance. A farther one cannot pass admission.
const DROP_SHARE: i64 = 1;
/// A u/v curve must reproduce its edge within this share of the tolerance
/// between the samples it was fitted to.
const FIT_SHARE: i64 = 16;
/// u/v fit tolerances tried, loosest first, as shares of the domain's width.
const UV_SHARES: [f64; 4] = [1e-5, 1e-7, 1e-9, 1e-11];

fn refused(face: &crate::Face, detail: impl Into<String>) -> ImportError {
    Refusal::new(
        "import.numerical-spline-family",
        format!("{}: {}", face.name, detail.into()),
    )
    .into()
}

fn f64_of(q: &Rational) -> f64 {
    q.to_f64_nearest()
}

fn exact(value: f64) -> Result<Rational, ImportError> {
    Rational::from_f64_exact(value)
        .ok_or_else(|| unsupported("a fitted spline value is not finite"))
}

/// A face carrier of the family, with what the u/v fits need.
pub(super) struct Carrier {
    /// The exact source of the admitted carrier.
    source: RationalSplineSurface,
    /// Whether the carrier's end rows meet in each parameter, so a point on
    /// that seam drops to either end.
    closed: [bool; 2],
    binary64: Surface64,
    domain: Extent2,
    exact_domain: [[Rational; 2]; 2],
}

/// Binary64 control points, homogeneous where the weights differ.
fn controls64(controls: &[[Rational; 3]], weights: &[Rational]) -> Vec<ControlPoint> {
    let rational = weights.iter().any(|w| w != &weights[0]);
    controls
        .iter()
        .zip(weights)
        .map(|(point, weight)| {
            let [x, y, z] = point.each_ref().map(f64_of);
            ControlPoint {
                coordinates: if rational {
                    let w = f64_of(weight);
                    [x * w, y * w, z * w, w]
                } else {
                    [x, y, z, NO_WEIGHT]
                },
            }
        })
        .collect()
}

fn surface64(source: &RationalSplineSurface) -> Result<Surface64, ImportError> {
    let points = controls64(source.controls(), source.weights());
    Surface64::new(
        source.degrees(),
        source
            .knots()
            .map(|knots| knots.iter().map(f64_of).collect()),
        source.control_count(),
        points,
    )
    .map_err(|_| unsupported("a spline carrier has no binary64 form"))
}

fn curve64(source: &RationalSplineCurve) -> Result<Curve64, ImportError> {
    let points = controls64(source.controls(), source.weights());
    Curve64::new(
        source.degree(),
        source.knots().iter().map(f64_of).collect(),
        points,
    )
    .map_err(|_| unsupported("a spline edge has no binary64 form"))
}

/// The family's carrier for `face`, or `None` when the face is not a spline
/// face. An offset face's deviation joins `tolerances`.
#[derive(Default)]
pub(crate) struct OffsetFits(BTreeMap<String, OffsetFit>);

enum OffsetFit {
    Certified(n::surface::CertifiedSplineOffset, u64),
    Refused { adaptive_eligible: bool },
}

impl OffsetFits {
    pub(crate) fn has_refusal(&self) -> bool {
        self.0
            .values()
            .any(|fit| matches!(fit, OffsetFit::Refused { .. }))
    }

    pub(super) fn can_retry(
        &self,
        file: &crate::StepFile,
        dec: &mut Decider,
    ) -> Result<bool, ImportError> {
        if catallax_numbers::operation_work_left() == Some(0) {
            return Ok(false);
        }
        for face in file.solids.iter().flat_map(|solid| &solid.faces) {
            let Some(OffsetFit::Refused { adaptive_eligible }) = self.0.get(&face.name) else {
                continue;
            };
            let crate::Surface::Retained(retained) = &face.surface else {
                continue;
            };
            let eligible = match retained.offset_revolution(dec)? {
                Some(revolution) => revolution.meridian_strip(dec)?.is_some(),
                None => *adaptive_eligible,
            };
            if eligible {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

fn fit_offset(
    basis: &RationalSplineSurface,
    distance: &Rational,
    target: &Rational,
    fitter: impl FnOnce(
        &RationalSplineSurface,
        Rational,
        &Rational,
        &mut Decider,
    ) -> Result<n::surface::CertifiedSplineOffset, Refusal>,
    dec: &mut Decider,
) -> Result<n::surface::CertifiedSplineOffset, Refusal> {
    catallax_numbers::capped_attempt(|| {
        catallax_numbers::cap_attempt(OFFSET_WORK);
        fitter(basis, distance.clone(), target, dec)
    })
}

pub(super) fn carrier(
    solid: &Solid,
    face: &crate::Face,
    options: &n::NumericalOptions,
    tolerances: &mut Vec<FaceTolerance>,
    extended: bool,
    offsets: &mut OffsetFits,
    dec: &mut Decider,
) -> Result<Option<Carrier>, ImportError> {
    let (source, deviation) = match &face.surface {
        crate::Surface::BSpline(spline) => (spline.geometry.clone(), None),
        crate::Surface::Retained(retained) => {
            let previous = offsets.0.get(&face.name);
            if let Some(OffsetFit::Certified(fit, work)) = previous {
                dec.charge_work(*work)?;
                (fit.net().clone(), Some(fit.error_upper_mm().clone()))
            } else {
                let Some((basis, distance)) = retained.offset_basis(&face.loops, extended, dec)?
                else {
                    return match retained.recognized_surface(&face.loops, dec) {
                        Ok(crate::Surface::BSpline(spline)) => {
                            Ok(Some(binary64_carrier(spline.geometry, dec)?))
                        }
                        _ => Ok(None),
                    };
                };
                let target = &options.tolerance_mm / &Rational::from_i64(OFFSET_SHARE);
                let fit_error = |refusal: &Refusal| {
                    refused(
                        face,
                        format!("the offset fit did not certify: {}", refusal.detail),
                    )
                };
                use crate::geometry_source::OffsetBasis;
                match basis {
                    OffsetBasis::Spline(basis) => {
                        let basis = decimal_parameters(basis, dec)?;
                        let before = catallax_numbers::current_operation_work().used;
                        let mut adaptive_eligible = false;
                        let fit = fit_offset(
                            &basis,
                            &distance,
                            &target,
                            |basis, distance, target, dec| {
                                if !extended {
                                    n::surface::certified_global_offset(
                                        basis,
                                        distance,
                                        target,
                                        &mut adaptive_eligible,
                                        dec,
                                    )
                                } else if previous.is_some() {
                                    n::surface::certified_adaptive_offset(
                                        basis, distance, target, dec,
                                    )
                                } else {
                                    n::surface::certified_offset(basis, distance, target, dec)
                                }
                            },
                            dec,
                        );
                        let fit = match fit {
                            Ok(fit) => fit,
                            Err(error) => {
                                if !extended {
                                    offsets.0.insert(
                                        face.name.clone(),
                                        OffsetFit::Refused { adaptive_eligible },
                                    );
                                }
                                return Err(fit_error(&error));
                            }
                        };
                        let result = (fit.net().clone(), Some(fit.error_upper_mm().clone()));
                        if !extended {
                            let work = catallax_numbers::current_operation_work()
                                .used
                                .saturating_sub(before);
                            offsets
                                .0
                                .insert(face.name.clone(), OffsetFit::Certified(fit, work));
                        }
                        result
                    }
                    OffsetBasis::Revolution(revolution) => {
                        dec.check_deadline()?;
                        let strip = revolution.meridian_strip(dec)?.ok_or_else(|| {
                            refused(
                                face,
                                "the revolution offset needs a certified meridian strip",
                            )
                        })?;
                        let strip = decimal_parameters(strip, dec)?;
                        let fit = fit_offset(
                            &strip,
                            &distance,
                            &target,
                            n::surface::certified_offset,
                            dec,
                        )
                        .map_err(|error| fit_error(&error))?;
                        (
                            revolution.sweep_fit(fit.net(), dec)?,
                            Some(fit.error_upper_mm().clone()),
                        )
                    }
                    OffsetBasis::Other => {
                        return Err(refused(
                            face,
                            "an offset of an analytic surface is outside this family",
                        ));
                    }
                }
            }
        }
        _ => return Ok(None),
    };
    let carrier = binary64_carrier(source, dec)?;
    if let Some(bound) = deviation {
        tolerances.push(FaceTolerance {
            solid: solid.name.clone(),
            face: face.name.clone(),
            deviation_lower_mm: "0".into(),
            deviation_upper_mm: upper_decimal(&bound),
            approved_tolerance_mm: crate::gap::decimal(&options.tolerance_mm),
            feature_size_squared_mm2: "0".into(),
        });
    }
    Ok(Some(carrier))
}

/// `source` with each parameter axis whose knots are not all terminating
/// decimals moved affinely onto [0, 1], where that makes them so. The
/// surface is unchanged; a decimal writer then writes its knots, and so its
/// chart boundaries, as they are.
fn decimal_parameters(
    source: RationalSplineSurface,
    dec: &mut Decider,
) -> Result<RationalSplineSurface, ImportError> {
    let terminating = |knots: &[Rational]| knots.iter().all(|k| k.to_decimal_exact().is_some());
    let mut knots = source.knots().map(<[Rational]>::to_vec);
    let mut changed = false;
    for axis in &mut knots {
        dec.charge_work(axis.len() as u64)?;
        if terminating(axis) {
            continue;
        }
        let (lo, hi) = (axis[0].clone(), axis[axis.len() - 1].clone());
        let width = &hi - &lo;
        let mapped: Vec<Rational> = axis.iter().map(|k| &(k - &lo) / &width).collect();
        if terminating(&mapped) {
            *axis = mapped;
            changed = true;
        }
    }
    if !changed {
        return Ok(source);
    }
    Ok(RationalSplineSurface::new(
        source.degrees(),
        knots,
        source.control_count(),
        source.controls().to_vec(),
        source.weights().to_vec(),
        dec,
    )?)
}

/// A decimal at or above `q`, to fifteen places.
fn upper_decimal(q: &Rational) -> String {
    const PLACES: i64 = 1_000_000_000_000_000;
    let scale = Rational::from_i64(PLACES);
    let ceiling = Rational::from_integer((q * &scale).ceil());
    crate::gap::decimal(&(&ceiling / &scale))
}

/// The work one carrier's chart cover may charge before it is refused.
/// The census carriers that admit stay far below it.
const ATLAS_WORK: u64 = 20_000_000;

/// A carrier for the u/v work: the clamped source and its binary64 form.
fn binary64_carrier(
    source: RationalSplineSurface,
    dec: &mut Decider,
) -> Result<Carrier, ImportError> {
    let source = source.into_clamped(dec)?;
    let binary64 = surface64(&source)?;
    let closed = closed_axes(&source);
    let exact_domain = source.domain().map(|axis| axis.map(Rational::clone));
    let domain = Extent2::new(
        Vector2::new(f64_of(&exact_domain[0][0]), f64_of(&exact_domain[1][0])),
        Vector2::new(f64_of(&exact_domain[0][1]), f64_of(&exact_domain[1][1])),
    );
    Ok(Carrier {
        source,
        closed,
        binary64,
        domain,
        exact_domain,
    })
}

/// The face's admitted carrier: one rational atlas over the whole source.
fn atlas(
    face: &crate::Face,
    source: &RationalSplineSurface,
    dec: &mut Decider,
) -> Result<Surface, ImportError> {
    let support = source.to_surface(dec)?;
    let polynomial = source.weights().iter().all(|w| w == &source.weights()[0]);
    let atlases = if polynomial {
        RationalAtlas::partition_with_polynomial_bounds(support, [false; 2], dec)?
    } else {
        RationalAtlas::partition(support, [false; 2], dec)?
    };
    let [atlas] = <[_; 1]>::try_from(atlases).map_err(|atlases| {
        refused(
            face,
            format!(
                "a spline carrier with {} smooth components needs each face split",
                atlases.len()
            ),
        )
    })?;
    Ok(Surface::BSpline(SplineSupport::RationalAtlas(atlas)))
}

/// A whole non-G1 knot line disconnects the nonperiodic atlas. Checking
/// its joins before fitting any body trims avoids building a rational chart
/// cover for a source face that would need to be split.
pub(super) fn preflight_join(face: &crate::Face, dec: &mut Decider) -> Result<(), ImportError> {
    let crate::Surface::BSpline(source) = &face.surface else {
        return Ok(());
    };
    let source = &source.geometry;
    let degrees = source.degrees();
    let knots = source.knots();
    let [nu, nv] = source.control_count();
    let counts = [nu, nv];
    if !(0..2).any(|axis| {
        let d = degrees[axis];
        // A simple cubic knot (or a double one) is at least C1.
        (d + 1..counts[axis]).any(|k| {
            knots[axis][k] == knots[axis][k + d - 1]
                && knots[axis][k] > knots[axis][d]
                && knots[axis][k] < knots[axis][counts[axis]]
        })
    }) {
        return Ok(());
    }
    let probe = catallax_numbers::refund_on_refusal(|| {
        Err::<(), _>(catallax_numbers::capped_attempt(|| {
            catallax_numbers::cap_attempt(1_000_000);
            has_non_g1_line(source, dec)
        }))
    })
    .unwrap_err();
    match probe {
        Ok(true) => Err(refused(
            face,
            "a full nonsmooth knot line requires the source face to be split",
        )),
        Ok(false) => Ok(()),
        Err(error)
            if matches!(
                error.code,
                catallax_numbers::ATTEMPT_CAP | "numbers.operation-budget"
            ) =>
        {
            Ok(())
        }
        Err(error) => Err(error.into()),
    }
}

fn has_non_g1_line(source: &RationalSplineSurface, dec: &mut Decider) -> Result<bool, Refusal> {
    let cross = |a: &Vec3, b: &Vec3, dec: &mut Decider| -> Result<Vec3, Refusal> {
        let mut component = |i, j| {
            let left = dec.exact_mul(&a[i], &b[j])?;
            let right = dec.exact_mul(&a[j], &b[i])?;
            dec.exact_sub(&left, &right)
        };
        Ok([component(1, 2)?, component(2, 0)?, component(0, 1)?])
    };
    let source = source.clone().into_clamped(dec)?;
    let knots = source.knots();
    let degree = source.degrees();
    let count = source.control_count();
    let spans: [Vec<usize>; 2] = std::array::from_fn(|axis| {
        (degree[axis]..count[axis])
            .filter(|&i| knots[axis][i] < knots[axis][i + 1])
            .collect()
    });
    let support = source.to_surface(dec)?;
    for axis in 0..2 {
        let transverse = 1 - axis;
        for pair in spans[axis].windows(2) {
            if pair[1] - pair[0] < degree[axis] {
                continue;
            }
            let seam = &knots[axis][pair[1]];
            let mut disconnected = true;
            for &s in &spans[transverse] {
                let t =
                    &(&knots[transverse][s] + &knots[transverse][s + 1]) / &Rational::from_i64(2);
                let uv = if axis == 0 { [seam, &t] } else { [&t, seam] };
                let span = |k| if axis == 0 { [k, s] } else { [s, k] };
                let (p, [pu, pv]) = support.rational_first_on_span(span(pair[0]), uv, dec)?;
                let (q, [qu, qv]) = support.rational_first_on_span(span(pair[1]), uv, dec)?;
                if p != q {
                    continue;
                }
                let n = cross(&pu, &pv, dec)?;
                let m = cross(&qu, &qv, dec)?;
                if cross(&n, &m, dec)?.iter().all(Rational::is_zero) {
                    disconnected = false;
                    break;
                }
                // Rational seam jets cannot agree on any open subinterval
                // when this span has a witness of different tangent planes.
            }
            if disconnected {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// Whether the first and last control rows of each parameter coincide.
fn closed_axes(source: &RationalSplineSurface) -> [bool; 2] {
    let [nu, nv] = source.control_count();
    let controls = source.controls();
    let at = |i: usize, j: usize| &controls[i * nv + j];
    [
        (0..nv).all(|j| at(0, j) == at(nu - 1, j)),
        (0..nu).all(|i| at(i, 0) == at(i, nv - 1)),
    ]
}

/// A spline edge's curve, its binary64 form and its parameters in vertex
/// order. The end parameters are binary64 nearest points, made exact; the
/// admission measures each end against its vertex.
pub(super) fn curve(
    edge: &crate::OrientedEdge,
    dec: &mut Decider,
) -> Result<(Curve, [Rational; 2]), ImportError> {
    let crate::Curve::BSpline(source) = &edge.curve else {
        unreachable!("only spline edges are read here")
    };
    let rational = source.geometry.clone().into_clamped(dec)?;
    let curve = rational.to_curve(dec)?;
    let binary64 = curve64(&rational)?;
    let [lo, hi] = rational.domain().map(Rational::clone);
    let parameters = if edge.start.name == edge.end.name {
        if edge.curve_same_sense {
            [lo, hi]
        } else {
            [hi, lo]
        }
    } else {
        let ends = [&edge.start.point, &edge.end.point]
            .map(|point| nearest_parameter(&binary64, [&lo, &hi], point));
        let [a, b] = ends;
        let (a, b) = (a?, b?);
        if (a < b) != edge.curve_same_sense || a == b {
            return Err(unsupported(
                "a spline edge's vertices run against its curve",
            ));
        }
        [a, b]
    };
    dec.charge_work(1)?;
    Ok((Curve::BSpline(curve), parameters))
}

fn point3(p: Vector3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

/// The parameter of `curve` nearest `point`, snapped to an end within a
/// relative 1e-12 of it.
fn nearest_parameter(
    curve: &Curve64,
    [lo, hi]: [&Rational; 2],
    point: &Vec3,
) -> Result<Rational, ImportError> {
    let target = point.each_ref().map(f64_of);
    let (a, b) = (f64_of(lo), f64_of(hi));
    let at = |t: f64| -> Result<f64, ImportError> {
        curve
            .evaluate_point(t)
            .map(|p| distance(point3(p), target))
            .map_err(|_| unsupported("a spline edge does not evaluate"))
    };
    let steps = 64 * curve.knots().len().max(2);
    let mut best = (a, at(a)?);
    for i in 1..=steps {
        let t = a + (b - a) * (i as f64 / steps as f64);
        let d = at(t)?;
        if d < best.1 {
            best = (t, d);
        }
    }
    let width = (b - a) / steps as f64;
    let (mut left, mut right) = ((best.0 - width).max(a), (best.0 + width).min(b));
    for _ in 0..100 {
        let m1 = left + (right - left) / 3.0;
        let m2 = right - (right - left) / 3.0;
        if at(m1)? <= at(m2)? {
            right = m2;
        } else {
            left = m1;
        }
    }
    let t = 0.5 * (left + right);
    let snap = 1e-12 * (b - a);
    if t - a <= snap {
        return Ok(lo.clone());
    }
    if b - t <= snap {
        return Ok(hi.clone());
    }
    exact(t)
}

/// Where `curve` is at `t`, in binary64.
fn edge_point(
    curve: &Curve,
    binary64: Option<&Curve64>,
    t: f64,
    dec: &mut Decider,
) -> Result<[f64; 3], ImportError> {
    if let Some(spline) = binary64 {
        return spline
            .evaluate_point(t)
            .map(point3)
            .map_err(|_| unsupported("a spline edge does not evaluate"));
    }
    let at = Ball::from_rational(&exact(t)?, BITS);
    let p = curve
        .evaluate(&at, dec)?
        .ok_or_else(|| unsupported("an edge of a spline face has no evaluator"))?;
    Ok(p.each_ref().map(|q| q.mid().to_f64_nearest()))
}

fn binary64_curve(curve: &Curve) -> Result<Option<Curve64>, ImportError> {
    let Curve::BSpline(spline) = curve else {
        return Ok(None);
    };
    let weights: Vec<Rational> = spline
        .weights()
        .map(|w| {
            w.as_rational()
                .ok_or_else(|| unsupported("a spline edge weight is not rational"))
        })
        .collect::<Result<_, _>>()?;
    let rational = weights.iter().any(|w| w != &weights[0]);
    let points = spline
        .controls()
        .zip(&weights)
        .map(|(point, weight)| {
            let [x, y, z] = [&point.x, &point.y, &point.z].map(|q| q.to_f64());
            ControlPoint {
                coordinates: if rational {
                    let w = f64_of(weight);
                    [x * w, y * w, z * w, w]
                } else {
                    [x, y, z, NO_WEIGHT]
                },
            }
        })
        .collect();
    Curve64::new(
        spline.degree(),
        spline.knots().iter().map(f64_of).collect(),
        points,
    )
    .map(Some)
    .map_err(|_| unsupported("a spline edge has no binary64 form"))
}

/// The edge's sample parameters over `[lo, hi]`, ascending, `density`
/// times the first sampling.
fn samples(curve: &Curve, [lo, hi]: [f64; 2], density: usize) -> Vec<f64> {
    let mut breaks = vec![lo];
    let per = if let Curve::BSpline(spline) = curve {
        for knot in spline.knots() {
            let t = f64_of(knot);
            if t > lo && t < hi && breaks.last().is_some_and(|last| t > *last) {
                breaks.push(t);
            }
        }
        SPAN_SAMPLES * density
    } else {
        CURVE_SAMPLES * density
    };
    breaks.push(hi);
    let mut ts = vec![lo];
    for pair in breaks.windows(2) {
        for i in 1..=per {
            let t = if i == per {
                pair[1]
            } else {
                pair[0] + (pair[1] - pair[0]) * (i as f64 / per as f64)
            };
            if t > *ts.last().unwrap() {
                ts.push(t);
            }
        }
    }
    ts
}

/// How far inside its carrier's domain a u/v point is kept, as a share of
/// the domain's width: an enclosure of a value on a non-dyadic domain end
/// would otherwise leave the domain.
const INSET: f64 = 1.0 / (1u64 << 40) as f64;

impl Carrier {
    /// `uv` moved inside the domain by the inset.
    fn inside(&self, uv: [f64; 2]) -> [f64; 2] {
        let (min, max) = (self.domain.min, self.domain.max);
        let du = (max.x - min.x) * INSET;
        let dv = (max.y - min.y) * INSET;
        [
            uv[0].clamp(min.x + du, max.x - du),
            uv[1].clamp(min.y + dv, max.y - dv),
        ]
    }

    fn point(&self, uv: [f64; 2]) -> Result<[f64; 3], ImportError> {
        catallax_trace::surface_eval::evaluate_point(&self.binary64, Vector2::new(uv[0], uv[1]))
            .map(point3)
            .map_err(|_| unsupported("a spline carrier does not evaluate"))
    }

    fn drop(&self, point: [f64; 3], guess: Option<[f64; 2]>) -> Option<([f64; 2], f64)> {
        let found = drop_point(
            &self.binary64,
            self.domain,
            Vector3::new(point[0], point[1], point[2]),
            guess.map(|uv| Vector2::new(uv[0], uv[1])),
            SolverOperation::Minimize,
        )
        .ok()?;
        found
            .success
            .then_some(([found.uv.x, found.uv.y], found.gap))
    }

    /// The u/v point of a vertex on this carrier: its binary64 drop, made
    /// exact. Every use on the face that meets the vertex ends there, so the
    /// face's u/v loops close.
    pub(super) fn vertex_uv(
        &self,
        face: &crate::Face,
        point: &Vec3,
        options: &n::NumericalOptions,
    ) -> Result<[f64; 2], ImportError> {
        let p = point.each_ref().map(f64_of);
        let limit = f64_of(&options.tolerance_mm) / DROP_SHARE as f64;
        match self.drop(p, None) {
            Some((uv, gap)) if gap <= limit => Ok(self.inside(uv)),
            Some((_, gap)) => Err(refused(
                face,
                format!("a vertex lies {gap:e} mm from the carrier"),
            )),
            None => Err(refused(face, "a vertex has no point drop")),
        }
    }

    /// The admitted carrier, under its own work cap.
    pub(super) fn surface(
        &self,
        face: &crate::Face,
        dec: &mut Decider,
    ) -> Result<Surface, ImportError> {
        catallax_numbers::capped_attempt(|| {
            catallax_numbers::cap_attempt(ATLAS_WORK);
            Ok(atlas(face, &self.source, dec))
        })
        .map_err(|refusal| {
            refused(
                face,
                format!(
                    "the carrier's chart cover did not admit: {}",
                    refusal.detail
                ),
            )
        })?
    }

    /// The u/v points of a face's vertices on this carrier. On a closed
    /// carrier a vertex on the seam drops to either end; it is moved to the
    /// end nearer the face's other vertices, so the face's loops stay on one
    /// side of the seam.
    pub(super) fn vertex_uvs(
        &self,
        face: &crate::Face,
        options: &n::NumericalOptions,
    ) -> Result<BTreeMap<String, [f64; 2]>, ImportError> {
        let mut uvs = BTreeMap::new();
        for vertex in face
            .loops
            .iter()
            .flat_map(|bound| &bound.edges)
            .flat_map(|edge| [&edge.start, &edge.end])
        {
            if !uvs.contains_key(&vertex.name) {
                uvs.insert(
                    vertex.name.clone(),
                    self.vertex_uv(face, &vertex.point, options)?,
                );
            }
        }
        let (min, max) = (
            [self.domain.min.x, self.domain.min.y],
            [self.domain.max.x, self.domain.max.y],
        );
        for axis in 0..2 {
            if !self.closed[axis] {
                continue;
            }
            let width = max[axis] - min[axis];
            let near = 1e-6 * width;
            let on_seam =
                |uv: &[f64; 2]| uv[axis] - min[axis] <= near || max[axis] - uv[axis] <= near;
            let others: Vec<f64> = uvs
                .values()
                .filter(|uv| !on_seam(uv))
                .map(|uv| uv[axis])
                .collect();
            if others.is_empty() {
                continue;
            }
            let middle = others.iter().sum::<f64>() / others.len() as f64;
            let end = if middle - min[axis] < max[axis] - middle {
                min[axis]
            } else {
                max[axis]
            };
            for uv in uvs.values_mut() {
                if on_seam(uv) {
                    uv[axis] = end;
                    *uv = self.inside(*uv);
                }
            }
        }
        Ok(uvs)
    }

    /// The u/v curve of one edge use, at the edge's own parameter, from the
    /// u/v point of its first vertex to that of its second, and its u/v ends
    /// in traversal order.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn trim(
        &self,
        face: &crate::Face,
        boundary: usize,
        use_index: usize,
        edge: &n::NumericalEdge,
        vertex_uv: [[f64; 2]; 2],
        sense: Sense,
        options: &n::NumericalOptions,
        extended: bool,
        native: &mut Vec<NumericalNativeTrim>,
        dec: &mut Decider,
    ) -> Result<[[Rational; 2]; 2], ImportError> {
        let mut interval = edge.parameters.clone();
        interval.sort();
        // The u/v ends at the low and high parameter.
        let ends = if edge.parameters[0] == interval[0] {
            vertex_uv
        } else {
            [vertex_uv[1], vertex_uv[0]]
        };
        let range = interval.each_ref().map(f64_of);
        let binary64 = binary64_curve(&edge.curve)?;
        let tolerance = f64_of(&options.tolerance_mm);
        let drop_limit = tolerance / DROP_SHARE as f64;
        let fit_limit = tolerance / FIT_SHARE as f64;
        let width = [
            self.domain.max.x - self.domain.min.x,
            self.domain.max.y - self.domain.min.y,
        ];
        let scale = width[0].max(width[1]);
        let mut failure = "no u/v curve was fitted".to_owned();
        let mut end_gap = None;
        for density in DENSITIES {
            let ts = samples(&edge.curve, range, density);
            dec.charge_work(ts.len() as u64)?;
            let mut uvs: Vec<[f64; 2]> = Vec::with_capacity(ts.len());
            for (i, &t) in ts.iter().enumerate() {
                if i == 0 || i + 1 == ts.len() {
                    uvs.push(if i == 0 { ends[0] } else { ends[1] });
                    continue;
                }
                let p = edge_point(&edge.curve, binary64.as_ref(), t, dec)?;
                let Some((uv, gap)) = self.drop(p, uvs.last().copied()) else {
                    return Err(refused(
                        face,
                        format!("edge {} has no point drop", edge.key),
                    ));
                };
                if gap > drop_limit {
                    return Err(refused(
                        face,
                        format!("edge {} lies {gap:e} mm from the carrier", edge.key),
                    ));
                }
                uvs.push(uv);
            }
            // Each use ends at its vertices' shared u/v points, where the edge's
            // own ends may drop elsewhere; the fit may differ by that much there.
            let end_gap = match end_gap {
                Some(gap) => gap,
                None => {
                    let mut gap = 0.0f64;
                    for (slot, t) in [ts[0], ts[ts.len() - 1]].into_iter().enumerate() {
                        let p = edge_point(&edge.curve, binary64.as_ref(), t, dec)?;
                        if let Some((dropped, _)) = self.drop(p, Some(ends[slot])) {
                            gap = gap.max(distance(self.point(dropped)?, self.point(ends[slot])?));
                        }
                    }
                    if extended {
                        end_gap = Some(gap);
                    }
                    gap
                }
            };
            let data: Vec<Vector3> = uvs
                .iter()
                .map(|uv| Vector3::new(uv[0], uv[1], 0.0))
                .collect();
            // The loosest u/v tolerance whose curve follows the edge: fewer
            // spans cost the admission less.
            let mut chosen = None;
            let mut midpoint_drops = Vec::new();
            for share in UV_SHARES {
                let Ok(fit) = approximate_within_at(&data, &ts, 3, share * scale, ts.len()) else {
                    continue;
                };
                let worst = if extended {
                    if midpoint_drops.is_empty() {
                        midpoint_drops =
                            self.midpoint_drops(face, edge, binary64.as_ref(), &ts, &uvs, dec)?;
                    }
                    self.cached_fit_error(&fit.curve, &midpoint_drops)?
                } else {
                    self.fit_error(face, edge, binary64.as_ref(), &fit.curve, &ts, &uvs, dec)?
                };
                if worst <= fit_limit + end_gap {
                    chosen = Some(fit);
                    break;
                }
                failure = format!("edge {}: the u/v fit is {worst:e} mm off", edge.key);
            }
            let Some(fit) = chosen else {
                continue;
            };
            let curve = self.exact_uv(&fit.curve, &interval, dec)?;
            let ends = [
                curve.controls().next().expect("controls"),
                curve.controls().last().expect("controls"),
            ]
            .map(|p| {
                [p.x.as_rational(), p.y.as_rational()].map(|q| q.expect("rational u/v control"))
            });
            native.push(NumericalNativeTrim {
                face: face.name.clone(),
                boundary,
                use_index,
                edge: edge.key.clone(),
                curve,
                tag: CopyTag::Independent,
            });
            let first = if sense == Sense::Same {
                &edge.parameters[0]
            } else {
                &edge.parameters[1]
            };
            let [low, high] = ends;
            return Ok(if first == &interval[0] {
                [low, high]
            } else {
                [high, low]
            });
        }
        Err(refused(face, failure))
    }

    /// The largest distance, between the samples, from where `fit` puts the
    /// edge on the carrier to where the edge drops there.
    #[allow(clippy::too_many_arguments)]
    fn fit_error(
        &self,
        face: &crate::Face,
        edge: &n::NumericalEdge,
        binary64: Option<&Curve64>,
        fit: &Curve64,
        ts: &[f64],
        uvs: &[[f64; 2]],
        dec: &mut Decider,
    ) -> Result<f64, ImportError> {
        let mut worst = 0.0f64;
        for (i, pair) in ts.windows(2).enumerate() {
            let t = 0.5 * (pair[0] + pair[1]);
            let uv = fit
                .evaluate_point(t)
                .map_err(|_| unsupported("a u/v fit does not evaluate"))?;
            let uv = self.inside([uv.x, uv.y]);
            let on_edge = edge_point(&edge.curve, binary64, t, dec)?;
            let Some((dropped, _)) = self.drop(on_edge, Some(uvs[i])) else {
                return Err(refused(
                    face,
                    format!("edge {} has no point drop", edge.key),
                ));
            };
            worst = worst.max(distance(self.point(uv)?, self.point(dropped)?));
        }
        Ok(worst)
    }

    /// The carrier points used to compare candidate u/v fits at one density.
    /// Point projection is independent of the candidate curve.
    fn midpoint_drops(
        &self,
        face: &crate::Face,
        edge: &n::NumericalEdge,
        binary64: Option<&Curve64>,
        ts: &[f64],
        uvs: &[[f64; 2]],
        dec: &mut Decider,
    ) -> Result<Vec<(f64, [f64; 3])>, ImportError> {
        let mut result = Vec::with_capacity(ts.len().saturating_sub(1));
        for (i, pair) in ts.windows(2).enumerate() {
            let t = 0.5 * (pair[0] + pair[1]);
            let on_edge = edge_point(&edge.curve, binary64, t, dec)?;
            let Some((dropped, _)) = self.drop(on_edge, Some(uvs[i])) else {
                return Err(refused(
                    face,
                    format!("edge {} has no point drop", edge.key),
                ));
            };
            result.push((t, self.point(dropped)?));
        }
        Ok(result)
    }

    fn cached_fit_error(
        &self,
        fit: &Curve64,
        reference: &[(f64, [f64; 3])],
    ) -> Result<f64, ImportError> {
        let mut worst = 0.0f64;
        for (t, point) in reference {
            let uv = fit
                .evaluate_point(*t)
                .map_err(|_| unsupported("a u/v fit does not evaluate"))?;
            worst = worst.max(distance(self.point(self.inside([uv.x, uv.y]))?, *point));
        }
        Ok(worst)
    }

    /// The exact u/v curve of a binary64 fit over `interval`: its end knots
    /// are the edge's exact end parameters, its controls are clamped into the
    /// carrier's domain, and its weights are one.
    fn exact_uv(
        &self,
        fit: &Curve64,
        interval: &[Rational; 2],
        dec: &mut Decider,
    ) -> Result<BSplineCurve, ImportError> {
        let degree = fit.degree();
        let knots = fit.knots();
        let count = knots.len();
        let mut exact_knots = Vec::with_capacity(count);
        for (i, knot) in knots.iter().enumerate() {
            exact_knots.push(if i <= degree {
                interval[0].clone()
            } else if i >= count - degree - 1 {
                interval[1].clone()
            } else {
                let value = exact(*knot)?;
                if value <= interval[0] || value >= interval[1] {
                    return Err(unsupported("a u/v fit's knots leave its edge"));
                }
                value
            });
        }
        let mut points = Vec::new();
        for control in fit.control_points() {
            let p = control.euclidean();
            let [x, y] = self.inside([p.x, p.y]);
            let p = Vector2::new(x, y);
            let u = exact(p.x)?
                .max(self.exact_domain[0][0].clone())
                .min(self.exact_domain[0][1].clone());
            let v = exact(p.y)?
                .max(self.exact_domain[1][0].clone())
                .min(self.exact_domain[1][1].clone());
            points.push(Point3::new(u.into(), v.into(), Rational::zero().into()));
        }
        let weights = vec![Real::one(); points.len()];
        Ok(BSplineCurve::new(
            degree,
            exact_knots,
            points,
            weights,
            dec,
        )?)
    }
}

#[cfg(test)]
mod join_tests {
    use super::*;

    #[test]
    fn a_partial_knot_line_does_not_disconnect_the_chart() {
        let mut dec = Decider::default();
        let knots = [0, 0, 1, 2, 2].map(Rational::from_i64).to_vec();
        let make = |partial: bool| {
            let points = (0..3)
                .flat_map(|x| {
                    (0..3).map(move |y| {
                        [x, y, i64::from(x == 2 && (!partial || y == 2))].map(Rational::from_i64)
                    })
                })
                .collect();
            RationalSplineSurface::new(
                [1; 2],
                [knots.clone(), knots.clone()],
                [3; 2],
                points,
                vec![Rational::one(); 9],
                &Decider::default(),
            )
            .unwrap()
        };
        assert!(has_non_g1_line(&make(false), &mut dec).unwrap());
        assert!(!has_non_g1_line(&make(true), &mut dec).unwrap());
    }
}
