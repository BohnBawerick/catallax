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
use catallax_shapes::spline_tools::{RationalSplineCurve, RationalSplineSurface, full_turn_axis};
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

type OffsetCertificate = n::surface::CertifiedSplineOffset;

struct CachedFit {
    input: OffsetInput,
    fit: OffsetCertificate,
    work: u64,
    paid: bool,
    legacy: bool,
}

#[derive(Default)]
pub(crate) struct OffsetFits {
    fits: Vec<CachedFit>,
    refused: Option<LegacyRefusal>,
    prepared: Option<(crate::geometry_source::RetainedGeometry, PreparedMeridian)>,
    /// The first failed ordinary rim fit, retained until the extended pass
    /// either finds a different lift or returns this same refusal.
    closed_rim: Option<(String, usize, usize, ImportError)>,
    failed_adaptive: Option<(OffsetInput, Refusal)>,
}

struct LegacyRefusal {
    source: crate::geometry_source::RetainedGeometry,
    input: OffsetInput,
    error: Refusal,
    adaptive_eligible: bool,
}

struct PreparedMeridian {
    revolution: Box<crate::recognize::Revolution>,
    strip: RationalSplineSurface,
    distance: Rational,
}

impl PreparedMeridian {
    fn new(
        revolution: Box<crate::recognize::Revolution>,
        distance: Rational,
        dec: &mut Decider,
    ) -> Result<Option<Self>, ImportError> {
        if distance.is_zero() {
            return Ok(None);
        }
        Ok(revolution.meridian_strip(dec)?.map(|strip| Self {
            revolution,
            strip,
            distance,
        }))
    }

    fn fit(
        self,
        face: &crate::Face,
        target: Rational,
        offsets: &mut OffsetFits,
        dec: &mut Decider,
    ) -> Result<(RationalSplineSurface, Option<Rational>), ImportError> {
        let input = OffsetInput {
            basis: decimal_parameters(self.strip, dec)?,
            distance: self.distance,
            target,
        };
        let fit = offsets.extended_fit(input, face, dec)?;
        Ok((
            self.revolution.sweep_fit(fit.net(), dec)?,
            Some(fit.error_upper_mm().clone()),
        ))
    }
}

fn offset_fit_error(face: &crate::Face, error: &Refusal) -> ImportError {
    refused(
        face,
        format!("the offset fit did not certify: {}", error.detail),
    )
}

fn offset_net(fit: &OffsetCertificate) -> (RationalSplineSurface, Option<Rational>) {
    (fit.net().clone(), Some(fit.error_upper_mm().clone()))
}

#[derive(PartialEq, Eq)]
struct OffsetInput {
    basis: RationalSplineSurface,
    distance: Rational,
    target: Rational,
}

impl OffsetFits {
    pub(super) fn refund_work(&mut self) {
        for cached in &mut self.fits {
            cached.paid = false;
        }
    }

    pub(crate) fn has_refusal(&self) -> bool {
        self.refused.is_some()
    }

    /// Whether the first pass left something for the extended pass: a
    /// refused offset fit it may retry, or a closed rim it reads.
    pub(crate) fn wants_retry(&self) -> bool {
        self.refused.is_some() || self.closed_rim.is_some()
    }

    pub(crate) fn has_closed_rim(&self) -> bool {
        self.closed_rim.is_some()
    }

    pub(super) fn record_rim(
        &mut self,
        face: &str,
        boundary: usize,
        use_index: usize,
        error: &ImportError,
    ) {
        self.closed_rim = Some((face.to_owned(), boundary, use_index, error.clone()));
    }

    pub(super) fn failed_rim(
        &self,
        face: &str,
        boundary: usize,
        use_index: usize,
    ) -> Option<&ImportError> {
        self.closed_rim
            .as_ref()
            .and_then(|(key, row, slot, error)| {
                (key == face && *row == boundary && *slot == use_index).then_some(error)
            })
    }

    pub(super) fn prepare_retry(&mut self, dec: &mut Decider) -> Result<bool, ImportError> {
        if catallax_numbers::operation_work_left() == Some(0) {
            return Ok(false);
        }
        let Some(refusal) = &self.refused else {
            return Ok(false);
        };
        if self.fits.iter().any(|cached| cached.input == refusal.input) {
            return Ok(true);
        }
        if let Some((revolution, distance)) = refusal.source.offset_revolution(dec)? {
            self.prepared = PreparedMeridian::new(Box::new(revolution), distance, dec)?
                .map(|prepared| (refusal.source.clone(), prepared));
            return Ok(self.prepared.is_some());
        }
        Ok(refusal.adaptive_eligible)
    }

    fn replay<'a>(
        cached: &'a mut CachedFit,
        dec: &mut Decider,
    ) -> Result<&'a OffsetCertificate, Refusal> {
        if !cached.paid && cached.work != 0 {
            dec.charge_work(cached.work)?;
            cached.paid = true;
        }
        Ok(&cached.fit)
    }

    fn replay_revolution(
        &mut self,
        revolution: &crate::recognize::Revolution,
        distance: &Rational,
        target: &Rational,
        dec: &mut Decider,
    ) -> Result<Option<&OffsetCertificate>, ImportError> {
        let (degrees, counts) = revolution.sweep_shape();
        let plausible = |cached: &CachedFit| {
            let input = &cached.input;
            cached.legacy
                && &input.distance == distance
                && &input.target == target
                && input.basis.degrees() == degrees
                && input.basis.control_count() == counts
        };
        if !self.fits.iter().any(plausible) {
            return Ok(None);
        }
        let input = OffsetInput {
            basis: decimal_parameters(revolution.clone().surface(dec)?.geometry, dec)?,
            distance: distance.clone(),
            target: target.clone(),
        };
        let Some(cached) = self
            .fits
            .iter_mut()
            .find(|cached| plausible(cached) && cached.input == input)
        else {
            return Ok(None);
        };
        Ok(Some(Self::replay(cached, dec)?))
    }

    fn spline_fit(
        &mut self,
        face: &crate::Face,
        source: &crate::geometry_source::RetainedGeometry,
        basis_entity: crate::geometry_source::EntityId,
        input: OffsetInput,
        extended: bool,
        dec: &mut Decider,
    ) -> Result<(RationalSplineSurface, Option<Rational>), ImportError> {
        if extended {
            return self.extended_fit(input, face, dec).map(offset_net);
        }

        // Legacy admission always performs and charges the original fit in
        // face order, regardless of any proof retained for an extended pass.
        let before = catallax_numbers::current_operation_work().used;
        let mut adaptive_eligible = false;
        let fit = fit_offset(
            &input.basis,
            &input.distance,
            &input.target,
            |basis, distance, target, dec| {
                n::surface::certified_global_offset(
                    basis,
                    distance,
                    target,
                    &mut adaptive_eligible,
                    dec,
                )
            },
            dec,
        );
        match fit {
            Ok(fit) => {
                let result = offset_net(&fit);
                if !self.fits.iter().any(|cached| cached.input == input) {
                    let work = catallax_numbers::current_operation_work()
                        .used
                        .saturating_sub(before);
                    self.fits.push(CachedFit {
                        input,
                        fit,
                        work,
                        paid: false,
                        legacy: true,
                    });
                }
                Ok(result)
            }
            Err(error) => {
                let message = offset_fit_error(face, &error);
                let may_retry = adaptive_eligible
                    || (!input.distance.is_zero()
                        && matches!(source.is_revolution_basis(basis_entity), Ok(true)))
                    || self.fits.iter().any(|cached| cached.input == input);
                // The admission pass drops this body's cache if no retry remains.
                self.refused = may_retry.then(|| LegacyRefusal {
                    source: source.clone(),
                    input,
                    error,
                    adaptive_eligible,
                });
                Err(message)
            }
        }
    }

    fn take_meridian(
        &mut self,
        source: &crate::geometry_source::RetainedGeometry,
    ) -> Option<PreparedMeridian> {
        if self
            .prepared
            .as_ref()
            .is_some_and(|(retained, _)| retained == source)
        {
            self.prepared.take().map(|(_, prepared)| prepared)
        } else {
            None
        }
    }

    fn extended_fit(
        &mut self,
        input: OffsetInput,
        face: &crate::Face,
        dec: &mut Decider,
    ) -> Result<&OffsetCertificate, ImportError> {
        if let Some(index) = self.fits.iter().position(|cached| cached.input == input) {
            return Ok(Self::replay(&mut self.fits[index], dec)?);
        }
        if let Some((prior, error)) = &self.failed_adaptive
            && prior == &input
        {
            return Err(offset_fit_error(face, error));
        }
        let fitter = match self.refused.as_ref().filter(|prior| prior.input == input) {
            Some(prior) if !prior.adaptive_eligible => {
                return Err(offset_fit_error(face, &prior.error));
            }
            Some(_) => n::surface::certified_adaptive_offset,
            None => n::surface::certified_offset,
        };
        let before = catallax_numbers::current_operation_work().used;
        let fit = match fit_offset(&input.basis, &input.distance, &input.target, fitter, dec) {
            Ok(fit) => fit,
            Err(error) => {
                let refusal = offset_fit_error(face, &error);
                self.failed_adaptive = Some((input, error));
                return Err(refusal);
            }
        };
        let work = catallax_numbers::current_operation_work()
            .used
            .saturating_sub(before);
        let index = self.fits.len();
        self.fits.push(CachedFit {
            input,
            fit,
            work,
            paid: true,
            legacy: false,
        });
        Ok(&self.fits[index].fit)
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
            let target = &options.tolerance_mm / &Rational::from_i64(OFFSET_SHARE);
            if let Some(prepared) = offsets.take_meridian(retained) {
                prepared.fit(face, target, offsets, dec)?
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
                use crate::geometry_source::OffsetBasis;
                match basis {
                    OffsetBasis::Spline { geometry, entity } => {
                        let input = OffsetInput {
                            basis: decimal_parameters(geometry, dec)?,
                            distance,
                            target,
                        };
                        offsets.spline_fit(face, retained, entity, input, extended, dec)?
                    }
                    OffsetBasis::Revolution(revolution) => {
                        if let Some(fit) =
                            offsets.replay_revolution(&revolution, &distance, &target, dec)?
                        {
                            offset_net(fit)
                        } else {
                            let prepared = PreparedMeridian::new(revolution, distance, dec)?
                                .ok_or_else(|| refused(
                                    face,
                                    "the revolution offset needs a certified meridian strip and nonzero distance",
                                ))?;
                            prepared.fit(face, target, offsets, dec)?
                        }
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

/// Called after exact extraction at the active knots: the outer rows of
/// this clamped net are its boundary curves, not the STEP net's raw rows.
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
        family: SplineFamily,
        previous: Option<&ImportError>,
        native: &mut Vec<NumericalNativeTrim>,
        dec: &mut Decider,
    ) -> Result<([[Rational; 2]; 2], bool), ImportError> {
        let mut interval = edge.parameters.clone();
        interval.sort();
        // The u/v ends at the low and high parameter.
        let ends = if edge.parameters[0] == interval[0] {
            vertex_uv
        } else {
            [vertex_uv[1], vertex_uv[0]]
        };
        let seam_candidate =
            family == SplineFamily::Extended && self.winds(edge) && self.near_closed_seam(ends[0]);
        if !seam_candidate && let Some(error) = previous {
            return Err(error.clone());
        }
        let range = interval.each_ref().map(f64_of);
        let binary64 = binary64_curve(&edge.curve)?;
        let (ends, winding) = if seam_candidate {
            let lifted = match self.rim_ends(face, edge, binary64.as_ref(), range, ends, dec) {
                Ok(lifted) => lifted,
                Err(error) => return Err(previous.cloned().unwrap_or(error)),
            };
            let axis = (0..2).find(|&axis| lifted[0][axis].total_cmp(&lifted[1][axis]).is_ne());
            (lifted, axis)
        } else {
            (ends, None)
        };
        if winding.is_none()
            && let Some(error) = previous
        {
            return Err(error.clone());
        }
        let tolerance = f64_of(&options.tolerance_mm);
        let drop_limit = tolerance / DROP_SHARE as f64;
        let fit_limit = tolerance / FIT_SHARE as f64;
        let mut bind = |curve: BSplineCurve| {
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
            if first == &interval[0] {
                [low, high]
            } else {
                [high, low]
            }
        };
        if let Some(axis) = winding {
            return Ok((
                bind(self.rim_curve(edge, &interval, axis, ends, fit_limit, dec)?),
                true,
            ));
        }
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
                    if family != SplineFamily::Legacy {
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
                let worst = if family != SplineFamily::Legacy {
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
            return Ok((bind(curve), false));
        }
        Err(refused(face, failure))
    }

    /// Whether an edge may be a rim round this carrier: a closed edge on a
    /// carrier whose end rows meet.
    pub(super) fn winds(&self, edge: &n::NumericalEdge) -> bool {
        edge.vertices[0] == edge.vertices[1]
            && matches!(edge.curve, Curve::Circle(_))
            && (self.closed[0] ^ self.closed[1])
    }

    fn near_closed_seam(&self, uv: [f64; 2]) -> bool {
        let min = [self.domain.min.x, self.domain.min.y];
        let max = [self.domain.max.x, self.domain.max.y];
        (0..2).any(|axis| {
            let near = 1e-6 * (max[axis] - min[axis]);
            self.closed[axis] && (uv[axis] - min[axis] <= near || max[axis] - uv[axis] <= near)
        })
    }

    /// The u/v ends of a closed edge whose vertex lies on the seam of a
    /// closed carrier, at its low and high parameter. The edge leaves the
    /// vertex on one side of the seam and comes back on the same side, or
    /// on the other side when it runs once round the carrier. Each end is
    /// put on the side the edge is on just inside it. Admission measures the
    /// whole use, so a wrong side is refused there.
    fn rim_ends(
        &self,
        face: &crate::Face,
        edge: &n::NumericalEdge,
        binary64: Option<&Curve64>,
        [lo, hi]: [f64; 2],
        mut ends: [[f64; 2]; 2],
        dec: &mut Decider,
    ) -> Result<[[f64; 2]; 2], ImportError> {
        let (min, max) = (
            [self.domain.min.x, self.domain.min.y],
            [self.domain.max.x, self.domain.max.y],
        );
        dec.charge_work(2)?;
        let step = (hi - lo) / 16.0;
        let mut inner = [[0.0; 2]; 2];
        for (slot, t) in [lo + step, hi - step].into_iter().enumerate() {
            let p = edge_point(&edge.curve, binary64, t, dec)?;
            let Some((uv, _)) = self.drop(p, None) else {
                return Err(refused(
                    face,
                    format!("edge {} has no point drop", edge.key),
                ));
            };
            inner[slot] = uv;
        }
        for axis in 0..2 {
            if !self.closed[axis] {
                continue;
            }
            for slot in 0..2 {
                let mut uv = ends[slot];
                uv[axis] = if inner[slot][axis] - min[axis] < max[axis] - inner[slot][axis] {
                    min[axis]
                } else {
                    max[axis]
                };
                ends[slot] = self.inside(uv);
            }
        }
        Ok(ends)
    }

    /// Lift one circle at constant chart height. Each cubic Bézier span has
    /// ordered controls, and the two exact end controls differ by one period:
    /// the resulting pcurve has winding +1 or -1, independently of sampling.
    /// Quarter- and midpoint distances guide subdivision, not the winding test.
    fn rim_curve(
        &self,
        edge: &n::NumericalEdge,
        interval: &[Rational; 2],
        axis: usize,
        ends: [[f64; 2]; 2],
        limit: f64,
        dec: &mut Decider,
    ) -> Result<BSplineCurve, ImportError> {
        const CELLS: i64 = 1024;
        let range = interval.each_ref().map(f64_of);
        let increasing = ends[0][axis] < ends[1][axis];
        let exact_ends = [usize::from(!increasing), usize::from(increasing)]
            .map(|i| &self.exact_domain[axis][i]);
        let [first, last] = exact_ends.map(f64_of);
        let level = ends[0][1 - axis];
        let chart = |u: f64| if axis == 0 { [u, level] } else { [level, u] };
        let height = exact(level)?;
        let point = |u: Rational| {
            let v = height.clone();
            let [u, v] = if axis == 0 { [u, v] } else { [v, u] };
            Point3::new(u.into(), v.into(), Real::zero())
        };
        let mut knots = vec![interval[0].clone(); 4];
        let mut controls = vec![point(exact_ends[0].clone())];
        let mut stack = vec![(0, CELLS, first, last)];
        while let Some((i, j, a, d)) = stack.pop() {
            dec.charge_work(1)?;
            let parameter = |s: f64| {
                range[0] + (range[1] - range[0]) * (i as f64 + s * (j - i) as f64) / CELLS as f64
            };
            let dropped = |s: f64, dec: &mut Decider| -> Result<f64, ImportError> {
                let p = edge_point(&edge.curve, None, parameter(s), dec)?;
                self.drop(p, Some(chart(a + (d - a) * s)))
                    .map(|(uv, _)| uv[axis])
                    .ok_or_else(|| unsupported("no point drop on a circular rim"))
            };
            // Interpolate the two interior samples in the cubic Bernstein basis.
            let e = 27.0 * (dropped(1.0 / 3.0, dec)? - a) - (d - a);
            let f = 27.0 * (dropped(2.0 / 3.0, dec)? - a) - 8.0 * (d - a);
            let b = a + (2.0 * e - f) / 18.0;
            let c = a + (2.0 * f - e) / 18.0;
            let monotone = if increasing {
                a <= b && b <= c && c <= d
            } else {
                a >= b && b >= c && c >= d
            };
            let mut gap = None;
            if monotone {
                for s in [0.25, 0.5, 0.75] {
                    let r = 1.0 - s;
                    let u = r * r * r * a + 3.0 * r * s * (r * b + s * c) + s * s * s * d;
                    let p = edge_point(&edge.curve, None, parameter(s), dec)?;
                    let distance = distance(self.point(chart(u))?, p);
                    if distance > limit {
                        gap = Some((s, u, distance));
                        break;
                    }
                }
            }
            if !monotone || gap.is_some() {
                if j - i == 1 {
                    let failure = if let Some((s, u, distance)) = gap {
                        format!(
                            "metric error {distance:e} mm exceeds {limit:e} mm at t={}, uv={:?}",
                            parameter(s),
                            chart(u)
                        )
                    } else {
                        format!("nonmonotone chart controls {a}, {b}, {c}, {d}")
                    };
                    return Err(unsupported(&format!(
                        "circular edge {} span [{}, {}]: {failure}",
                        edge.key,
                        parameter(0.0),
                        parameter(1.0)
                    )));
                }
                let mid = (i + j) / 2;
                let u = dropped(0.5, dec)?;
                stack.push((mid, j, u, d));
                stack.push((i, mid, a, u));
                continue;
            }
            let b = exact(b)?;
            let c = exact(c)?;
            if [&b, &c]
                .iter()
                .any(|&q| q < &self.exact_domain[axis][0] || q > &self.exact_domain[axis][1])
            {
                return Err(unsupported(
                    "a circular lift leaves its exact chart interval",
                ));
            }
            controls.push(point(b));
            controls.push(point(c));
            let end = if j == CELLS {
                exact_ends[1].clone()
            } else {
                exact(d)?
            };
            controls.push(point(end));
            let fraction = Rational::from_ratio(j, CELLS).expect("positive subdivision count");
            let t = &interval[0] + &((&interval[1] - &interval[0]) * fraction);
            knots.extend(std::iter::repeat_n(t, if j == CELLS { 4 } else { 3 }));
        }
        if full_turn_axis(
            &controls,
            self.exact_domain.each_ref().map(|row| row.each_ref()),
            dec,
        )? != Some(axis)
        {
            return Err(unsupported(
                "the circular lift does not span exactly one chart turn",
            ));
        }
        let weights = vec![Real::one(); controls.len()];
        Ok(BSplineCurve::new(3, knots, controls, weights, dec)?)
    }

    /// Joins two rims that run round a closed carrier into one loop, with a
    /// derived seam between their vertices, as the analytic family joins
    /// the rims of a cylinder. Each rim is one closed edge whose vertex lies
    /// on the carrier's seam, and the two run opposite ways. The seam's
    /// curve is the carrier's own end row, so its two uses differ by the
    /// carrier's width. Any other pair of loops is left as it is.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn join_rims(
        &self,
        definition: &mut n::NumericalDefinition,
        loops: &mut Vec<Vec<n::NumericalTrim>>,
        solid: &Solid,
        face: &crate::Face,
        repairs: &mut Vec<NumericalTopologyRepair>,
        native: &mut Vec<NumericalNativeTrim>,
        dec: &mut Decider,
    ) -> Result<(), ImportError> {
        if loops.len() != 2 || loops.iter().any(|boundary| boundary.len() != 1) {
            return Ok(());
        }
        dec.charge_work(1)?;
        let first = loops[0][0].clone();
        let second = loops[1][0].clone();
        let rims = [
            &definition.edges[first.edge],
            &definition.edges[second.edge],
        ];
        if rims.iter().any(|edge| edge.vertices[0] != edge.vertices[1]) {
            return Ok(());
        }
        let Some(axis) =
            (0..2).find(|&axis| self.closed[axis] && first.uv[0][axis] != first.uv[1][axis])
        else {
            return Ok(());
        };
        let other = 1 - axis;
        let mut span = [first.uv[0][axis].clone(), first.uv[1][axis].clone()];
        span.sort();
        if span != self.exact_domain[axis]
            || first.uv[1][axis] != second.uv[0][axis]
            || second.uv[1][axis] != first.uv[0][axis]
            || first.uv[0][other] != first.uv[1][other]
            || second.uv[0][other] != second.uv[1][other]
            || first.uv[0][other] == second.uv[0][other]
        {
            return Err(refused(
                face,
                "rims round a closed carrier must run opposite ways from one seam",
            ));
        }
        // The carrier's first row along the closed parameter.
        let [nu, nv] = self.source.control_count();
        let row: Vec<usize> = if axis == 0 {
            (0..nv).collect()
        } else {
            (0..nu).map(|i| i * nv).collect()
        };
        // Equal end controls alone do not identify a rational seam. Their
        // weights must yield the same parameterization on both sides.
        let stride = if axis == 0 { (nu - 1) * nv } else { nv - 1 };
        let weights = self.source.weights();
        for &i in &row {
            dec.charge_work(1)?;
            if &weights[i] * &weights[stride] != &weights[i + stride] * &weights[0] {
                return Err(refused(
                    face,
                    "opposite rational chart rows have different seam parameters",
                ));
            }
        }
        let curve = RationalSplineCurve::new(
            self.source.degrees()[other],
            self.source.knots()[other].to_vec(),
            row.iter()
                .map(|&at| self.source.controls()[at].clone())
                .collect(),
            row.iter()
                .map(|&at| self.source.weights()[at].clone())
                .collect(),
            dec,
        )?
        .to_curve(dec)?;
        let vertices = [rims[0].vertices[0], rims[1].vertices[0]];
        let parameters = [first.uv[1][other].clone(), second.uv[0][other].clone()];
        let key = format!("derived:{}:periodic-seam", face.name);
        repairs.push(NumericalTopologyRepair {
            solid: solid.name.clone(),
            face: face.name.clone(),
            source_rim_edges: rims.map(|edge| edge.key.clone()),
            source_vertices: vertices.map(|v| definition.vertices[v].key.clone()),
            derived_seam_edge: key.clone(),
            method: "paired_spline_seam/1".into(),
        });
        let seam = definition.edges.len();
        definition.edges.push(n::NumericalEdge {
            key: key.clone(),
            curve: Curve::BSpline(curve),
            parameters: parameters.clone(),
            vertices,
        });
        // The second rim is now the third use of the one loop.
        for trim in native.iter_mut() {
            if trim.face == face.name && trim.boundary == 1 && trim.use_index == 0 {
                trim.boundary = 0;
                trim.use_index = 2;
            }
        }
        let mut interval = parameters;
        interval.sort();
        for (use_index, across) in [(1, &first.uv[1][axis]), (3, &first.uv[0][axis])] {
            let at = |along: &Rational| {
                let mut uv = [Rational::zero(), Rational::zero()];
                uv[axis] = across.clone();
                uv[other] = along.clone();
                let [u, v] = uv;
                Point3::new(u.into(), v.into(), Rational::zero().into())
            };
            native.push(NumericalNativeTrim {
                face: face.name.clone(),
                boundary: 0,
                use_index,
                edge: key.clone(),
                curve: BSplineCurve::new(
                    1,
                    vec![
                        interval[0].clone(),
                        interval[0].clone(),
                        interval[1].clone(),
                        interval[1].clone(),
                    ],
                    vec![at(&interval[0]), at(&interval[1])],
                    vec![Real::one(); 2],
                    dec,
                )?,
                tag: CopyTag::Independent,
            });
        }
        *loops = vec![vec![
            first.clone(),
            n::NumericalTrim {
                tag: CopyTag::Independent,
                edge: seam,
                sense: Sense::Same,
                uv: [first.uv[1].clone(), second.uv[0].clone()],
            },
            second.clone(),
            n::NumericalTrim {
                tag: CopyTag::Independent,
                edge: seam,
                sense: Sense::Reversed,
                uv: [second.uv[1].clone(), first.uv[0].clone()],
            },
        ]];
        Ok(())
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

/// The binary64 chart of an analytic cylinder: u is the angle from the
/// reference direction and v the height along the axis, as the kernel's
/// cylinder has them. It proposes the u/v curve of a spline edge on a
/// cylindrical face. Admission measures the use again.
pub(super) struct CylinderChart {
    origin: [f64; 3],
    axes: [[f64; 3]; 3],
    radius: f64,
}

impl CylinderChart {
    pub(super) fn new(frame: &crate::Placement, radius: &Rational) -> Result<Self, ImportError> {
        let unit = |v: [f64; 3]| {
            let length = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            (length.is_finite() && length > 0.0)
                .then(|| v.map(|x| x / length))
                .ok_or_else(|| unsupported("a cylinder frame has no binary64 form"))
        };
        let z = unit(frame.axis.each_ref().map(f64_of))?;
        let cross = |a: [f64; 3], b: [f64; 3]| {
            [
                a[1] * b[2] - a[2] * b[1],
                a[2] * b[0] - a[0] * b[2],
                a[0] * b[1] - a[1] * b[0],
            ]
        };
        let y = unit(cross(z, frame.ref_dir.each_ref().map(f64_of)))?;
        let x = cross(y, z);
        Ok(Self {
            origin: frame.origin.each_ref().map(f64_of),
            axes: [x, y, z],
            radius: f64_of(radius),
        })
    }

    /// The angle in (-pi, pi], the height and the distance from the wall.
    fn drop(&self, point: [f64; 3]) -> ([f64; 2], f64) {
        let [x, y, z] = self.axes.map(|axis| {
            (0..3)
                .map(|i| (point[i] - self.origin[i]) * axis[i])
                .sum::<f64>()
        });
        ([y.atan2(x), z], (x.hypot(y) - self.radius).abs())
    }

    fn point(&self, [u, v]: [f64; 2]) -> [f64; 3] {
        let [x, y, z] = &self.axes;
        let (sin, cos) = u.sin_cos();
        std::array::from_fn(|i| self.origin[i] + self.radius * (cos * x[i] + sin * y[i]) + v * z[i])
    }

    /// The u/v curve of one use of a spline edge, at the edge's own
    /// parameter, and its u/v ends in traversal order.
    ///
    /// The declared points are those of the use's two vertices in traversal
    /// order, the first already on the branch of the use before it. The
    /// curve starts there and follows the edge round the cylinder; the
    /// second point is moved by whole turns onto the branch the edge
    /// arrives on. Both are the curve's end controls exactly, so the face's
    /// u/v loop closes.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn trim(
        &self,
        face: &crate::Face,
        boundary: usize,
        use_index: usize,
        edge: &n::NumericalEdge,
        declared: [[Rational; 2]; 2],
        sense: Sense,
        options: &n::NumericalOptions,
        native: &mut Vec<NumericalNativeTrim>,
        dec: &mut Decider,
    ) -> Result<[[Rational; 2]; 2], ImportError> {
        use std::f64::consts::TAU;

        let mut interval = edge.parameters.clone();
        interval.sort();
        let first = if sense == Sense::Same {
            &edge.parameters[0]
        } else {
            &edge.parameters[1]
        };
        let ascending = first == &interval[0];
        let range = interval.each_ref().map(f64_of);
        let binary64 = binary64_curve(&edge.curve)?;
        let tolerance = f64_of(&options.tolerance_mm);
        let drop_limit = tolerance / DROP_SHARE as f64;
        let fit_limit = tolerance / FIT_SHARE as f64;
        let [start, end] = declared.each_ref().map(|uv| uv.each_ref().map(f64_of));
        let mut failure = "no u/v curve was fitted".to_owned();
        for density in DENSITIES {
            let ts = samples(&edge.curve, range, density);
            dec.charge_work(ts.len() as u64)?;
            // The use's samples from its first vertex to its second, each
            // angle on the branch of the one before.
            let last = ts.len() - 1;
            let mut uvs = vec![[0.0; 2]; ts.len()];
            let mut previous = start[0];
            let mut end_gap = 0.0f64;
            for step in 0..ts.len() {
                let at = if ascending { step } else { last - step };
                let p = edge_point(&edge.curve, binary64.as_ref(), ts[at], dec)?;
                let (mut uv, gap) = self.drop(p);
                if step == 0 || step == last {
                    // The edge's own end may drop beside its vertex's point.
                    let vertex = if step == 0 { start } else { end };
                    end_gap = end_gap.max(distance(self.point(uv), self.point(vertex)));
                    uv = vertex;
                } else if gap > drop_limit {
                    return Err(refused(
                        face,
                        format!("edge {} lies {gap:e} mm from the cylinder", edge.key),
                    ));
                }
                uv[0] += TAU * ((previous - uv[0]) / TAU).round();
                previous = uv[0];
                uvs[at] = uv;
            }
            let arrived = if ascending { uvs[last] } else { uvs[0] };
            let turns = ((arrived[0] - end[0]) / TAU).round();
            if edge.vertices[0] == edge.vertices[1] && turns != 0.0 {
                return Err(refused(
                    face,
                    format!(
                        "closed edge {} winds round the cylinder and needs a paired seam",
                        edge.key
                    ),
                ));
            }
            let scale = uvs
                .iter()
                .flat_map(|uv| [(uv[0] - start[0]).abs(), (uv[1] - start[1]).abs()])
                .fold(TAU, f64::max);
            let data: Vec<Vector3> = uvs
                .iter()
                .map(|uv| Vector3::new(uv[0], uv[1], 0.0))
                .collect();
            let mut chosen = None;
            for share in UV_SHARES {
                let Ok(fit) = approximate_within_at(&data, &ts, 3, share * scale, ts.len()) else {
                    continue;
                };
                let mut worst = 0.0f64;
                for pair in ts.windows(2) {
                    let t = 0.5 * (pair[0] + pair[1]);
                    let uv = fit
                        .curve
                        .evaluate_point(t)
                        .map_err(|_| unsupported("a u/v fit does not evaluate"))?;
                    let on_edge = edge_point(&edge.curve, binary64.as_ref(), t, dec)?;
                    let (dropped, _) = self.drop(on_edge);
                    worst = worst.max(distance(self.point([uv.x, uv.y]), self.point(dropped)));
                }
                if worst <= fit_limit + end_gap {
                    chosen = Some(fit);
                    break;
                }
                failure = format!("edge {}: the u/v fit is {worst:e} mm off", edge.key);
            }
            let Some(fit) = chosen else {
                continue;
            };
            let mut arrival = declared[1].clone();
            if turns != 0.0 {
                arrival[0] = &arrival[0] + &(&turn() * &exact(turns)?);
            }
            let ends = if ascending {
                [declared[0].clone(), arrival.clone()]
            } else {
                [arrival.clone(), declared[0].clone()]
            };
            native.push(NumericalNativeTrim {
                face: face.name.clone(),
                boundary,
                use_index,
                edge: edge.key.clone(),
                curve: exact_uv_between(&fit.curve, &interval, ends, dec)?,
                tag: CopyTag::FittedCylinder,
            });
            return Ok([declared[0].clone(), arrival]);
        }
        Err(refused(face, failure))
    }
}

/// The exact u/v curve of a binary64 fit over an edge's parameter interval:
/// its end knots are the edge's exact end parameters, its end controls are
/// the given u/v ends, and its weights are one.
fn exact_uv_between(
    fit: &Curve64,
    interval: &[Rational; 2],
    ends: [[Rational; 2]; 2],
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
    let controls = fit.control_points();
    let last = controls.len() - 1;
    let [low, high] = ends;
    let mut ends = [Some(low), Some(high)];
    let mut points = Vec::with_capacity(controls.len());
    for (i, control) in controls.iter().enumerate() {
        let [u, v] = match i {
            0 => ends[0].take().expect("one first control"),
            i if i == last => ends[1].take().expect("one last control"),
            _ => {
                let p = control.euclidean();
                [exact(p.x)?, exact(p.y)?]
            }
        };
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

#[cfg(test)]
fn p22_offset_basis(
    face: &crate::Face,
    extended: bool,
    dec: &mut Decider,
) -> (RationalSplineSurface, Rational) {
    use crate::geometry_source::OffsetBasis;

    let crate::Surface::Retained(source) = &face.surface else {
        panic!("the fixture must retain its offset surface");
    };
    let (basis, distance) = source
        .offset_basis(&face.loops, extended, dec)
        .unwrap()
        .unwrap();
    let basis = match basis {
        OffsetBasis::Spline { geometry, .. } => geometry,
        OffsetBasis::Revolution(revolution) => revolution.surface(dec).unwrap().geometry,
        OffsetBasis::Other => panic!("the fixture must have a spline offset basis"),
    };
    (decimal_parameters(basis, dec).unwrap(), distance)
}

#[test]
fn p22_staggered_complete_ellipses_refuse_the_derived_generator() {
    let paired = fixtures::elliptical_extrusion::SOURCE
        .replace(
            "#33=EDGE_LOOP('',(#27,#28,#29,#30));",
            "#33=EDGE_LOOP('',(#27));\n#60=EDGE_LOOP('',(#29));\n#61=FACE_BOUND('',#60,.T.);",
        )
        .replace("'curved side',(#36)", "'curved side',(#36,#61)");
    let read_wall = |step: &str| {
        let mut file = p22_offset_file(step);
        let solid = &mut file.solids[0];
        solid.faces.retain(|f| f.name == "#39");
        assert_eq!(solid.faces.len(), 1);
        definition(
            solid,
            &mut Vec::new(),
            &mut SplineParts::default(),
            &n::NumericalOptions::default(),
            Some((SplineFamily::Extended, &mut OffsetFits::default())),
            &mut Decider::default(),
        )
    };
    let admit = |step| {
        n::build_surface(
            read_wall(step).unwrap(),
            n::NumericalOptions::default(),
            &mut Decider::default(),
        )
    };
    assert_eq!(admit(&paired).unwrap().counts().edges, 3);
    let staggered = paired.replace(
        "#4=CARTESIAN_POINT('',(-2.,0.,3.));",
        "#4=CARTESIAN_POINT('',(0.,1.,3.));",
    );
    let error = admit(&staggered).expect_err("staggered rim anchors");
    assert_eq!(error.code, "numerical.invalid-trim");
    assert!(error.detail.contains("share one generatrix"), "{error:?}");
}

#[test]
fn p22_staggered_complete_ellipses_refuse_the_authored_generator() {
    let aligned = fixtures::elliptical_extrusion::SOURCE
        .replace(",2.,1.);", ",1.,0.5);")
        .replace("(-2.,0.,", "(-1.,0.,");
    let mut file = p22_offset_file(&aligned);
    let solid = &mut file.solids[0];
    solid.faces.retain(|f| f.name == "#39");
    let options = n::NumericalOptions {
        tolerance_mm: Rational::parse("0.001").unwrap(),
        ..n::NumericalOptions::default()
    };
    let mut dec = Decider::default();
    let mut wall = definition(
        solid,
        &mut Vec::new(),
        &mut SplineParts::default(),
        &options,
        Some((SplineFamily::Extended, &mut OffsetFits::default())),
        &mut dec,
    )
    .unwrap();
    n::build_surface(wall.clone(), options.clone(), &mut dec).unwrap();

    let q = |s| Rational::parse(s).unwrap();
    let height = q("3");
    let upper = wall
        .vertices
        .iter()
        .position(|v| v.position[2] == height)
        .unwrap();
    wall.vertices[upper].position = ["-0.999998", "0.001", "3"].map(q);
    let stagger = q("0.002");
    for edge in &mut wall.edges {
        match &mut edge.curve {
            Curve::Line(line) => {
                let [a, b] = edge.vertices.map(|i| &wall.vertices[i].position);
                // Connect the two anchors, not three times their displacement.
                line.origin = point(a);
                line.dir = vector(&std::array::from_fn(|i| &b[i] - &a[i]));
                edge.parameters = [Rational::zero(), Rational::one()];
            }
            Curve::Ellipse(_) if edge.vertices == [upper; 2] => {
                for parameter in &mut edge.parameters {
                    *parameter = &*parameter - &stagger;
                }
            }
            _ => {}
        }
    }
    for uv in wall.faces[0]
        .loops
        .iter_mut()
        .flatten()
        .flat_map(|trim| &mut trim.uv)
    {
        if uv[1] == height {
            uv[0] = &uv[0] - &stagger;
        }
    }
    let error = n::build_surface(wall, options, &mut dec).expect_err("staggered rim anchors");
    assert_eq!(error.code, "numerical.invalid-trim");
    assert!(error.detail.contains("share one generatrix"), "{error:?}");
}

#[test]
fn p22_interior_anchor_hole_keeps_its_first_fit_refusal() {
    let q = Rational::from_i64;
    let mut dec = Decider::default();
    // Four sides of a closed prism. A closed circular hole with a single
    // vertex in the interior of the first chart is not a rim on its seam.
    let ring = [(1, 0), (0, 1), (-1, 0), (0, -1), (1, 0)];
    let controls = ring
        .into_iter()
        .flat_map(|(x, y)| [0, 1].map(|z| [q(x), q(y), q(z)]))
        .collect();
    let source = RationalSplineSurface::new(
        [1, 1],
        [
            [0, 0, 1, 2, 3, 4, 4].map(q).to_vec(),
            [0, 0, 1, 1].map(q).to_vec(),
        ],
        [5, 2],
        controls,
        vec![q(1); 10],
        &dec,
    )
    .unwrap();
    let carrier = binary64_carrier(source, &mut dec).unwrap();
    let f = p22_offset_file(include_str!(
        "../../../tests/fixtures/offset-spline-ridge.step"
    ));
    let face = &f.solids[0].faces[0];
    let half = Rational::from_ratio(1, 2).unwrap();
    let hole = n::NumericalEdge {
        key: "interior-hole".into(),
        vertices: [0, 0],
        parameters: [q(0), turn()],
        curve: Curve::Circle(Circle {
            center: point(&[-half.clone(), half.clone(), half]),
            normal: vector(&[q(0), q(0), q(1)]),
            ref_dir: vector(&[q(1), q(0), q(0)]),
            radius_sq: q(1).into(),
        }),
    };
    let fit = |extended, previous, dec: &mut Decider| {
        carrier.trim(
            face,
            0,
            0,
            &hole,
            [[0.5, 0.5]; 2],
            Sense::Same,
            &Default::default(),
            extended,
            previous,
            &mut Vec::new(),
            dec,
        )
    };
    let first = fit(SplineFamily::Legacy, None, &mut dec).unwrap_err();
    let mut cache = OffsetFits::default();
    cache.record_rim(&face.name, 0, 0, &first);
    let (retry, work) = catallax_numbers::with_operation_budget(1, || {
        fit(
            SplineFamily::Extended,
            cache.failed_rim(&face.name, 0, 0),
            &mut dec,
        )
    });
    let (ImportError::Numerical(first), Err(ImportError::Numerical(retry))) = (first, retry) else {
        panic!("expected the original geometric refusal");
    };
    assert!(first.detail.contains("interior-hole"), "{first:?}");
    assert_eq!((retry.code, retry.detail), (first.code, first.detail));
    assert_eq!(work.used, 0);
}

#[test]
fn p22_unclamped_equal_rows_do_not_close_the_active_boundaries() {
    for axis in 0..2 {
        let mut dec = Decider::default();
        let q = Rational::from_i64;
        let uniform = (0..7).map(q).collect();
        let linear = vec![q(0), q(0), q(1), q(1)];
        let (degrees, knots, count) = if axis == 0 {
            ([2, 1], [uniform, linear], [4, 2])
        } else {
            ([1, 2], [linear, uniform], [2, 4])
        };
        let mut points = Vec::new();
        for u in 0..count[0] {
            for v in 0..count[1] {
                let ij = [u, v];
                points.push([q([0, 1, -1, 0][ij[axis]]), q(0), q(ij[1 - axis] as i64)]);
            }
        }
        let net =
            RationalSplineSurface::new(degrees, knots, count, points, vec![q(1); 8], &dec).unwrap();
        let carrier = binary64_carrier(net, &mut dec).unwrap();
        let controls = carrier.source.controls();
        let last = if axis == 0 {
            (count[0] - 1) * count[1]
        } else {
            count[1] - 1
        };
        assert_eq!(&controls[0][0] - &controls[last][0], q(1));
        assert!(
            !carrier.closed[axis],
            "distinct active boundaries cannot support a periodic seam"
        );
    }
}

#[cfg(test)]
fn p22_refunded_carrier(build: impl FnOnce() -> Carrier) -> Carrier {
    let mut carrier = None;
    let _: Result<(), ()> = catallax_numbers::refund_on_refusal(|| {
        carrier = Some(build());
        Err(())
    });
    carrier.unwrap()
}

#[cfg(test)]
fn p22_global_fit_work(face: &crate::Face, tolerance: &Rational, budget: u64) -> u64 {
    let (basis, distance) = p22_offset_basis(face, false, &mut Decider::default());
    let target = tolerance / &Rational::from_i64(OFFSET_SHARE);
    let (fit, work) = catallax_numbers::with_operation_budget(budget, || {
        n::surface::certified_global_offset(
            &basis,
            distance,
            &target,
            &mut false,
            &mut Decider::default(),
        )
    });
    fit.unwrap();
    assert!(work.used > 0);
    work.used
}

#[cfg(test)]
fn p22_carrier_work_without_fit(
    face: &crate::Face,
    net: &RationalSplineSurface,
    budget: u64,
) -> u64 {
    catallax_numbers::with_operation_budget(budget, || {
        let mut dec = Decider::default();
        p22_offset_basis(face, true, &mut dec);
        binary64_carrier(net.clone(), &mut dec).unwrap();
    })
    .1
    .used
}

#[cfg(test)]
#[test]
fn p22_offset_carrier_reuses_fit_across_distinct_face_trims() {
    use catallax_numbers::with_operation_budget;

    let ridge = include_str!("../../../tests/fixtures/offset-spline-ridge.step");
    let mut spline = String::new();
    let rows = [0, 2, 4, 8, 10, 12]
        .into_iter()
        .zip([0, 0, 0, 0, 1, 3])
        .enumerate()
        .map(|(i, (u, crease))| {
            let ids = [0, 4, 8, 12].map(|v| {
                let id = 200 + 4 * i + v / 4;
                let z = u * (v / 4) + 3 * crease;
                let (u, v) = (3 * u, 3 * v);
                spline.push_str(&format!("#{id}=CARTESIAN_POINT('',({u}.,{v}.,{z}.));\n"));
                format!("#{id}")
            });
            format!("({})", ids.join(","))
        })
        .collect::<Vec<_>>()
        .join(",");
    spline.push_str(&format!(
        "#83=B_SPLINE_SURFACE_WITH_KNOTS('',3,3,({rows}),.UNSPECIFIED.,.F.,.F.,.F.,(4,2,4),(4,4),(0.,0.5,1.),(0.,1.),.UNSPECIFIED.);"
    ));
    let ridge = ridge
        .lines()
        .find(|line| line.starts_with("#83="))
        .map(|line| {
            ridge
                .replace(line, &spline)
                .replace("#83,1.,.F.", "#83,4.5,.F.")
                .replace(
                    "#144=ADVANCED_FACE('right',(#138),#143",
                    "#144=ADVANCED_FACE('right',(#138),#84",
                )
        })
        .unwrap();
    let mut dec = Decider::default();
    let bytes = ridge.as_bytes();
    let source = crate::tolerant::read_step(
        bytes,
        &crate::sha256_hex(bytes),
        Default::default(),
        &mut dec,
    )
    .unwrap();
    let file = source.definition(&mut dec).unwrap();
    let solid = &file.solids[0];
    let first = solid.faces.iter().find(|face| face.name == "#151").unwrap();
    let second = solid.faces.iter().find(|face| face.name == "#144").unwrap();
    assert_ne!(first.loops, second.loops);

    let options = n::NumericalOptions {
        tolerance_mm: Rational::from_ratio(9, 25).unwrap(),
        vertex_tolerance_mm: None,
    };
    let mut offsets = OffsetFits::default();
    let mut fit = |face, extended, budget| {
        with_operation_budget(budget, || {
            carrier(
                solid,
                face,
                &options,
                &mut Vec::new(),
                extended,
                &mut offsets,
                &mut Decider::default(),
            )
        })
    };
    assert!(fit(first, false, 10_000_000).0.is_err());
    let (first, fresh_work) = fit(first, true, 100_000_000);
    let first = first.unwrap().unwrap();
    let (reused, work) = fit(second, true, fresh_work.used / 2);
    assert_eq!(reused.unwrap().unwrap().source, first.source);
    assert_eq!(work.refunded, 0);
    assert_eq!(
        work.used,
        p22_carrier_work_without_fit(second, &first.source, fresh_work.used / 2)
    );
}

#[cfg(test)]
fn p22_revolution_offset_step(profile_y: u8) -> String {
    let ridge = include_str!("../../../tests/fixtures/offset-spline-ridge.step");
    let basis = ridge.lines().find(|line| line.starts_with("#83=")).unwrap();
    ridge
        .replace(
            basis,
            &format!(
                "#200=CARTESIAN_POINT('',(0.,0.,0.));\n\
                 #201=CARTESIAN_POINT('',(1.,0.,0.));\n\
                 #202=CARTESIAN_POINT('',(1.,{profile_y}.,1.));\n\
                 #203=B_SPLINE_CURVE_WITH_KNOTS('',1,(#201,#202),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.);\n\
                 #204=AXIS1_PLACEMENT('',#200,$);\n\
                 #83=SURFACE_OF_REVOLUTION('',#203,#204);",
            ),
        )
        .replace("#83,1.,.F.", "#83,0.01,.F.")
        .replace(
            "#144=ADVANCED_FACE('right',(#138),#143,.T.);",
            "#205=OFFSET_SURFACE('',#83,0.01,.F.);\n\
             #144=ADVANCED_FACE('right',(#138),#205,.T.);",
        )
}

#[cfg(test)]
fn p22_direct_and_revolution_offset_step() -> String {
    p22_revolution_offset_step(0).replace(
        "#84=OFFSET_SURFACE('',#83,0.01,.F.);",
        "#206=CARTESIAN_POINT('',(1.,1.,0.));\n\
         #207=CARTESIAN_POINT('',(1.,1.,1.));\n\
         #208=B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#201,#202),(#206,#207)),.UNSPECIFIED.,.F.,.F.,.F.,(2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.);\n\
         #84=OFFSET_SURFACE('',#208,0.01,.F.);",
    )
}

#[cfg(test)]
fn p22_offset_file(step: &str) -> crate::StepFile {
    let mut dec = Decider::default();
    let bytes = step.as_bytes();
    crate::tolerant::read_step(
        bytes,
        &crate::sha256_hex(bytes),
        Default::default(),
        &mut dec,
    )
    .unwrap()
    .definition(&mut dec)
    .unwrap()
}

#[cfg(test)]
#[path = "../../../../catallax-topology/tests/common/periodic.rs"]
mod periodic_fixture;
#[cfg(test)]
#[path = "../../../../catallax-topology/tests/common/winding.rs"]
mod winding_fixture;

#[cfg(test)]
fn offset_and_winding_step() -> (String, String) {
    let mut dec = Decider::default();
    let body = n::build(
        periodic_fixture::bore(),
        n::NumericalOptions::default(),
        &mut dec,
    )
    .unwrap();
    let written = catallax_step::numerical::build(&body, &Default::default(), &mut dec).unwrap();
    let mut step = std::str::from_utf8(written.bytes()).unwrap().to_owned();
    let by_name = |name: &str| step.lines().find(|row| row.contains(name)).unwrap();
    let by_id = |key: &str| {
        step.lines()
            .find(|row| row.split_once('=').unwrap_or_default().0 == key)
            .unwrap()
    };
    let refs = |line: &str| {
        line.split('#')
            .skip(2)
            .map(|tail| {
                format!(
                    "#{}",
                    tail.split(|c: char| !c.is_ascii_digit()).next().unwrap()
                )
            })
            .collect::<Vec<_>>()
    };
    let plane = by_name("=ADVANCED_FACE('f2',").to_owned();
    let wall = by_name("=ADVANCED_FACE('bore-wall',").to_owned();
    let offset_face = plane.split_once('=').unwrap().0.to_owned();
    let [bound, cylinder] = <[_; 2]>::try_from(refs(&wall)).unwrap();
    let bound_row = by_id(&bound);
    let loop_row = by_id(&refs(bound_row)[0]);
    let coedges = refs(loop_row);
    let rim = format!(
        "{}=EDGE_LOOP('',({}));",
        loop_row.split_once('=').unwrap().0,
        coedges[0]
    );
    let far_bound = format!(
        "#1000=EDGE_LOOP('',({}));\n#1001=FACE_OUTER_BOUND('',#1000,.T.);\n",
        coedges[2]
    );
    step = step
        .replace(loop_row, &rim)
        .replace(
            &wall,
            &wall
                .replace(&format!("({bound})"), &format!("({bound},#1001)"))
                .replace(&cylinder, "#1002"),
        )
        .replace(
            &plane,
            &plane.replace(refs(&plane).last().unwrap(), "#1034"),
        );
    let mut geometry = far_bound;
    let mut ring = Vec::new();
    for (i, [x, y]) in winding_fixture::RING.into_iter().enumerate() {
        let a = 1003 + 2 * i;
        let b = a + 1;
        ring.push(format!("(#{a},#{b})"));
        geometry.push_str(&format!(
            "#{a}=CARTESIAN_POINT('',({x},{y},0.));\n#{b}=CARTESIAN_POINT('',({x},{y},1.));\n"
        ));
    }
    geometry.push_str(&format!(
        "#1002=B_SPLINE_SURFACE_WITH_KNOTS('',3,1,({}),.UNSPECIFIED.,.F.,.F.,.F.,(4,3,3,3,4),(2,2),(0.,1.,2.,3.,4.),(0.,1.),.UNSPECIFIED.);\n",
        ring.join(",")
    ));
    geometry.push_str(
        "#1029=CARTESIAN_POINT('',(-2.,-1.9,0.));\n\
         #1030=CARTESIAN_POINT('',(-2.,-1.9,1.));\n\
         #1031=CARTESIAN_POINT('',(2.,-1.9,0.));\n\
         #1032=CARTESIAN_POINT('',(2.,-1.9,1.));\n\
         #1033=B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#1029,#1030),(#1031,#1032)),.UNSPECIFIED.,.F.,.F.,.F.,(2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.);\n\
         #1034=OFFSET_SURFACE('',#1033,0.1,.F.);\n",
    );
    step.insert_str(step.rfind("ENDSEC;").unwrap(), &geometry);
    (step, offset_face)
}

#[test]
fn p22_review_refunded_offset_fits_are_charged_on_the_next_admission() {
    use catallax_numbers::with_operation_budget;

    let (step, offset_face) = offset_and_winding_step();
    let valid = p22_offset_file(&step);
    let parsed =
        crate::geometry_source::ParsedStep::read(step.as_bytes(), &mut Decider::default()).unwrap();
    let options = n::NumericalOptions::default();
    let admit = |file, family, offsets: &mut OffsetFits, limit| {
        with_operation_budget(limit, || {
            super::admit_definition(
                &mut super::super::EdgeCap::of_the_checker(),
                file,
                Some((&parsed, family, offsets)),
                parsed.source_sha256(),
                ImportRefusal::NotSolid {
                    detail: "the offset requires numerical admission".into(),
                },
                &options,
                true,
                None,
                &mut Decider::default(),
            )
        })
    };
    let ample = 100_000_000;
    let mut legacy = OffsetFits::default();
    let (result, work) = admit(&valid, SplineFamily::Legacy, &mut legacy, ample);
    assert!(result.is_err());
    assert!(legacy.has_closed_rim(), "{result:?}");
    assert!(work.refunded > 0 && work.used == 0);
    let face = valid.solids[0]
        .faces
        .iter()
        .find(|face| face.name == offset_face)
        .unwrap();
    let fit_work = p22_global_fit_work(face, &options.tolerance_mm, ample);

    let mut reference = OffsetFits::default();
    assert!(
        admit(&valid, SplineFamily::Legacy, &mut reference, ample)
            .0
            .is_err()
    );
    let [fit] = &mut reference.fits[..] else {
        panic!("the offset must certify before the ordinary winding attempt refuses");
    };
    fit.paid = true;
    let (valid_body, without_fit) = admit(&valid, SplineFamily::Extended, &mut reference, ample);
    assert!(valid_body.is_ok(), "{valid_body:?}");
    let short = without_fit.used + fit_work - 1;
    for _ in 0..2 {
        let (result, work) = admit(&valid, SplineFamily::Extended, &mut legacy, short);
        assert!(result.is_err(), "the body admitted with a refunded fit");
        assert_eq!(work.used, 0);
    }
    let (body, committed) = admit(&valid, SplineFamily::Extended, &mut legacy, ample);
    assert!(body.is_ok(), "{body:?}");
    assert!(committed.used >= without_fit.used + fit_work);

    let mut open_shell = valid.clone();
    open_shell.solids[0].faces.remove(0);
    let mut extended = OffsetFits::default();
    assert!(
        admit(&open_shell, SplineFamily::Legacy, &mut extended, ample)
            .0
            .is_err()
    );
    extended.fits.clear();
    let (_, refunded) = admit(&open_shell, SplineFamily::Extended, &mut extended, ample);
    assert!(refunded.refunded > 0 && refunded.used == 0);
    assert_eq!(extended.fits.len(), 1);
    let (result, work) = admit(&valid, SplineFamily::Extended, &mut extended, short);
    assert!(
        result.is_err(),
        "the body admitted with a refunded extended fit"
    );
    assert_eq!(work.used, 0);
    let (body, work) = admit(&valid, SplineFamily::Extended, &mut extended, ample);
    assert!(body.is_ok(), "{body:?}");
    assert!(work.used >= without_fit.used + fit_work);
}

#[cfg(test)]
use crate::numerical::{periodic_fixture, unit_circle};

#[cfg(test)]
fn offset_and_winding_step() -> (String, String) {
    let mut dec = Decider::default();
    let body = n::build(
        periodic_fixture::bore(),
        n::NumericalOptions::default(),
        &mut dec,
    )
    .unwrap();
    let written = catallax_step::numerical::build(&body, &Default::default(), &mut dec).unwrap();
    let mut step = std::str::from_utf8(written.bytes()).unwrap().to_owned();
    let by_name = |name: &str| step.lines().find(|row| row.contains(name)).unwrap();
    let by_id = |key: &str| {
        step.lines()
            .find(|row| row.split_once('=').unwrap_or_default().0 == key)
            .unwrap()
    };
    let refs = |line: &str| {
        line.split('#')
            .skip(2)
            .map(|tail| {
                format!(
                    "#{}",
                    tail.split(|c: char| !c.is_ascii_digit()).next().unwrap()
                )
            })
            .collect::<Vec<_>>()
    };
    let plane = by_name("=ADVANCED_FACE('f2',").to_owned();
    let wall = by_name("=ADVANCED_FACE('bore-wall',").to_owned();
    let offset_face = plane.split_once('=').unwrap().0.to_owned();
    let [bound, cylinder] = <[_; 2]>::try_from(refs(&wall)).unwrap();
    let bound_row = by_id(&bound);
    let loop_row = by_id(&refs(bound_row)[0]);
    let coedges = refs(loop_row);
    let rim = format!(
        "{}=EDGE_LOOP('',({}));",
        loop_row.split_once('=').unwrap().0,
        coedges[0]
    );
    let far_bound = format!(
        "#1000=EDGE_LOOP('',({}));\n#1001=FACE_OUTER_BOUND('',#1000,.T.);\n",
        coedges[2]
    );
    step = step
        .replace(loop_row, &rim)
        .replace(
            &wall,
            &wall
                .replace(&format!("({bound})"), &format!("({bound},#1001)"))
                .replace(&cylinder, "#1002"),
        )
        .replace(
            &plane,
            &plane.replace(refs(&plane).last().unwrap(), "#1034"),
        );
    let mut geometry = far_bound;
    let mut ring = Vec::new();
    for (i, [x, y]) in unit_circle::RING.into_iter().enumerate() {
        let a = 1003 + 2 * i;
        let b = a + 1;
        ring.push(format!("(#{a},#{b})"));
        geometry.push_str(&format!(
            "#{a}=CARTESIAN_POINT('',({x},{y},0.));\n#{b}=CARTESIAN_POINT('',({x},{y},1.));\n"
        ));
    }
    geometry.push_str(&format!(
        "#1002=B_SPLINE_SURFACE_WITH_KNOTS('',3,1,({}),.UNSPECIFIED.,.F.,.F.,.F.,(4,3,3,3,4),(2,2),(0.,1.,2.,3.,4.),(0.,1.),.UNSPECIFIED.);\n",
        ring.join(",")
    ));
    geometry.push_str(
        "#1029=CARTESIAN_POINT('',(-2.,-1.9,0.));\n\
         #1030=CARTESIAN_POINT('',(-2.,-1.9,1.));\n\
         #1031=CARTESIAN_POINT('',(2.,-1.9,0.));\n\
         #1032=CARTESIAN_POINT('',(2.,-1.9,1.));\n\
         #1033=B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#1029,#1030),(#1031,#1032)),.UNSPECIFIED.,.F.,.F.,.F.,(2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.);\n\
         #1034=OFFSET_SURFACE('',#1033,0.1,.F.);\n",
    );
    step.insert_str(step.rfind("ENDSEC;").unwrap(), &geometry);
    (step, offset_face)
}

#[test]
fn p22_review_refunded_offset_fits_are_charged_on_the_next_admission() {
    use catallax_numbers::with_operation_budget;

    let (step, offset_face) = offset_and_winding_step();
    let valid = p22_offset_file(&step);
    let parsed =
        crate::geometry_source::ParsedStep::read(step.as_bytes(), &mut Decider::default()).unwrap();
    let options = n::NumericalOptions::default();
    let admit = |file, family, offsets: &mut OffsetFits, limit| {
        with_operation_budget(limit, || {
            super::admit_definition(
                &mut super::super::EdgeCap::of_the_checker(),
                file,
                Some((&parsed, family, offsets)),
                parsed.source_sha256(),
                ImportRefusal::NotSolid {
                    detail: "the offset requires numerical admission".into(),
                },
                &options,
                true,
                None,
                &mut Decider::default(),
            )
        })
    };
    let ample = 100_000_000;
    let mut legacy = OffsetFits::default();
    let (result, work) = admit(&valid, SplineFamily::Legacy, &mut legacy, ample);
    assert!(result.is_err());
    assert!(legacy.has_closed_rim(), "{result:?}");
    assert!(work.refunded > 0 && work.used == 0);
    let face = valid.solids[0]
        .faces
        .iter()
        .find(|face| face.name == offset_face)
        .unwrap();
    let fit_work = p22_global_fit_work(face, &options.tolerance_mm, ample);

    let mut reference = OffsetFits::default();
    assert!(
        admit(&valid, SplineFamily::Legacy, &mut reference, ample)
            .0
            .is_err()
    );
    let [fit] = &mut reference.fits[..] else {
        panic!("the offset must certify before the ordinary winding attempt refuses");
    };
    fit.paid = true;
    let (valid_body, without_fit) = admit(&valid, SplineFamily::Extended, &mut reference, ample);
    assert!(valid_body.is_ok(), "{valid_body:?}");
    let short = without_fit.used + fit_work - 1;
    for _ in 0..2 {
        let (result, work) = admit(&valid, SplineFamily::Extended, &mut legacy, short);
        assert!(result.is_err(), "the body admitted with a refunded fit");
        assert_eq!(work.used, 0);
    }
    let (body, committed) = admit(&valid, SplineFamily::Extended, &mut legacy, ample);
    assert!(body.is_ok(), "{body:?}");
    assert!(committed.used >= without_fit.used + fit_work);

    let mut open_shell = valid.clone();
    open_shell.solids[0].faces.remove(0);
    let mut extended = OffsetFits::default();
    assert!(
        admit(&open_shell, SplineFamily::Legacy, &mut extended, ample)
            .0
            .is_err()
    );
    extended.fits.clear();
    let (_, refunded) = admit(&open_shell, SplineFamily::Extended, &mut extended, ample);
    assert!(refunded.refunded > 0 && refunded.used == 0);
    assert_eq!(extended.fits.len(), 1);
    let (result, work) = admit(&valid, SplineFamily::Extended, &mut extended, short);
    assert!(
        result.is_err(),
        "the body admitted with a refunded extended fit"
    );
    assert_eq!(work.used, 0);
    let (body, work) = admit(&valid, SplineFamily::Extended, &mut extended, ample);
    assert!(body.is_ok(), "{body:?}");
    assert!(work.used >= without_fit.used + fit_work);
}

#[cfg(test)]
#[test]
fn p22_declined_meridian_retry_surfaces_deadline_after_refund() {
    use catallax_numbers::{TestDeadline, TestDeadlinePoint, with_operation_budget};

    let step = p22_revolution_offset_step(1);
    let file = p22_offset_file(&step);
    let parsed =
        crate::geometry_source::ParsedStep::read(step.as_bytes(), &mut Decider::default()).unwrap();
    let solid = &file.solids[0];
    let face = solid.faces.iter().find(|face| face.name == "#151").unwrap();
    let options = n::NumericalOptions {
        tolerance_mm: Rational::from_ratio(1, 10).unwrap(),
        vertex_tolerance_mm: None,
    };
    let mut offsets = OffsetFits::default();
    let (legacy, _) = with_operation_budget(50_000, || {
        carrier(
            solid,
            face,
            &options,
            &mut Vec::new(),
            false,
            &mut offsets,
            &mut Decider::default(),
        )
    });
    assert!(legacy.is_err());
    assert!(offsets.has_refusal());

    let mut retry = |dec: &mut Decider| {
        with_operation_budget(50_000, || {
            super::admit_definition(
                &mut super::super::EdgeCap::of_the_checker(),
                &file,
                Some((&parsed, SplineFamily::Adaptive, &mut offsets)),
                parsed.source_sha256(),
                ImportRefusal::NotSolid {
                    detail: "the skew profile needs a meridian certificate".into(),
                },
                &options,
                true,
                None,
                dec,
            )
        })
    };
    let (ordinary, work) = retry(&mut Decider::default());
    assert!(matches!(
        ordinary,
        Err(ImportError::Source(ImportRefusal::NotSolid { .. }))
    ));
    assert_eq!(work.used, 0);
    assert!(work.refunded > 0 && !work.exhausted);

    let clock = TestDeadline::after(TestDeadlinePoint::Enclosure, 2);
    let mut dec = Decider::default();
    dec.set_deadline(Some(clock.instant()));
    let (expired, work) = retry(&mut dec);
    clock.assert_expired();
    assert!(
        matches!(expired, Err(ImportError::Numerical(error)) if error.code == "numbers.deadline")
    );
    assert_eq!(work.used, 0);
    assert!(work.refunded > 0 && !work.exhausted);
}

#[cfg(test)]
#[test]
fn p22_collapsed_legacy_offset_is_ineligible_for_retry() {
    use catallax_numbers::with_operation_budget;

    let step = p22_direct_and_revolution_offset_step().replace(
        "#205=OFFSET_SURFACE('',#83,0.01,.F.);",
        "#209=B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#201,#201),(#206,#207)),.UNSPECIFIED.,.F.,.F.,.F.,(2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.);\n\
         #205=OFFSET_SURFACE('',#209,0.01,.F.);",
    );
    let file = p22_offset_file(&step);
    let solid = &file.solids[0];
    let plane = solid.faces.iter().find(|face| face.name == "#151").unwrap();
    let collapsed = solid.faces.iter().find(|face| face.name == "#144").unwrap();
    let options = n::NumericalOptions {
        tolerance_mm: Rational::from_ratio(1, 10).unwrap(),
        vertex_tolerance_mm: None,
    };
    let mut offsets = OffsetFits::default();
    with_operation_budget(100_000, || {
        let mut build = |face| {
            carrier(
                solid,
                face,
                &options,
                &mut Vec::new(),
                false,
                &mut offsets,
                &mut Decider::default(),
            )
        };
        assert!(build(plane).unwrap().is_some());
        let Err(ImportError::Numerical(error)) = build(collapsed) else {
            panic!("the collapsed offset must refuse");
        };
        assert!(error.detail.contains("normal"), "{error:?}");
        assert!(!offsets.has_refusal());
        assert!(!offsets.prepare_retry(&mut Decider::default()).unwrap());
    });
}

#[cfg(test)]
#[test]
fn p22_offset_carrier_replays_legacy_revolution_once() {
    use catallax_numbers::{current_operation_work, with_operation_budget};

    let file = p22_offset_file(&p22_revolution_offset_step(1));
    let solid = &file.solids[0];
    let first = solid.faces.iter().find(|face| face.name == "#151").unwrap();
    let second = solid.faces.iter().find(|face| face.name == "#144").unwrap();
    assert_ne!(first.loops, second.loops);
    let options = n::NumericalOptions {
        tolerance_mm: Rational::one(),
        vertex_tolerance_mm: None,
    };
    let build = |face, extended, offsets: &mut OffsetFits| {
        carrier(
            solid,
            face,
            &options,
            &mut Vec::new(),
            extended,
            offsets,
            &mut Decider::default(),
        )
    };
    let budget = 100_000_000;
    let (uncached, _) =
        with_operation_budget(budget, || build(first, true, &mut OffsetFits::default()));
    assert!(uncached.is_err(), "the skew profile has no meridian strip");

    let fit_work = p22_global_fit_work(first, &options.tolerance_mm, budget);
    let mut offsets = OffsetFits::default();
    let mut refunded_legacy = |face| {
        let (legacy, refunded) = with_operation_budget(budget, || {
            p22_refunded_carrier(|| build(face, false, &mut offsets).unwrap().unwrap())
        });
        assert_eq!(refunded.used, 0);
        assert!(refunded.refunded >= fit_work);
        legacy
    };
    let legacy = refunded_legacy(first);
    assert_eq!(refunded_legacy(second).source, legacy.source);
    assert_eq!(offsets.fits.len(), 1);

    let ((first_work, other_trim_work), _) = with_operation_budget(budget, || {
        let replay = build(first, true, &mut offsets).unwrap().unwrap();
        let first_work = current_operation_work().used;
        let other_trim = build(second, true, &mut offsets).unwrap().unwrap();
        let other_trim_work = current_operation_work().used - first_work;

        assert_eq!(replay.source, legacy.source);
        assert_eq!(other_trim.source, legacy.source);
        (first_work, other_trim_work)
    });
    assert_eq!(
        first_work,
        fit_work + 1 + p22_carrier_work_without_fit(first, &legacy.source, budget),
        "first replay pays for the fit and one deadline checkpoint"
    );
    assert_eq!(
        other_trim_work,
        p22_carrier_work_without_fit(second, &legacy.source, budget)
    );
}

#[cfg(test)]
#[test]
fn p22_revolution_reuses_matching_direct_certificate() {
    use catallax_numbers::{current_operation_work, with_operation_budget};

    // The authored plane is exactly the cylinder's unit tangent strip.
    // Its angular degree and control count cannot match the cylinder's sweep.
    let step = p22_direct_and_revolution_offset_step();
    let file = p22_offset_file(&step);
    let solid = &file.solids[0];
    let direct = solid.faces.iter().find(|face| face.name == "#151").unwrap();
    let revolved = solid.faces.iter().find(|face| face.name == "#144").unwrap();
    let options = n::NumericalOptions {
        tolerance_mm: Rational::one(),
        vertex_tolerance_mm: None,
    };
    let build = |face, extended, offsets: &mut OffsetFits| {
        carrier(
            solid,
            face,
            &options,
            &mut Vec::new(),
            extended,
            offsets,
            &mut Decider::default(),
        )
    };
    let budget = 100_000_000;
    let (cold, cold_work) =
        with_operation_budget(budget, || build(revolved, true, &mut OffsetFits::default()));
    let cold = cold.unwrap().unwrap();
    let fit_work = p22_global_fit_work(direct, &options.tolerance_mm, budget);
    assert_eq!(cold_work.refunded, 0);
    let ((legacy, direct_work), _) = with_operation_budget(budget, || {
        let mut offsets = OffsetFits::default();
        let legacy = p22_refunded_carrier(|| build(direct, false, &mut offsets).unwrap().unwrap());
        let refunded = current_operation_work();
        assert_eq!(refunded.used, 0);
        assert!(refunded.refunded >= fit_work);

        let replay = build(direct, true, &mut offsets).unwrap().unwrap();
        let direct_work = current_operation_work().used;
        assert_eq!(replay.source, legacy.source);
        let carrier = build(revolved, true, &mut offsets).unwrap().unwrap();
        assert_eq!(carrier.source, cold.source);
        assert_eq!(
            current_operation_work().used - direct_work,
            cold_work.used - fit_work
        );
        (legacy, direct_work)
    });
    assert_eq!(
        direct_work,
        fit_work + 1 + p22_carrier_work_without_fit(direct, &legacy.source, budget),
        "first replay pays for the fit and one deadline checkpoint"
    );
}
