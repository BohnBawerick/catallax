//! Finite rational tensor-product B-spline definitions and certified chart jets.
//!
//! Controls remain exact definitions. A represented face additionally needs
//! regularity, joins, finite trims and its correspondence certificate.

use std::sync::{Arc, OnceLock};

use catallax_numbers::transfer::{self, Codec, Reader, Registry, Writer};
use catallax_numbers::{Ball, Decider, Rational, Real, Refusal, Sign};

use crate::spline_tools::RationalPoint;
use crate::{Isometry, Point3, Pose, math};
pub(crate) use controls::ControlNumber;
use controls::Controls;

mod area;
mod controls;
mod curve;
mod surface;
pub use curve::{BSplineCurve, BSplineCurveJet, PatchRow, SplineBoundary, SplineCurveParameter};
pub use surface::SpanPolynomialEvaluator;

fn validate_axis(
    degree: usize,
    knots: &[Rational],
    n: usize,
    dec: &Decider,
) -> Result<(), Refusal> {
    if degree == 0
        || degree >= n
        || n.checked_add(degree).and_then(|x| x.checked_add(1)) != Some(knots.len())
    {
        return Err(invalid("invalid degree or expanded knot count"));
    }
    for pair in knots.windows(2) {
        dec.check_deadline()?;
        if pair[0] > pair[1] {
            return Err(invalid("knot vector is not nondecreasing"));
        }
    }
    if knots[degree] >= knots[n] {
        return Err(invalid("zero-width active knot domain"));
    }
    if !knots[..=degree].iter().all(|x| x == &knots[degree])
        || !knots[n..].iter().all(|x| x == &knots[n])
    {
        return Err(invalid("finite spline endpoints must be clamped"));
    }
    if knots[degree + 1] == knots[degree] || knots[n - 1] == knots[n] {
        return Err(invalid(
            "endpoint knot multiplicity exceeds degree plus one",
        ));
    }
    let mut multiplicity = 0;
    let mut previous = None;
    for knot in &knots[degree + 1..n] {
        multiplicity = if previous == Some(knot) {
            multiplicity + 1
        } else {
            1
        };
        if multiplicity > degree {
            return Err(invalid("discontinuous internal knot"));
        }
        previous = Some(knot);
    }
    Ok(())
}

fn validate_points(points: &[Point3], dec: &mut Decider) -> Result<(), Refusal> {
    points
        .iter()
        .try_for_each(|point| math::validate_point(point, dec))
}

/// The least weight, and whether all are the same.
fn validate_weights(weights: &[Real], dec: &mut Decider) -> Result<(Rational, bool), Refusal> {
    let mut minimum: Option<Rational> = None;
    for weight in weights {
        dec.check_deadline()?;
        math::validate(weight, dec)?;
        math::positive(weight, "shapes.bspline-weight", dec)?;
        let lower = positive_weight_bound(weight, dec)?;
        minimum = Some(match minimum {
            Some(old) => old.min(lower),
            None => lower,
        });
    }
    let constant = weights[1..].iter().all(|w| w.same_definition(&weights[0]));
    Ok((minimum.expect("validated nonempty control net"), constant))
}

#[derive(catallax_numbers::Transfer)]
struct HomogeneousData {
    controls: Vec<Point3>,
    weights: Arc<[Real]>,
    lower: Rational,
    constant: bool,
}

fn validate_homogeneous(net: &[[Real; 4]], dec: &mut Decider) -> Result<HomogeneousData, Refusal> {
    let mut controls = Vec::with_capacity(net.len());
    let mut weights = Vec::with_capacity(net.len());
    let mut minimum: Option<Rational> = None;
    for [x, y, z, w] in net {
        dec.check_deadline()?;
        math::validate(w, dec)?;
        math::positive(w, "shapes.bspline-weight", dec)?;
        let lower = positive_weight_bound(w, dec)?;
        minimum = Some(minimum.map_or_else(|| lower.clone(), |old| old.min(lower.clone())));
        let point = Point3::new(x / w, y / w, z / w);
        math::validate_point(&point, dec)?;
        controls.push(point);
        weights.push(w.clone());
    }
    let constant = weights[1..].iter().all(|w| w.same_definition(&weights[0]));
    Ok(HomogeneousData {
        controls,
        weights: weights.into(),
        lower: minimum.expect("validated nonempty homogeneous net"),
        constant,
    })
}

fn invalid(detail: impl Into<String>) -> Refusal {
    Refusal::new("shapes.bspline-data", detail)
}
fn bounds(lo: &Rational, hi: &Rational, precision: u32) -> Ball {
    Ball::from_rational(lo, precision).hull(&Ball::from_rational(hi, precision))
}
fn zero(precision: u32) -> Ball {
    Ball::from_rational(&Rational::zero(), precision)
}

fn positive_weight_bound(weight: &Real, dec: &mut Decider) -> Result<Rational, Refusal> {
    if let Some(value) = weight.rational_ref() {
        return Ok(value.clone());
    }
    let maximum = dec.policy().max_precision_bits;
    if maximum == 0 {
        return Err(Refusal::new(
            "numbers.precision-limit",
            "no spline weight precision available",
        ));
    }
    let mut precision = maximum.min(64);
    loop {
        let lower = dec.enclose_budgeted_at(weight, precision)?.lo();
        if lower.sign() == Sign::Positive {
            return Ok(lower);
        }
        if precision == maximum {
            return Err(Refusal::new(
                "numbers.geometric-gap-unproven",
                "positive spline weight lower bound unresolved within caller policy",
            ));
        }
        precision = precision.saturating_mul(2).min(maximum);
    }
}

#[derive(Clone, Debug, catallax_numbers::Transfer)]
pub(crate) struct Net<T = [Real; 4]> {
    pub(crate) degrees: [usize; 2],
    knots: [Arc<[Rational]>; 2],
    count: [usize; 2],
    controls: Vec<T>,
}

pub(crate) trait OffsetCoefficient {
    fn rational_for_offset(&self, dec: &mut Decider) -> Result<Rational, Refusal>;
}

impl OffsetCoefficient for Rational {
    fn rational_for_offset(&self, dec: &mut Decider) -> Result<Rational, Refusal> {
        dec.exact_clone(self)
    }
}

impl OffsetCoefficient for Real {
    fn rational_for_offset(&self, dec: &mut Decider) -> Result<Rational, Refusal> {
        self.rational_budgeted(dec)?.ok_or_else(|| {
            Refusal::new(
                "shapes.rational-atlas-polynomial-coefficients",
                "polynomial-bound admission needs exact rational homogeneous span coefficients",
            )
        })
    }
}

/// The knot indices at which a nonzero span begins.
fn spans(knots: &[Rational], degree: usize, count: usize) -> impl Iterator<Item = usize> + '_ {
    (degree..count).filter(move |&i| knots[i] < knots[i + 1])
}

impl Net {
    fn derivative(&self, axis: usize) -> Option<Self> {
        let degree = self.degrees[axis];
        if degree == 0 {
            return None;
        }
        let mut count = self.count;
        count[axis] -= 1;
        let scale = Real::from_rational(Rational::from_integer((degree as u64).into()));
        let mut controls = Vec::with_capacity(count[0] * count[1]);
        for u in 0..count[0] {
            for v in 0..count[1] {
                let i = if axis == 0 { u } else { v };
                let denominator = &self.knots[axis][i + degree + 1] - &self.knots[axis][i + 1];
                let a = &self.controls[u * self.count[1] + v];
                let b = &self.controls
                    [(u + usize::from(axis == 0)) * self.count[1] + v + usize::from(axis == 1)];
                controls.push(if denominator.is_zero() {
                    // A repeated-knot zero-support basis contributes nothing.
                    std::array::from_fn(|_| Real::zero())
                } else {
                    let factor = &scale / &Real::from_rational(denominator);
                    std::array::from_fn(|k| &(&b[k] - &a[k]) * &factor)
                });
            }
        }
        let mut degrees = self.degrees;
        degrees[axis] -= 1;
        let mut knots = self.knots.clone();
        knots[axis] = Arc::from(&self.knots[axis][1..self.knots[axis].len() - 1]);
        Some(Self {
            degrees,
            knots,
            count,
            controls,
        })
    }

    fn spans(&self, axis: usize) -> impl Iterator<Item = usize> + '_ {
        spans(&self.knots[axis], self.degrees[axis], self.count[axis])
    }

    fn evaluate_span<P: DeBoorParameter>(
        &self,
        span: [usize; 2],
        parameter: [P; 2],
        precision: u32,
        dec: &Decider,
        workspace: &mut [Vec<[Ball; 4]>; 2],
    ) -> Result<[Ball; 4], Refusal> {
        self.evaluate_span_about(span, parameter, None, precision, dec, workspace)
    }

    /// [`Self::evaluate_span`] of the net moved by `-c`. Each homogeneous
    /// control `(x, y, z, w)` is read as `(x - c w, ..., w)` before the
    /// evaluation, so the enclosure widths follow the distance from `c`,
    /// not from the origin. An empty `centre` takes `c` from the first
    /// control this call encloses, a point of the span's own net, and keeps
    /// it for the calls that follow.
    fn evaluate_span_about<P: DeBoorParameter>(
        &self,
        span: [usize; 2],
        parameter: [P; 2],
        mut centre: Option<&mut Option<[Ball; 3]>>,
        precision: u32,
        dec: &Decider,
        workspace: &mut [Vec<[Ball; 4]>; 2],
    ) -> Result<[Ball; 4], Refusal> {
        let [row, columns] = workspace;
        columns.clear();
        // At a clamped end one row of controls is all there is, and at a
        // corner one control, which is then read and not evaluated.
        let [across, along] = [0, 1].map(|axis| {
            let sole = parameter[axis].at().and_then(|at| {
                sole_control(&self.knots[axis], self.degrees[axis], span[axis], &at)
            });
            (
                sole,
                sole.map_or(span[axis] - self.degrees[axis]..=span[axis], |i| i..=i),
            )
        });
        let corner = across.0.is_some() && along.0.is_some();
        for j in along.1 {
            row.clear();
            for i in across.1.clone() {
                dec.check_deadline()?;
                let point = &self.controls[i * self.count[1] + j];
                let read = |value: &Real| {
                    if corner {
                        dec.ball_at(value, precision)
                    } else {
                        dec.enclose_at(value, precision)
                    }
                };
                let mut control = [
                    read(&point[0])?,
                    read(&point[1])?,
                    read(&point[2])?,
                    read(&point[3])?,
                ];
                if let Some(centre) = centre.as_deref_mut() {
                    let centre = centre.get_or_insert_with(|| {
                        let weight = control[3].mid();
                        std::array::from_fn(|axis| {
                            if weight.is_zero() {
                                Ball::from_rational(&Rational::zero(), precision)
                            } else {
                                Ball::from_rational(&(&control[axis].mid() / &weight), precision)
                            }
                        })
                    });
                    for axis in 0..3 {
                        control[axis] = &control[axis] - &(&centre[axis] * &control[3]);
                    }
                }
                row.push(control);
            }
            columns.push(de_boor(
                row,
                &self.knots[0],
                span[0],
                parameter[0],
                precision,
                dec,
            )?);
        }
        de_boor(
            columns,
            &self.knots[1],
            span[1],
            parameter[1],
            precision,
            dec,
        )
    }

    fn enclose(
        &self,
        parameter: [&Ball; 2],
        precision: u32,
        dec: &Decider,
        workspace: &mut [Vec<[Ball; 4]>; 2],
    ) -> Result<[Ball; 4], Refusal> {
        let input = parameter.map(|t| (t.lo(), t.hi()));
        let mut result: Option<[Ball; 4]> = None;
        for u in self.spans(0) {
            let ulo = input[0].0.clone().max(self.knots[0][u].clone());
            let uhi = input[0].1.clone().min(self.knots[0][u + 1].clone());
            if ulo > uhi {
                continue;
            }
            let u_parameter = bounds(&ulo, &uhi, precision);
            for v in self.spans(1) {
                let vlo = input[1].0.clone().max(self.knots[1][v].clone());
                let vhi = input[1].1.clone().min(self.knots[1][v + 1].clone());
                if vlo > vhi {
                    continue;
                }
                let v_parameter = bounds(&vlo, &vhi, precision);
                let value = self.evaluate_span(
                    [u, v],
                    [&u_parameter, &v_parameter],
                    precision,
                    dec,
                    workspace,
                )?;
                match &mut result {
                    None => result = Some(value),
                    Some(previous) => {
                        for (old, new) in previous.iter_mut().zip(value) {
                            *old = old.hull(&new);
                        }
                    }
                }
            }
        }
        result.ok_or_else(|| invalid("parameter box meets no nonzero knot span"))
    }
}

/// The one control a span has at `at`, where that is an end of it with full
/// knot multiplicity: every other basis function is zero there (Piegl and
/// Tiller, "The NURBS Book", section 2.2).
fn sole_control(knots: &[Rational], degree: usize, span: usize, at: &Rational) -> Option<usize> {
    if *at == knots[span] && knots[span + 1 - degree.max(1)] == knots[span] {
        Some(span - degree)
    } else if *at == knots[span + 1] && knots[span + degree.max(1)] == knots[span + 1] {
        Some(span)
    } else {
        None
    }
}

trait DeBoorParameter: Copy {
    const OWNED_SPAN: bool = false;
    /// The parameter, where the box is a single one.
    fn at(self) -> Option<Rational>;
    fn alpha(self, knot: &Rational, width: &Rational, precision: u32) -> Result<Ball, Refusal>;
}

impl DeBoorParameter for &Ball {
    fn at(self) -> Option<Rational> {
        let at = self.lo();
        (at == self.hi()).then_some(at)
    }
    fn alpha(self, knot: &Rational, width: &Rational, precision: u32) -> Result<Ball, Refusal> {
        (self - &Ball::from_rational(knot, precision))
            .checked_div(&Ball::from_rational(width, precision))
            .ok_or_else(|| invalid("knot denominator was not separated from zero"))
    }
}

impl DeBoorParameter for [&Rational; 2] {
    const OWNED_SPAN: bool = true;
    fn at(self) -> Option<Rational> {
        (self[0] == self[1]).then(|| self[0].clone())
    }
    fn alpha(self, knot: &Rational, width: &Rational, precision: u32) -> Result<Ball, Refusal> {
        Ok(bounds(
            &(&(self[0] - knot) / width),
            &(&(self[1] - knot) / width),
            precision,
        ))
    }
}

fn de_boor<P: DeBoorParameter>(
    values: &mut Vec<[Ball; 4]>,
    knots: &[Rational],
    span: usize,
    parameter: P,
    precision: u32,
    dec: &Decider,
) -> Result<[Ball; 4], Refusal> {
    let degree = values.len() - 1;
    let one = Ball::from_rational(&Rational::one(), precision);
    for r in 1..=degree {
        for j in (r..=degree).rev() {
            dec.check_deadline()?;
            let i = span - degree + j;
            let denominator = &knots[i + degree + 1 - r] - &knots[i];
            if denominator.sign() != Sign::Positive {
                return Err(invalid("zero-support interval in de Boor evaluation"));
            }
            let alpha = parameter.alpha(&knots[i], &denominator, precision)?;
            let complement = &one - &alpha;
            let (before, current) = values.split_at_mut(j);
            for (value, previous) in current[0].iter_mut().zip(&before[j - 1]) {
                if P::OWNED_SPAN {
                    // The exact box stays in this knot span, so every actual
                    // alpha is in [0,1]. Both the arithmetic enclosure and the
                    // control hull contain the same convex combination.
                    let result = &complement * previous + &alpha * &*value;
                    let lo = result.lo().max(previous.lo().min(value.lo()));
                    let hi = result.hi().min(previous.hi().max(value.hi()));
                    debug_assert!(lo <= hi);
                    *value = bounds(&lo, &hi, precision);
                } else {
                    *value = &complement * previous + &alpha * &*value;
                }
            }
        }
    }
    Ok(values.pop().expect("nonempty de Boor control row"))
}

#[derive(Debug)]
struct Data {
    degrees: [usize; 2],
    knots: [Arc<[Rational]>; 2],
    count: [usize; 2],
    controls: Controls,
    weights: Arc<[Real]>,
    weight_lower: Rational,
    constant_weight: bool,
    // Value, u, v, uu, uv and vv homogeneous derivative nets.
    jets: Jets,
    /// The parameters already found for points of each boundary row, which the
    /// boundary views of this surface share.
    placed: [crate::rational_patch::Placed<(usize, Real)>; 4],
}

/// A surface's homogeneous value net and its u, v, uu, uv and vv derivative
/// nets, each made on first use. A chart that is only ever placed or evaluated
/// for position does not hold the derivatives: the exact atlas of a degree-five
/// face keeps one carrier per cell, often hundreds of them. One that is only
/// drawn holds none. Each net is exact, so when it is made changes no value,
/// and a surface read back makes them again when it needs them.
#[derive(Default)]
struct Jets {
    // Filled from the start where it is not the controls times the weights.
    value: OnceLock<Net>,
    derivatives: OnceLock<[Option<Net>; 5]>,
}

// Which nets have been made is no part of the surface.
impl std::fmt::Debug for Jets {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("..")
    }
}

impl Data {
    fn spans(&self, axis: usize) -> impl Iterator<Item = usize> + '_ {
        spans(&self.knots[axis], self.degrees[axis], self.count[axis])
    }

    fn value_net(&self) -> &Net {
        // An uncharged memo on a shared surface: its fill is not counted.
        self.jets.value.get_or_init(|| {
            catallax_numbers::uncounted_memo(|| Net {
                degrees: self.degrees,
                knots: self.knots.clone(),
                count: self.count,
                controls: weighted(self.controls.points(), &self.weights),
            })
        })
    }

    /// Net `index` in value, u, v, uu, uv and vv order, or `None` where a
    /// derivative of degree zero vanishes.
    fn net(&self, index: usize) -> Option<&Net> {
        match index {
            0 => Some(self.value_net()),
            _ => self.derivatives()[index - 1].as_ref(),
        }
    }

    fn nets(&self) -> [Option<&Net>; 6] {
        std::array::from_fn(|index| self.net(index))
    }

    fn derivatives(&self) -> &[Option<Net>; 5] {
        let value = self.value_net();
        self.jets.derivatives.get_or_init(|| {
            catallax_numbers::uncounted_memo(|| {
                let u = value.derivative(0);
                let v = value.derivative(1);
                let uu = u.as_ref().and_then(|n| n.derivative(0));
                let uv = u.as_ref().and_then(|n| n.derivative(1));
                let vv = v.as_ref().and_then(|n| n.derivative(1));
                [u, v, uu, uv, vv]
            })
        })
    }
}

/// The homogeneous controls that a spline's controls and weights make. A weight of one
/// leaves a control as it is, and the two are then kept once.
fn weighted(controls: &[Point3], weights: &[Real]) -> Vec<[Real; 4]> {
    let one = Rational::one();
    let times = |x: &Real, w: &Real, plain: bool| if plain { x.clone() } else { x * w };
    controls
        .iter()
        .zip(weights)
        .map(|(p, w)| {
            let plain = w.rational_ref() == Some(&one);
            let [x, y, z] = [&p.x, &p.y, &p.z].map(|x| times(x, w, plain));
            [x, y, z, w.clone()]
        })
        .collect()
}

/// Writes the homogeneous controls of a spline: only that they are the
/// products of its controls and weights, where they are, as they always are
/// in a net not made yet.
fn write_homogeneous(
    net: Option<&Net>,
    controls: &Controls,
    weights: &[Real],
    writer: &mut Writer<'_>,
) -> Result<(), Refusal> {
    let Some(Net {
        controls: homogeneous,
        ..
    }) = net
    else {
        return true.write(writer);
    };
    let controls = controls.points();
    let one = Rational::one();
    let follows = homogeneous.len() == controls.len()
        && homogeneous.iter().zip(controls.iter().zip(weights)).all(
            |([x, y, z, w], (p, weight))| {
                let plain = weight.rational_ref() == Some(&one);
                let of = |made: &Real, own: &Real| {
                    if plain {
                        made.same_node(own)
                    } else {
                        made.is_product_of(own, weight)
                    }
                };
                w.same_node(weight) && of(x, &p.x) && of(y, &p.y) && of(z, &p.z)
            },
        );
    follows.write(writer)?;
    if !follows {
        homogeneous.write(writer)?;
    }
    Ok(())
}

fn read_homogeneous(
    controls: &Controls,
    weights: &[Real],
    reader: &mut Reader<'_>,
) -> Result<Option<Vec<[Real; 4]>>, Refusal> {
    let homogeneous = if bool::read(reader)? {
        None
    } else {
        Some(Vec::read(reader)?)
    };
    let made = homogeneous.as_ref().map_or(controls.len(), Vec::len);
    if made != controls.len() || controls.len() != weights.len() {
        return Err(transfer::invalid("spline controls and weights differ"));
    }
    Ok(homogeneous)
}

// The derivative nets, and the value net where it is the controls times the
// weights, follow from what is written.
impl Codec for Data {
    fn write(&self, writer: &mut Writer<'_>) -> Result<(), Refusal> {
        self.degrees.write(writer)?;
        self.knots.write(writer)?;
        self.count.write(writer)?;
        self.controls.write(writer)?;
        self.weights.write(writer)?;
        self.weight_lower.write(writer)?;
        self.constant_weight.write(writer)?;
        write_homogeneous(self.jets.value.get(), &self.controls, &self.weights, writer)
    }

    fn read(reader: &mut Reader<'_>) -> Result<Self, Refusal> {
        let degrees = Codec::read(reader)?;
        let knots: [Arc<[Rational]>; 2] = Codec::read(reader)?;
        let count = Codec::read(reader)?;
        let controls: Controls = Codec::read(reader)?;
        let weights: Arc<[Real]> = Codec::read(reader)?;
        let weight_lower = Codec::read(reader)?;
        let constant_weight = Codec::read(reader)?;
        let mut jets = Jets::default();
        if let Some(controls) = read_homogeneous(&controls, &weights, reader)? {
            jets.value = OnceLock::from(Net {
                degrees,
                knots: knots.clone(),
                count,
                controls,
            });
        }
        Ok(Self {
            degrees,
            knots,
            count,
            controls,
            weights,
            weight_lower,
            constant_weight,
            jets,
            placed: Default::default(),
        })
    }

    fn register(registry: &mut Registry) {
        registry.add::<Net>();
        registry.add::<Controls>();
        registry.add::<Arc<[Real]>>();
    }
}

/// Clamped unit-weight value net prepared for offset position proofs.
#[derive(Debug)]
pub struct OffsetFit(pub(crate) Net<[Rational; 3]>);

impl OffsetFit {
    pub(crate) fn from_unit_rational_spline(
        source: &crate::spline_tools::RationalSplineSurface,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let degrees = source.degrees();
        if degrees != [3; 2] {
            return Err(invalid("fitted spline carrier requires bicubic degrees"));
        }
        let knots = source.knots();
        let count = source.control_count();
        for axis in 0..2 {
            crate::spline_tools::validate_bicubic_axis(
                knots[axis],
                count[axis],
                &mut dec.exact_work(),
            )?;
        }
        let one = Rational::one();
        dec.reserve_exact_steps(source.controls().len() as u64)?;
        let mut controls = Vec::with_capacity(source.controls().len());
        for ([x, y, z], w) in source.controls().iter().zip(source.weights()) {
            dec.charge_work(1)?;
            if !dec.exact_eq(w, &one)? {
                return Err(invalid("fitted spline carrier requires unit weights"));
            }
            let [x, y, z] = [
                dec.exact_clone(x)?,
                dec.exact_clone(y)?,
                dec.exact_clone(z)?,
            ];
            controls.push([x, y, z]);
        }
        dec.reserve_exact_steps((knots[0].len() as u64).saturating_add(knots[1].len() as u64))?;
        dec.reserve_rational_copies(knots.into_iter().flatten())?;
        Ok(Self(Net {
            degrees,
            knots: knots.map(Arc::from),
            count,
            controls,
        }))
    }
}

/// Exact definition of a finite rational tensor-product B-spline surface.
///
/// Positive weights prove a positive rational denominator over every span.
/// Construction validates the representation, not regularity or injectivity.
/// Topology must also prove joins, orientation and finite-domain correspondence.
#[derive(Clone, Debug, catallax_numbers::Transfer)]
pub struct BSplineSurface {
    data: Arc<Data>,
}

/// Outward chart enclosures, with one-sided hulls at internal knots.
#[derive(Clone, Debug)]
pub struct BSplineJet {
    /// Position in millimetres.
    pub value: [Ball; 3],
    /// First derivatives in u, v order.
    pub first: [[Ball; 3]; 2],
    /// Second derivatives in uu, uv, vv order.
    pub second: [[Ball; 3]; 3],
}

impl BSplineSurface {
    /// Validates degrees, expanded knots, rectangular controls and positive weights.
    /// Controls and weights are in u-major, v-minor order.
    pub fn new(
        degrees: [usize; 2],
        knots: [Vec<Rational>; 2],
        count: [usize; 2],
        controls: Vec<Point3>,
        weights: Vec<Real>,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        validate_points(&controls, dec)?;
        Self::of_controls(degrees, knots, count, controls.into(), weights, dec)
    }

    /// The surface a file states: [`Self::new`] of short exact numbers, which are held
    /// as they are until exact work asks for the points.
    pub(crate) fn stated(
        degrees: [usize; 2],
        knots: [Vec<Rational>; 2],
        count: [usize; 2],
        controls: &[RationalPoint],
        weights: Vec<Real>,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let controls = Controls::stated(controls);
        Self::of_controls(degrees, knots, count, controls, weights, dec)
    }

    fn of_controls(
        degrees: [usize; 2],
        knots: [Vec<Rational>; 2],
        count: [usize; 2],
        controls: Controls,
        weights: Vec<Real>,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        dec.check_deadline()?;
        let size = count[0]
            .checked_mul(count[1])
            .ok_or_else(|| invalid("control-net size overflow"))?;
        if controls.len() != size || weights.len() != size {
            return Err(invalid(
                "control and weight counts do not match the rectangular net",
            ));
        }
        for axis in 0..2 {
            validate_axis(degrees[axis], &knots[axis], count[axis], dec)?;
        }
        let (weight_lower, constant_weight) = validate_weights(&weights, dec)?;
        Ok(Self::from_validated(
            degrees,
            knots.map(Arc::from),
            count,
            controls,
            weights.into(),
            weight_lower,
            constant_weight,
        ))
    }

    fn from_validated(
        degrees: [usize; 2],
        knots: [Arc<[Rational]>; 2],
        count: [usize; 2],
        controls: Controls,
        weights: Arc<[Real]>,
        weight_lower: Rational,
        constant_weight: bool,
    ) -> Self {
        Self {
            data: Arc::new(Data {
                degrees,
                knots,
                count,
                controls,
                weights,
                weight_lower,
                constant_weight,
                jets: Jets::default(),
                placed: Default::default(),
            }),
        }
    }

    fn from_net(
        net: Net,
        controls: Vec<Point3>,
        weights: Arc<[Real]>,
        weight_lower: Rational,
        constant_weight: bool,
    ) -> Self {
        let degrees = net.degrees;
        let knots = net.knots.clone();
        let count = net.count;
        Self {
            data: Arc::new(Data {
                degrees,
                knots,
                count,
                controls: controls.into(),
                weights,
                weight_lower,
                constant_weight,
                jets: Jets {
                    value: net.into(),
                    derivatives: OnceLock::new(),
                },
                placed: Default::default(),
            }),
        }
    }

    pub(crate) fn value_net(&self) -> &Net {
        self.data.value_net()
    }

    /// Tensor degrees, with no inference from control-point count.
    pub fn degrees(&self) -> [usize; 2] {
        self.data.degrees
    }
    /// Rectangular control counts in u, v order.
    pub fn control_count(&self) -> [usize; 2] {
        self.data.count
    }
    /// Exact expanded knot vectors.
    pub fn knots(&self) -> [&[Rational]; 2] {
        self.data.knots.each_ref().map(AsRef::as_ref)
    }
    /// Exact controls in u-major, v-minor order.
    pub fn controls(&self) -> &[Point3] {
        self.data.controls.points()
    }
    /// One control and its weight for a reader who does not keep them.
    pub(crate) fn read_control(&self, at: usize) -> ([ControlNumber<'_>; 3], &Real) {
        (self.data.controls.numbers(at), &self.data.weights[at])
    }
    /// Exact positive weights, one for a polynomial carrier.
    pub fn weights(&self) -> &[Real] {
        &self.data.weights
    }
    /// Whether every weight is the same, so that the surface is a polynomial
    /// spline of its controls.
    pub(crate) fn has_constant_weight(&self) -> bool {
        self.data.constant_weight
    }
    /// Cheap positive definition identity, not a negative geometry comparison.
    pub fn same_definition(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.data, &other.data)
            || (self.data.degrees == other.data.degrees
                && self.data.knots == other.data.knots
                && self.data.count == other.data.count
                && self.controls().iter().zip(other.controls()).all(|(a, b)| {
                    [&a.x, &a.y, &a.z]
                        .into_iter()
                        .zip([&b.x, &b.y, &b.z])
                        .all(|(a, b)| a.same_definition(b))
                })
                && self
                    .weights()
                    .iter()
                    .zip(other.weights())
                    .all(|(a, b)| a.same_definition(b)))
    }

    /// Whether every control and weight has a cached exact rational value.
    pub fn has_rational_definition(&self) -> bool {
        self.controls()
            .iter()
            .all(|p| p.rational_components().is_some())
            && self.weights().iter().all(|w| w.rational_ref().is_some())
    }
    /// Closed active parameter intervals.
    pub fn domain(&self) -> [[&Rational; 2]; 2] {
        std::array::from_fn(|axis| {
            [
                &self.data.knots[axis][self.data.degrees[axis]],
                &self.data.knots[axis][self.data.count[axis]],
            ]
        })
    }
    /// Ordered nonzero span intervals in the selected parameter direction.
    pub fn spans(&self, axis: usize) -> impl Iterator<Item = [&Rational; 2]> {
        self.data
            .spans(axis)
            .map(move |i| [&self.data.knots[axis][i], &self.data.knots[axis][i + 1]])
    }

    /// Control indices of each nonzero tensor span, each in u-major order.
    /// Positive weights keep a span inside the convex hull of its own controls.
    pub(crate) fn span_controls(&self) -> impl Iterator<Item = Vec<usize>> + '_ {
        let net = &self.data;
        let [p, q] = self.data.degrees;
        let columns = self.data.count[1];
        net.spans(0).flat_map(move |u| {
            net.spans(1).map(move |v| {
                (u - p..=u)
                    .flat_map(|i| (v - q..=v).map(move |j| i * columns + j))
                    .collect()
            })
        })
    }

    /// Applies an exact rigid motion, sharing unchanged knots and scalar weights.
    pub fn transformed(&self, pose: &Pose) -> Self {
        self.mapped(&Isometry::from(pose))
    }
    pub(crate) fn mapped(&self, pose: &Isometry) -> Self {
        Self::from_validated(
            self.data.degrees,
            self.data.knots.clone(),
            self.data.count,
            self.controls()
                .iter()
                .map(|p| pose.apply_point(p))
                .collect::<Vec<_>>()
                .into(),
            self.data.weights.clone(),
            self.data.weight_lower.clone(),
            self.data.constant_weight,
        )
    }

    fn check_binary_box(&self, u: &Ball, v: &Ball, dec: &Decider) -> Result<u32, Refusal> {
        dec.check_deadline()?;
        let precision = u.precision().max(v.precision());
        if precision > dec.policy().max_precision_bits {
            return Err(Refusal::new(
                "numbers.precision-limit",
                "spline chart precision exceeds caller policy",
            ));
        }
        for (parameter, domain) in [u, v].into_iter().zip(self.domain()) {
            if parameter.lo() < *domain[0] || parameter.hi() > *domain[1] {
                return Err(Refusal::new(
                    "shapes.bspline-domain",
                    "chart box leaves the finite spline domain",
                ));
            }
        }
        Ok(precision)
    }

    /// Encloses position without evaluating unrequested derivatives.
    pub fn evaluate(&self, u: &Ball, v: &Ball, dec: &Decider) -> Result<[Ball; 3], Refusal> {
        let precision = self.check_binary_box(u, v, dec)?;
        let ([value], denominator) = self.homogeneous_cover(u, v, precision, dec)?;
        cartesian(&value, &denominator)
    }

    /// Encloses both first derivatives, without evaluating second derivatives.
    pub fn derivatives(
        &self,
        u: &Ball,
        v: &Ball,
        dec: &Decider,
    ) -> Result<[[Ball; 3]; 2], Refusal> {
        let precision = self.check_binary_box(u, v, dec)?;
        let ([position, du, dv], denominator) = self.homogeneous_cover(u, v, precision, dec)?;
        if self.data.constant_weight {
            return Ok([cartesian(&du, &denominator)?, cartesian(&dv, &denominator)?]);
        }
        let value = cartesian(&position, &denominator)?;
        Ok([
            quotient_first(&value, &du, &denominator)?,
            quotient_first(&value, &dv, &denominator)?,
        ])
    }

    /// Encloses position and all first/second chart derivatives on a finite box.
    /// Boxes crossing knots are covered by every intersected nonzero span.
    pub fn jet(&self, u: &Ball, v: &Ball, dec: &Decider) -> Result<BSplineJet, Refusal> {
        let precision = self.check_binary_box(u, v, dec)?;
        self.jet_cover(u, v, precision, dec)
    }

    /// Encloses position on an exact rational box, including non-dyadic finite
    /// endpoints, without computing unrequested derivatives.
    pub fn evaluate_box(
        &self,
        u: [&Rational; 2],
        v: [&Rational; 2],
        precision: u32,
        dec: &Decider,
    ) -> Result<[Ball; 3], Refusal> {
        self.check_rational_box(u, v, precision, dec)?;
        let u = bounds(u[0], u[1], precision);
        let v = bounds(v[0], v[1], precision);
        let ([value], denominator) = self.homogeneous_cover(&u, &v, precision, dec)?;
        cartesian(&value, &denominator)
    }

    /// Encloses an exact rational parameter box, including non-dyadic finite
    /// endpoints. Outward rounding does not turn a valid endpoint into an
    /// out-of-domain request; only the declared rational box is being covered.
    pub fn jet_box(
        &self,
        u: [&Rational; 2],
        v: [&Rational; 2],
        precision: u32,
        dec: &Decider,
    ) -> Result<BSplineJet, Refusal> {
        self.check_rational_box(u, v, precision, dec)?;
        self.jet_cover(
            &bounds(u[0], u[1], precision),
            &bounds(v[0], v[1], precision),
            precision,
            dec,
        )
    }

    fn check_rational_box(
        &self,
        u: [&Rational; 2],
        v: [&Rational; 2],
        precision: u32,
        dec: &Decider,
    ) -> Result<(), Refusal> {
        dec.check_deadline()?;
        if precision == 0 || precision > dec.policy().max_precision_bits {
            return Err(Refusal::new(
                "numbers.precision-limit",
                "spline chart precision exceeds caller policy",
            ));
        }
        for (parameter, domain) in [u, v].into_iter().zip(self.domain()) {
            if parameter[0] > parameter[1] || parameter[0] < domain[0] || parameter[1] > domain[1] {
                return Err(Refusal::new(
                    "shapes.bspline-domain",
                    "rational chart box leaves the finite spline domain",
                ));
            }
        }
        Ok(())
    }

    fn jet_cover(
        &self,
        u: &Ball,
        v: &Ball,
        precision: u32,
        dec: &Decider,
    ) -> Result<BSplineJet, Refusal> {
        let (homogeneous, denominator) = self.homogeneous_cover::<6>(u, v, precision, dec)?;
        Self::cartesian_jet(homogeneous, denominator, precision)
    }

    pub(crate) fn cartesian_jet(
        homogeneous: [[Ball; 4]; 6],
        denominator: Ball,
        precision: u32,
    ) -> Result<BSplineJet, Refusal> {
        let divide = |value: Ball| {
            value
                .checked_div(&denominator)
                .ok_or_else(|| invalid("positive rational chart denominator was not separated"))
        };
        let value = [
            divide(homogeneous[0][0].clone())?,
            divide(homogeneous[0][1].clone())?,
            divide(homogeneous[0][2].clone())?,
        ];
        let mut first: [[Ball; 3]; 2] =
            std::array::from_fn(|_| std::array::from_fn(|_| zero(precision)));
        for axis in 0..2 {
            for k in 0..3 {
                let correction = &value[k] * &homogeneous[axis + 1][3];
                first[axis][k] = divide(&homogeneous[axis + 1][k] - &correction)?;
            }
        }
        let mut second: [[Ball; 3]; 3] =
            std::array::from_fn(|_| std::array::from_fn(|_| zero(precision)));
        for (output, (a, b)) in [(0, 0), (0, 1), (1, 1)].into_iter().enumerate() {
            for k in 0..3 {
                let correction = &first[a][k] * &homogeneous[b + 1][3]
                    + &first[b][k] * &homogeneous[a + 1][3]
                    + &value[k] * &homogeneous[output + 3][3];
                second[output][k] = divide(&homogeneous[output + 3][k] - &correction)?;
            }
        }
        Ok(BSplineJet {
            value,
            first,
            second,
        })
    }

    fn homogeneous_cover<const N: usize>(
        &self,
        u: &Ball,
        v: &Ball,
        precision: u32,
        dec: &Decider,
    ) -> Result<([[Ball; 4]; N], Ball), Refusal> {
        let mut values: [Option<[Ball; 4]>; N] = [const { None }; N];
        let mut workspace = self
            .data
            .degrees
            .map(|degree| Vec::with_capacity(degree + 1));
        for (index, output) in values.iter_mut().enumerate() {
            *output = Some(match self.data.net(index) {
                Some(net) => net.enclose([u, v], precision, dec, &mut workspace)?,
                None => std::array::from_fn(|_| zero(precision)),
            });
        }
        let homogeneous =
            values.map(|value| value.expect("every requested homogeneous derivative assigned"));
        // Partition of unity bounds the denominator independently of interval
        // dependencies in de Boor's expression.
        let denominator = self.denominator(&homogeneous[0][3], precision, dec)?;
        Ok((homogeneous, denominator))
    }

    fn denominator(&self, weight: &Ball, precision: u32, dec: &Decider) -> Result<Ball, Refusal> {
        Ok(if self.data.constant_weight {
            dec.ball_at(&self.data.weights[0], precision)?
        } else {
            bounds(
                &weight.lo().max(self.data.weight_lower.clone()),
                &weight.hi(),
                precision,
            )
        })
    }
}

fn cartesian(value: &[Ball; 4], denominator: &Ball) -> Result<[Ball; 3], Refusal> {
    let divide = |i: usize| {
        value[i]
            .checked_div(denominator)
            .ok_or_else(|| invalid("positive chart denominator was not separated"))
    };
    Ok([divide(0)?, divide(1)?, divide(2)?])
}

fn quotient_first(
    value: &[Ball; 3],
    derivative: &[Ball; 4],
    denominator: &Ball,
) -> Result<[Ball; 3], Refusal> {
    let component = |i: usize| {
        let correction = &value[i] * &derivative[3];
        (&derivative[i] - &correction)
            .checked_div(denominator)
            .ok_or_else(|| invalid("positive chart denominator was not separated"))
    };
    Ok([component(0)?, component(1)?, component(2)?])
}

#[cfg(test)]
mod tests {
    use super::*;

    fn q(n: i64) -> Rational {
        Rational::from_ratio(n, 1).unwrap()
    }

    // A biquadratic patch over the unit square with a raised middle weight.
    fn patch(dec: &mut Decider) -> BSplineSurface {
        let knots: Vec<Rational> = [0, 0, 0, 1, 1, 1].map(q).to_vec();
        let mut controls = Vec::new();
        let mut weights = Vec::new();
        for i in 0..3 {
            for j in 0..3 {
                controls.push(Point3::new(
                    Real::from_rational(q(i)),
                    Real::from_rational(q(j)),
                    Real::from_rational(q(i * j % 2)),
                ));
                weights.push(Real::from_rational(q(if i == 1 && j == 1 { 2 } else { 1 })));
            }
        }
        BSplineSurface::new(
            [2, 2],
            [knots.clone(), knots],
            [3, 3],
            controls,
            weights,
            dec,
        )
        .unwrap()
    }

    #[test]
    fn a_spline_evaluated_for_position_makes_no_derivative_nets() {
        let mut dec = Decider::default();
        let surface = patch(&mut dec);
        let half = Ball::from_rational(&Rational::from_ratio(1, 2).unwrap(), 64);
        surface.evaluate(&half, &half, &dec).unwrap();
        assert!(surface.data.jets.derivatives.get().is_none());
        let late = surface.derivatives(&half, &half, &dec).unwrap();
        assert!(surface.data.jets.derivatives.get().is_some());
        // Nets made before any evaluation give the same enclosures.
        let early = patch(&mut dec);
        early.data.derivatives();
        let early = early.derivatives(&half, &half, &dec).unwrap();
        assert_eq!(format!("{early:?}"), format!("{late:?}"));
    }

    #[test]
    fn a_spline_writes_no_derivative_net_whether_or_not_it_has_made_them() {
        // The bytes carry each shared value's memos, and zero, one and minus
        // one are shared by the whole process. Filling theirs first keeps a
        // test running beside this one from changing the bytes between the
        // writes.
        for value in [0, 1, -1] {
            let _ = format!("{:?}", Real::from_i64(value));
        }
        let mut dec = Decider::default();
        let surface = patch(&mut dec);
        let unmade = catallax_numbers::transfer::encode(&surface, &mut dec).unwrap();
        let made = patch(&mut dec);
        made.data.derivatives();
        assert_eq!(
            catallax_numbers::transfer::encode(&made, &mut dec).unwrap(),
            unmade
        );
        let read: BSplineSurface = catallax_numbers::transfer::decode(&unmade, &mut dec).unwrap();
        assert!(read.data.jets.derivatives.get().is_none());
        assert_eq!(
            catallax_numbers::transfer::encode(&read, &mut dec).unwrap(),
            unmade
        );
        // The nets it makes when it needs them are the ones it had.
        let half = Ball::from_rational(&Rational::from_ratio(1, 2).unwrap(), 64);
        let [read, made] =
            [&read, &made].map(|surface| surface.derivatives(&half, &half, &dec).unwrap());
        assert_eq!(format!("{read:?}"), format!("{made:?}"));
    }
}
