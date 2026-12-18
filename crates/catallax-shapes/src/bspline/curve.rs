//! One-dimensional carriers, including exact views of clamped surface boundaries.

use super::{
    BSplineSurface, Net, bounds, de_boor, invalid, validate_axis, validate_controls, zero,
};
use crate::{Isometry, Point3, Pose, math};
use catallax_numbers::{
    Ball, Decider, Outcome, Rational, Real, RealPoly, Refusal, Sign, ZeroProof,
};
use std::sync::Arc;

mod construction;

#[cfg(test)]
#[path = "curve/jet_tests.rs"]
mod jet_tests;

/// One clamped boundary of a tensor-product surface. A view shares its controls.
#[derive(Clone, Copy, Debug, PartialEq, Eq, catallax_numbers::Transfer)]
pub enum SplineBoundary {
    /// First u row; the curve parameter is v.
    UMin,
    /// Last u row; the curve parameter is v.
    UMax,
    /// First v column; the curve parameter is u.
    VMin,
    /// Last v column; the curve parameter is u.
    VMax,
}
impl SplineBoundary {
    fn axis(self) -> usize {
        match self {
            Self::UMin | Self::UMax => 1,
            _ => 0,
        }
    }
    fn fixed(self, counts: [usize; 2]) -> usize {
        match self {
            Self::UMin | Self::VMin => 0,
            Self::UMax => counts[0] - 1,
            Self::VMax => counts[1] - 1,
        }
    }
}

#[derive(Debug, catallax_numbers::Transfer)]
struct Owned {
    degree: usize,
    knots: Arc<[Rational]>,
    controls: Vec<Point3>,
    weights: Arc<[Real]>,
    lower: Rational,
    constant: bool,
    nets: [Option<Net>; 3],
    transport: Option<CurveTransport>,
    /// Points whose only parameter on this curve a solver already found.
    #[transfer(skip)]
    placed: crate::rational_patch::Placed<(usize, Real)>,
}
#[derive(Debug, catallax_numbers::Transfer)]
struct CurveTransport {
    source: BSplineCurve,
    pose: Isometry,
    inverse: Isometry,
}
#[derive(Clone, Debug, catallax_numbers::Transfer)]
enum Definition {
    Boundary {
        surface: BSplineSurface,
        side: SplineBoundary,
    },
    Owned(Arc<Owned>),
}

/// Finite positive-weight B-spline curve. A surface-boundary view does not fit,
/// copy or independently move an edge. Regularity and closure are separate proofs.
#[derive(Clone, catallax_numbers::Transfer)]
pub struct BSplineCurve {
    definition: Definition,
    query_curve: Option<Arc<BSplineCurve>>,
    /// Rows of rational patches that this curve is by construction.
    #[transfer(skip)]
    rows: Option<Arc<[PatchRow]>>,
}

impl std::fmt::Debug for BSplineCurve {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("BSplineCurve")
            .field("definition", &self.definition)
            .field("query_curve", &self.query_curve)
            .finish()
    }
}

/// A stretch of a curve that runs along one row of a rational patch. On the
/// curve's parameters `interval`, the curve's point at `t` is the patch's
/// point whose parameter on axis `along` is `scale * t + shift` and whose
/// other parameter is `at`. A builder records it only where the curve is
/// that row by construction, so a point placed on the curve is placed on the
/// patch without a solve.
#[derive(Clone, Debug)]
pub struct PatchRow {
    patch: crate::RationalPatch,
    interval: [Rational; 2],
    along: usize,
    at: Real,
    scale: Rational,
    shift: Rational,
}

impl PatchRow {
    /// The row of `patch` where its parameter on the axis other than
    /// `along` is `at`, for a curve whose parameter over `interval` is
    /// the patch's own parameter on `along`.
    pub fn new(
        patch: crate::RationalPatch,
        along: usize,
        at: Real,
        interval: [Rational; 2],
    ) -> Self {
        Self::mapped(
            patch,
            along,
            at,
            interval,
            [Rational::one(), Rational::zero()],
        )
    }

    /// As [`Self::new`], for a curve whose parameter `t` over `interval`
    /// is the patch parameter `scale * t + shift`, with `map` that pair.
    pub(crate) fn mapped(
        patch: crate::RationalPatch,
        along: usize,
        at: Real,
        interval: [Rational; 2],
        [scale, shift]: [Rational; 2],
    ) -> Self {
        Self {
            patch,
            interval,
            along,
            at,
            scale,
            shift,
        }
    }

    /// The same row for the reversed curve, whose parameter `t` is this
    /// curve's `sum - t`.
    pub fn reflected(&self, sum: &Rational) -> Self {
        Self::mapped(
            self.patch.clone(),
            self.along,
            self.at.clone(),
            [sum - &self.interval[1], sum - &self.interval[0]],
            [-&self.scale, &(&self.scale * sum) + &self.shift],
        )
    }

    /// The patch this is a row of.
    pub fn patch(&self) -> &crate::RationalPatch {
        &self.patch
    }

    /// The curve parameters over which the curve is this row.
    pub fn interval(&self) -> &[Rational; 2] {
        &self.interval
    }

    /// The patch parameter axis that varies along the row.
    pub fn along(&self) -> usize {
        self.along
    }

    /// The patch parameter on the other axis, fixed along the row.
    pub fn at(&self) -> &Real {
        &self.at
    }

    /// The patch parameter on [`Self::along`] at curve parameter `t`.
    pub fn along_at(&self, t: &Real) -> Real {
        if self.scale == Rational::one() && self.shift.is_zero() {
            t.clone()
        } else {
            &(t * &Real::from_rational(self.scale.clone()))
                + &Real::from_rational(self.shift.clone())
        }
    }

    /// The same row for a curve that gives the span `[lo, hi]` of this
    /// row's curve the unit interval from `index`, in the same direction or
    /// reversed. `None` when the span leaves the row.
    fn on_unit(&self, [lo, hi]: [&Rational; 2], index: usize, forward: bool) -> Option<Self> {
        if lo < &self.interval[0] || hi > &self.interval[1] {
            return None;
        }
        let width = hi - lo;
        let start = Rational::from_i64(index as i64);
        // Forward the old parameter is lo + width (t - index); reversed it is
        // hi - width (t - index).
        let (slope, base) = if forward {
            (width.clone(), lo - &(&width * &start))
        } else {
            (-&width, hi + &(&width * &start))
        };
        Some(Self::mapped(
            self.patch.clone(),
            self.along,
            self.at.clone(),
            [start.clone(), &start + &Rational::one()],
            [&self.scale * &slope, &(&self.scale * &base) + &self.shift],
        ))
    }

    /// The patch parameters of the curve's point at `t`, when `t` lies in
    /// this row's interval by exact rational comparison or by a hardware
    /// enclosure strictly inside it.
    fn parameters(&self, t: &Real) -> Option<[Real; 2]> {
        let inside = match t.rational_ref() {
            Some(value) => &self.interval[0] <= value && value <= &self.interval[1],
            None => {
                let value = t.approx();
                let [lo, hi] = self
                    .interval
                    .each_ref()
                    .map(|bound| Real::from_rational(bound.clone()).approx());
                lo.hi() < value.lo() && value.hi() < hi.lo()
            }
        };
        if !inside {
            return None;
        }
        let mut at = [self.at.clone(), self.at.clone()];
        at[self.along] = self.along_at(t);
        Some(at)
    }
}

/// Position and first/second parameter derivatives, including knot-side hulls.
#[derive(Clone, Debug)]
pub struct BSplineCurveJet {
    /// Curve position in millimetres.
    pub value: [Ball; 3],
    /// First parameter derivative, not a unit tangent.
    pub first: [Ball; 3],
    /// Second parameter derivative, not curvature.
    pub second: [Ball; 3],
}

impl BSplineCurve {
    /// Validates a standalone finite clamped curve with exact controls/weights.
    pub fn new(
        degree: usize,
        knots: Vec<Rational>,
        controls: Vec<Point3>,
        weights: Vec<Real>,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        dec.check_deadline()?;
        if controls.len() != weights.len() {
            return Err(invalid("curve control and weight counts differ"));
        }
        validate_axis(degree, &knots, controls.len(), dec)?;
        let (lower, constant) = validate_controls(&controls, &weights, dec)?;
        Ok(Self::from_validated(
            degree,
            knots.into(),
            controls,
            weights.into(),
            lower,
            constant,
            None,
        ))
    }
    fn from_validated(
        degree: usize,
        knots: Arc<[Rational]>,
        controls: Vec<Point3>,
        weights: Arc<[Real]>,
        lower: Rational,
        constant: bool,
        transport: Option<CurveTransport>,
    ) -> Self {
        let net = Net {
            degrees: [degree, 0],
            knots: [knots, Arc::from([Rational::zero(), Rational::one()])],
            count: [controls.len(), 1],
            controls: controls
                .iter()
                .zip(weights.iter())
                .map(|(p, w)| [&p.x * w, &p.y * w, &p.z * w, w.clone()])
                .collect(),
        };
        Self::from_net(net, controls, weights, lower, constant, transport)
    }

    fn from_net(
        net: Net,
        controls: Vec<Point3>,
        weights: Arc<[Real]>,
        lower: Rational,
        constant: bool,
        transport: Option<CurveTransport>,
    ) -> Self {
        let degree = net.degrees[0];
        let knots = net.knots[0].clone();
        let first = net.derivative(0);
        let second = first.as_ref().and_then(|n| n.derivative(0));
        Self {
            definition: Definition::Owned(Arc::new(Owned {
                degree,
                knots,
                controls,
                weights,
                lower,
                constant,
                nets: [Some(net), first, second],
                transport,
                placed: crate::rational_patch::Placed::default(),
            })),
            query_curve: None,
            rows: None,
        }
    }
    /// Exact boundary view of an existing clamped surface. No controls are copied.
    pub fn boundary(surface: &BSplineSurface, side: SplineBoundary) -> Self {
        Self {
            definition: Definition::Boundary {
                surface: surface.clone(),
                side,
            },
            query_curve: None,
            rows: None,
        }
    }

    /// The same curve, recording that it is these patch rows by construction.
    /// The caller proves each identity; nothing here checks it.
    pub fn with_rows(mut self, rows: Vec<PatchRow>) -> Self {
        self.rows = (!rows.is_empty()).then(|| rows.into());
        self
    }

    /// The patch rows this curve is by construction.
    pub fn rows(&self) -> &[PatchRow] {
        self.rows.as_deref().unwrap_or_default()
    }

    /// Records the patch parameters of `point`, this curve's point at `t`,
    /// on every recorded row that holds `t`, for preimages later in the same
    /// request. The caller proves that `point` is the point at `t`. Nothing
    /// is solved or charged.
    pub fn place_on_rows(&self, point: &Point3, t: &Real, dec: &Decider) {
        for row in self.rows() {
            if let Some(at) = row.parameters(t) {
                row.patch.keep_place(point, at, dec);
            }
        }
    }
    /// Keeps the authoritative definition, but removes artificial common factors
    /// from its query equations. Both positive-weight curves must have the same
    /// parameter partition. Every homogeneous cross-product coefficient is
    /// proved exactly zero, not sampled or accepted under a separation allowance.
    pub(crate) fn with_query_curve(
        mut self,
        query: BSplineCurve,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        {
            let mut spans = query.spans();
            for (span, interval) in self.spans() {
                let Some((query_span, query_interval)) = spans.next() else {
                    return Err(invalid("query reduction changes the parameter partition"));
                };
                if interval != query_interval {
                    return Err(invalid("query reduction changes the parameter partition"));
                }
                let original = self.span_polynomials(span, dec)?;
                let reduced = query.span_polynomials(query_span, dec)?;
                for axis in 0..3 {
                    let difference = &original[axis] * &reduced[3] - &reduced[axis] * &original[3];
                    for (_, coefficient) in difference.terms() {
                        match dec.sign(&coefficient) {
                            Outcome::ProvenCoincident(proof)
                                if proof.proof != ZeroProof::SeparationBound => {}
                            Outcome::Refused(error) => return Err(error),
                            Outcome::NotExact(error) => {
                                return Err(Refusal::from(error));
                            }
                            _ => {
                                return Err(Refusal::new(
                                    "numbers.geometric-gap-unproven",
                                    "a query reduction requires exact whole-span identities",
                                ));
                            }
                        }
                    }
                }
            }
            if spans.next().is_some() {
                return Err(invalid("query reduction changes the parameter partition"));
            }
        }
        self.query_curve = Some(Arc::new(query));
        Ok(self)
    }

    /// Carries an already proved reduction through the same exact rigid motion
    /// as its boundary. The caller supplies the corresponding mapped carrier.
    pub(crate) fn mapped_boundary(
        &self,
        surface: &BSplineSurface,
        side: SplineBoundary,
        pose: &Isometry,
    ) -> Self {
        let mut boundary = Self::boundary(surface, side);
        boundary.query_curve = self
            .query_curve
            .as_ref()
            .map(|query| Arc::new(query.mapped(pose)));
        boundary
    }

    /// Whether a recorded row makes this curve the whole side `side` of
    /// `patch` by construction, and if so whether it runs with the side's
    /// parameter. `None` is no geometric inequality.
    pub fn follows_side(&self, patch: &crate::RationalPatch, side: SplineBoundary) -> Option<bool> {
        let domain = patch.domain();
        let (along, at) = match side {
            SplineBoundary::UMin => (1, &domain[0][0]),
            SplineBoundary::UMax => (1, &domain[0][1]),
            SplineBoundary::VMin => (0, &domain[1][0]),
            SplineBoundary::VMax => (0, &domain[1][1]),
        };
        let [lo, hi] = self.domain();
        let [first, last] = &domain[along];
        self.rows().iter().find_map(|row| {
            if row.along != along
                || row.at.rational_ref() != Some(at)
                || &row.interval[0] != lo
                || &row.interval[1] != hi
                || !row.patch.shares_definition_nodes(patch)
            {
                return None;
            }
            let start = &(&row.scale * lo) + &row.shift;
            let end = &(&row.scale * hi) + &row.shift;
            if &start == first && &end == last {
                Some(true)
            } else if &start == last && &end == first {
                Some(false)
            } else {
                None
            }
        })
    }

    /// Whether this is the named shared data view; false is not geometric inequality.
    pub fn is_boundary_of(&self, surface: &BSplineSurface, side: SplineBoundary) -> bool {
        matches!(&self.definition, Definition::Boundary { surface: original, side: boundary }
            if *boundary == side && Arc::ptr_eq(&original.data, &surface.data))
    }
    fn transport(&self) -> Option<&CurveTransport> {
        match &self.definition {
            Definition::Owned(data) => data.transport.as_ref(),
            Definition::Boundary { .. } => None,
        }
    }
    fn axis(&self) -> usize {
        match &self.definition {
            Definition::Boundary { side, .. } => side.axis(),
            _ => 0,
        }
    }
    fn fixed(&self, net: &Net) -> usize {
        match &self.definition {
            Definition::Boundary { side, .. } => side.fixed(net.count),
            _ => 0,
        }
    }
    fn net(&self, order: usize) -> Option<&Net> {
        match &self.definition {
            Definition::Owned(data) => data.nets[order].as_ref(),
            Definition::Boundary { surface, side } => {
                let index = if side.axis() == 0 {
                    [0, 1, 3]
                } else {
                    [0, 2, 5]
                };
                surface.data.jets[index[order]].as_ref()
            }
        }
    }
    /// Polynomial degree, independent of control count.
    pub fn degree(&self) -> usize {
        match &self.definition {
            Definition::Owned(d) => d.degree,
            Definition::Boundary { surface, side } => surface.data.degrees[side.axis()],
        }
    }
    /// Number of controls along the curve.
    pub fn control_count(&self) -> usize {
        match &self.definition {
            Definition::Owned(d) => d.controls.len(),
            Definition::Boundary { surface, side } => surface.data.count[side.axis()],
        }
    }
    /// Exact expanded knot vector.
    pub fn knots(&self) -> &[Rational] {
        match &self.definition {
            Definition::Owned(d) => &d.knots,
            Definition::Boundary { surface, side } => &surface.data.knots[side.axis()],
        }
    }
    fn index(i: usize, side: SplineBoundary, counts: [usize; 2]) -> usize {
        assert!(i < counts[side.axis()]);
        if side.axis() == 0 {
            i * counts[1] + side.fixed(counts)
        } else {
            side.fixed(counts) * counts[1] + i
        }
    }
    /// One exact control. Out-of-range indices are programming errors.
    pub fn control(&self, i: usize) -> &Point3 {
        match &self.definition {
            Definition::Owned(d) => &d.controls[i],
            Definition::Boundary { surface, side } => {
                &surface.data.controls[Self::index(i, *side, surface.data.count)]
            }
        }
    }
    /// One exact positive weight.
    pub fn weight(&self, i: usize) -> &Real {
        match &self.definition {
            Definition::Owned(d) => &d.weights[i],
            Definition::Boundary { surface, side } => {
                &surface.data.weights[Self::index(i, *side, surface.data.count)]
            }
        }
    }
    /// Shared exact controls in parameter order, without a temporary array.
    pub fn controls(&self) -> impl ExactSizeIterator<Item = &Point3> {
        (0..self.control_count()).map(move |i| self.control(i))
    }
    /// Exact positive weights in parameter order.
    pub fn weights(&self) -> impl ExactSizeIterator<Item = &Real> {
        (0..self.control_count()).map(move |i| self.weight(i))
    }
    /// Proves that the finite curves are disjoint through the patch-pair
    /// engine's strict control-box exclusion certificate. Cartesian controls
    /// must be rational; weights retain their existing positivity proof.
    /// False means no certificate, including boxes that merely touch.
    pub fn proves_control_hull_separation(
        &self,
        other: &Self,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        crate::rational_patch::curve_hulls_disjoint(self, other, dec)
    }

    /// Closed active finite parameter interval.
    pub fn domain(&self) -> [&Rational; 2] {
        [
            &self.knots()[self.degree()],
            &self.knots()[self.control_count()],
        ]
    }
    /// Ordered nonzero spans, with their expanded-knot indices.
    pub fn spans(&self) -> impl Iterator<Item = (usize, [&Rational; 2])> {
        (self.degree()..self.control_count())
            .filter(move |&i| self.knots()[i] < self.knots()[i + 1])
            .map(move |i| (i, [&self.knots()[i], &self.knots()[i + 1]]))
    }
    fn weight_bound(&self) -> (&Rational, Option<&Real>) {
        match &self.definition {
            Definition::Owned(d) => (&d.lower, d.constant.then(|| &d.weights[0])),
            Definition::Boundary { surface, .. } => (
                &surface.data.weight_lower,
                surface
                    .data
                    .constant_weight
                    .then(|| &surface.data.weights[0]),
            ),
        }
    }
    fn denominator(&self, raw: &Ball, precision: u32, dec: &Decider) -> Result<Ball, Refusal> {
        let (lower, constant) = self.weight_bound();
        match constant {
            Some(w) => dec.enclose_at(w, precision),
            None => Ok(bounds(&raw.lo().max(lower.clone()), &raw.hi(), precision)),
        }
    }
    fn cartesian_jet<const N: usize>(
        &self,
        parameter: [&Rational; 2],
        precision: u32,
        dec: &Decider,
        row: &mut Vec<[Ball; 4]>,
    ) -> Result<[[Ball; 3]; N], Refusal> {
        dec.check_deadline()?;
        if precision == 0 || precision > dec.policy().max_precision_bits {
            return Err(Refusal::new(
                "numbers.precision-limit",
                "curve chart precision exceeds caller policy",
            ));
        }
        let domain = self.domain();
        if parameter[0] > parameter[1] || parameter[0] < domain[0] || parameter[1] > domain[1] {
            return Err(Refusal::new(
                "shapes.bspline-domain",
                "curve box leaves the finite knot domain",
            ));
        }
        let mut result: Option<[[Ball; 3]; N]> = None;
        for (span, interval) in self.spans() {
            let lo = parameter[0].clone().max(interval[0].clone());
            let hi = parameter[1].clone().min(interval[1].clone());
            if lo > hi {
                continue;
            }
            let mut raw: [Option<[Ball; 4]>; N] = [const { None }; N];
            for (order, value) in raw.iter_mut().enumerate() {
                *value = Some(match self.net(order) {
                    Some(net) => enclose_row(
                        net,
                        self.axis(),
                        self.fixed(net),
                        span - order,
                        [&lo, &hi],
                        precision,
                        dec,
                        row,
                    )?,
                    None => std::array::from_fn(|_| zero(precision)),
                });
            }
            let raw = raw.map(|value| value.expect("every homogeneous derivative was assigned"));
            let denominator = self.denominator(&raw[0][3], precision, dec)?;
            let mut next: [Option<[Ball; 3]>; N] = [const { None }; N];
            next[0] = Some(cartesian(&raw[0], &denominator)?);
            if self.weight_bound().1.is_some() {
                for order in 1..N {
                    next[order] = Some(cartesian(&raw[order], &denominator)?);
                }
            } else {
                if N > 1 {
                    let value = next[0].as_ref().expect("position was assigned");
                    let derivative = |i: usize| {
                        let correction = &value[i] * &raw[1][3];
                        (&raw[1][i] - &correction)
                            .checked_div(&denominator)
                            .ok_or_else(|| invalid("unresolved positive curve denominator"))
                    };
                    next[1] = Some([derivative(0)?, derivative(1)?, derivative(2)?]);
                }
                if N > 2 {
                    let value = next[0].as_ref().expect("position was assigned");
                    let first = next[1].as_ref().expect("first derivative was assigned");
                    let twice = Ball::from_rational(&Rational::from_i64(2), precision);
                    let derivative = |i: usize| {
                        let first_term = &(&first[i] * &raw[1][3]) * &twice;
                        let second_term = &value[i] * &raw[2][3];
                        let correction = &first_term + &second_term;
                        (&raw[2][i] - &correction)
                            .checked_div(&denominator)
                            .ok_or_else(|| invalid("unresolved positive curve denominator"))
                    };
                    next[2] = Some([derivative(0)?, derivative(1)?, derivative(2)?]);
                }
            }
            let next = next.map(|value| value.expect("every Cartesian derivative was assigned"));
            // Weight derivatives can jump at a knot while Cartesian tangents
            // agree. Dehomogenize each side before hulling correlated jumps.
            match &mut result {
                None => result = Some(next),
                Some(previous) => {
                    for (old, new) in previous
                        .iter_mut()
                        .flatten()
                        .zip(next.into_iter().flatten())
                    {
                        *old = old.hull(&new);
                    }
                }
            }
        }
        result.ok_or_else(|| invalid("curve box meets no nonzero knot span"))
    }
    /// Certified position enclosure at the supplied binary-box precision.
    pub fn evaluate(&self, parameter: &Ball, dec: &Decider) -> Result<[Ball; 3], Refusal> {
        let interval = [parameter.lo(), parameter.hi()];
        self.evaluate_box(interval.each_ref(), parameter.precision(), dec)
    }
    /// Certified position over an exact rational interval, including finite endpoints.
    pub fn evaluate_box(
        &self,
        parameter: [&Rational; 2],
        precision: u32,
        dec: &Decider,
    ) -> Result<[Ball; 3], Refusal> {
        let mut row = Vec::with_capacity(self.degree() + 1);
        let [value] = self.cartesian_jet(parameter, precision, dec, &mut row)?;
        Ok(value)
    }
    /// Position and first/second derivatives over a finite exact parameter interval.
    pub fn jet_box(
        &self,
        parameter: [&Rational; 2],
        precision: u32,
        dec: &Decider,
    ) -> Result<BSplineCurveJet, Refusal> {
        let mut row = Vec::with_capacity(self.degree() + 1);
        let [value, first, second] = self.cartesian_jet(parameter, precision, dec, &mut row)?;
        Ok(BSplineCurveJet {
            value,
            first,
            second,
        })
    }
    /// Reuses the span workspace and evaluates no unrequested second derivative.
    pub(crate) fn first_box_reusing(
        &self,
        parameter: [&Rational; 2],
        precision: u32,
        dec: &Decider,
        row: &mut Vec<[Ball; 4]>,
    ) -> Result<[[Ball; 3]; 2], Refusal> {
        self.cartesian_jet(parameter, precision, dec, row)
    }
    /// Exact rigid transport, retaining the source frame for inverse queries.
    /// Repeated motions compose against the original controls, not the last fit.
    pub fn transformed(&self, pose: &Pose) -> Self {
        self.mapped(&Isometry::from(pose))
    }
    pub(crate) fn mapped(&self, pose: &Isometry) -> Self {
        let query_curve = self
            .query_curve
            .as_ref()
            .map(|query| Arc::new(query.mapped(pose)));
        let (source, pose) = match self.transport() {
            None => (self, pose.clone()),
            Some(transport) => (&transport.source, transport.pose.then(pose)),
        };
        let (lower, constant) = source.weight_bound();
        let knots = match &source.definition {
            Definition::Owned(data) => data.knots.clone(),
            Definition::Boundary { surface, side } => surface.data.knots[side.axis()].clone(),
        };
        let weights = match &source.definition {
            Definition::Owned(data) => data.weights.clone(),
            Definition::Boundary { .. } => source.weights().cloned().collect(),
        };
        let inverse = pose.inverse();
        let mut mapped = Self::from_validated(
            source.degree(),
            knots,
            source.controls().map(|p| pose.apply_point(p)).collect(),
            weights,
            lower.clone(),
            constant.is_some(),
            Some(CurveTransport {
                source: source.clone(),
                pose,
                inverse,
            }),
        );
        mapped.query_curve = query_curve;
        mapped
    }
    /// Safe positive definition identity; false does not prove different point sets.
    pub fn same_definition(&self, other: &Self) -> bool {
        self.degree() == other.degree()
            && self.knots() == other.knots()
            && self.control_count() == other.control_count()
            && self.controls().zip(other.controls()).all(|(a, b)| {
                [&a.x, &a.y, &a.z]
                    .into_iter()
                    .zip([&b.x, &b.y, &b.z])
                    .all(|(a, b)| a.same_definition(b))
            })
            && self
                .weights()
                .zip(other.weights())
                .all(|(a, b)| a.same_definition(b))
    }
    /// Whether all defining fields have cheap exact rational values.
    pub fn has_rational_definition(&self) -> bool {
        self.controls().all(|p| p.rational_components().is_some())
            && self.weights().all(|w| w.rational_ref().is_some())
    }
    /// Positive construction proof of closure; otherwise a geometric query is needed.
    pub fn is_closed(&self) -> Option<bool> {
        let a = self.control(0);
        let b = self.control(self.control_count() - 1);
        [&a.x, &a.y, &a.z]
            .into_iter()
            .zip([&b.x, &b.y, &b.z])
            .all(|(a, b)| a.same_definition(b))
            .then_some(true)
    }
}

fn cartesian(value: &[Ball; 4], denominator: &Ball) -> Result<[Ball; 3], Refusal> {
    let divide = |i: usize| {
        value[i]
            .checked_div(denominator)
            .ok_or_else(|| invalid("unresolved positive curve denominator"))
    };
    Ok([divide(0)?, divide(1)?, divide(2)?])
}
#[allow(clippy::too_many_arguments)]
fn enclose_row(
    net: &Net,
    axis: usize,
    fixed: usize,
    span: usize,
    parameter: [&Rational; 2],
    precision: u32,
    dec: &Decider,
    row: &mut Vec<[Ball; 4]>,
) -> Result<[Ball; 4], Refusal> {
    row.clear();
    for i in span - net.degrees[axis]..=span {
        dec.check_deadline()?;
        let index = if axis == 0 {
            i * net.count[1] + fixed
        } else {
            fixed * net.count[1] + i
        };
        let p = &net.controls[index];
        row.push([
            dec.enclose_at(&p[0], precision)?,
            dec.enclose_at(&p[1], precision)?,
            dec.enclose_at(&p[2], precision)?,
            dec.enclose_at(&p[3], precision)?,
        ]);
    }
    de_boor(row, &net.knots[axis], span, parameter, precision, dec)
}

/// One exact preimage of a point, bound to its immutable curve and knot span.
/// The value is recovered by a common polynomial factor, not a rounded inverse.
#[derive(Debug)]
pub struct SplineCurveParameter<'a> {
    curve: &'a BSplineCurve,
    span: usize,
    value: Real,
}
impl SplineCurveParameter<'_> {
    /// Exact global knot parameter.
    pub fn value(&self) -> &Real {
        &self.value
    }
    /// Expanded-knot index selecting the certified branch.
    pub fn span(&self) -> usize {
        self.span
    }
    /// Exact point on the selected branch.
    pub fn point(&self, dec: &Decider) -> Result<Point3, Refusal> {
        self.curve.point_on_span(self.span, &self.value, dec)
    }
    /// Exact first derivative of the selected branch.
    pub fn first(&self, dec: &Decider) -> Result<crate::Vector3, Refusal> {
        self.curve.first_on_span(self.span, &self.value, dec)
    }
    /// Arriving and leaving derivatives at this parameter, including a closed
    /// seam. A stationary branch refuses instead of inventing a tangent.
    pub fn tangents(&self, dec: &mut Decider) -> Result<[crate::Vector3; 2], Refusal> {
        let mut arriving = None;
        let mut leaving = None;
        for (span, interval) in self.curve.spans() {
            let from = math::sign(
                &(&self.value - &Real::from_rational(interval[0].clone())),
                dec,
            )?;
            let to = math::sign(
                &(&self.value - &Real::from_rational(interval[1].clone())),
                dec,
            )?;
            if from == Sign::Positive && to == Sign::Negative {
                let tangent = self.curve.first_on_span(span, &self.value, dec)?;
                if math::sign(&tangent.norm_squared(), dec)? == Sign::Zero {
                    return Err(invalid("stationary spline branch has no regular tangent"));
                }
                return Ok([tangent.clone(), tangent]);
            }
            if to == Sign::Zero {
                arriving = Some(self.curve.first_on_span(span, &self.value, dec)?);
            }
            if from == Sign::Zero {
                leaving = Some(self.curve.first_on_span(span, &self.value, dec)?);
            }
        }
        let domain = self.curve.domain();
        if self.curve.is_closed() == Some(true) {
            if math::sign(
                &(&self.value - &Real::from_rational(domain[0].clone())),
                dec,
            )? == Sign::Zero
            {
                arriving = Some(self.curve.first_on_span(
                    self.curve.control_count() - 1,
                    &Real::from_rational(domain[1].clone()),
                    dec,
                )?);
            }
            if math::sign(
                &(&self.value - &Real::from_rational(domain[1].clone())),
                dec,
            )? == Sign::Zero
            {
                leaving = Some(self.curve.first_on_span(
                    self.curve.degree(),
                    &Real::from_rational(domain[0].clone()),
                    dec,
                )?);
            }
        }
        let tangents = match (arriving, leaving) {
            (Some(a), Some(b)) => [a, b],
            (Some(tangent), None) | (None, Some(tangent)) => [tangent.clone(), tangent],
            (None, None) => return Err(invalid("spline preimage leaves its finite domain")),
        };
        for tangent in &tangents {
            if math::sign(&tangent.norm_squared(), dec)? == Sign::Zero {
                return Err(invalid("stationary spline branch has no regular tangent"));
            }
        }
        Ok(tangents)
    }
}

impl BSplineCurve {
    fn span_interval(&self, span: usize) -> Result<[&Rational; 2], Refusal> {
        if span < self.degree()
            || span >= self.control_count()
            || self.knots()[span] >= self.knots()[span + 1]
        {
            return Err(Refusal::new(
                "shapes.bspline-domain",
                "not a nonzero curve knot span",
            ));
        }
        Ok([&self.knots()[span], &self.knots()[span + 1]])
    }

    /// Positive homogeneous Bézier controls on one complete knot span.
    /// The local parameter is [0,1]; the stored representative, not a query
    /// reduction, supplies the weights. Convex blossom extraction retains
    /// nonuniform knots without fitting or global-power cancellation.
    pub fn span_bezier_controls(
        &self,
        span: usize,
        dec: &Decider,
    ) -> Result<Vec<[Real; 4]>, Refusal> {
        let bounds = self.span_interval(span)?;
        self.bezier_controls_on(span, bounds, dec)
    }

    /// Exact positive homogeneous controls on a nonempty subinterval of one
    /// knot span. The local [0,1] parameter covers precisely `bounds`.
    pub fn span_bezier_controls_on(
        &self,
        span: usize,
        bounds: [&Rational; 2],
        dec: &Decider,
    ) -> Result<Vec<[Real; 4]>, Refusal> {
        let original = self.span_interval(span)?;
        if bounds[0] < original[0] || bounds[1] > original[1] || bounds[0] >= bounds[1] {
            return Err(Refusal::new(
                "shapes.bspline-domain",
                "a Bezier subinterval must lie within its nonzero knot span",
            ));
        }
        self.bezier_controls_on(span, bounds, dec)
    }

    fn bezier_controls_on(
        &self,
        span: usize,
        bounds: [&Rational; 2],
        dec: &Decider,
    ) -> Result<Vec<[Real; 4]>, Refusal> {
        dec.check_deadline()?;
        let degree = self.degree();
        let net = self.net(0).expect("curve value net");
        let axis = self.axis();
        let fixed = self.fixed(net);
        let source = |i| {
            &net.controls[if axis == 0 {
                i * net.count[1] + fixed
            } else {
                fixed * net.count[1] + i
            }]
        };
        let mut controls: Vec<_> = (span - degree..=span).map(|i| source(i).clone()).collect();
        let knots = self.knots();
        if bounds != [&knots[span], &knots[span + 1]]
            || knots[span - degree] != knots[span]
            || knots[span + 1] != knots[span + degree + 1]
        {
            let mut work = Vec::with_capacity(degree + 1);
            for (i, control) in controls.iter_mut().enumerate() {
                work.clear();
                work.extend((span - degree..=span).map(|j| source(j).clone()));
                super::surface::blossom(&mut work, knots, span, bounds, i, dec)?;
                *control = work.last().expect("nonempty curve basis").clone();
            }
        }
        Ok(controls)
    }

    /// Exact query equations in the original global parameter. A checked
    /// reduction may remove positive common factors without changing points or
    /// derivatives. Its homogeneous weights are independent of the stored net's
    /// weights; use `span_polynomials` for that original representative.
    pub fn query_span_polynomials(
        &self,
        span: usize,
        dec: &Decider,
    ) -> Result<[RealPoly; 4], Refusal> {
        dec.check_deadline()?;
        if let Some(query) = &self.query_curve {
            let interval = self.span_interval(span)?;
            let query_span = query
                .spans()
                .find_map(|(index, bounds)| (bounds == interval).then_some(index))
                .expect("a checked query reduction retains every parameter span");
            return query.query_span_polynomials(query_span, dec);
        }
        self.span_polynomials(span, dec)
    }

    /// Homogeneous coordinate polynomials on one nonzero knot span.
    /// The variable is the original global parameter; no span is extrapolated.
    pub fn span_polynomials(&self, span: usize, dec: &Decider) -> Result<[RealPoly; 4], Refusal> {
        dec.check_deadline()?;
        self.span_interval(span)?;
        let net = self.net(0).expect("curve value net");
        let axis = self.axis();
        let fixed = self.fixed(net);
        let degree = self.degree();
        let mut values = Vec::with_capacity(degree + 1);
        for i in span - degree..=span {
            let index = if axis == 0 {
                i * net.count[1] + fixed
            } else {
                fixed * net.count[1] + i
            };
            values.push(
                net.controls[index]
                    .each_ref()
                    .map(|v| RealPoly::constant(1, v.clone())),
            );
        }
        let variable = RealPoly::var(1, 0);
        let one = RealPoly::constant(1, Real::one());
        let constant = self.weight_bound().1;
        let components = if constant.is_some() { 3 } else { 4 };
        for r in 1..=degree {
            for j in (r..=degree).rev() {
                dec.check_deadline()?;
                let i = span - degree + j;
                let width = &self.knots()[i + degree + 1 - r] - &self.knots()[i];
                if width <= Rational::zero() {
                    return Err(invalid("zero-support symbolic curve basis"));
                }
                let alpha = (&variable - &RealPoly::constant(1, self.knots()[i].clone().into()))
                    .scale(&Real::from_rational(width.recip().unwrap()));
                let complement = &one - &alpha;
                let (before, current) = values.split_at_mut(j);
                for (next, previous) in current[0][..components]
                    .iter_mut()
                    .zip(&before[j - 1][..components])
                {
                    *next = &complement * previous + &alpha * &*next;
                }
            }
        }
        let mut value = values.pop().expect("nonempty curve basis");
        if let Some(weight) = constant {
            value[3] = RealPoly::constant(1, weight.clone());
        }
        Ok(value)
    }

    fn span_for(&self, parameter: &Real, dec: &mut Decider) -> Result<usize, Refusal> {
        dec.check_deadline()?;
        math::validate(parameter, dec)?;
        for (span, interval) in self.spans() {
            dec.check_deadline()?;
            let contained = if let Some(value) = parameter.rational_ref() {
                value >= interval[0] && value <= interval[1]
            } else {
                math::sign(
                    &(parameter - &Real::from_rational(interval[0].clone())),
                    dec,
                )? != Sign::Negative
                    && math::sign(
                        &(parameter - &Real::from_rational(interval[1].clone())),
                        dec,
                    )? != Sign::Positive
            };
            if contained {
                return Ok(span);
            }
        }
        Err(Refusal::new(
            "shapes.bspline-domain",
            "exact parameter leaves the finite curve",
        ))
    }
    fn point_on_span(
        &self,
        span: usize,
        parameter: &Real,
        dec: &Decider,
    ) -> Result<Point3, Refusal> {
        if let Some(transport) = self.transport() {
            return Ok(transport
                .pose
                .apply_point(&transport.source.point_on_span(span, parameter, dec)?));
        }
        let p = self.query_span_polynomials(span, dec)?;
        let denominator = p[3].eval_real(std::slice::from_ref(parameter));
        Ok(Point3::new(
            &p[0].eval_real(std::slice::from_ref(parameter)) / &denominator,
            &p[1].eval_real(std::slice::from_ref(parameter)) / &denominator,
            &p[2].eval_real(std::slice::from_ref(parameter)) / &denominator,
        ))
    }
    fn first_on_span(
        &self,
        span: usize,
        parameter: &Real,
        dec: &Decider,
    ) -> Result<crate::Vector3, Refusal> {
        if let Some(transport) = self.transport() {
            return Ok(transport
                .pose
                .apply_vector(&transport.source.first_on_span(span, parameter, dec)?));
        }
        let p = self.query_span_polynomials(span, dec)?;
        let denominator = p[3].eval_real(std::slice::from_ref(parameter));
        let weight_derivative = p[3].partial(0).eval_real(std::slice::from_ref(parameter));
        let derivative = |i: usize| {
            let value = p[i].eval_real(std::slice::from_ref(parameter));
            (&p[i].partial(0).eval_real(std::slice::from_ref(parameter)) * &denominator
                - &value * &weight_derivative)
                / denominator.square()
        };
        Ok(crate::Vector3::new(
            derivative(0),
            derivative(1),
            derivative(2),
        ))
    }
    /// Exact position at a proven finite parameter, without fitting or rounding.
    pub fn point_at(&self, parameter: &Real, dec: &mut Decider) -> Result<Point3, Refusal> {
        let span = self.span_for(parameter, dec)?;
        self.point_on_span(span, parameter, dec)
    }
    /// Exact first derivative on the selected knot side.
    pub fn first_at(&self, parameter: &Real, dec: &mut Decider) -> Result<crate::Vector3, Refusal> {
        let span = self.span_for(parameter, dec)?;
        self.first_on_span(span, parameter, dec)
    }

    /// Finds an exact point preimage in deterministic knot-span order.
    /// Coordinate-polynomial gcd recovers a common parameter directly in the
    /// existing coefficient field, avoiding unrelated one-coordinate roots.
    /// A closed seam selects its first preimage; this is not a uniqueness proof
    /// for an arbitrary unchecked, possibly self-intersecting curve.
    pub fn parameter_of<'a>(
        &'a self,
        point: &Point3,
        dec: &mut Decider,
    ) -> Result<Option<SplineCurveParameter<'a>>, Refusal> {
        self.preimage(point, dec, false)
    }
    /// As [`Self::keep_unique_parameter`] when one span holds `value` by an
    /// exact rational comparison or a hardware enclosure strictly inside it;
    /// otherwise only the patch rows are kept.
    pub fn keep_unique_point(&self, point: &Point3, value: &Real, dec: &Decider) {
        let span = self.spans().find_map(|(span, [lo, hi])| {
            let inside = match value.rational_ref() {
                Some(value) => lo <= value && value <= hi,
                None => {
                    let at = value.approx();
                    Real::from_rational(lo.clone()).approx().hi() < at.lo()
                        && at.hi() < Real::from_rational(hi.clone()).approx().lo()
                }
            };
            inside.then_some(span)
        });
        match span {
            Some(span) => self.keep_unique_parameter(point, span, value, dec),
            None => self.place_on_rows(point, value, dec),
        }
    }
    /// Records that `value` in `span` is this curve's only parameter at
    /// `point`, for inverses later in the same request. The caller proves it
    /// is the only one: a solver that found every parameter where the curve
    /// meets a surface through the point, and no other at that position.
    pub fn keep_unique_parameter(&self, point: &Point3, span: usize, value: &Real, dec: &Decider) {
        if let Definition::Owned(owned) = &self.definition {
            owned.placed.keep(point, &(span, value.clone()), dec);
        }
        self.place_on_rows(point, value, dec);
    }
    /// Finds a unique preimage, identifying structurally shared closed endpoints.
    /// Other multiple preimages refuse; ordering never selects an arbitrary branch.
    pub fn unique_parameter_of<'a>(
        &'a self,
        point: &Point3,
        dec: &mut Decider,
    ) -> Result<Option<SplineCurveParameter<'a>>, Refusal> {
        self.preimage(point, dec, true)
    }
    fn preimage<'a>(
        &'a self,
        point: &Point3,
        dec: &mut Decider,
        unique: bool,
    ) -> Result<Option<SplineCurveParameter<'a>>, Refusal> {
        dec.check_deadline()?;
        if let Definition::Owned(owned) = &self.definition
            && let Some((span, value)) = owned.placed.get(point, dec)?
        {
            return Ok(Some(SplineCurveParameter {
                curve: self,
                span,
                value,
            }));
        }
        if let Some(transport) = self.transport() {
            return Ok(transport
                .source
                .preimage(&transport.inverse.apply_point(point), dec, unique)?
                .map(|parameter| SplineCurveParameter {
                    curve: self,
                    span: parameter.span,
                    value: parameter.value,
                }));
        }
        math::validate_point(point, dec)?;
        let bits = 128.min(dec.policy().max_precision_bits);
        if bits == 0 {
            return Err(Refusal::new(
                "numbers.precision-limit",
                "no curve-inverse working precision",
            ));
        }
        let query = [
            dec.enclose_at(&point.x, bits)?,
            dec.enclose_at(&point.y, bits)?,
            dec.enclose_at(&point.z, bits)?,
        ];
        let mut found: Option<SplineCurveParameter<'a>> = None;
        let canonical_seam = unique && self.is_closed() == Some(true);
        for (span, interval) in self.spans() {
            dec.check_deadline()?;
            let mut possible = true;
            for axis in 0..3 {
                let mut hull: Option<Ball> = None;
                for i in span - self.degree()..=span {
                    let control = self.control(i);
                    let coordinate = [&control.x, &control.y, &control.z][axis];
                    let value = dec.enclose_at(coordinate, bits)?;
                    hull = Some(match hull {
                        None => value,
                        Some(old) => old.hull(&value),
                    });
                }
                let hull = hull.expect("nonempty positive-weight span hull");
                if query[axis].hi() < hull.lo() || query[axis].lo() > hull.hi() {
                    possible = false;
                    break;
                }
            }
            if !possible {
                continue;
            }
            let coordinates = self.query_span_polynomials(span, dec)?;
            let mut common: Option<RealPoly> = None;
            let mut excluded = false;
            for (coordinate, target) in coordinates[..3].iter().zip([&point.x, &point.y, &point.z])
            {
                let equation = coordinate - &coordinates[3].scale(target);
                if equation.is_zero(dec)? {
                    continue;
                }
                let factor = match &common {
                    None => equation,
                    Some(old) => old.gcd(&equation, dec)?,
                };
                if factor.total_degree(dec)? == Some(0) {
                    excluded = true;
                    break;
                }
                common = Some(factor);
            }
            if excluded {
                continue;
            }
            let Some(common) = common else {
                return Err(Refusal::new(
                    "shapes.spline-inverse",
                    "constant curve has no isolated point preimage",
                ));
            };
            for parameter in small_roots(&common, dec)? {
                if math::sign(
                    &(&parameter - &Real::from_rational(interval[0].clone())),
                    dec,
                )? != Sign::Negative
                    && math::sign(
                        &(&parameter - &Real::from_rational(interval[1].clone())),
                        dec,
                    )? != Sign::Positive
                {
                    let mut candidate = SplineCurveParameter {
                        curve: self,
                        span,
                        value: parameter,
                    };
                    if !unique {
                        return Ok(Some(candidate));
                    }
                    if canonical_seam
                        && math::sign(
                            &(&candidate.value - &Real::from_rational(self.domain()[1].clone())),
                            dec,
                        )? == Sign::Zero
                    {
                        candidate.span = self.degree();
                        candidate.value = Real::from_rational(self.domain()[0].clone());
                    }
                    if let Some(old) = &found {
                        if math::sign(&(&candidate.value - &old.value), dec)? != Sign::Zero {
                            return Err(Refusal::new(
                                "shapes.spline-ambiguous-parameter",
                                "point has distinct finite spline preimages",
                            ));
                        }
                    } else {
                        found = Some(candidate);
                    }
                }
            }
        }
        // A proved unique preimage is kept for the request's later questions,
        // on this curve and on the patch rows it records.
        if unique && let Some(parameter) = &found {
            self.keep_unique_parameter(point, parameter.span, &parameter.value, dec);
        }
        Ok(found)
    }
}

fn small_roots(polynomial: &RealPoly, dec: &mut Decider) -> Result<Vec<Real>, Refusal> {
    let degree = polynomial.total_degree(dec)?;
    let terms = polynomial.terms();
    let coefficient = |power| {
        terms
            .iter()
            .find(|(m, _)| m.exponents()[0] == power)
            .map_or_else(Real::zero, |(_, c)| c.clone())
    };
    match degree {
        None | Some(0) => Ok(Vec::new()),
        Some(1) => Ok(vec![-coefficient(0) / coefficient(1)]),
        Some(2) => {
            let a = coefficient(2);
            let b = coefficient(1);
            let c = coefficient(0);
            let discriminant = b.square() - &Real::from_i64(4) * &(&a * &c);
            let denominator = &Real::from_i64(2) * &a;
            match math::sign(&discriminant, dec)? {
                Sign::Negative => Ok(Vec::new()),
                Sign::Zero => Ok(vec![-b / denominator]),
                Sign::Positive => {
                    let root = discriminant.sqrt();
                    let negative = -b;
                    let mut values = vec![
                        (&negative - &root) / denominator.clone(),
                        (&negative + &root) / denominator,
                    ];
                    if math::sign(&a, dec)? == Sign::Negative {
                        values.swap(0, 1);
                    }
                    Ok(values)
                }
            }
        }
        _ => polynomial.real_roots(dec),
    }
}
