//! Exact homogeneous equations on finite tensor-product knot spans.

use super::*;
use catallax_numbers::{MPoly, RealPoly};
use std::borrow::Cow;
use std::collections::VecDeque;
use std::rc::Rc;

type HomogeneousPolynomials = [RealPoly; 4];

fn symbolic_de_boor(
    mut values: Vec<Cow<'_, HomogeneousPolynomials>>,
    knots: &[Rational],
    span: usize,
    axis: usize,
    dec: &Decider,
) -> Result<HomogeneousPolynomials, Refusal> {
    let degree = values.len() - 1;
    let variable = RealPoly::var(2, axis);
    let one = RealPoly::constant(2, Real::one());
    for r in 1..=degree {
        for j in (r..=degree).rev() {
            dec.check_deadline()?;
            let index = span - degree + j;
            let width = &knots[index + degree + 1 - r] - &knots[index];
            if width <= Rational::zero() {
                return Err(invalid("zero-support symbolic surface basis"));
            }
            let alpha = (&variable - &RealPoly::constant(2, knots[index].clone().into())).scale(
                &Real::from_rational(width.recip().expect("positive knot width")),
            );
            let complement = &one - &alpha;
            values[j] = Cow::Owned(std::array::from_fn(|coordinate| {
                &complement * &values[j - 1][coordinate] + &alpha * &values[j][coordinate]
            }));
        }
    }
    Ok(values.pop().expect("nonempty symbolic basis").into_owned())
}

pub(super) fn blossom(
    values: &mut [[Real; 4]],
    knots: &[Rational],
    span: usize,
    bounds: [&Rational; 2],
    high_arguments: usize,
    dec: &Decider,
) -> Result<(), Refusal> {
    let degree = values.len() - 1;
    let one = Rational::one();
    for r in 1..=degree {
        let parameter = bounds[usize::from(r > degree - high_arguments)];
        for j in (r..=degree).rev() {
            dec.check_deadline()?;
            let index = span - degree + j;
            let width = &knots[index + degree + 1 - r] - &knots[index];
            let alpha = &(parameter - &knots[index]) / &width;
            if alpha == one {
                continue;
            }
            let (before, current) = values.split_at_mut(j);
            if alpha.is_zero() {
                current[0] = before[j - 1].clone();
                continue;
            }
            let beta = Real::from_rational(&one - &alpha);
            let alpha = Real::from_rational(alpha);
            for (value, previous) in current[0].iter_mut().zip(&before[j - 1]) {
                *value = &beta * previous + &alpha * &*value;
            }
        }
    }
    Ok(())
}

/// Reuses the first de Boor pass across adjacent spans of one surface.
pub struct SpanPolynomialEvaluator<'a> {
    surface: &'a BSplineSurface,
    // Columns are consecutive from `first[1]` and all use span `first[0]`.
    first: [usize; 2],
    columns: VecDeque<HomogeneousPolynomials>,
}

impl SpanPolynomialEvaluator<'_> {
    /// Evaluates the same global homogeneous polynomials as
    /// [`BSplineSurface::span_polynomials`]. Spans must advance in u-major
    /// order. Spans can be skipped; only one knot window is retained.
    pub fn evaluate(&mut self, span: [usize; 2], dec: &Decider) -> Result<[RealPoly; 4], Refusal> {
        dec.check_deadline()?;
        self.surface.span_domain(span)?;
        let [u, v] = span;
        let first_v = v - self.surface.data.degrees[1];
        if [u, first_v] <= self.first {
            return Err(Refusal::new(
                "shapes.bspline-span-order",
                "span polynomial queries must advance in u-major order",
            ));
        }
        if u != self.first[0] {
            self.columns.clear();
        } else {
            let discard = (first_v - self.first[1]).min(self.columns.len());
            self.columns.drain(..discard);
        }
        self.first = [u, first_v];
        for column in first_v + self.columns.len()..=v {
            self.columns
                .push_back(self.surface.span_u_column(u, column, dec)?);
        }
        self.surface
            .finish_symbolic_span(self.columns.iter().map(Cow::Borrowed).collect(), v, dec)
    }
}

impl BSplineSurface {
    /// Expanded-knot indices of every nonzero tensor span, in u-major order.
    pub fn span_indices(&self) -> impl Iterator<Item = [usize; 2]> + '_ {
        let net = &self.data.jets.value;
        net.spans(0)
            .flat_map(move |u| net.spans(1).map(move |v| [u, v]))
    }

    /// Creates a local evaluator for a forward traversal of the knot spans.
    pub fn span_polynomial_evaluator(&self) -> SpanPolynomialEvaluator<'_> {
        SpanPolynomialEvaluator {
            surface: self,
            first: [0; 2],
            columns: VecDeque::new(),
        }
    }

    /// Homogeneous [X,Y,Z,W] polynomials in the original global parameters.
    /// The caller retains the selected finite knot rectangle; these equations
    /// do not authorise extrapolation beyond it.
    pub fn span_polynomials(
        &self,
        span: [usize; 2],
        dec: &Decider,
    ) -> Result<[RealPoly; 4], Refusal> {
        dec.check_deadline()?;
        self.span_domain(span)?;
        let columns = (span[1] - self.data.degrees[1]..=span[1])
            .map(|v| self.span_u_column(span[0], v, dec).map(Cow::Owned))
            .collect::<Result<_, _>>()?;
        self.finish_symbolic_span(columns, span[1], dec)
    }

    fn span_u_column(
        &self,
        u_span: usize,
        v_control: usize,
        dec: &Decider,
    ) -> Result<HomogeneousPolynomials, Refusal> {
        let net = self.value_net();
        let controls = (u_span - net.degrees[0]..=u_span)
            .map(|u| {
                Cow::Owned(
                    net.controls[u * net.count[1] + v_control]
                        .each_ref()
                        .map(|value| RealPoly::constant(2, value.clone())),
                )
            })
            .collect();
        symbolic_de_boor(controls, &net.knots[0], u_span, 0, dec)
    }

    fn finish_symbolic_span(
        &self,
        columns: Vec<Cow<'_, HomogeneousPolynomials>>,
        v_span: usize,
        dec: &Decider,
    ) -> Result<HomogeneousPolynomials, Refusal> {
        let mut value = symbolic_de_boor(columns, &self.data.knots[1], v_span, 1, dec)?;
        if self.data.constant_weight {
            value[3] = RealPoly::constant(2, self.data.weights[0].clone());
        }
        Ok(value)
    }

    /// Extracts the homogeneous polynomials `[X, Y, Z, W]` for a selected
    /// nonempty knot rectangle in the original surface parameters.
    pub fn rational_span_polynomials(
        &self,
        span: [usize; 2],
        dec: &mut Decider,
    ) -> Result<[MPoly; 4], Refusal> {
        self.span_domain_budgeted(span, dec)?;
        Self::evaluate_rational_span(
            &self.data.jets.value,
            span,
            dec,
            |point| point.map(|c| MPoly::constant(2, c)),
            |line, axis, dec| self.rational_symbolic_line(line, span[axis], axis, dec),
        )
    }

    fn rational_symbolic_line(
        &self,
        values: &mut [[MPoly; 4]],
        span: usize,
        axis: usize,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let degree = values.len() - 1;
        let knots = &self.data.knots[axis];
        let variable = MPoly::var(2, axis);
        let one = MPoly::constant(2, Rational::one());
        for r in 1..=degree {
            let active = &values[r - 1..];
            dec.reserve_exact_steps((active.len() as u64).saturating_mul(16))?;
            let terms = active.iter().flatten().fold(0u64, |total, polynomial| {
                total.saturating_add(polynomial.term_count() as u64)
            });
            dec.reserve_exact_steps(terms.saturating_mul(16))?;
            for j in (r..=degree).rev() {
                let index = span - degree + j;
                let width = dec.exact_sub(&knots[index + degree + 1 - r], &knots[index])?;
                let inverse = dec.exact_div(&Rational::one(), &width)?;
                let knot = MPoly::constant(2, dec.exact_clone(&knots[index])?);
                let alpha = variable
                    .sub_budgeted(&knot, dec)?
                    .scale_budgeted(&inverse, dec)?;
                let beta = one.sub_budgeted(&alpha, dec)?;
                let (before, current) = values.split_at_mut(j);
                for (value, previous) in current[0].iter_mut().zip(&before[j - 1]) {
                    let left = beta.mul_budgeted(previous, dec)?;
                    let right = alpha.mul_budgeted(value, dec)?;
                    *value = left.add_budgeted(&right, dec)?;
                }
            }
        }
        Ok(())
    }

    fn rational_span_net<const N: usize>(
        source: &Net<[impl OffsetCoefficient; N]>,
        span: [usize; 2],
        dec: &mut Decider,
    ) -> Result<Vec<[Rational; N]>, Refusal> {
        let count = (source.degrees[0] + 1) * (source.degrees[1] + 1);
        dec.reserve_exact_steps(count as u64)?;
        let mut net = Vec::new();
        net.try_reserve_exact(count)
            .map_err(|err| Refusal::new("shapes.spline-construction-memory", err.to_string()))?;
        for u in span[0] - source.degrees[0]..=span[0] {
            for v in span[1] - source.degrees[1]..=span[1] {
                let mut point = [(); N].map(|_| Rational::zero());
                for (out, value) in point
                    .iter_mut()
                    .zip(&source.controls[u * source.count[1] + v])
                {
                    *out = value.rational_for_offset(dec)?;
                }
                net.push(point);
            }
        }
        Ok(net)
    }

    fn rational_blossom_factors(
        degree: usize,
        knots: &[Rational],
        span: usize,
        bounds: [&Rational; 2],
        dec: &mut Decider,
    ) -> Result<[Vec<[Rational; 2]>; 2], Refusal> {
        let one = Rational::one();
        let mut factors = [Vec::new(), Vec::new()];
        let sides = if dec.exact_eq(bounds[0], bounds[1])? {
            1
        } else {
            2
        };
        let d = degree as u128;
        let entries = d * (d + 1) / 2 * sides as u128;
        let entries = u64::try_from(entries).map_err(|_| {
            Refusal::new("numbers.budget-exhausted", "blossom factor count overflows")
        })?;
        dec.reserve_exact_steps(entries)?;
        for r in 1..=degree {
            for j in (r..=degree).rev() {
                let index = span - degree + j;
                let left = &knots[index];
                let right = &knots[index + degree + 1 - r];
                let width = dec.exact_sub(right, left)?;
                for side in 0..sides {
                    let pair = if dec.exact_eq(bounds[side], left)? {
                        [Rational::one(), Rational::zero()]
                    } else if dec.exact_eq(bounds[side], right)? {
                        [Rational::zero(), Rational::one()]
                    } else {
                        let offset = dec.exact_sub(bounds[side], left)?;
                        let alpha = dec.exact_div(&offset, &width)?;
                        [dec.exact_sub(&one, &alpha)?, alpha]
                    };
                    factors[side].push(pair);
                }
            }
        }
        Ok(factors)
    }

    fn rational_blossom<const N: usize>(
        values: &mut [[Rc<Rational>; N]],
        factors: &[Vec<[Rational; 2]>; 2],
        high_arguments: usize,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let degree = values.len() - 1;
        // The first factor table has one entry per inner iteration, including
        // endpoint and equal-control blends that do no rational arithmetic.
        dec.reserve_exact_steps(factors[0].len() as u64)?;
        let mut index = 0;
        for r in 1..=degree {
            let side = usize::from(r > degree - high_arguments);
            for j in (r..=degree).rev() {
                let [beta, alpha] = &factors[side][index];
                index += 1;
                if beta.is_zero() {
                    continue;
                }
                let (before, current) = values.split_at_mut(j);
                if alpha.is_zero() {
                    current[0] = before[j - 1].clone();
                    continue;
                }
                for (value, previous) in current[0].iter_mut().zip(&before[j - 1]) {
                    if Rc::ptr_eq(value, previous) || dec.exact_eq(value, previous)? {
                        continue;
                    }
                    let left = dec.exact_mul(beta, previous)?;
                    let right = dec.exact_mul(alpha, value)?;
                    *value = Rc::new(if left.is_zero() {
                        right
                    } else if right.is_zero() {
                        left
                    } else {
                        dec.exact_add(&left, &right)?
                    });
                }
            }
        }
        Ok(())
    }

    /// Evaluates a rational point in the selected closed knot span.
    pub fn rational_point_on_span(
        &self,
        span: [usize; 2],
        uv: [&Rational; 2],
        dec: &mut Decider,
    ) -> Result<[Rational; 3], Refusal> {
        let [x, y, z, w] = self.checked_homogeneous_point(span, uv, dec)?;
        Ok([
            dec.exact_div(&x, &w)?,
            dec.exact_div(&y, &w)?,
            dec.exact_div(&z, &w)?,
        ])
    }

    fn checked_homogeneous_point(
        &self,
        span: [usize; 2],
        uv: [&Rational; 2],
        dec: &mut Decider,
    ) -> Result<[Rational; 4], Refusal> {
        for (axis, bounds) in self
            .span_domain_budgeted(span, dec)?
            .into_iter()
            .enumerate()
        {
            if dec.exact_cmp(uv[axis], bounds[0])?.is_lt()
                || dec.exact_cmp(uv[axis], bounds[1])?.is_gt()
            {
                return Err(invalid("parameter leaves its owned knot rectangle"));
            }
        }
        Self::rational_homogeneous_point(&self.data.jets.value, span, uv, dec)
    }

    /// Evaluates position and the u and v derivatives in the selected closed
    /// knot span. At a knot, the selected span determines the one-sided values.
    pub fn rational_first_on_span(
        &self,
        span: [usize; 2],
        uv: [&Rational; 2],
        dec: &mut Decider,
    ) -> Result<([Rational; 3], [[Rational; 3]; 2]), Refusal> {
        let [x, y, z, weight] = self.checked_homogeneous_point(span, uv, dec)?;
        let point = [
            dec.exact_div(&x, &weight)?,
            dec.exact_div(&y, &weight)?,
            dec.exact_div(&z, &weight)?,
        ];
        let mut first = [(); 2].map(|_| [(); 3].map(|_| Rational::zero()));
        for (axis, tangent) in first.iter_mut().enumerate() {
            let mut derivative_span = span;
            derivative_span[axis] -= 1;
            let net = self
                .data
                .jets
                .get(axis + 1)
                .expect("positive surface degrees");
            let d = Self::rational_homogeneous_point(net, derivative_span, uv, dec)?;
            for (i, value) in tangent.iter_mut().enumerate() {
                let correction = dec.exact_mul(&point[i], &d[3])?;
                let numerator = dec.exact_sub(&d[i], &correction)?;
                *value = dec.exact_div(&numerator, &weight)?;
            }
        }
        Ok((point, first))
    }

    fn rational_homogeneous_point(
        net: &Net,
        span: [usize; 2],
        uv: [&Rational; 2],
        dec: &mut Decider,
    ) -> Result<[Rational; 4], Refusal> {
        let factors = [
            Self::rational_blossom_factors(
                net.degrees[0],
                &net.knots[0],
                span[0],
                [uv[0]; 2],
                dec,
            )?,
            Self::rational_blossom_factors(
                net.degrees[1],
                &net.knots[1],
                span[1],
                [uv[1]; 2],
                dec,
            )?,
        ];
        let point = Self::evaluate_rational_span(
            net,
            span,
            dec,
            |point| point.map(Rc::new),
            |line, axis, dec| Self::rational_blossom(line, &factors[axis], 0, dec),
        )?;
        Self::own_rational_point(point, dec)
    }

    fn own_rational_point<const N: usize>(
        point: [Rc<Rational>; N],
        dec: &mut Decider,
    ) -> Result<[Rational; N], Refusal> {
        let mut result = [(); N].map(|_| Rational::zero());
        for (output, value) in result.iter_mut().zip(point) {
            *output = match Rc::try_unwrap(value) {
                Ok(value) => value,
                Err(shared) => dec.exact_clone(&shared)?,
            };
        }
        Ok(result)
    }

    fn evaluate_rational_span<T>(
        source: &Net,
        span: [usize; 2],
        dec: &mut Decider,
        map: impl Fn([Rational; 4]) -> [T; 4],
        mut reduce: impl FnMut(&mut [[T; 4]], usize, &mut Decider) -> Result<(), Refusal>,
    ) -> Result<[T; 4], Refusal> {
        let mut net = Self::rational_span_net(source, span, dec)?;
        let [nu, nv] = source.degrees.map(|degree| degree + 1);
        dec.reserve_exact_steps((nu as u64).saturating_add(nv as u64))?;
        let mut columns = Vec::with_capacity(nv);
        let mut line = Vec::with_capacity(nu);
        for v in 0..nv {
            line.clear();
            line.extend((0..nu).map(|u| map(std::mem::take(&mut net[u * nv + v]))));
            reduce(&mut line, 0, dec)?;
            columns.push(line.pop().unwrap());
        }
        reduce(&mut columns, 1, dec)?;
        Ok(columns.pop().unwrap())
    }

    /// Exact positive homogeneous Bézier net on one complete knot rectangle.
    /// Both parameter axes are normalised to [0,1], with u-major controls.
    /// Blossom extraction uses convex rational blends, not fitted samples or
    /// global-power coefficients with large translated knot coordinates.
    pub fn span_bezier_controls(
        &self,
        span: [usize; 2],
        dec: &Decider,
    ) -> Result<Vec<[Real; 4]>, Refusal> {
        let bounds = self.span_domain(span)?;
        self.bezier_controls_on(span, bounds, dec)
    }

    /// Exact positive homogeneous controls on a nonempty subrectangle of one
    /// knot span. The returned net uses local [0,1] parameters; the source knot
    /// coordinates and defining surface are unchanged.
    pub fn span_bezier_controls_on(
        &self,
        span: [usize; 2],
        bounds: [[&Rational; 2]; 2],
        dec: &Decider,
    ) -> Result<Vec<[Real; 4]>, Refusal> {
        let original = self.span_domain(span)?;
        for (part, whole) in bounds.iter().zip(original) {
            if part[0] < whole[0] || part[1] > whole[1] || part[0] >= part[1] {
                return Err(Refusal::new(
                    "shapes.bspline-domain",
                    "a Bezier subrectangle must lie within its nonzero knot span",
                ));
            }
        }
        self.bezier_controls_on(span, bounds, dec)
    }

    /// Validates an exact positive homogeneous tensor net without multiplying
    /// its numerators by the weights a second time.
    pub fn from_homogeneous(
        degrees: [usize; 2],
        knots: [Vec<Rational>; 2],
        count: [usize; 2],
        homogeneous: Vec<[Real; 4]>,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        if count[0].checked_mul(count[1]) != Some(homogeneous.len()) {
            return Err(invalid("homogeneous tensor control counts differ"));
        }
        for axis in 0..2 {
            validate_axis(degrees[axis], &knots[axis], count[axis], dec)?;
        }
        let data = validate_homogeneous(&homogeneous, dec)?;
        let net = Net {
            degrees,
            knots: knots.map(Arc::from),
            count,
            controls: homogeneous,
        };
        Ok(Self::from_net(
            net,
            data.controls,
            data.weights,
            data.lower,
            data.constant,
        ))
    }

    /// Retains precisely a subrectangle of one knot span as a clamped exact
    /// surface, in the original global parameters. Positivity and constant
    /// weights are inherited through the convex blossom construction.
    pub fn bezier_patch(
        &self,
        span: [usize; 2],
        bounds: [[&Rational; 2]; 2],
        dec: &Decider,
    ) -> Result<Self, Refusal> {
        let mut homogeneous = self.span_bezier_controls_on(span, bounds, dec)?;
        // A chart is kept as long as its face. A rational control point keeps
        // its number, not the sums that gave it: those hold every step of the
        // subdivision, and each later polynomial of the chart would repeat
        // them.
        for value in homogeneous.iter_mut().flatten() {
            if value.rational_leaf_ref().is_none()
                && let Some(number) = value.as_rational()
            {
                *value = Real::from_rational(number);
            }
        }
        let count = self.data.degrees.map(|degree| degree + 1);
        let knots = std::array::from_fn(|axis| {
            std::iter::repeat_n(bounds[axis][0].clone(), count[axis])
                .chain(std::iter::repeat_n(bounds[axis][1].clone(), count[axis]))
                .collect::<Vec<_>>()
                .into()
        });
        let mut controls = Vec::with_capacity(homogeneous.len());
        let mut weights = Vec::with_capacity(homogeneous.len());
        for point in &homogeneous {
            let weight = &point[3];
            controls.push(Point3::new(
                &point[0] / weight,
                &point[1] / weight,
                &point[2] / weight,
            ));
            weights.push(weight.clone());
        }
        let net = Net {
            degrees: self.data.degrees,
            knots,
            count,
            controls: homogeneous,
        };
        Ok(Self::from_net(
            net,
            controls,
            weights.into(),
            self.data.weight_lower.clone(),
            self.data.constant_weight,
        ))
    }

    fn span_domain(&self, span: [usize; 2]) -> Result<[[&Rational; 2]; 2], Refusal> {
        self.value_net().span_domain_with(span, |a, b| Ok(a < b))
    }

    fn span_domain_budgeted(
        &self,
        span: [usize; 2],
        dec: &mut Decider,
    ) -> Result<[[&Rational; 2]; 2], Refusal> {
        self.value_net().span_domain_budgeted(span, dec)
    }

    fn bezier_controls_on(
        &self,
        span: [usize; 2],
        bounds: [[&Rational; 2]; 2],
        dec: &Decider,
    ) -> Result<Vec<[Real; 4]>, Refusal> {
        dec.check_deadline()?;
        let count = self.data.degrees.map(|degree| degree + 1);
        let source = &self.data.jets.value;
        let mut net = Vec::with_capacity(count[0] * count[1]);
        for u in span[0] - self.data.degrees[0]..=span[0] {
            for v in span[1] - self.data.degrees[1]..=span[1] {
                net.push(source.controls[u * self.data.count[1] + v].clone());
            }
        }
        source.restrict_bezier_net(
            span,
            bounds,
            net,
            &mut &*dec,
            |dec, row, _, knots, span, bounds, i| blossom(row, knots, span, bounds, i, dec),
            |_, a, b| Ok(a == b),
        )
    }

    /// Reusable scratch storage for finite-span evaluation. The evaluator grows
    /// it when a later carrier needs more controls.
    pub fn span_workspace(&self) -> [Vec<[Ball; 4]>; 2] {
        self.data
            .degrees
            .map(|degree| Vec::with_capacity(degree + 1))
    }

    fn homogeneous_span<const N: usize>(
        &self,
        span: [usize; 2],
        domain: &[[Rational; 2]; 2],
        precision: u32,
        dec: &Decider,
        workspace: &mut [Vec<[Ball; 4]>; 2],
    ) -> Result<([[Ball; 4]; N], Ball), Refusal> {
        self.homogeneous_span_about(span, domain, None, precision, dec, workspace)
    }

    fn homogeneous_span_about<const N: usize>(
        &self,
        span: [usize; 2],
        domain: &[[Rational; 2]; 2],
        mut centre: Option<&mut Option<[Ball; 3]>>,
        precision: u32,
        dec: &Decider,
        workspace: &mut [Vec<[Ball; 4]>; 2],
    ) -> Result<([[Ball; 4]; N], Ball), Refusal> {
        for axis in 0..2 {
            if span[axis] < self.data.degrees[axis]
                || span[axis] >= self.data.count[axis]
                || domain[axis][0] > domain[axis][1]
                || domain[axis][0] < self.data.knots[axis][span[axis]]
                || domain[axis][1] > self.data.knots[axis][span[axis] + 1]
            {
                return Err(invalid("parameter box leaves its owned knot rectangle"));
            }
        }
        let orders = [[0, 0], [1, 0], [0, 1], [2, 0], [1, 1], [0, 2]];
        let mut values: [Option<[Ball; 4]>; N] = [const { None }; N];
        for (i, output) in values.iter_mut().enumerate() {
            *output = Some(match self.data.jets.get(i) {
                Some(net) => net.evaluate_span_about(
                    [span[0] - orders[i][0], span[1] - orders[i][1]],
                    domain.each_ref().map(|bounds| bounds.each_ref()),
                    centre.as_deref_mut(),
                    precision,
                    dec,
                    workspace,
                )?,
                None => std::array::from_fn(|_| zero(precision)),
            });
        }
        let values = values.map(|value| value.expect("requested owned derivative assigned"));
        let denominator = self.denominator(&values[0][3], precision, dec)?;
        Ok((values, denominator))
    }

    pub(crate) fn value_on_span(
        &self,
        span: [usize; 2],
        domain: &[[Rational; 2]; 2],
        precision: u32,
        dec: &Decider,
        workspace: &mut [Vec<[Ball; 4]>; 2],
    ) -> Result<[Ball; 3], Refusal> {
        let ([value], denominator) =
            self.homogeneous_span(span, domain, precision, dec, workspace)?;
        cartesian(&value, &denominator)
    }

    pub(crate) fn derivatives_on_span(
        &self,
        span: [usize; 2],
        domain: &[[Rational; 2]; 2],
        precision: u32,
        dec: &Decider,
        workspace: &mut [Vec<[Ball; 4]>; 2],
    ) -> Result<[[Ball; 3]; 2], Refusal> {
        self.derivatives_with(span, domain, None, precision, dec, workspace)
    }

    /// First derivatives on a parameter box, from the net moved so that the
    /// span's first control sits at the origin. Moving the net leaves the
    /// derivatives as they are, but the quotient rule's position term then
    /// measures from a point of the span, so the enclosure does not widen
    /// with the span's distance from the origin. The move costs no reads
    /// beyond the ones the plain bound makes.
    pub(crate) fn derivatives_on_span_centred(
        &self,
        span: [usize; 2],
        domain: &[[Rational; 2]; 2],
        precision: u32,
        dec: &Decider,
        workspace: &mut [Vec<[Ball; 4]>; 2],
    ) -> Result<[[Ball; 3]; 2], Refusal> {
        self.derivatives_with(span, domain, Some(&mut None), precision, dec, workspace)
    }

    fn derivatives_with(
        &self,
        span: [usize; 2],
        domain: &[[Rational; 2]; 2],
        centre: Option<&mut Option<[Ball; 3]>>,
        precision: u32,
        dec: &Decider,
        workspace: &mut [Vec<[Ball; 4]>; 2],
    ) -> Result<[[Ball; 3]; 2], Refusal> {
        let ([position, du, dv], denominator) =
            self.homogeneous_span_about(span, domain, centre, precision, dec, workspace)?;
        if self.data.constant_weight {
            return Ok([cartesian(&du, &denominator)?, cartesian(&dv, &denominator)?]);
        }
        let value = cartesian(&position, &denominator)?;
        Ok([
            quotient_first(&value, &du, &denominator)?,
            quotient_first(&value, &dv, &denominator)?,
        ])
    }

    /// Encloses a jet on an exact rational rectangle within one owned knot span.
    /// Exact endpoint addresses avoid a binary ball crossing a finite boundary.
    /// Span, rectangle and precision are checked before evaluation.
    pub fn jet_on_span(
        &self,
        span: [usize; 2],
        domain: &[[Rational; 2]; 2],
        precision: u32,
        dec: &Decider,
        workspace: &mut [Vec<[Ball; 4]>; 2],
    ) -> Result<BSplineJet, Refusal> {
        dec.check_deadline()?;
        if precision == 0 || precision > dec.policy().max_precision_bits {
            return Err(Refusal::new(
                "numbers.precision-limit",
                "spline span precision exceeds caller policy",
            ));
        }
        let (values, denominator) =
            self.homogeneous_span(span, domain, precision, dec, workspace)?;
        Self::cartesian_jet(values, denominator, precision)
    }
}

impl<C, const N: usize> Net<[C; N]> {
    pub(crate) fn span_domain_budgeted(
        &self,
        span: [usize; 2],
        dec: &mut Decider,
    ) -> Result<[[&Rational; 2]; 2], Refusal> {
        self.span_domain_with(span, |a, b| Ok(dec.exact_cmp(a, b)?.is_lt()))
    }

    fn span_domain_with(
        &self,
        span: [usize; 2],
        mut less: impl FnMut(&Rational, &Rational) -> Result<bool, Refusal>,
    ) -> Result<[[&Rational; 2]; 2], Refusal> {
        for (axis, &index) in span.iter().enumerate() {
            if index < self.degrees[axis]
                || index >= self.count[axis]
                || !less(&self.knots[axis][index], &self.knots[axis][index + 1])?
            {
                return Err(Refusal::new(
                    "shapes.bspline-domain",
                    "not a nonzero surface knot span",
                ));
            }
        }
        Ok(std::array::from_fn(|axis| {
            [
                &self.knots[axis][span[axis]],
                &self.knots[axis][span[axis] + 1],
            ]
        }))
    }

    pub(crate) fn rational_bezier_controls_on(
        &self,
        span: [usize; 2],
        bounds: [[&Rational; 2]; 2],
        dec: &mut Decider,
    ) -> Result<Vec<[Rational; N]>, Refusal>
    where
        C: OffsetCoefficient,
    {
        for (part, whole) in bounds.iter().zip(self.span_domain_budgeted(span, dec)?) {
            if dec.exact_cmp(part[0], whole[0])?.is_lt()
                || dec.exact_cmp(part[1], whole[1])?.is_gt()
                || !dec.exact_cmp(part[0], part[1])?.is_lt()
            {
                return Err(Refusal::new(
                    "shapes.bspline-domain",
                    "a Bezier subrectangle must lie within its nonzero knot span",
                ));
            }
        }
        let net = BSplineSurface::rational_span_net(self, span, dec)?;
        let row_len = self.degrees[0].max(self.degrees[1]) as u64 + 1;
        dec.reserve_exact_steps((net.len() as u64).saturating_add(row_len).saturating_mul(2))?;
        let mut factors = [None, None];
        self.restrict_bezier_net(
            span,
            bounds,
            net.into_iter().map(|point| point.map(Rc::new)).collect(),
            dec,
            |dec, row, axis, knots, span, bounds, i| {
                if factors[axis].is_none() {
                    factors[axis] = Some(BSplineSurface::rational_blossom_factors(
                        row.len() - 1,
                        knots,
                        span,
                        bounds,
                        dec,
                    )?);
                }
                BSplineSurface::rational_blossom(row, factors[axis].as_ref().unwrap(), i, dec)
            },
            Decider::exact_eq,
        )?
        .into_iter()
        .map(|point| BSplineSurface::own_rational_point(point, dec))
        .collect()
    }

    fn restrict_bezier_net<T: Clone, D>(
        &self,
        span: [usize; 2],
        bounds: [[&Rational; 2]; 2],
        mut net: Vec<[T; N]>,
        dec: &mut D,
        mut blend: impl FnMut(
            &mut D,
            &mut [[T; N]],
            usize,
            &[Rational],
            usize,
            [&Rational; 2],
            usize,
        ) -> Result<(), Refusal>,
        mut equal: impl FnMut(&mut D, &Rational, &Rational) -> Result<bool, Refusal>,
    ) -> Result<Vec<[T; N]>, Refusal> {
        let count = self.degrees.map(|degree| degree + 1);
        let maximum = count[0].max(count[1]);
        let mut row = Vec::new();
        let mut work = Vec::new();
        for axis in 0..2 {
            let degree = self.degrees[axis];
            let knots = &self.knots[axis];
            if equal(dec, bounds[axis][0], &knots[span[axis]])?
                && equal(dec, bounds[axis][1], &knots[span[axis] + 1])?
                && equal(dec, &knots[span[axis] - degree], &knots[span[axis]])?
                && equal(dec, &knots[span[axis] + 1], &knots[span[axis] + degree + 1])?
            {
                continue;
            }
            if row.capacity() == 0 {
                row.reserve_exact(maximum);
                work.reserve_exact(maximum);
            }
            for fixed in 0..count[1 - axis] {
                let at = |i| {
                    if axis == 0 {
                        i * count[1] + fixed
                    } else {
                        fixed * count[1] + i
                    }
                };
                row.clear();
                for i in 0..count[axis] {
                    row.push(net[at(i)].clone());
                }
                for i in 0..count[axis] {
                    work.clone_from(&row);
                    blend(dec, &mut work, axis, knots, span[axis], bounds[axis], i)?;
                    net[at(i)] = work.pop().expect("positive degree");
                }
            }
        }
        Ok(net)
    }
}

#[cfg(test)]
mod budget_tests {
    use super::*;
    use catallax_numbers::with_operation_budget;

    #[test]
    fn span_coefficients_match_exact_tensor_de_boor() {
        let knots: [Vec<Rational>; 2] = [
            [-2, -2, -2, -1, -1, 1, 3, 3, 3].as_slice(),
            [-3, -3, -3, -3, 0, 1, 1, 4, 4, 4, 4].as_slice(),
        ]
        .map(|axis| axis.iter().copied().map(Rational::from_i64).collect());
        let count = [6, 7];
        let controls: Vec<_> = (0..42)
            .map(|i| {
                Point3::new(
                    Real::from_i64(i % 6 - 2),
                    Real::from_i64(i * i % 17 - 8),
                    Real::from_i64(i % 3 - 1),
                )
            })
            .collect();
        let mut dec = Decider::default();
        for rational in [false, true] {
            let weights = (0..42)
                .map(|i| {
                    if rational {
                        Real::from(&Rational::from_i64(2 + i % 5) / &Rational::from_i64(3))
                    } else {
                        Real::one()
                    }
                })
                .collect();
            let surface = BSplineSurface::new(
                [2, 3],
                knots.clone(),
                count,
                controls.clone(),
                weights,
                &mut dec,
            )
            .unwrap();
            let mut evaluator = surface.span_polynomial_evaluator();
            let mut saved = 0;
            for span in surface.span_indices() {
                let expected = surface.rational_span_polynomials(span, &mut dec).unwrap();
                let (cold, cold_work) =
                    with_operation_budget(u64::MAX, || surface.span_polynomials(span, &dec));
                let (cached, cached_work) =
                    with_operation_budget(u64::MAX, || evaluator.evaluate(span, &dec));
                saved += cold_work.used.checked_sub(cached_work.used).unwrap();
                for actual in [cold.unwrap(), cached.unwrap()] {
                    assert_eq!(
                        actual.each_ref().map(|poly| poly.rational().unwrap()),
                        expected.each_ref(),
                        "rational weights: {rational}; span: {span:?}"
                    );
                }
            }
            assert!(saved > 0, "overlapping columns must not be charged again");
        }
    }

    #[test]
    fn sparse_span_scan_preserves_exact_algebraic_coefficients() {
        let root = Real::from_i64(2).sqrt();
        let controls = (0..=1)
            .flat_map(|u| {
                let x = if u == 0 { Real::zero() } else { root.clone() };
                (0..=4)
                    .map(move |v| Point3::new(x.clone(), Real::from_i64(v), Real::from_i64(u * v)))
            })
            .collect();
        let knots = [[0, 0, 1, 1].as_slice(), [0, 0, 1, 2, 3, 4, 4].as_slice()]
            .map(|axis| axis.iter().copied().map(Rational::from_i64).collect());
        let mut dec = Decider::default();
        let surface = BSplineSurface::new(
            [1, 1],
            knots,
            [2, 5],
            controls,
            vec![Real::one(); 10],
            &mut dec,
        )
        .unwrap();
        // Each patch is the bilinear interpolation of (sqrt(2)u, v, uv).
        let u = RealPoly::var(2, 0);
        let v = RealPoly::var(2, 1);
        let expected = [
            u.scale(&root),
            v.clone(),
            &u * &v,
            RealPoly::constant(2, Real::one()),
        ];
        let mut evaluator = surface.span_polynomial_evaluator();
        for span in [[1, 1], [1, 2], [1, 4]] {
            let actual = evaluator.evaluate(span, &dec).unwrap();
            for (actual, expected) in actual.iter().zip(&expected) {
                assert!(actual.equals(expected, &mut dec).unwrap(), "span {span:?}");
            }
        }
        assert_eq!(
            evaluator.evaluate([1, 3], &dec).unwrap_err().code,
            "shapes.bspline-span-order"
        );
    }

    #[test]
    fn endpoint_blossom_reserves_the_traversal_before_moving_controls() {
        let degree = 8;
        let steps = degree * (degree + 1) / 2;
        let factors = [vec![[Rational::one(), Rational::zero()]; steps], vec![]];
        let mut controls: Vec<[Rc<Rational>; 4]> = (0..=degree)
            .map(|i| std::array::from_fn(|_| Rc::new(Rational::from_i64(i as i64))))
            .collect();
        let original = controls.clone();
        let (result, _) = with_operation_budget(steps as u64 - 1, || {
            BSplineSurface::rational_blossom(&mut controls, &factors, 0, &mut Decider::default())
        });
        assert_eq!(result.unwrap_err().code, "numbers.operation-budget");
        assert_eq!(controls, original);
        BSplineSurface::rational_blossom(&mut controls, &factors, 0, &mut Decider::default())
            .unwrap();
        assert_eq!(controls[degree], original[0]);
    }
}
