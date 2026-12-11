//! Exact clipped graph pieces of a retained regular section.

use super::*;
use crate::rational_patch::trace_series::series;
use catallax_numbers::Ball;

const JET_DERIVATIVE: &str = "section trace jets need a strict transverse derivative enclosure";

/// One ordered subarc in a certified section cell. Its free chart coordinate
/// varies affinely on [0, 1]; its other coordinate is the cell's unique root.
#[derive(Clone, Debug)]
pub struct SectionTracePiece {
    branch: PatchSectionBranch,
    cell: usize,
    ends: [[Real; 2]; 2],
    equation: RealPoly,
    transverse: RealPoly,
    /// The cut's derivative in the free coordinate.
    along: RealPoly,
    slope: Sign,
}

impl PatchSectionBranch {
    /// Complete ordered cell pieces of a finite natural arc. Equal endpoints
    /// select a whole closed component. An open component needs both endpoints.
    pub fn trace_arc(
        &self,
        from: Option<&Point3>,
        to: Option<&Point3>,
        dec: &mut Decider,
    ) -> Result<Vec<SectionTracePiece>, Refusal> {
        let before = dec.stats().coincident_separation;
        let endpoint =
            |name: &str, point: &Point3, dec: &mut Decider| -> Result<(Real, [Real; 2]), Refusal> {
                let span = catallax_numbers::OperationSpan::begin(
                    "brep",
                    &name,
                    "section.trace-endpoint",
                    dec,
                );
                let (cell, fraction, at) = self.locate(point, dec)?.ok_or_else(|| {
                    failure("trace endpoint is outside its retained section component")
                })?;
                let at = match at {
                    Some(at) => at,
                    None => self.cells[cell].ends
                        [usize::from(exact_sign(&fraction, dec)? != Sign::Zero)]
                    .clone(),
                };
                span.finish(dec, None, None);
                Ok((Real::from_i64(cell as i64) + fraction, at))
            };
        let count = Real::from_i64(self.cells.len() as i64);
        let (start, mut end, start_at, end_at) = match (from, to) {
            (None, None) if self.closed => (
                Real::zero(),
                count.clone(),
                self.cells[0].ends[0].clone(),
                self.cells.last().unwrap().ends[1].clone(),
            ),
            (Some(from), Some(to)) => {
                let (start, start_at) = endpoint("start", from, dec)?;
                let (end, end_at) = endpoint("end", to, dec)?;
                (start, end, start_at, end_at)
            }
            _ => return Err(failure("an open section trace needs both finite endpoints")),
        };
        let order = exact_sign(&(&end - &start), dec)?;
        if order != Sign::Positive {
            if !self.closed {
                return Err(failure(
                    "open section trace endpoints oppose its natural direction",
                ));
            }
            end = &end + &count;
        }
        let assembly = catallax_numbers::OperationSpan::begin(
            "brep",
            &"section",
            "section.trace-assembly",
            dec,
        );
        let mut pieces = Vec::new();
        for turn in 0..=usize::from(self.closed) {
            for (index, cell) in self.cells.iter().enumerate() {
                dec.check_deadline()?;
                let low = Real::from_i64((turn * self.cells.len() + index) as i64);
                let high = &low + &Real::one();
                let a = if exact_sign(&(&start - &low), dec)? == Sign::Positive {
                    start.clone()
                } else {
                    low.clone()
                };
                let b = if exact_sign(&(&end - &high), dec)? == Sign::Negative {
                    end.clone()
                } else {
                    high.clone()
                };
                if exact_sign(&(&b - &a), dec)? != Sign::Positive {
                    continue;
                }
                let first = if exact_sign(&(&a - &low), dec)? == Sign::Zero {
                    cell.ends[0].clone()
                } else {
                    start_at.clone()
                };
                let last = if exact_sign(&(&b - &high), dec)? == Sign::Zero {
                    cell.ends[1].clone()
                } else {
                    end_at.clone()
                };
                let equation = self.surface.equation(self.span(cell));
                let transverse = equation.partial(cell.solved);
                let along = equation.partial(1 - cell.solved);
                let middle = midpoint(&cell.domain).map(Real::from_rational);
                let slope = exact_sign(&transverse.eval_real(&middle), dec)?;
                if slope == Sign::Zero {
                    return Err(failure(
                        "a retained graph cell lost its strict transverse derivative",
                    ));
                }
                pieces.push(SectionTracePiece {
                    branch: self.clone(),
                    cell: index,
                    ends: [first, last],
                    equation,
                    transverse,
                    along,
                    slope,
                });
            }
        }
        if pieces.is_empty() || dec.stats().coincident_separation != before {
            return Err(failure(
                "section trace clipping needs exact endpoint ownership",
            ));
        }
        assembly.finish(dec, None, None);
        Ok(pieces)
    }
}

impl SectionTracePiece {
    /// Whether a Taylor enclosure stopped because its parameter interval
    /// was too wide to separate the regular derivative from zero.
    pub fn can_subdivide_jet_refusal(refusal: &Refusal) -> bool {
        refusal.code == SECTION_REFUSAL && refusal.detail == JET_DERIVATIVE
    }

    fn cell(&self) -> &ArcCell {
        &self.branch.cells[self.cell]
    }

    fn parameters(&self, t: &Ball, dec: &Decider) -> Result<[Ball; 2], Refusal> {
        match self.parameters_from_middle(t, dec) {
            // Rounding can widen the free range past a clipped end, where
            // the middle has no root in the cell. The contraction over the
            // whole range asks for none there.
            Err(refusal) if refusal.code == SECTION_REFUSAL => self.parameters_over_range(t, dec),
            found => found,
        }
    }

    /// The parameter box over `t` from the root at the middle of the free
    /// range, widened to the whole range by two lines the curve does not
    /// reach.
    fn parameters_from_middle(&self, t: &Ball, dec: &Decider) -> Result<[Ball; 2], Refusal> {
        let bits = t.precision();
        if bits > dec.policy().max_precision_bits
            || t.lo() < Rational::zero()
            || t.hi() > Rational::one()
        {
            return Err(failure(
                "section trace enclosure is outside its finite parameter domain or precision policy",
            ));
        }
        let cell = self.cell();
        if t.lo() == t.hi() {
            for end in 0..2 {
                if t.lo() == Rational::from_i64(end as i64) {
                    return Ok([
                        dec.enclose_at(&self.ends[end][0], bits)?,
                        dec.enclose_at(&self.ends[end][1], bits)?,
                    ]);
                }
            }
        }
        let free = 1 - cell.solved;
        let start = dec.enclose_at(&self.ends[0][free], bits)?;
        let speed = dec.enclose_at(&(&self.ends[1][free] - &self.ends[0][free]), bits)?;
        let coordinate = &start + &(&speed * t);
        let mut parameters = box_balls(&cell.domain, bits);
        let free_low = coordinate.lo().max(cell.domain[free][0].clone());
        let free_high = coordinate.hi().min(cell.domain[free][1].clone());
        if free_low > free_high {
            return Err(failure(
                "section trace free-coordinate bounds lost their cell",
            ));
        }
        parameters[free] =
            Ball::from_rational(&free_low, bits).hull(&Ball::from_rational(&free_high, bits));
        // The root at the middle of the free range first. There the cut is a
        // polynomial in the solved coordinate alone, so a sign at a point
        // always narrows it, and Newton's step does once the derivative has
        // a strict enclosure.
        let middle_free = (&free_low + &free_high).mul_pow2(-1);
        let radius = (&free_high - &free_low).mul_pow2(-1);
        let mut at = parameters.clone();
        at[free] = Ball::from_rational(&middle_free, bits);
        let mut lo = cell.domain[cell.solved][0].clone();
        let mut hi = cell.domain[cell.solved][1].clone();
        let minimum = Rational::one().mul_pow2(-i64::from(bits));
        let target = radius.mul_pow2(-2).max(minimum.clone());
        let rising = self.slope == Sign::Positive;
        for _ in 0..bits.saturating_mul(2) {
            dec.check_deadline()?;
            if &hi - &lo <= target {
                break;
            }
            let old = [lo.clone(), hi.clone()];
            at[cell.solved] = Ball::from_rational(&lo, bits).hull(&Ball::from_rational(&hi, bits));
            let middle = (&lo + &hi).mul_pow2(-1);
            let derivative = self.transverse.eval_ball(&at, dec)?;
            let mut at_middle = at.clone();
            at_middle[cell.solved] = Ball::from_rational(&middle, bits);
            let residual = self.equation.eval_ball(&at_middle, dec)?;
            if let Some(delta) = residual.checked_div(&derivative) {
                let image = &Ball::from_rational(&middle, bits) - &delta;
                lo = lo.max(image.lo());
                hi = hi.min(image.hi());
                if lo > hi {
                    return Err(failure(
                        "section trace root contraction lost its certified graph",
                    ));
                }
            } else if let Some(sign) = residual.sign() {
                if (sign == catallax_numbers::StrictSign::Positive) == rising {
                    hi = middle;
                } else {
                    lo = middle;
                }
            }
            if old == [lo.clone(), hi.clone()] {
                let width = &hi - &lo;
                for cut in [&lo + &width.mul_pow2(-2), &hi - &width.mul_pow2(-2)] {
                    let mut test = at.clone();
                    test[cell.solved] = Ball::from_rational(&cut, bits);
                    let value = self.equation.eval_ball(&test, dec)?;
                    if let Some(sign) = value.sign() {
                        if (sign == catallax_numbers::StrictSign::Positive) == rising {
                            hi = hi.min(cut);
                        } else {
                            lo = lo.max(cut);
                        }
                    }
                }
                if old == [lo.clone(), hi.clone()] {
                    break;
                }
            }
        }
        // Then the whole free range. The cut keeps one strict sign along a
        // line of constant solved coordinate that the graph does not reach,
        // and its value there is its value at the middle plus the free
        // derivative over the range times the distance.
        if radius.sign() == Sign::Positive {
            let spread = Ball::from_rational(&-radius.clone(), bits)
                .hull(&Ball::from_rational(&radius, bits));
            let clear = |cut: &Rational, above: bool, dec: &Decider| -> Result<bool, Refusal> {
                let mut test = parameters.clone();
                test[cell.solved] = Ball::from_rational(cut, bits);
                let drift = self.along.eval_ball(&test, dec)?;
                test[free] = Ball::from_rational(&middle_free, bits);
                let value = &self.equation.eval_ball(&test, dec)? + &(&spread * &drift);
                Ok(value.sign().is_some_and(|sign| {
                    ((sign == catallax_numbers::StrictSign::Positive) == rising) == above
                }))
            };
            let mut reach = {
                let mut test = parameters.clone();
                test[cell.solved] =
                    Ball::from_rational(&lo, bits).hull(&Ball::from_rational(&hi, bits));
                let drift = self.along.eval_ball(&test, dec)?;
                let derivative = self.transverse.eval_ball(&test, dec)?;
                match drift.checked_div(&derivative) {
                    Some(ratio) => {
                        let slope = ratio.lo().abs().max(ratio.hi().abs());
                        (&(&slope * &radius) * &Rational::from_ratio(9, 8).expect("nonzero"))
                            .max(minimum.clone())
                    }
                    None => radius.clone().max(minimum.clone()),
                }
            };
            let [floor, ceiling] = cell.domain[cell.solved].clone();
            let (mut below, mut above) = (None, None);
            for _ in 0..bits.saturating_mul(2) {
                dec.check_deadline()?;
                if below.is_none() {
                    let cut = &lo - &reach;
                    if cut <= floor {
                        below = Some(floor.clone());
                    } else if clear(&cut, false, dec)? {
                        below = Some(cut);
                    }
                }
                if above.is_none() {
                    let cut = &hi + &reach;
                    if cut >= ceiling {
                        above = Some(ceiling.clone());
                    } else if clear(&cut, true, dec)? {
                        above = Some(cut);
                    }
                }
                if below.is_some() && above.is_some() {
                    break;
                }
                reach = reach.mul_pow2(1);
            }
            lo = below.unwrap_or(floor);
            hi = above.unwrap_or(ceiling);
        }
        parameters[cell.solved] =
            Ball::from_rational(&lo, bits).hull(&Ball::from_rational(&hi, bits));
        Ok(parameters)
    }

    /// The parameter box over `t` by contracting the solved coordinate over
    /// the whole free range at once. It needs no root at any one free value,
    /// and is wider than [`Self::parameters_from_middle`] where that succeeds.
    fn parameters_over_range(&self, t: &Ball, dec: &Decider) -> Result<[Ball; 2], Refusal> {
        let bits = t.precision();
        if bits > dec.policy().max_precision_bits
            || t.lo() < Rational::zero()
            || t.hi() > Rational::one()
        {
            return Err(failure(
                "section trace enclosure is outside its finite parameter domain or precision policy",
            ));
        }
        let cell = self.cell();
        if t.lo() == t.hi() {
            for end in 0..2 {
                if t.lo() == Rational::from_i64(end as i64) {
                    return Ok([
                        dec.enclose_at(&self.ends[end][0], bits)?,
                        dec.enclose_at(&self.ends[end][1], bits)?,
                    ]);
                }
            }
        }
        let free = 1 - cell.solved;
        let start = dec.enclose_at(&self.ends[0][free], bits)?;
        let speed = dec.enclose_at(&(&self.ends[1][free] - &self.ends[0][free]), bits)?;
        let coordinate = &start + &(&speed * t);
        let mut parameters = box_balls(&cell.domain, bits);
        let free_low = coordinate.lo().max(cell.domain[free][0].clone());
        let free_high = coordinate.hi().min(cell.domain[free][1].clone());
        if free_low > free_high {
            return Err(failure(
                "section trace free-coordinate bounds lost their cell",
            ));
        }
        parameters[free] =
            Ball::from_rational(&free_low, bits).hull(&Ball::from_rational(&free_high, bits));
        let mut lo = cell.domain[cell.solved][0].clone();
        let mut hi = cell.domain[cell.solved][1].clone();
        let minimum = Rational::one().mul_pow2(-i64::from(bits));
        let target = (coordinate.hi() - coordinate.lo()).max(minimum);
        for _ in 0..bits {
            dec.check_deadline()?;
            if &hi - &lo <= target {
                break;
            }
            let old = [lo.clone(), hi.clone()];
            parameters[cell.solved] =
                Ball::from_rational(&lo, bits).hull(&Ball::from_rational(&hi, bits));
            let middle = (&lo + &hi).mul_pow2(-1);
            let derivative = self.transverse.eval_ball(&parameters, dec)?;
            let mut at_middle = parameters.clone();
            at_middle[cell.solved] = Ball::from_rational(&middle, bits);
            let residual = self.equation.eval_ball(&at_middle, dec)?;
            if let Some(delta) = residual.checked_div(&derivative) {
                let image = &Ball::from_rational(&middle, bits) - &delta;
                lo = lo.max(image.lo());
                hi = hi.min(image.hi());
                if lo > hi {
                    return Err(failure(
                        "section trace root contraction lost its certified graph",
                    ));
                }
            }
            if old == [lo.clone(), hi.clone()] {
                let width = &hi - &lo;
                for cut in [&lo + &width.mul_pow2(-2), &hi - &width.mul_pow2(-2)] {
                    let mut test = parameters.clone();
                    test[cell.solved] = Ball::from_rational(&cut, bits);
                    let value = self.equation.eval_ball(&test, dec)?;
                    if let Some(sign) = value.sign() {
                        let positive = sign == catallax_numbers::StrictSign::Positive;
                        if positive == (self.slope == Sign::Positive) {
                            hi = hi.min(cut);
                        } else {
                            lo = lo.max(cut);
                        }
                    }
                }
                if old == [lo.clone(), hi.clone()] {
                    break;
                }
            }
        }
        parameters[cell.solved] =
            Ball::from_rational(&lo, bits).hull(&Ball::from_rational(&hi, bits));
        Ok(parameters)
    }

    /// The piece's own parameter at a point of its branch that lies in the
    /// piece's cell, including shared cell ends. It is outside `[0, 1]`
    /// when the point is beyond a clipped end.
    pub fn parameter_of(&self, point: &Point3, dec: &mut Decider) -> Result<Option<Real>, Refusal> {
        let Some((index, fraction, at)) = self.branch.locate(point, dec)? else {
            return Ok(None);
        };
        let cell = self.cell();
        let free = 1 - cell.solved;
        let value = if index == self.cell {
            match at {
                Some(at) => at[free].clone(),
                None => {
                    cell.ends[usize::from(exact_sign(&fraction, dec)? != Sign::Zero)][free].clone()
                }
            }
        } else {
            if at.is_some() {
                return Ok(None);
            }
            let count = self.branch.cells.len();
            let previous = index + 1 == self.cell
                || (self.branch.closed && self.cell == 0 && index + 1 == count);
            let next = self.cell + 1 == index
                || (self.branch.closed && index == 0 && self.cell + 1 == count);
            let end = if previous && fraction.rational_ref() == Some(&Rational::one()) {
                0
            } else if next && fraction.rational_ref().is_some_and(Rational::is_zero) {
                1
            } else {
                return Ok(None);
            };
            cell.ends[end][free].clone()
        };
        // At the piece's own ends the parameter is the end itself, not a
        // quotient that an enclosure can only place near it.
        for (end, exact) in [(0, Real::zero()), (1, Real::one())] {
            let at = &self.ends[end][free];
            if value.same_node(at)
                || matches!((value.rational_ref(), at.rational_ref()), (Some(a), Some(b)) if a == b)
            {
                return Ok(Some(exact));
            }
        }
        Ok(Some(
            (&value - &self.ends[0][free]) / (&self.ends[1][free] - &self.ends[0][free]),
        ))
    }

    /// A box round the piece over all of `t`. Evaluating the patch over a box
    /// of parameters overstates a wide range, so the box is cut down to the
    /// point at the middle of `t` plus the derivative over `t` times the
    /// distance from the middle, wherever that is the tighter.
    pub fn enclose(&self, t: &Ball, dec: &Decider) -> Result<[Ball; 3], Refusal> {
        let whole = self.taylor(t, 0, dec)?.remove(0);
        let radius = (t.hi() - t.lo()).mul_pow2(-1);
        if radius.sign() != Sign::Positive {
            return Ok(whole);
        }
        let bits = t.precision();
        // The box over all of `t` stands whatever the tighter one meets: a
        // derivative too wide to use, or a middle that rounding at this
        // precision moved off the piece.
        let jets = match self.taylor(t, 1, dec) {
            Ok(jets) => jets,
            Err(refusal) if refusal.code == SECTION_REFUSAL => return Ok(whole),
            Err(refusal) => return Err(refusal),
        };
        let middle = (t.lo() + t.hi()).mul_pow2(-1);
        let centre = match self.taylor(&Ball::from_rational(&middle, bits), 0, dec) {
            Ok(mut jets) => jets.remove(0),
            Err(refusal) if refusal.code == SECTION_REFUSAL => return Ok(whole),
            Err(refusal) => return Err(refusal),
        };
        let spread =
            Ball::from_rational(&-radius.clone(), bits).hull(&Ball::from_rational(&radius, bits));
        Ok(std::array::from_fn(|axis| {
            let slanted = &centre[axis] + &(&jets[1][axis] * &spread);
            let lo = whole[axis].lo().max(slanted.lo());
            let hi = whole[axis].hi().min(slanted.hi());
            if lo <= hi {
                Ball::from_rational(&lo, bits).hull(&Ball::from_rational(&hi, bits))
            } else {
                whole[axis].clone()
            }
        }))
    }

    /// Exact point on the selected finite implicit graph, including clipped ends.
    pub fn point_at(&self, t: &Rational, dec: &mut Decider) -> Result<Point3, Refusal> {
        if t < &Rational::zero() || t > &Rational::one() {
            return Err(failure("section trace point is outside [0, 1]"));
        }
        let cell = self.cell();
        let span = self.branch.span(cell);
        for end in 0..2 {
            if t == &Rational::from_i64(end as i64) {
                return Ok(span.point(&self.ends[end]));
            }
        }
        let before_separation = dec.stats().coincident_separation;
        let free = 1 - cell.solved;
        let value = &self.ends[0][free]
            + &(&(&self.ends[1][free] - &self.ends[0][free]) * &Real::from(t.clone()));
        let restricted = self
            .equation
            .substitute(free, &RealPoly::constant(2, value.clone()));
        let polynomial = axis_polynomial(&restricted, cell.solved, dec)?;
        let mut found = None;
        for root in polynomial.real_roots(dec)? {
            if in_range(&root, &cell.domain[cell.solved], dec)? {
                if found.is_some() {
                    return Err(failure(
                        "section trace selected more than one transverse root",
                    ));
                }
                let mut at = [value.clone(), value.clone()];
                at[cell.solved] = root;
                let point = span.point(&at);
                found = Some(point);
            }
        }
        if dec.stats().coincident_separation != before_separation {
            return Err(failure(
                "section trace root selection needs exact cell membership",
            ));
        }
        found.ok_or_else(|| failure("section trace selected no transverse root"))
    }

    fn parameter_series(
        &self,
        t: &Ball,
        order: usize,
        dec: &Decider,
    ) -> Result<[Vec<Ball>; 2], Refusal> {
        let at = self.parameters(t, dec)?;
        let bits = t.precision();
        let zero = || Ball::from_rational(&Rational::zero(), bits);
        let cell = self.cell();
        let free = 1 - cell.solved;
        let mut parameters: [Vec<Ball>; 2] = std::array::from_fn(|axis| {
            let mut v = vec![zero(); order + 1];
            v[0] = at[axis].clone();
            v
        });
        if order > 0 {
            parameters[free][1] =
                dec.enclose_at(&(&self.ends[1][free] - &self.ends[0][free]), bits)?;
            let derivative = self.transverse.eval_ball(&at, dec)?;
            for n in 1..=order {
                let residual = series(&self.equation, &parameters, n, bits, dec)?
                    .pop()
                    .unwrap();
                parameters[cell.solved][n] = (-&residual)
                    .checked_div(&derivative)
                    .ok_or_else(|| failure(JET_DERIVATIVE))?;
            }
        }
        Ok(parameters)
    }

    /// Taylor enclosures of the retained source chart coordinates.
    pub fn parameter_taylor(
        &self,
        t: &Ball,
        order: usize,
        dec: &Decider,
    ) -> Result<Vec<[Ball; 2]>, Refusal> {
        let parameters = self.parameter_series(t, order, dec)?;
        Ok((0..=order)
            .map(|i| [parameters[0][i].clone(), parameters[1][i].clone()])
            .collect())
    }

    /// Taylor coefficient enclosures valid at every parameter in `t`. The
    /// implicit-function recurrence divides only by a strict transverse bound.
    pub fn taylor(&self, t: &Ball, order: usize, dec: &Decider) -> Result<Vec<[Ball; 3]>, Refusal> {
        let parameters = self.parameter_series(t, order, dec)?;
        let bits = t.precision();
        let zero = || Ball::from_rational(&Rational::zero(), bits);
        let cell = self.cell();
        let span = self.branch.span(cell);
        let mut homogeneous = Vec::with_capacity(4);
        for coordinate in &span.coordinates {
            homogeneous.push(series(coordinate, &parameters, order, bits, dec)?);
        }
        // A B-spline denominator is a convex blend of its positive weights.
        let mut low: Option<Rational> = None;
        let mut high: Option<Rational> = None;
        for weight in self.branch.charts[cell.chart].carrier().weights() {
            let bound = dec.enclose_at(weight, bits)?;
            low = Some(low.map_or_else(|| bound.lo(), |old| old.min(bound.lo())));
            high = Some(high.map_or_else(|| bound.hi(), |old| old.max(bound.hi())));
        }
        let low = homogeneous[3][0]
            .lo()
            .max(low.expect("nonempty spline weights"));
        let high = homogeneous[3][0]
            .hi()
            .min(high.expect("nonempty spline weights"));
        if low > high {
            return Err(failure(
                "section trace denominator left its spline weight bounds",
            ));
        }
        homogeneous[3][0] = Ball::from_rational(&low, bits).hull(&Ball::from_rational(&high, bits));
        let mut result: Vec<[Ball; 3]> = Vec::with_capacity(order + 1);
        for n in 0..=order {
            let mut xyz: [Ball; 3] = std::array::from_fn(|_| zero());
            for axis in 0..3 {
                let mut numerator = homogeneous[axis][n].clone();
                for k in 1..=n {
                    numerator = &numerator - &(&homogeneous[3][k] * &result[n - k][axis]);
                }
                xyz[axis] = numerator.checked_div(&homogeneous[3][0]).ok_or_else(|| {
                    failure("section trace homogeneous denominator needs a positive enclosure")
                })?;
            }
            result.push(xyz);
        }
        Ok(result)
    }
}
