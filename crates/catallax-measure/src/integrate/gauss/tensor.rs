//! Product Gauss integration with complete pure-partial remainder bounds.

use super::*;

mod native_area;
pub(crate) use native_area::NativeArea;

// DLMF 3.5.E19. The jet holds the derivative divided by 16!.
fn remainder_factor(widths: &[Rational; 2], axis: usize) -> Rational {
    widths[axis].pow(17).unwrap() * widths[1 - axis].clone()
        / Rational::from_i64(17 * 12870 * 12870)
}

impl Program {
    pub(crate) fn parameter_tensor_rectangle(
        &self,
        u: [&Rational; 2],
        v: [&Rational; 2],
        work: &mut Work,
    ) -> Checked<Vec<Ball>> {
        let ub = work.interval(u[0], u[1])?;
        let vb = work.interval(v[0], v[1])?;
        let area = work.rational(&((u[1] - u[0]) * (v[1] - v[0])))?;
        self.evaluate(&[[ub], [vb]], Coefficients::All, work)?
            .into_iter()
            .map(|[value]| work.mul(&value, &area))
            .collect()
    }

    /// [`Self::parameter_tensor_rectangle`] that halves the panel both ways,
    /// at most `levels` times, where its integrand has no enclosure. Each
    /// quarter is a box of its own, so the sum encloses the same integral.
    pub(crate) fn parameter_tensor_rectangle_split(
        &self,
        u: [&Rational; 2],
        v: [&Rational; 2],
        levels: u32,
        work: &mut Work,
    ) -> Checked<Vec<Ball>> {
        match self.parameter_tensor_rectangle(u, v, work) {
            Err(Stop::Split | Stop::GaugeSplit) if levels > 0 => {
                let u_middle = (u[0] + u[1]).mul_pow2(-1);
                let v_middle = (v[0] + v[1]).mul_pow2(-1);
                let mut sums: Option<Vec<Ball>> = None;
                for u in [[u[0], &u_middle], [&u_middle, u[1]]] {
                    for v in [[v[0], &v_middle], [&v_middle, v[1]]] {
                        let values =
                            self.parameter_tensor_rectangle_split(u, v, levels - 1, work)?;
                        sums = Some(match sums {
                            None => values,
                            Some(sums) => sums
                                .iter()
                                .zip(values)
                                .map(|(sum, value)| work.add(sum, &value))
                                .collect::<Result<_, _>>()?,
                        });
                    }
                }
                Ok(sums.expect("four quarters"))
            }
            values => values,
        }
    }

    /// Iu Iv - Qu Qv = Iv (Iu - Qu) + Qu (Iv - Qv). Positive Gauss
    /// weights sum to each interval's width, so complete-box pure-partial
    /// remainders bound both terms. Samples supply only Qu Qv, never the proof.
    pub(crate) fn parameter_tensor_panel(
        &self,
        u: [&Rational; 2],
        v: [&Rational; 2],
        rule: &Rule,
        track_dominance: bool,
        track_tensor_error: bool,
        work: &mut Work,
    ) -> Checked<Vec<Ball>> {
        if u[0] >= u[1] || v[0] >= v[1] {
            return Err(certificate());
        }
        let widths = [u[1] - u[0], v[1] - v[0]];
        let centers = [
            work.rational(&(u[0] + u[1]).mul_pow2(-1))?,
            work.rational(&(v[0] + v[1]).mul_pow2(-1))?,
        ];
        let halves = [
            work.rational(&widths[0].mul_pow2(-1))?,
            work.rational(&widths[1].mul_pow2(-1))?,
        ];
        let ranges = [work.interval(u[0], u[1])?, work.interval(v[0], v[1])?];
        let mut nodes = [Vec::with_capacity(8), Vec::with_capacity(8)];
        for axis in 0..2 {
            for (point, weight) in &rule.points {
                let offset = work.mul(&halves[axis], point)?;
                nodes[axis].push((work.add(&centers[axis], &offset)?, weight));
            }
        }
        let zero = work.rational(&Rational::zero())?;
        let mut sums = vec![zero; self.outputs.len()];
        for (u, wu) in &nodes[0] {
            for (v, wv) in &nodes[1] {
                let weight = work.mul(wu, wv)?;
                let values = self.evaluate(&[[u.clone()], [v.clone()]], Coefficients::All, work)?;
                for (sum, [value]) in sums.iter_mut().zip(values) {
                    let value = work.mul(&value, &weight)?;
                    *sum = work.add(sum, &value)?;
                }
            }
        }
        let scale = work.mul(&halves[0], &halves[1])?;
        for sum in &mut sums {
            *sum = work.mul(sum, &scale)?;
        }
        let one = work.rational(&Rational::one())?;
        for axis in 0..2 {
            let mut input: [[Ball; SIZE]; 2] = std::array::from_fn(|_| work.zeros());
            input[0][0] = ranges[0].clone();
            input[1][0] = ranges[1].clone();
            input[axis][1] = one.clone();
            let remainder = self.evaluate(&input, Coefficients::GaussRemainder, work)?;
            let factor = work.rational(&remainder_factor(&widths, axis))?;
            for (sum, remainder) in sums.iter_mut().zip(remainder) {
                let error = work.mul(&remainder[ORDER], &factor)?;
                if track_tensor_error {
                    work.tensor_error[axis] += (&error.hi() - &error.lo()).to_f64_nearest();
                }
                if track_dominance && error.rad() > sum.rad() {
                    if track_tensor_error {
                        work.tensor_quadrature_dominates = true;
                    } else {
                        work.quadrature_dominates = true;
                    }
                }
                *sum = work.add(sum, &error)?;
            }
        }
        Ok(sums)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use crate::integrate::Builder;
    use catallax_numbers::{Decider, with_operation_budget};

    #[test]
    fn product_rule_bounds_a_nonzero_remainder_in_both_directions() {
        let ((), work_used) = with_operation_budget(10_000_000, || {
            let dec = Decider::default();
            let policy = *dec.policy();
            let mut work = Work::new(&policy, 128, policy.max_work, &dec).unwrap();
            let rule = work.gauss_rule().unwrap();
            let k = Builder::default();
            fn power<'a>(mut value: crate::integrate::Expr<'a>) -> crate::integrate::Expr<'a> {
                for _ in 0..4 {
                    value = value.square();
                }
                value
            }
            let program = k.finish(&[power(k.input(0)) * power(k.input(1))]);
            let zero = Rational::zero();
            let one = Rational::one();
            let value = program
                .parameter_tensor_panel(
                    [&zero, &one],
                    [&zero, &one],
                    &rule,
                    false,
                    false,
                    &mut work,
                )
                .unwrap();
            let exact = Rational::from_ratio(1, 17 * 17).unwrap();
            assert!(value[0].lo() <= exact && value[0].hi() >= exact);
            assert!(value[0].hi() - value[0].lo() < Rational::parse("1e-6").unwrap());
        });
        assert!(!work_used.exhausted);
    }
}
