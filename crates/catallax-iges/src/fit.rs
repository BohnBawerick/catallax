//! Piecewise degree-seven Bezier fits of traced curves, with a certified
//! deviation bound. The fit is written as one IGES 126 spline.

use crate::{IgesError, exact as ex};
use catallax_intersect::CurveTrace;
use catallax_numbers::{Ball, Decider, Rational, Refusal, Sign};
use catallax_shapes::SectionTracePiece;

const DEGREE: usize = 7;
const BITS: u32 = 160;
const SHORTEST_JETS: i64 = 20;

pub(crate) struct Fit {
    pub points: Vec<[Rational; 3]>,
    /// Expanded knot vector of the curve.
    pub knots: Vec<Rational>,
    pub degree: usize,
    /// Certified bound on the distance from the written curve to the trace.
    pub error: Rational,
}

struct Span {
    points: Vec<[Rational; 3]>,
    ideals: Vec<[[Rational; 2]; 3]>,
    remainder: Rational,
}

impl Span {
    fn error(&self) -> Rational {
        let mut error = self.remainder.clone();
        for (point, ideal) in self.points.iter().zip(&self.ideals) {
            let mut here = Rational::zero();
            for i in 0..3 {
                let apart = (&point[i] - &ideal[i][0])
                    .abs()
                    .max((&point[i] - &ideal[i][1]).abs());
                here = here + apart;
            }
            if here > error {
                error = here;
            }
        }
        error
    }
}

fn rounded(point: &[[Rational; 2]; 3]) -> Result<[Rational; 3], IgesError> {
    let mut out: [Rational; 3] = std::array::from_fn(|_| Rational::zero());
    for i in 0..3 {
        let [lo, hi] = &point[i];
        let mid = (lo + hi).mul_pow2(-1);
        let (value, _) = ex::terminating(&mid)?;
        out[i] = value;
    }
    Ok(out)
}

fn magnitude(ball: &Ball) -> Rational {
    ball.lo().abs().max(ball.hi().abs())
}

/// Fit the whole trace in its natural direction.
pub(crate) fn fit_trace(
    trace: &CurveTrace,
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<Fit, IgesError> {
    let mut spans = Vec::new();
    for piece in trace.pieces() {
        let (lo, hi) = piece.range();
        let whole = Ball::from_rational(&lo, BITS).hull(&Ball::from_rational(&hi, BITS));
        let mut pending = vec![(lo, hi)];
        let mut produced = 0usize;
        while let Some((lo, hi)) = pending.pop() {
            dec.check_deadline()?;
            let span = match span(piece, &lo, &hi, &whole, dec)? {
                Some(span) => span,
                None => {
                    if produced >= 4096 || (&hi - &lo) <= Rational::one().mul_pow2(-SHORTEST_JETS) {
                        return Err(IgesError::Decision(Refusal::new(
                            "iges.curve-fit",
                            "a traced curve needs too many spans",
                        )));
                    }
                    let mid = (&lo + &hi).mul_pow2(-1);
                    pending.push((mid.clone(), hi));
                    pending.push((lo, mid));
                    continue;
                }
            };
            let error = span.error();
            let useful =
                (&span.remainder * &Rational::from_i64(4)) > error.clone().max(tolerance.clone());
            if &error > tolerance && useful && produced < 4096 {
                let mid = (&lo + &hi).mul_pow2(-1);
                pending.push((mid.clone(), hi));
                pending.push((lo, mid));
            } else {
                spans.push(span);
                produced += 1;
            }
        }
    }
    if spans.is_empty() {
        return Err(IgesError::Decision(Refusal::new(
            "iges.curve-fit",
            "a traced curve has no spans",
        )));
    }
    // Stitch all spans into one C0 piecewise Bezier curve.
    let mut points: Vec<[Rational; 3]> = Vec::new();
    let mut error = Rational::zero();
    let mut count = 0usize;
    for mut span in spans {
        let mut added = Rational::zero();
        if let Some(previous) = points.last() {
            for i in 0..3 {
                added = added + (&span.points[0][i] - &previous[i]).abs();
            }
            span.points[0] = previous.clone();
        }
        let span_error = &span.error() + &added;
        if span_error > error {
            error = span_error;
        }
        let start = usize::from(!points.is_empty());
        points.extend(span.points.into_iter().skip(start));
        count += 1;
    }
    if points.len() != count * DEGREE + 1 {
        return Err(IgesError::Decision(Refusal::new(
            "iges.curve-fit",
            "a fitted curve has the wrong control count",
        )));
    }
    let mut knots = Vec::with_capacity(count * DEGREE + 9);
    for _ in 0..=DEGREE {
        knots.push(Rational::zero());
    }
    for index in 1..count {
        for _ in 0..DEGREE {
            knots.push(Rational::from_i64(index as i64));
        }
    }
    for _ in 0..=DEGREE {
        knots.push(Rational::from_i64(count as i64));
    }
    Ok(Fit {
        points,
        knots,
        degree: DEGREE,
        error,
    })
}

fn power(base: &Rational, exponent: usize) -> Rational {
    let mut power = Rational::one();
    for _ in 0..exponent {
        power = &power * base;
    }
    power
}

fn binomial(n: usize, k: usize) -> i64 {
    (0..k).fold(1, |v, i| v * (n - i) as i64 / (i + 1) as i64)
}

fn span(
    piece: &catallax_intersect::TracePiece,
    lo: &Rational,
    hi: &Rational,
    whole: &Ball,
    dec: &mut Decider,
) -> Result<Option<Span>, IgesError> {
    let mid = (lo + hi).mul_pow2(-1);
    let width = hi - lo;
    let lower = whole.lo();
    let upper = whole.hi();
    let inside = |ball: &Ball| ball.lo() >= lower && ball.hi() <= upper;
    let raw_center = Ball::from_rational(&mid, BITS);
    let center = if inside(&raw_center) {
        &raw_center
    } else {
        whole
    };
    let candidate = (lo != &lower || hi != &upper)
        .then(|| Ball::from_rational(lo, BITS).hull(&Ball::from_rational(hi, BITS)));
    let domain = candidate
        .as_ref()
        .filter(|ball| inside(ball))
        .unwrap_or(whole);
    let coefficients = match piece.taylor(center, DEGREE, dec) {
        Ok(v) => v,
        Err(e) if SectionTracePiece::can_subdivide_jet_refusal(&e) => return Ok(None),
        Err(e) => return Err(IgesError::Decision(e)),
    };
    let remainder_coefficient = match piece.taylor(domain, DEGREE + 1, dec) {
        Ok(mut v) => v.pop().expect("a Taylor coefficient"),
        Err(e) if SectionTracePiece::can_subdivide_jet_refusal(&e) => return Ok(None),
        Err(e) => return Err(IgesError::Decision(e)),
    };
    let sum = remainder_coefficient
        .iter()
        .fold(Rational::zero(), |total, b| total + magnitude(b));
    let remainder = &sum * &power(&width.mul_pow2(-1), DEGREE + 1);
    let taylor = taylor_controls(&coefficients, &width)?;
    let mut points = taylor.0;
    let mut ideals = taylor.1;
    for (index, t) in [(0, lo), (DEGREE, hi)] {
        let raw = Ball::from_rational(t, BITS);
        let parameter = if inside(&raw) { &raw } else { whole };
        let position = match piece.evaluate(parameter, dec) {
            Ok(p) => p,
            Err(e) if SectionTracePiece::can_subdivide_jet_refusal(&e) => return Ok(None),
            Err(e) => return Err(IgesError::Decision(e)),
        };
        let ideal = position.each_ref().map(|b| [b.lo(), b.hi()]);
        points[index] = rounded(&ideal)?;
        ideals[index] = ideal;
    }
    Ok(Some(Span {
        points,
        ideals,
        remainder,
    }))
}

type IdealPoint = [[Rational; 2]; 3];
type TaylorControls = (Vec<[Rational; 3]>, Vec<IdealPoint>);

/// Convert the centered Taylor coefficients into rational Bezier controls and
/// their exact enclosures.
fn taylor_controls(
    coefficients: &[[Ball; 3]],
    width: &Rational,
) -> Result<TaylorControls, IgesError> {
    use std::sync::LazyLock;
    static WEIGHTS: LazyLock<[[Rational; DEGREE + 1]; DEGREE / 2 + 1]> = LazyLock::new(|| {
        catallax_numbers::uncounted_memo(|| {
            std::array::from_fn(|j| {
                std::array::from_fn(|k| {
                    (0..=k.min(j)).fold(Rational::zero(), |sum, l| {
                        sum + Rational::from_ratio(
                            binomial(k, l) * binomial(j, l),
                            binomial(DEGREE, l),
                        )
                        .unwrap()
                            * Rational::from_ratio(-1, 2)
                                .unwrap()
                                .pow((k - l) as i32)
                                .unwrap()
                    })
                })
            })
        })
    });
    let zeros = || -> [[[Rational; 2]; 3]; DEGREE + 1] {
        std::array::from_fn(|_| std::array::from_fn(|_| [Rational::zero(), Rational::zero()]))
    };
    let mut scaled = zeros();
    let mut factor = Rational::one();
    for (k, (row, coefficient)) in scaled.iter_mut().zip(coefficients).enumerate() {
        if k != 0 {
            factor = &factor * width;
        }
        for (cell, ball) in row.iter_mut().zip(coefficient) {
            if !ball.is_exact_zero() {
                *cell = [&ball.lo() * &factor, &ball.hi() * &factor];
                if factor.sign() == Sign::Negative {
                    cell.swap(0, 1);
                }
            }
        }
    }
    let mut controls = zeros();
    for (j, weights) in WEIGHTS.iter().enumerate() {
        let mut parts: [[[Rational; 2]; 3]; 2] =
            std::array::from_fn(|_| std::array::from_fn(|_| [Rational::zero(), Rational::zero()]));
        for (k, (coefficient, weight)) in scaled.iter().zip(weights).enumerate() {
            let [lo, hi] = match weight.sign() {
                Sign::Zero => continue,
                Sign::Positive => [0, 1],
                Sign::Negative => [1, 0],
            };
            for (interval, coefficient) in parts[k % 2].iter_mut().zip(coefficient) {
                if !coefficient[0].is_zero() || !coefficient[1].is_zero() {
                    interval[0] = &interval[0] + &(&coefficient[lo] * weight);
                    interval[1] = &interval[1] + &(&coefficient[hi] * weight);
                }
            }
        }
        for i in 0..3 {
            let (even, odd) = (&parts[0][i], &parts[1][i]);
            controls[j][i] = [&even[0] + &odd[0], &even[1] + &odd[1]];
            if DEGREE - j != j {
                controls[DEGREE - j][i] = [&even[0] - &odd[1], &even[1] - &odd[0]];
            }
        }
    }
    let mut values = Vec::with_capacity(DEGREE + 1);
    for control in &controls {
        values.push(rounded(control)?);
    }
    Ok((values, controls.to_vec()))
}
