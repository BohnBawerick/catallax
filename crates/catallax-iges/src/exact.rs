//! Exact rational recovery and decimal encodings. Candidates are never evidence:
//! the shared decider must prove equality against the retained Real definition.
use crate::IgesError;
use catallax_numbers::{Ball, Decider, Integer, Outcome, Rational, Real, Sign};
use catallax_shapes::{Point3, Vector3};

pub(crate) fn rational(x: &Real, dec: &mut Decider) -> Result<Rational, IgesError> {
    // Also enclose rational leaves so caller work/deadline policies are observed.
    let ball = dec.enclose_at(x, 128)?;
    if let Some(q) = x.as_rational() {
        return Ok(q);
    }
    // Recover rational expressions such as sqrt(4/9) without replacing an
    // algebraic value by a nearby decimal. Continued fractions propose small
    // rationals; only an exact equality proof can accept one.
    let mid = ball.mid();
    let negative = mid < Rational::zero();
    let mut numerator = mid.numerator().abs();
    let mut denominator = mid.denominator().clone();
    let (mut p0, mut p1) = (Integer::zero(), Integer::one());
    let (mut q0, mut q1) = (Integer::one(), Integer::zero());
    for _ in 0..128 {
        if denominator.is_zero() {
            break;
        }
        let (a, remainder) = numerator.div_rem_floor(&denominator).unwrap();
        let p = &(&a * &p1) + &p0;
        let q = &(&a * &q1) + &q0;
        if q.bit_length() > 64 {
            break;
        }
        let candidate =
            Rational::new(if negative { -p.clone() } else { p.clone() }, q.clone()).unwrap();
        if ball.contains(&candidate) {
            match dec.compare(x, &Real::from(candidate.clone())) {
                Outcome::ProvenCoincident(_) => return Ok(candidate),
                Outcome::Refused(r) => return Err(r.into()),
                _ => {}
            }
        }
        (p0, p1) = (p1, p);
        (q0, q1) = (q1, q);
        numerator = denominator;
        denominator = remainder;
    }
    for digits in [17, 34] {
        let (lo, hi) = ball.mid().to_decimal_bounds(digits);
        for text in [lo, hi] {
            let q = Rational::parse(&text)
                .map_err(|_| IgesError::UnrepresentableDefinition("rational candidate"))?;
            match dec.compare(x, &Real::from(q.clone())) {
                Outcome::ProvenCoincident(_) => return Ok(q),
                Outcome::Refused(r) => return Err(r.into()),
                _ => {}
            }
        }
    }
    Err(IgesError::UnrepresentableDefinition(
        "non-rational numeric definition",
    ))
}
/// Significant decimal digits of a rounded value.
const DIGITS: u32 = 25;

/// The most significant digits of any written number. Readers copy a number
/// into a short buffer before they parse it. OpenCASCADE's holds about fifty
/// characters, and what it cuts off is the exponent. Forty digits with a sign,
/// a point and an exponent fit.
pub(crate) const READABLE: u32 = 40;

/// The shortest decimal that reads back as the same binary64 number.
pub(crate) fn shortest(x: f64) -> Result<Rational, IgesError> {
    if !x.is_finite() {
        return Err(IgesError::UnrepresentableDefinition(
            "a coordinate is not finite",
        ));
    }
    parse(&format!("{x:?}"))
}

fn parse(text: &str) -> Result<Rational, IgesError> {
    Rational::parse(text).map_err(|_| {
        IgesError::UnrepresentableDefinition("a rounded value exceeds the parser's range")
    })
}

/// The nearest value of 25 digits to a number with no recovered rational form,
/// and a bound on the difference.
fn nearest(ball: &Ball) -> Result<(Rational, Rational), IgesError> {
    let (lower, upper) = ball.mid().to_decimal_bounds(DIGITS);
    let away = |q: &Rational| (q - &ball.lo()).abs().max((q - &ball.hi()).abs());
    let (lower, upper) = (parse(&lower)?, parse(&upper)?);
    let (a, b) = (away(&lower), away(&upper));
    Ok(if a <= b { (lower, a) } else { (upper, b) })
}
/// A value and the bound on its rounding, zero for a recovered rational. The
/// file's common scale is a multiple of every denominator, so a long fraction
/// that is no short decimal is rounded too.
pub(crate) fn number(x: &Real, dec: &mut Decider) -> Result<(Rational, Rational), IgesError> {
    match rational(x, dec) {
        Err(IgesError::UnrepresentableDefinition(_)) => nearest(&dec.enclose_at(x, 192)?),
        Ok(q) if q.denominator().bit_length() > 64 => terminating(&q),
        exact => Ok((exact?, Rational::zero())),
    }
}
/// A value with a readable decimal, and the bound on its rounding to one.
pub(crate) fn terminating(q: &Rational) -> Result<(Rational, Rational), IgesError> {
    let (lower, upper) = q.to_decimal_bounds(READABLE);
    if lower == upper {
        return Ok((q.clone(), Rational::zero()));
    }
    nearest(&Ball::from_rational(q, 192))
}
/// The angle of `(x, y)` in degrees from 0 to 360, and the bound on its
/// rounding. A quarter turn is exact.
pub(crate) fn degrees(
    x: &Rational,
    y: &Rational,
    dec: &Decider,
) -> Result<(Rational, Rational), IgesError> {
    let quarter = |turns: i64| Ok((Rational::from_i64(90 * turns), Rational::zero()));
    match (x.sign(), y.sign()) {
        (Sign::Zero, Sign::Zero) => {
            return Err(IgesError::UnrepresentableDefinition(
                "a point on an axis has no angle about it",
            ));
        }
        (Sign::Positive, Sign::Zero) => return quarter(0),
        (Sign::Zero, Sign::Positive) => return quarter(1),
        (Sign::Negative, Sign::Zero) => return quarter(2),
        (Sign::Zero, Sign::Negative) => return quarter(3),
        _ => {}
    }
    // The arc tangent of the smaller over the larger, from the nearest axis.
    let (ratio, base) = if y.abs() <= x.abs() {
        (y / x, if x.sign() == Sign::Positive { 0 } else { 180 })
    } else {
        (-(x / y), if y.sign() == Sign::Positive { 90 } else { 270 })
    };
    let base = if base == 0 && ratio.sign() == Sign::Negative {
        360
    } else {
        base
    };
    let turn = Ball::from_rational(&ratio, 192).atan_checked(dec)?
        * Ball::from_rational(&Rational::from_i64(180), 192);
    let turn = turn
        .checked_div(&Ball::pi_checked(192, dec)?)
        .expect("pi is not zero");
    // Whole turns are added to an angle, so it is rounded to one place and not
    // to a count of digits. The sums then stay readable.
    let angle = &turn + &Ball::from_rational(&Rational::from_i64(base), 192);
    let place = Rational::from_integer(Integer::from_i64(10).pow(22));
    let half = Rational::from_ratio(1, 2).expect("nonzero denominator");
    let value = &Rational::from_integer((&(&angle.mid() * &place) + &half).floor()) / &place;
    let error = (&value - &angle.lo())
        .abs()
        .max((&value - &angle.hi()).abs());
    Ok((value, error))
}
pub(crate) fn point(p: &Point3, dec: &mut Decider) -> Result<[Rational; 3], IgesError> {
    Ok([
        rational(&p.x, dec)?,
        rational(&p.y, dec)?,
        rational(&p.z, dec)?,
    ])
}
pub(crate) fn vector(p: &Vector3, dec: &mut Decider) -> Result<[Rational; 3], IgesError> {
    point(&Point3::new(p.x.clone(), p.y.clone(), p.z.clone()), dec)
}
pub(crate) fn unit(p: &Vector3, dec: &mut Decider) -> Result<[Rational; 3], IgesError> {
    vector(&p.scaled(&(Real::one() / p.norm_squared().sqrt())), dec)
}
pub(crate) fn lcm(a: &Integer, b: &Integer) -> Integer {
    &a.div_rem_floor(&a.gcd(b)).unwrap().0 * b
}
/// An integer without its factors of two and five.
pub(crate) fn without_tens(d: &Integer) -> Integer {
    let mut rest = d.clone();
    loop {
        let common = rest.gcd(&Integer::from_i64(10));
        if common == Integer::one() {
            return rest;
        }
        rest = rest.div_rem_floor(&common).expect("nonzero").0;
    }
}
pub(crate) fn denominator(values: impl IntoIterator<Item = Rational>) -> Integer {
    values
        .into_iter()
        .fold(Integer::one(), |d, q| lcm(&d, q.denominator()))
}
pub(crate) fn integer_vector(v: [Rational; 3]) -> [Rational; 3] {
    let d = Rational::from_integer(denominator(v.clone()));
    v.map(|x| &x * &d)
}
pub(crate) fn dot(a: &[Rational; 3], b: &[Rational; 3]) -> Rational {
    (0..3)
        .map(|i| &a[i] * &b[i])
        .fold(Rational::zero(), |a, b| a + b)
}
pub(crate) fn cross(a: &[Rational; 3], b: &[Rational; 3]) -> [Rational; 3] {
    [
        &a[1] * &b[2] - &a[2] * &b[1],
        &a[2] * &b[0] - &a[0] * &b[2],
        &a[0] * &b[1] - &a[1] * &b[0],
    ]
}
pub(crate) fn sub(a: &[Rational; 3], b: &[Rational; 3]) -> [Rational; 3] {
    std::array::from_fn(|i| &a[i] - &b[i])
}
pub(crate) fn bound(p: &[Rational; 3]) -> Rational {
    p.iter().fold(Rational::zero(), |a, b| a + b.abs())
}
/// The one text form of a written number: exact where its decimal is readable,
/// and otherwise rounded to a readable one. The second value bounds the
/// rounding, and the caller owes it to the report.
pub(crate) fn written(q: &Rational) -> Result<(String, Rational), IgesError> {
    let (lower, upper) = q.to_decimal_bounds(READABLE);
    let (text, error) = if lower == upper {
        (lower, Rational::zero())
    } else {
        let [a, b] = [(q - &parse(&lower)?).abs(), (q - &parse(&upper)?).abs()];
        if a <= b { (lower, a) } else { (upper, b) }
    };
    Ok((text.replace('e', "E"), error))
}
/// A number that must keep its exact value: a knot, a weight, a percentage.
pub(crate) fn decimal(q: &Rational) -> Result<String, IgesError> {
    match written(q)? {
        (text, error) if error.is_zero() => Ok(text),
        _ => Err(IgesError::UnrepresentableDefinition(
            "a number that must be exact has no readable decimal",
        )),
    }
}
pub(crate) fn scale(d: Integer, digits: u32) -> Result<Rational, IgesError> {
    let reciprocal = Rational::new(Integer::one(), d.clone()).unwrap();
    let (a, b) = reciprocal.to_decimal_bounds(digits);
    let a = Rational::parse(&a).map_err(|_| {
        IgesError::UnrepresentableDefinition("scale exponent exceeds numeric parser range")
    })?;
    let b = Rational::parse(&b).map_err(|_| {
        IgesError::UnrepresentableDefinition("scale exponent exceeds numeric parser range")
    })?;
    let q = if (&reciprocal - &a).abs() <= (&b - &reciprocal).abs() {
        a
    } else {
        b
    };
    Ok(Rational::from_integer(d) * q)
}
