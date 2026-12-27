//! Exact roots of a polynomial between zero and one.
//!
//! Descartes' rule of signs on Bernstein coefficients bounds the roots in an
//! open interval: no sign change means none and one means exactly one. Halving
//! ends for a square-free polynomial (Collins and Akritas, "Polynomial real root
//! isolation using Descartes' rule of signs", 1976).

use crate::{
    Decider, GEOMETRIC_GAP_UNPROVEN, Outcome, Rational, Real, RealPoly, Refusal, Sign, StrictSign,
    UPoly, ZeroProof,
};

/// One simple root: the only one of `polynomial` in the open interval, or the
/// interval's single point.
#[derive(Clone, Debug)]
pub struct UnitRoot {
    polynomial: UPoly,
    interval: [Rational; 2],
}

/// Bernstein coefficients over an interval, in the polynomial's own degree.
fn bernstein(polynomial: &UPoly, [lo, hi]: &[Rational; 2]) -> Vec<Rational> {
    let local = polynomial.compose(&UPoly::new(vec![lo.clone(), hi - lo]));
    let mut row = local.coefficients().to_vec();
    let degree = row.len().saturating_sub(1);
    // Scale to the Bernstein differences at zero, then sum them back up.
    let mut binomial = Rational::one();
    for (i, value) in row.iter_mut().enumerate() {
        *value = &*value / &binomial;
        binomial =
            binomial * Rational::from_ratio((degree - i) as i64, i as i64 + 1).expect("positive");
    }
    for order in (0..degree).rev() {
        for i in order..degree {
            row[i + 1] = &row[i + 1] + &row[i];
        }
    }
    row
}

fn signs(row: &[Rational]) -> impl Iterator<Item = Sign> {
    row.iter().map(Rational::sign).filter(|s| *s != Sign::Zero)
}

fn changes(row: &[Rational]) -> usize {
    let signs: Vec<_> = signs(row).collect();
    signs.windows(2).filter(|pair| pair[0] != pair[1]).count()
}

fn middle([lo, hi]: &[Rational; 2]) -> Rational {
    (lo + hi) / Rational::from_i64(2)
}

impl UPoly {
    /// The distinct roots of a nonzero polynomial strictly between zero and one.
    pub fn roots_inside_unit(&self, dec: &Decider) -> Result<Vec<UnitRoot>, Refusal> {
        let unit = [Rational::zero(), Rational::one()];
        let mut roots = Vec::new();
        if changes(&bernstein(self, &unit)) == 0 {
            return Ok(roots);
        }
        let repeated = self.gcd(&self.derivative());
        let simple = self
            .div_rem(&repeated)
            .expect("the divisor of a nonzero polynomial is not zero")
            .0;
        let mut pending = vec![unit];
        while let Some(interval) = pending.pop() {
            dec.check_deadline()?;
            match changes(&bernstein(&simple, &interval)) {
                0 => {}
                1 => roots.push(UnitRoot {
                    polynomial: simple.clone(),
                    interval,
                }),
                _ => {
                    let mid = middle(&interval);
                    if simple.eval(&mid).is_zero() {
                        roots.push(UnitRoot {
                            polynomial: simple.clone(),
                            interval: [mid.clone(), mid.clone()],
                        });
                    }
                    let [lo, hi] = interval;
                    pending.extend([[lo, mid.clone()], [mid, hi]]);
                }
            }
        }
        Ok(roots)
    }
}

/// A point at a root is told apart from others by its hardware box, and that
/// box is no narrower than the root's own bracket. Halving a rational bracket
/// to a double's precision is plain arithmetic.
const NARROW: i64 = 60;

fn narrow() -> Rational {
    Rational::one().mul_pow2(-NARROW)
}

/// A polynomial of degree three or more read so that roots which mirror one
/// another are written with one number. Exact proofs about two roots of one
/// polynomial are dear, and a mirrored part brings them in pairs: two crossings
/// on one wall, whose polynomial is its own mirror image, or one crossing on
/// each of two mirrored walls, whose polynomials are images under `1 - t`.
struct Mirrored {
    polynomial: UPoly,
    /// The roots asked for are one less these.
    flipped: bool,
    /// The point this polynomial's roots mirror in, when they do.
    centre: Option<Rational>,
}

impl Mirrored {
    fn new(polynomial: UPoly) -> Self {
        let Some(degree) = polynomial.degree().filter(|degree| *degree > 2) else {
            return Self {
                polynomial,
                flipped: false,
                centre: None,
            };
        };
        let back = UPoly::new(vec![Rational::one(), -Rational::one()]);
        let image = polynomial.compose(&back);
        // Of the two images, the one whose coefficients come first.
        let (own, other) = (polynomial.monic(), image.monic());
        let flipped = other.coefficients().iter().lt(own.coefficients());
        let (polynomial, monic) = if flipped {
            (image, other)
        } else {
            (polynomial, own)
        };
        // Roots that mirror in a point have it for their mean.
        let degree = Rational::from_i64(degree as i64);
        let next = &monic.coefficients()[monic.coefficients().len() - 2];
        let centre = -(next / &degree);
        let about = monic.compose(&UPoly::new(vec![&centre + &centre, -Rational::one()]));
        let centre = (about.monic() == monic).then_some(centre);
        Self {
            polynomial,
            flipped,
            centre,
        }
    }
}

/// The distinct roots of a polynomial strictly between zero and one, in
/// increasing order, as numbers in brackets as narrow as a double's own. Roots
/// that mirror one another, in one polynomial or in two that are each other's
/// mirror image, are written with one number. A root's number is found when it
/// is first asked for.
#[derive(Clone, Debug)]
pub struct UnitRoots {
    /// The roots of the polynomial that is read, which is the given one or its
    /// image under `1 - t`.
    roots: Vec<UnitRoot>,
    values: Vec<Option<Real>>,
    flipped: bool,
    centre: Option<Rational>,
    /// How many roots lie before the centre, and whether one lies on it.
    before: usize,
    at_centre: bool,
}

impl UnitRoots {
    /// Isolates the roots of a nonzero polynomial.
    pub fn new(polynomial: &UPoly, dec: &Decider) -> Result<Self, Refusal> {
        // `1 - t` takes the unit interval to itself, so either reading of the
        // polynomial has its roots here.
        let Mirrored {
            polynomial,
            flipped,
            centre,
        } = Mirrored::new(polynomial.clone());
        let mut roots = polynomial.roots_inside_unit(dec)?;
        // Isolating intervals share no more than an end.
        roots.sort_by(|a, b| a.interval.cmp(&b.interval));
        let (mut before, mut at_centre) = (0, false);
        if let Some(centre) = &centre {
            let line = UPoly::new(vec![-centre, Rational::one()]);
            for root in &mut roots {
                match root.sign_of(&line, dec)? {
                    Sign::Negative => before += 1,
                    Sign::Zero => at_centre = true,
                    Sign::Positive => break,
                }
            }
        }
        Ok(Self {
            values: vec![None; roots.len()],
            roots,
            flipped,
            centre,
            before,
            at_centre,
        })
    }

    /// How many roots there are.
    pub fn count(&self) -> usize {
        self.roots.len()
    }

    fn read(&self, index: usize) -> usize {
        if self.flipped {
            self.roots.len() - 1 - index
        } else {
            index
        }
    }

    /// One root of the given polynomial, for exact questions about it.
    pub fn root(&self, index: usize) -> UnitRoot {
        let root = &self.roots[self.read(index)];
        if !self.flipped {
            return root.clone();
        }
        let back = UPoly::new(vec![Rational::one(), -Rational::one()]);
        let [lo, hi] = root.interval.each_ref().map(|end| &Rational::one() - end);
        UnitRoot {
            polynomial: root.polynomial.compose(&back),
            interval: [hi, lo],
        }
    }

    /// Which root a root of the same polynomial, isolated elsewhere, is.
    pub fn find(&self, root: &UnitRoot, dec: &Decider) -> Result<Option<usize>, Refusal> {
        let lines = root
            .interval
            .each_ref()
            .map(|end| UPoly::new(vec![-end, Rational::one()]));
        for index in 0..self.count() {
            let mut own = self.root(index);
            let signs = [own.sign_of(&lines[0], dec)?, own.sign_of(&lines[1], dec)?];
            if signs == [Sign::Positive, Sign::Negative] || signs == [Sign::Zero; 2] {
                return Ok(Some(index));
            }
        }
        Ok(None)
    }

    /// Which roots lie in the given open intervals. Nothing where one of them
    /// does not hold exactly one.
    pub(crate) fn named(
        &self,
        brackets: &[[Rational; 2]],
        dec: &Decider,
    ) -> Result<Option<Vec<usize>>, Refusal> {
        let mut named = Vec::with_capacity(brackets.len());
        for bracket in brackets {
            let lines = bracket
                .each_ref()
                .map(|end| UPoly::new(vec![-end, Rational::one()]));
            let mut held = None;
            for index in 0..self.count() {
                let mut own = self.root(index);
                if own.sign_of(&lines[0], dec)? == Sign::Positive
                    && own.sign_of(&lines[1], dec)? == Sign::Negative
                    && held.replace(index).is_some()
                {
                    return Ok(None);
                }
            }
            let Some(index) = held else {
                return Ok(None);
            };
            named.push(index);
        }
        Ok(Some(named))
    }

    /// The root as a number.
    pub fn value(&mut self, index: usize, dec: &mut Decider) -> Result<Real, Refusal> {
        let value = self.read_value(self.read(index), dec)?;
        Ok(if self.flipped {
            &Real::one() - &value
        } else {
            value
        })
    }

    fn read_value(&mut self, index: usize, dec: &mut Decider) -> Result<Real, Refusal> {
        if let Some(value) = &self.values[index] {
            return Ok(value.clone());
        }
        // Where the whole set of roots mirrors in a point, the first past it is
        // the image of the last before it, and so on outward until one side has
        // no more in the interval.
        let first_past = self.before + usize::from(self.at_centre);
        let value = match &self.centre {
            Some(centre) if self.at_centre && index == self.before => Real::from(centre.clone()),
            Some(centre) if index >= first_past && index - first_past < self.before => {
                let twice = Real::from(centre + centre);
                &twice - &self.read_value(self.before - 1 - (index - first_past), dec)?
            }
            _ => self.roots[index].value(NARROW, dec)?,
        };
        self.values[index] = Some(value.clone());
        Ok(value)
    }
}

impl RealPoly {
    /// [`Self::real_roots`] with every root of a rational polynomial in a
    /// bracket as narrow as a double's own, and roots that mirror one another
    /// written with one number.
    pub fn narrow_roots(&self, dec: &mut Decider) -> Result<Vec<Real>, Refusal> {
        let Some(polynomial) = self.as_rational().and_then(|p| p.to_upoly(0)) else {
            return self.real_roots(dec);
        };
        let Mirrored {
            polynomial,
            flipped,
            centre,
        } = Mirrored::new(polynomial);
        match dec.real_roots(&polynomial) {
            Outcome::Proven(roots) => {
                let count = roots.len();
                let own = if centre.is_some() {
                    count.div_ceil(2)
                } else {
                    count
                };
                let mut values = roots
                    .into_iter()
                    .take(own)
                    .map(|root| dec.narrowed(&root.value, &narrow()).map(Real::from))
                    .collect::<Result<Vec<_>, _>>()?;
                if let Some(centre) = centre {
                    if count % 2 == 1 {
                        values[own - 1] = Real::from(centre.clone());
                    }
                    let twice = Real::from(&centre + &centre);
                    for i in (0..count / 2).rev() {
                        values.push(&twice - &values[i]);
                    }
                }
                if flipped {
                    values = values
                        .iter()
                        .rev()
                        .map(|root| &Real::one() - root)
                        .collect();
                }
                Ok(values)
            }
            Outcome::ProvenCoincident(_) => Err(Refusal::new(
                "numbers.root-isolation",
                "root isolation answered a coincidence instead of a root list",
            )),
            Outcome::NotExact(undecided) => Err(Refusal::from(undecided)),
            Outcome::Refused(refusal) => Err(refusal),
        }
    }

    /// Every root of a nonzero univariate polynomial in the closed unit
    /// interval, in increasing order. Roots anywhere else are never looked for
    /// where the coefficients are rational or lie in one tower of square roots.
    pub fn unit_roots(&self, dec: &mut Decider) -> Result<Vec<Real>, Refusal> {
        if let Some(polynomial) = self.as_rational().and_then(|p| p.to_upoly(0))
            && !polynomial.is_zero()
        {
            let mut roots = UnitRoots::new(&polynomial, dec)?;
            let inside = (0..roots.count())
                .map(|index| roots.value(index, dec))
                .collect::<Result<Vec<_>, _>>()?;
            let end = |at: Rational| {
                polynomial
                    .eval(&at)
                    .is_zero()
                    .then(|| Real::from_rational(at))
            };
            return Ok(end(Rational::zero())
                .into_iter()
                .chain(inside)
                .chain(end(Rational::one()))
                .collect());
        }
        // A polynomial with the square roots of a turn in its coefficients is
        // looked at in the interval alone too. A line or a parabola keeps the
        // closed form of its roots.
        if self.as_rational().is_none()
            && self.total_degree(dec)?.is_some_and(|degree| degree > 2)
            && let Some(roots) = self.unit_roots_in_tower(dec)?
        {
            return Ok(roots);
        }
        let mut inside = Vec::new();
        for root in self.narrow_roots(dec)? {
            if side(&root, dec)? != Sign::Negative
                && side(&(&Real::one() - &root), dec)? != Sign::Negative
            {
                inside.push(root);
            }
        }
        Ok(inside)
    }
}

fn side(value: &Real, dec: &mut Decider) -> Result<Sign, Refusal> {
    match dec.sign(value) {
        Outcome::Proven(StrictSign::Positive) => Ok(Sign::Positive),
        Outcome::Proven(StrictSign::Negative) => Ok(Sign::Negative),
        Outcome::ProvenCoincident(proof) if proof.proof != ZeroProof::SeparationBound => {
            Ok(Sign::Zero)
        }
        Outcome::ProvenCoincident(_) => Err(Refusal::new(
            GEOMETRIC_GAP_UNPROVEN,
            "a root at an end of its interval needs an exact incidence decision",
        )),
        Outcome::NotExact(undecided) => Err(Refusal::from(undecided)),
        Outcome::Refused(refusal) => Err(refusal),
    }
}

impl UnitRoot {
    /// The root of `polynomial` in the open `interval`, where the rule of
    /// signs proves that there is one and that it is the only one. The
    /// polynomial must be square-free.
    pub fn only_in(polynomial: &UPoly, interval: [Rational; 2]) -> Option<Self> {
        let ends = interval
            .each_ref()
            .map(|end| polynomial.eval(end).is_zero());
        (ends == [false; 2] && changes(&bernstein(polynomial, &interval)) == 1).then(|| Self {
            polynomial: polynomial.clone(),
            interval,
        })
    }

    /// Whether the root's own interval holds no root of `other`, by the rule
    /// of signs.
    pub fn none_of(other: &UPoly, interval: &[Rational; 2]) -> bool {
        interval.iter().all(|end| !other.eval(end).is_zero())
            && changes(&bernstein(other, interval)) == 0
    }

    /// Bounds of another polynomial over the root's interval: its extreme
    /// Bernstein coefficients there.
    pub fn bounds_of(&self, other: &UPoly) -> [Rational; 2] {
        if self.interval[0] == self.interval[1] {
            let value = other.eval(&self.interval[0]);
            return [value.clone(), value];
        }
        let row = bernstein(other, &self.interval);
        let end = |pick: fn(Rational, Rational) -> Rational| {
            row.iter()
                .cloned()
                .reduce(pick)
                .unwrap_or_else(Rational::zero)
        };
        [end(Rational::min), end(Rational::max)]
    }

    /// The root as a number in a bracket no wider than `2^-bits`, or as a
    /// rational where the plainest fraction in that bracket is the root.
    pub fn value(&mut self, bits: i64, dec: &mut Decider) -> Result<Real, Refusal> {
        if self.interval[0] != self.interval[1] {
            let integers = self.polynomial.primitive_integer();
            let polynomial = UPoly::new(integers.into_iter().map(Rational::from_integer).collect());
            let [lo, hi] = self.interval.clone();
            let root = dec.narrowed(
                &crate::Algebraic::isolated(polynomial, lo, hi),
                &Rational::one().mul_pow2(-bits),
            )?;
            let (lo, hi) = root.isolating_interval();
            self.interval = [lo, hi];
            if self.interval[0] != self.interval[1] {
                let plain = Rational::simplest_between(&self.interval[0], &self.interval[1]);
                match plain.filter(|plain| self.polynomial.eval(plain).is_zero()) {
                    Some(plain) => self.interval = [plain.clone(), plain],
                    None => return Ok(Real::from(root)),
                }
            }
        }
        Ok(Real::from_rational(self.interval[0].clone()))
    }

    /// The exact sign of another polynomial at this root.
    pub fn sign_of(&mut self, other: &UPoly, dec: &Decider) -> Result<Sign, Refusal> {
        let mut common_checked = false;
        loop {
            dec.check_deadline()?;
            if self.interval[0] == self.interval[1] {
                return Ok(other.eval(&self.interval[0]).sign());
            }
            let row = bernstein(other, &self.interval);
            if changes(&row) == 0 {
                return Ok(signs(&row).next().unwrap_or(Sign::Zero));
            }
            if !common_checked {
                // A common factor vanishes here exactly when it has this root,
                // its only possible one in the interval.
                let common = self.polynomial.gcd(other);
                if changes(&bernstein(&common, &self.interval)) == 1 {
                    return Ok(Sign::Zero);
                }
                common_checked = true;
            }
            let start = signs(&bernstein(&self.polynomial, &self.interval))
                .next()
                .expect("a polynomial with a simple root is not zero");
            let mid = middle(&self.interval);
            let sign = self.polynomial.eval(&mid).sign();
            if sign == Sign::Zero {
                self.interval = [mid.clone(), mid];
            } else {
                self.interval[usize::from(sign != start)] = mid;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roots_and_signs_match_known_factors() {
        let q = |a, b| Rational::from_ratio(a, b).unwrap();
        let dec = Decider::default();
        // A double root at 1/3, simple ones at 1/2 and 5/7, and none counted
        // at the ends or outside. x^2 - 1/2 adds an irrational one.
        let rational = UPoly::from_roots(&[
            q(0, 1),
            q(1, 3),
            q(1, 3),
            q(1, 2),
            q(5, 7),
            q(1, 1),
            q(4, 1),
        ]);
        let half_square = UPoly::new(vec![q(-1, 2), q(0, 1), q(1, 1)]);
        let mut found = (&rational * &half_square).roots_inside_unit(&dec).unwrap();
        assert_eq!(found.len(), 4);
        for value in [q(1, 3), q(1, 2), q(5, 7)] {
            let line = UPoly::from_roots(&[value]);
            let zeros = found
                .iter_mut()
                .filter_map(|root| (root.sign_of(&line, &dec).unwrap() == Sign::Zero).then_some(()))
                .count();
            assert_eq!(zeros, 1);
        }
        let irrational: Vec<_> = found
            .iter_mut()
            .filter_map(|root| {
                (root.sign_of(&half_square, &dec).unwrap() == Sign::Zero).then(|| {
                    root.sign_of(&UPoly::from_roots(&[q(707, 1000)]), &dec)
                        .unwrap()
                })
            })
            .collect();
        assert_eq!(irrational, [Sign::Positive]);
    }

    #[test]
    fn narrow_roots_refuse_at_every_allowance_that_is_too_small() {
        // x^3 - 2, whose one real root is irrational.
        let x = RealPoly::var(1, 0);
        let cubic = &(&(&x * &x) * &x) - &RealPoly::constant(1, Real::from_i64(2));
        let run = |allowance| {
            crate::with_operation_budget(allowance, || cubic.narrow_roots(&mut Decider::default()))
        };
        let (roots, work) = run(1_000_000);
        let [root] = &roots.unwrap()[..] else {
            panic!("one real root");
        };
        let at = root.approx();
        assert!(at.lo() <= 2_f64.cbrt() && at.hi() >= 2_f64.cbrt());
        assert!(at.hi() - at.lo() < 1e-15);
        for allowance in 0..work.used {
            assert!(run(allowance).0.is_err(), "{allowance}");
        }
    }

    #[test]
    fn roots_that_mirror_one_another_share_one_number() {
        // Degree four, six and eight, as where a quadratic, a cubic and a
        // quartic wall meet a circle: two roots either side of the centre, and
        // the same polynomial read from its other end.
        let q = |a, b| Rational::from_ratio(a, b).unwrap();
        for (centre, other) in [(q(1, 2), q(1, 2)), (q(3, 7), q(4, 7))] {
            for half in 2..=4_usize {
                // u^(2 half) + 3 u^2 - 2/5 about the centre has two real roots.
                let mut row = vec![Rational::zero(); 2 * half + 1];
                (row[0], row[2], row[2 * half]) =
                    (q(-2, 5), &row[2] + &q(3, 1), &row[2 * half] + &q(1, 1));
                let about = UPoly::new(row).compose(&UPoly::new(vec![-&centre, Rational::one()]));
                let turned = about.compose(&UPoly::new(vec![Rational::one(), -Rational::one()]));
                let read = |p: &UPoly| {
                    let x = RealPoly::var(1, 0);
                    p.coefficients()
                        .iter()
                        .rev()
                        .fold(RealPoly::constant(1, Real::zero()), |sum, c| {
                            &(&sum * &x) + &RealPoly::constant(1, Real::from(c.clone()))
                        })
                };
                let dec = &mut Decider::default();
                let (own, image) = (
                    read(&about).narrow_roots(dec).unwrap(),
                    read(&turned).narrow_roots(dec).unwrap(),
                );
                let ([a, b], [c, d]) = (&own[..], &image[..]) else {
                    panic!("two roots each");
                };
                assert!(a.approx().hi() < b.approx().lo() && c.approx().hi() < d.approx().lo());
                let expected = [
                    (a + b, &centre + &centre),
                    (c + d, &other + &other),
                    (a + d, q(1, 1)),
                    (b + c, q(1, 1)),
                ];
                // The unit interval holds both roots of the first centre and of
                // the second as well, and the same numbers come back.
                let dec = &mut Decider::default();
                let inside = [&about, &turned].map(|p| read(p).unit_roots(dec).unwrap());
                for (inside, all) in inside.iter().zip([&own, &image]) {
                    assert!(
                        inside.len() == 2
                            && inside
                                .iter()
                                .zip(all)
                                .all(|(a, b)| { (a.approx() - b.approx()).contains_zero() })
                    );
                }
                let sums = [
                    (&inside[0][0] + &inside[0][1], &centre + &centre),
                    (&inside[0][0] + &inside[1][1], q(1, 1)),
                ];
                for (sum, plain) in expected.into_iter().chain(sums) {
                    let (value, work) = crate::with_operation_budget(20_000, || {
                        Decider::default().rational_value(&sum)
                    });
                    assert_eq!(value.unwrap(), Some(plain), "{work:?}");
                }
            }
        }
    }

    #[test]
    fn roots_in_a_tower_leave_out_those_of_the_conjugates() {
        let q = |a, b| Real::from(Rational::from_ratio(a, b).unwrap());
        let root = |n: i64| Real::from_i64(n).sqrt();
        let with = |roots: &[Real]| {
            let x = RealPoly::var(1, 0);
            roots
                .iter()
                .fold(RealPoly::constant(1, Real::one()), |all, root| {
                    &all * &(&x - &RealPoly::constant(1, root.clone()))
                })
        };
        // Conjugates of the first lie at 0.154, those of the second at 0.185,
        // 0.468 and 0.532, all in the interval.
        let one = &q(1, 2) + &(&root(3) / &q(5, 1));
        let two = &q(1, 2) + &(&(&root(2) + &root(3)) / &q(10, 1));
        let third = q(1, 3);
        let past = root(3);
        for own in [
            vec![third.clone(), one.clone()],
            vec![third.clone(), two.clone()],
            vec![Real::zero(), one.clone(), Real::one()],
            vec![two.clone(), one.clone()],
            // A double root is told by an exact sign.
            vec![one.clone(), one.clone()],
        ] {
            let mut given = own.clone();
            given.push(past.clone());
            let dec = &mut Decider::default();
            let found = with(&given).unit_roots_in_tower(dec).unwrap().unwrap();
            let mut expected = own;
            expected.dedup_by(|a, b| (a.approx() - b.approx()).contains_zero());
            assert_eq!(found.len(), expected.len(), "{expected:?}");
            for (found, expected) in found.iter().zip(&expected) {
                assert_eq!(side(&(found - expected), dec).unwrap(), Sign::Zero);
            }
        }
    }
}
