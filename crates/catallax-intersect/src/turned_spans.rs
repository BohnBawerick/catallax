//! Every place where two plane polynomial spans meet, one of them turned by an
//! angle with square roots in its sine and cosine.
//!
//! This is the method of [`crate::plane_spans`] with coefficients in the field of
//! the turn. The Bezout matrix, its determinant and the parameter on the other
//! curve need sums, products and an exact zero test only, and all three hold in
//! that field. The determinant times its conjugates has rational coefficients,
//! so Descartes' rule isolates its roots as before, and an exact sign says which
//! of them belong to the determinant itself.
//!
//! Halving the hulls in machine intervals comes first, because most spans of two
//! turned parts are nowhere near each other.

use crate::Contact;
use crate::math::sign;
use crate::plane_spans::{SpanMeeting, SpanMeetings};
use catallax_numbers::{Decider, Interval, Rational, Real, RealPoly, Refusal, Sign};

/// A point of the plane.
pub(crate) type TurnedPoint = [Real; 2];

fn unproved(detail: &'static str) -> Refusal {
    Refusal::new("intersect.plane-spans", detail)
}
fn sub(a: &TurnedPoint, b: &TurnedPoint) -> TurnedPoint {
    std::array::from_fn(|i| &a[i] - &b[i])
}
fn dot(a: &TurnedPoint, b: &TurnedPoint) -> Real {
    &(&a[0] * &b[0]) + &(&a[1] * &b[1])
}
fn cross(a: &TurnedPoint, b: &TurnedPoint) -> Real {
    &(&a[0] * &b[1]) - &(&a[1] * &b[0])
}
fn constant(value: &Real) -> RealPoly {
    RealPoly::constant(1, value.clone())
}
fn whole(value: i64) -> Real {
    Real::from_i64(value)
}

type Near = [Interval; 2];

/// Whether halving the hulls proves that two spans have no point in common.
fn apart(a: &[TurnedPoint], b: &[TurnedPoint]) -> bool {
    const CELLS: usize = 400;
    let read = |points: &[TurnedPoint]| -> Vec<Near> {
        points
            .iter()
            .map(|p| p.each_ref().map(Real::approx))
            .collect()
    };
    let point = |x: f64| Interval::point(x).unwrap_or_else(Interval::entire);
    let clear = |a: &[Near], b: &[Near]| {
        let mut ways = vec![[1.0, 0.0], [0.0, 1.0]];
        for row in [a, b] {
            let (p, q) = (row[0], row[row.len() - 1]);
            ways.push([p[1].mid() - q[1].mid(), q[0].mid() - p[0].mid()]);
        }
        ways.into_iter().any(|way: [f64; 2]| {
            let range = |row: &[Near]| {
                row.iter()
                    .map(|p| p[0] * point(way[0]) + p[1] * point(way[1]))
                    .fold([f64::INFINITY, f64::NEG_INFINITY], |r, x| {
                        [r[0].min(x.lo()), r[1].max(x.hi())]
                    })
            };
            let (x, y) = (range(a), range(b));
            x[1] < y[0] || y[1] < x[0]
        })
    };
    let halves = |row: &[Near]| -> [Vec<Near>; 2] {
        let mut row = row.to_vec();
        let (mut low, mut high) = (vec![row[0]], vec![row[row.len() - 1]]);
        for count in (1..row.len()).rev() {
            for i in 0..count {
                row[i] = std::array::from_fn(|k| (row[i][k] + row[i + 1][k]) * point(0.5));
            }
            low.push(row[0]);
            high.push(row[count - 1]);
        }
        high.reverse();
        [low, high]
    };
    let reach = |row: &[Near]| {
        (0..2)
            .map(|k| {
                let values = row.iter().map(|p| p[k].mid());
                let (lo, hi) = values.fold((f64::INFINITY, f64::NEG_INFINITY), |r, x| {
                    (r.0.min(x), r.1.max(x))
                });
                hi - lo
            })
            .fold(0.0, f64::max)
    };
    let mut open = vec![(read(a), read(b))];
    let mut cells = 0;
    while let Some((a, b)) = open.pop() {
        if clear(&a, &b) {
            continue;
        }
        cells += 1;
        if cells > CELLS {
            return false;
        }
        if reach(&a) >= reach(&b) {
            open.extend(halves(&a).map(|half| (half, b.clone())));
        } else {
            open.extend(halves(&b).map(|half| (a.clone(), half)));
        }
    }
    true
}

/// A span's coordinates in powers of its parameter, to its true degree.
struct Powers {
    terms: Vec<TurnedPoint>,
    axes: [RealPoly; 2],
}

fn polynomial(terms: impl Iterator<Item = Real>) -> RealPoly {
    let terms = terms.enumerate().map(|(i, c)| (vec![i as u32], c));
    RealPoly::from_terms(1, terms.collect())
}

impl Powers {
    fn new(controls: &[TurnedPoint], dec: &mut Decider) -> Result<Self, Refusal> {
        let degree = controls.len() - 1;
        let mut row = controls.to_vec();
        let mut terms = vec![row[0].clone()];
        let mut binomial = 1;
        for order in 1..=degree {
            for i in 0..=degree - order {
                row[i] = sub(&row[i + 1], &row[i]);
            }
            binomial = binomial * (degree + 1 - order) / order;
            let scale = whole(binomial as i64);
            terms.push(row[0].each_ref().map(|x| x * &scale));
        }
        while terms.len() > 1 {
            let last = &terms[terms.len() - 1];
            if sign(&dot(last, last), dec)? != Sign::Zero {
                break;
            }
            terms.pop();
        }
        let axes = [0, 1].map(|i| polynomial(terms.iter().map(|p| p[i].clone())));
        Ok(Self { terms, axes })
    }

    fn degree(&self) -> usize {
        self.terms.len() - 1
    }

    /// The tangent at a parameter, times a positive number.
    fn slope(&self, at: &Real) -> TurnedPoint {
        self.axes
            .each_ref()
            .map(|p| p.partial(0).eval_real(std::slice::from_ref(at)))
    }

    /// As [`crate::plane_spans`] finds the affine change of parameter that makes
    /// this curve the other one. A change with a root in it is not looked for:
    /// a curve that a turn takes to itself keeps its parameter or reverses it.
    fn change_to(&self, other: &Self, dec: &mut Decider) -> Result<Option<[Rational; 2]>, Refusal> {
        let (a, b) = (&self.terms, &other.terms);
        let n = self.degree();
        if n != other.degree() || sign(&cross(&a[n], &b[n]), dec)? != Sign::Zero {
            return Ok(None);
        }
        let square = dot(&b[n], &b[n]);
        let lead = &dot(&a[n], &b[n]) / &square;
        let mut off = None;
        for i in (1..n).rev() {
            if sign(&cross(&b[i], &b[n]), dec)? != Sign::Zero {
                off = Some(i);
                break;
            }
        }
        let Some(off) = off else { return Ok(None) };
        let power = &cross(&a[off], &b[n]) / &cross(&b[off], &b[n]);
        let rate = if n - off == 1 {
            if sign(&power, dec)? == Sign::Zero {
                return Ok(None);
            }
            &lead / &power
        } else {
            power
        };
        let Some(rate) = dec.rational_value(&rate)? else {
            return Ok(None);
        };
        let Some(below) = rate.pow(n as i32 - 1).filter(|x| !x.is_zero()) else {
            return Ok(None);
        };
        let below = Real::from_rational(below);
        let over = sub(&a[n - 1].each_ref().map(|x| x / &below), &b[n - 1]);
        let start = &dot(&over, &b[n]) / &(&whole(n as i64) * &square);
        let Some(start) = dec.rational_value(&start)? else {
            return Ok(None);
        };
        let change = polynomial(
            [&start, &rate]
                .into_iter()
                .map(|x| Real::from_rational(x.clone())),
        );
        for i in 0..2 {
            let moved = other.axes[i].substitute(0, &change);
            for (_, coefficient) in (&moved - &self.axes[i]).terms() {
                if sign(&coefficient, dec)? != Sign::Zero {
                    return Ok(None);
                }
            }
        }
        Ok(Some([rate, start]))
    }

    /// The Bezout matrix of this curve less a point that runs along `path`.
    fn bezout(&self, path: &[RealPoly; 2]) -> Vec<Vec<RealPoly>> {
        let n = self.degree();
        let zero: [RealPoly; 2] = std::array::from_fn(|i| &constant(&self.terms[0][i]) - &path[i]);
        let bracket = |i: usize, j: usize| -> RealPoly {
            if j == 0 {
                let p = &self.terms[i];
                &(&constant(&p[0]) * &zero[1]) - &(&zero[0] * &constant(&p[1]))
            } else {
                constant(&cross(&self.terms[i], &self.terms[j]))
            }
        };
        (0..n)
            .map(|i| {
                (0..n)
                    .map(|j| {
                        let (low, high) = (i.min(j), i.max(j));
                        (0..=low.min(n - 1 - high))
                            .map(|k| bracket(high + k + 1, low - k))
                            .fold(RealPoly::zero(1), |sum, term| &sum + &term)
                    })
                    .collect()
            })
            .collect()
    }
}

/// The matrix's determinant, and the cofactors whose quotient is the kernel's
/// parameter: numerator, then denominator.
fn eliminated(m: &[Vec<RealPoly>]) -> (RealPoly, [RealPoly; 2]) {
    let minor = |a: [usize; 2], b: [usize; 2]| {
        &(&m[a[0]][b[0]] * &m[a[1]][b[1]]) - &(&m[a[0]][b[1]] * &m[a[1]][b[0]])
    };
    let none = RealPoly::zero(1);
    if m.len() == 2 {
        return (minor([0, 1], [0, 1]), [&none - &m[0][1], m[1][1].clone()]);
    }
    let [first, second, third] = [
        minor([1, 2], [1, 2]),
        minor([1, 2], [0, 2]),
        minor([1, 2], [0, 1]),
    ];
    let sum = &(&m[0][0] * &first) - &(&m[0][1] * &second);
    let all = &sum + &(&m[0][2] * &third);
    (all, [&none - &second, first])
}

/// Everything two spans have in common, proved complete, under the conditions of
/// [`crate::plane_spans::span_meetings`].
pub(crate) fn span_meetings(
    first: &[TurnedPoint],
    second: &[TurnedPoint],
    dec: &mut Decider,
) -> Result<SpanMeetings, Refusal> {
    let mut found = SpanMeetings {
        stretch: None,
        points: Vec::new(),
    };
    if apart(first, second) {
        return Ok(found);
    }
    let (a, b) = (Powers::new(first, dec)?, Powers::new(second, dec)?);
    for curve in [&a, &b] {
        let n = curve.degree();
        let mut bent = false;
        for i in 1..n {
            bent |= sign(&cross(&curve.terms[i], &curve.terms[n]), dec)? != Sign::Zero;
        }
        if !bent {
            return Err(unproved("a straight span has no curve equation"));
        }
    }
    if let Some([rate, start]) = a.change_to(&b, dec)? {
        let (zero, one) = (Rational::zero(), Rational::one());
        let to = |s: &Rational| &(&rate * s) + &start;
        let from = |t: &Rational| &(t - &start) / &rate;
        let (p, q) = (from(&zero), from(&one));
        let lo = p.clone().min(q.clone()).max(zero);
        let hi = p.max(q).min(one);
        if lo < hi {
            let second = [to(&lo), to(&hi)];
            found.stretch = Some([[lo, hi], second]);
        } else if lo == hi {
            found.points.push(SpanMeeting {
                at: [&lo, &to(&lo)].map(|x| Real::from_rational(x.clone())),
                contact: Contact::Tangent,
                turn: Sign::Zero,
            });
        }
        return Ok(found);
    }
    let (along, [over, under]) = eliminated(&b.bezout(&a.axes));
    if along.is_zero(dec)? {
        return Err(unproved(
            "one curve holds the other but no change of parameter does",
        ));
    }
    let roots = along.unit_roots_in_tower(dec)?.ok_or_else(|| {
        Refusal::new(
            "intersect.bezier-frame",
            "two polynomial profiles are turned by an angle without a closed form in square roots",
        )
    })?;
    for s in roots {
        dec.check_deadline()?;
        let at = std::slice::from_ref(&s);
        let (over, under) = (over.eval_real(at), under.eval_real(at));
        let side = sign(&under, dec)?;
        if side == Sign::Zero {
            return Err(unproved("a turned curve passes the other's double point"));
        }
        let t = &over / &under;
        let ends = [sign(&t, dec)?, sign(&(&Real::one() - &t), dec)?];
        if ends.contains(&Sign::Negative) {
            continue;
        }
        let t = match ends {
            [Sign::Zero, _] => Real::zero(),
            [_, Sign::Zero] => Real::one(),
            _ => t,
        };
        // The order of the first derivative that does not vanish says how often
        // the determinant's root counts.
        let mut order = 1;
        let mut rate = along.partial(0);
        while sign(&rate.eval_real(at), dec)? == Sign::Zero {
            order += 1;
            rate = rate.partial(0);
        }
        let turn = sign(&cross(&a.slope(&s), &b.slope(&t)), dec)?;
        found.points.push(SpanMeeting {
            at: [s, t],
            contact: if order % 2 == 0 {
                Contact::Tangent
            } else {
                Contact::Crossing
            },
            turn,
        });
    }
    Ok(found)
}

/// The rates `t = rate s + start` that turn the first span's parameter into the
/// second's, where the two are pieces of one curve that is not straight.
pub(crate) fn change_of_parameter(
    first: &[TurnedPoint],
    second: &[TurnedPoint],
    dec: &mut Decider,
) -> Result<Option<[Rational; 2]>, Refusal> {
    // Pieces of one curve that are apart have no use for its parameter.
    if apart(first, second) {
        return Ok(None);
    }
    Powers::new(first, dec)?.change_to(&Powers::new(second, dec)?, dec)
}
