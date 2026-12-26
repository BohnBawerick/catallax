//! Every place where two plane polynomial spans meet.
//!
//! A span is one Bezier curve of degree two or three with rational controls,
//! over the unit interval. Halving the control hulls proves most pairs apart
//! (Sederberg and Nishita, "Curve intersection using Bezier clipping", 1990).
//! What is left is decided exactly. The second curve's Bezout matrix at a point
//! of the plane is singular where the point lies on that curve, so along the
//! first curve its determinant is one rational polynomial whose roots are the
//! meetings, with their multiplicities. The matrix's kernel is spanned by the
//! powers of the second curve's parameter, so that parameter is a quotient of
//! two cofactors (Sederberg, Anderson and Goldman, "Implicit representation of
//! parametric curves and surfaces", 1984). Descartes' rule isolates the roots.

use crate::Contact;
use catallax_numbers::{Decider, Rational, Real, Refusal, Sign, UPoly, UnitRoot, UnitRoots};

/// A point of the plane.
pub type PlanePoint = [Rational; 2];

/// One place where two spans meet.
#[derive(Clone, Debug)]
pub struct SpanMeeting {
    /// The parameter on each span.
    pub at: [Real; 2],
    /// Whether the curves change sides there. A span that ends there is taken
    /// to run on.
    pub contact: Contact,
    /// The sign of the first tangent crossed with the second: zero where the
    /// curves share a tangent line.
    pub turn: Sign,
}

/// All that two spans have in common.
#[derive(Clone, Debug)]
pub struct SpanMeetings {
    /// The one stretch that both spans run along, if any: the first span's
    /// parameters at its two ends in increasing order, then the second's at the
    /// same two points.
    pub stretch: Option<[[Rational; 2]; 2]>,
    /// The other common points, in the order of the first span.
    pub points: Vec<SpanMeeting>,
}

fn sub(a: &PlanePoint, b: &PlanePoint) -> PlanePoint {
    std::array::from_fn(|i| &a[i] - &b[i])
}
fn dot(a: &PlanePoint, b: &PlanePoint) -> Rational {
    &(&a[0] * &b[0]) + &(&a[1] * &b[1])
}
fn cross(a: &PlanePoint, b: &PlanePoint) -> Rational {
    &(&a[0] * &b[1]) - &(&a[1] * &b[0])
}
fn constant(value: &Rational) -> UPoly {
    UPoly::constant(value.clone())
}
fn is_zero(p: &PlanePoint) -> bool {
    p.iter().all(Rational::is_zero)
}

/// The halves of a control row (de Casteljau).
pub fn halves(points: &[PlanePoint]) -> [Vec<PlanePoint>; 2] {
    let mut row = points.to_vec();
    let mut left = vec![row[0].clone()];
    let mut right = vec![row[row.len() - 1].clone()];
    for count in (1..row.len()).rev() {
        for i in 0..count {
            row[i] = std::array::from_fn(|j| (&row[i][j] + &row[i + 1][j]).mul_pow2(-1));
        }
        left.push(row[0].clone());
        right.push(row[count - 1].clone());
    }
    right.reverse();
    [left, right]
}

fn range(points: &[PlanePoint], axis: &PlanePoint) -> [Rational; 2] {
    let values: Vec<_> = points.iter().map(|p| dot(p, axis)).collect();
    let end = |pick: fn(Rational, Rational) -> Rational| {
        values.iter().cloned().reduce(pick).expect("controls")
    };
    [end(Rational::min), end(Rational::max)]
}

fn ends(p: &[PlanePoint]) -> [&PlanePoint; 2] {
    [&p[0], &p[p.len() - 1]]
}

/// Looks for a line between two hulls along the axes and across every leg of
/// either control net, which holds every edge of either hull. Gives the common
/// points of the two spans, all on that line, or `None` where no line is found.
/// A curved span touches a supporting line only at its own ends, so spans on
/// either side of one meet only where two ends are one point.
fn parted(a: &[PlanePoint], b: &[PlanePoint]) -> Option<Vec<PlanePoint>> {
    let one = Rational::one;
    let zero = Rational::zero;
    let mut axes = vec![[one(), zero()], [zero(), one()]];
    for points in [a, b] {
        for i in 0..points.len() {
            for j in i + 1..points.len() {
                let [x, y] = sub(&points[j], &points[i]);
                if !(x.is_zero() && y.is_zero()) {
                    axes.push([-y, x]);
                }
            }
        }
    }
    for axis in axes {
        let ([a_lo, a_hi], [b_lo, b_hi]) = (range(a, &axis), range(b, &axis));
        if a_hi < b_lo || b_hi < a_lo {
            return Some(Vec::new());
        }
        if a_hi == b_lo || b_hi == a_lo {
            return Some(
                ends(a)
                    .into_iter()
                    .filter(|p| ends(b).contains(p))
                    .cloned()
                    .collect(),
            );
        }
    }
    None
}

/// The most cells the halving looks at. Curves that cross never separate, so
/// the count only has to cover the gaps that are worth proving this way.
const CELLS: usize = 48;

/// Whether halving proves that the spans have at most the points `known` in
/// common. `false` leaves the question open.
fn separated(
    a: &[PlanePoint],
    b: &[PlanePoint],
    known: &[PlanePoint],
    dec: &Decider,
) -> Result<bool, Refusal> {
    let extent = |p: &[PlanePoint]| {
        let unit = |i| std::array::from_fn(|j| Rational::from_i64(i64::from(i == j)));
        (0..2)
            .map(|i| range(p, &unit(i)))
            .fold(Rational::zero(), |sum, [lo, hi]| sum + (hi - lo))
    };
    let mut pending = vec![(a.to_vec(), b.to_vec())];
    let mut cells = 0;
    while let Some((a, b)) = pending.pop() {
        dec.check_deadline()?;
        if let Some(common) = parted(&a, &b) {
            if common.iter().any(|p| !known.contains(p)) {
                return Ok(false);
            }
            continue;
        }
        cells += 1;
        if cells > CELLS {
            return Ok(false);
        }
        if extent(&a) >= extent(&b) {
            pending.extend(halves(&a).map(|half| (half, b.clone())));
        } else {
            pending.extend(halves(&b).map(|half| (a.clone(), half)));
        }
    }
    Ok(true)
}

/// A span's coordinates in powers of its parameter, to its true degree.
struct Powers {
    terms: Vec<PlanePoint>,
    axes: [UPoly; 2],
}

impl Powers {
    fn new(controls: &[PlanePoint]) -> Self {
        let degree = controls.len() - 1;
        let mut row = controls.to_vec();
        let mut terms = vec![row[0].clone()];
        let mut binomial = 1;
        for order in 1..=degree {
            for i in 0..=degree - order {
                row[i] = sub(&row[i + 1], &row[i]);
            }
            binomial = binomial * (degree + 1 - order) / order;
            let scale = Rational::from_i64(binomial as i64);
            terms.push(row[0].clone().map(|x| x * scale.clone()));
        }
        while terms.len() > 1 && is_zero(&terms[terms.len() - 1]) {
            terms.pop();
        }
        let axes = [0, 1].map(|i| UPoly::new(terms.iter().map(|p| p[i].clone()).collect()));
        Self { terms, axes }
    }

    fn degree(&self) -> usize {
        self.terms.len() - 1
    }

    fn slope(&self) -> [UPoly; 2] {
        self.axes.each_ref().map(UPoly::derivative)
    }

    /// The rates `t = rate s + start` that make `other` at `t` this curve at
    /// `s`, where the two are one curve. A polynomial curve of degree two or
    /// three that is not straight runs through each of its points once but for a
    /// double point, so its parameter is a rational coordinate of it (Lüroth)
    /// and two such parameters differ by an affine change.
    fn change_to(&self, other: &Self) -> Option<[Rational; 2]> {
        let (a, b) = (&self.terms, &other.terms);
        let n = self.degree();
        if n != other.degree() || !cross(&a[n], &b[n]).is_zero() {
            return None;
        }
        let lead = &dot(&a[n], &b[n]) / &dot(&b[n], &b[n]);
        // The next term off the leading direction carries a lower power of the rate.
        let off = (1..n).rev().find(|i| !cross(&b[*i], &b[n]).is_zero())?;
        let power = &cross(&a[off], &b[n]) / &cross(&b[off], &b[n]);
        if power.is_zero() || lead.is_zero() {
            return None;
        }
        let rate = match n - off {
            1 => &lead / &power,
            // A cubic whose second term runs along its third.
            _ => power,
        };
        let below = rate.pow(n as i32 - 1)?;
        // The coefficient under the leading one is rate^(n-1) (n start B_n + B_(n-1)).
        let over = sub(&a[n - 1].clone().map(|x| &x / &below), &b[n - 1]);
        let start = &dot(&over, &b[n]) / &(&Rational::from_i64(n as i64) * &dot(&b[n], &b[n]));
        let change = UPoly::new(vec![start.clone(), rate.clone()]);
        (0..2)
            .all(|i| other.axes[i].compose(&change) == self.axes[i])
            .then_some([rate, start])
    }

    /// The Bezout matrix of this curve less a point that runs along `path`.
    /// Its kernel at a point of the curve holds the powers of the parameter.
    fn bezout(&self, path: &[UPoly; 2]) -> Vec<Vec<UPoly>> {
        let n = self.degree();
        let zero: [UPoly; 2] = std::array::from_fn(|i| &constant(&self.terms[0][i]) - &path[i]);
        let bracket = |i: usize, j: usize| -> UPoly {
            match (i, j) {
                (i, 0) => {
                    let p = &self.terms[i];
                    &(&constant(&p[0]) * &zero[1]) - &(&zero[0] * &constant(&p[1]))
                }
                (i, j) => constant(&cross(&self.terms[i], &self.terms[j])),
            }
        };
        (0..n)
            .map(|i| {
                (0..n)
                    .map(|j| {
                        let (low, high) = (i.min(j), i.max(j));
                        (0..=low.min(n - 1 - high))
                            .map(|k| bracket(high + k + 1, low - k))
                            .fold(UPoly::zero(), |sum, term| &sum + &term)
                    })
                    .collect()
            })
            .collect()
    }
}

/// The matrix's determinant, and the cofactors whose quotient is the kernel's
/// parameter: numerator, then denominator.
fn eliminated(m: &[Vec<UPoly>]) -> (UPoly, [UPoly; 2]) {
    let minor = |a: [usize; 2], b: [usize; 2]| {
        &(&m[a[0]][b[0]] * &m[a[1]][b[1]]) - &(&m[a[0]][b[1]] * &m[a[1]][b[0]])
    };
    if m.len() == 2 {
        let share = [&UPoly::zero() - &m[0][1], m[1][1].clone()];
        return (minor([0, 1], [0, 1]), share);
    }
    let [first, second, third] = [
        minor([1, 2], [1, 2]),
        minor([1, 2], [0, 2]),
        minor([1, 2], [0, 1]),
    ];
    let sum = &(&m[0][0] * &first) - &(&m[0][1] * &second);
    let whole = &sum + &(&m[0][2] * &third);
    (whole, [&UPoly::zero() - &second, first])
}

/// A cubic's double point and the quadratic whose roots are its parameters.
fn double_point(curve: &Powers) -> Option<(PlanePoint, UPoly)> {
    if curve.degree() != 3 {
        return None;
    }
    // Over a free point x, y the two cofactors are linear, and the double point
    // is where both vanish. Reading them at three points gives their equations.
    let at = |x: i64, y: i64| {
        let point = [x, y].map(|v| UPoly::constant(Rational::from_i64(v)));
        let matrix = curve.bezout(&point);
        let zero = Rational::zero();
        let [over, under] = eliminated(&matrix).1.map(|p| p.eval(&zero));
        [over, under]
    };
    let ([over, under], [over_x, under_x], [over_y, under_y]) = (at(0, 0), at(1, 0), at(0, 1));
    let first = [&over_x - &over, &over_y - &over];
    let second = [&under_x - &under, &under_y - &under];
    let area = cross(&first, &second);
    if area.is_zero() {
        return None;
    }
    let point = [
        &(&(&under * &first[1]) - &(&over * &second[1])) / &area,
        &(&(&over * &second[0]) - &(&under * &first[0])) / &area,
    ];
    let there = curve.bezout(&point.each_ref().map(constant));
    let zero = Rational::zero();
    let row = there[2].iter().map(|entry| entry.eval(&zero)).collect();
    Some((point, UPoly::new(row)))
}

/// A parameter in the closed unit interval.
enum Place {
    At(Rational),
    /// A root for exact questions, and which one of its polynomial's it is.
    Root(UnitRoot, usize, usize),
}

/// The roots of each polynomial that one solve has met. A `Place` names one by
/// its polynomial's place here and its own among that polynomial's roots.
type Families = Vec<UnitRoots>;

impl Place {
    fn sign_of(&mut self, p: &UPoly, dec: &Decider) -> Result<Sign, Refusal> {
        match self {
            Self::At(value) => Ok(p.eval(value).sign()),
            Self::Root(root, ..) => root.sign_of(p, dec),
        }
    }
    fn bounds_of(&self, p: &UPoly) -> [Rational; 2] {
        match self {
            Self::At(value) => {
                let value = p.eval(value);
                [value.clone(), value]
            }
            Self::Root(root, ..) => root.bounds_of(p),
        }
    }
    /// The parameter as a number. Two crossings that mirror one another have one
    /// number between them, which keeps every exact proof about both cheap.
    fn value(&self, families: &mut Families, dec: &mut Decider) -> Result<Real, Refusal> {
        match self {
            Self::At(value) => Ok(Real::from_rational(value.clone())),
            Self::Root(_, family, index) => families[*family].value(*index, dec),
        }
    }
    /// Halves a root's bracket to `2^-bits`.
    fn narrow(&mut self, bits: i64, dec: &mut Decider) -> Result<(), Refusal> {
        if let Self::Root(root, ..) = self {
            root.value(bits, dec)?;
        }
        Ok(())
    }
}

/// The roots of a nonzero polynomial in the closed unit interval, each with its
/// multiplicity.
fn places(p: &UPoly, families: &mut Families, dec: &Decider) -> Result<Vec<(Place, u32)>, Refusal> {
    let mut found = Vec::new();
    let mut rest = p.clone();
    for last in [false, true] {
        let at = Rational::from_i64(i64::from(last));
        let factor = UPoly::new(vec![-&at, Rational::one()]);
        let mut count = 0;
        while !rest.is_zero() && rest.eval(&at).is_zero() {
            rest = rest.div_rem(&factor).expect("a linear divisor").0;
            count += 1;
        }
        if count > 0 {
            found.push((Place::At(at), count));
        }
    }
    if UnitRoot::none_of(&rest, &[Rational::zero(), Rational::one()]) {
        return Ok(found);
    }
    for (factor, multiplicity) in rest.square_free_factors() {
        let all = UnitRoots::new(&factor, dec)?;
        for index in 0..all.count() {
            let place = Place::Root(all.root(index), families.len(), index);
            found.push((place, multiplicity));
        }
        families.push(all);
    }
    Ok(found)
}

/// How the curves pass at one meeting: the sign of the first tangent crossed
/// with the second at `over / under`, written as a polynomial of the first
/// parameter.
fn turning(a: &Powers, b: &Powers, [over, under]: &[UPoly; 2]) -> UPoly {
    let n = b.degree();
    let slope: [UPoly; 2] = std::array::from_fn(|axis| {
        (1..=n).fold(UPoly::zero(), |sum, i| {
            let rate = &Rational::from_i64(i as i64) * &b.terms[i][axis];
            let mut term = UPoly::constant(rate);
            for _ in 1..i {
                term = &term * over;
            }
            for _ in i..n {
                term = &term * under;
            }
            &sum + &term
        })
    });
    let along = a.slope();
    &(&along[0] * &slope[1]) - &(&along[1] * &slope[0])
}

fn unproved(detail: &'static str) -> Refusal {
    Refusal::new("intersect.plane-spans", detail)
}

/// Bits of a parameter's bracket: a double's own precision and to spare.
const BITS: i64 = 60;

/// A square-free factor, and its roots once one is asked for.
type Factor = (UPoly, Option<usize>);

/// A proved quotient of two polynomials at a place, strictly between zero and
/// one, as a root of the one of `factors` that holds it.
fn matched(
    place: &mut Place,
    [over, under]: &[UPoly; 2],
    factors: &mut [Factor],
    families: &mut Families,
    dec: &mut Decider,
) -> Result<Place, Refusal> {
    // Distinct roots of the factors are apart, so a bracket that is narrow
    // enough holds one.
    for bits in [BITS, 2 * BITS, 4 * BITS, 8 * BITS] {
        place.narrow(bits, dec)?;
        let ([o_lo, o_hi], [u_lo, u_hi]) = (place.bounds_of(over), place.bounds_of(under));
        if u_lo.sign() != Sign::Positive {
            continue;
        }
        let quotients = [&o_lo / &u_lo, &o_lo / &u_hi, &o_hi / &u_lo, &o_hi / &u_hi];
        let [lo, hi] = [Rational::min, Rational::max].map(|pick: fn(Rational, Rational) -> _| {
            quotients
                .iter()
                .cloned()
                .reduce(pick)
                .expect("four quotients")
        });
        if lo == hi {
            return Ok(Place::At(lo));
        }
        // Short dyadic ends just outside.
        let grid = |value: Rational| value.mul_pow2(bits);
        let interval = [
            Rational::from_integer(grid(lo).floor()) - Rational::one(),
            Rational::from_integer(grid(hi).ceil()) + Rational::one(),
        ]
        .map(|value| value.mul_pow2(-bits));
        let mut found = Vec::new();
        for (index, (factor, _)) in factors.iter().enumerate() {
            if !UnitRoot::none_of(factor, &interval) {
                found.push((index, UnitRoot::only_in(factor, interval.clone())));
            }
        }
        if let [(factor, Some(root))] = found.as_slice() {
            let (factor, family) = &mut factors[*factor];
            let family = match family {
                Some(family) => *family,
                None => {
                    families.push(UnitRoots::new(factor, dec)?);
                    *family.insert(families.len() - 1)
                }
            };
            let index = families[family].find(root, dec)?;
            let index = index.ok_or_else(|| unproved("a parameter is no root of its equation"))?;
            return Ok(Place::Root(root.clone(), family, index));
        }
    }
    Err(unproved(
        "two meetings of two spans are too close to tell apart",
    ))
}

/// Both spans with whole-number controls, by one common scale. The scale moves
/// no parameter.
fn whole(spans: [&[PlanePoint]; 2]) -> [Vec<PlanePoint>; 2] {
    let mut scale = Rational::one();
    for value in spans.iter().copied().flatten().flatten() {
        let scaled = value * &scale;
        if !scaled.is_integer() {
            scale = scale * Rational::from_integer(scaled.denominator().clone());
        }
    }
    spans.map(|span| {
        span.iter()
            .map(|p| p.each_ref().map(|x| x * &scale))
            .collect()
    })
}

/// The rates `t = rate s + start` that turn the first span's parameter into the
/// second's, where the two are pieces of one curve that is not straight.
pub fn change_of_parameter(first: &[PlanePoint], second: &[PlanePoint]) -> Option<[Rational; 2]> {
    Powers::new(first).change_to(&Powers::new(second))
}

/// The controls of the same curve between two of its parameters, inside the
/// unit interval or beyond it: its blossom at each mix of the two (Piegl and
/// Tiller, "The NURBS Book", section 5.3).
pub fn between<const N: usize>(
    controls: &[[Rational; N]],
    [from, to]: [&Rational; 2],
) -> Vec<[Rational; N]> {
    let degree = controls.len() - 1;
    (0..=degree)
        .map(|high| {
            let mut row = controls.to_vec();
            for step in 0..degree {
                let t = if step < high { to } else { from };
                row = row
                    .windows(2)
                    .map(|p| std::array::from_fn(|i| &p[0][i] + &(&(&p[1][i] - &p[0][i]) * t)))
                    .collect();
            }
            row.remove(0)
        })
        .collect()
}

/// Whether two spans have a point in common other than the points `known`,
/// which are ends of both.
pub fn spans_meet(
    first: &[PlanePoint],
    second: &[PlanePoint],
    known: &[PlanePoint],
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    if separated(first, second, known, dec)? {
        return Ok(false);
    }
    let meetings = span_meetings(first, second, dec)?;
    let end = |at: &Real| {
        let at = at.rational_ref()?;
        (at.is_zero() || *at == Rational::one()).then(|| ends(first)[usize::from(!at.is_zero())])
    };
    Ok(meetings.stretch.is_some()
        || meetings
            .points
            .iter()
            .any(|point| end(&point.at[0]).is_none_or(|p| !known.contains(p))))
}

/// Everything two spans have in common, proved complete. Neither span may be
/// straight, stand still or pass one point twice.
pub fn span_meetings(
    first: &[PlanePoint],
    second: &[PlanePoint],
    dec: &mut Decider,
) -> Result<SpanMeetings, Refusal> {
    let [first, second] = whole([first, second]);
    let joined = ends(&first).iter().any(|p| ends(&second).contains(p));
    if !joined && separated(&first, &second, &[], dec)? {
        return Ok(SpanMeetings {
            stretch: None,
            points: Vec::new(),
        });
    }
    let (a, b) = (Powers::new(&first), Powers::new(&second));
    for curve in [&a, &b] {
        let straight = curve.degree() < 2
            || (1..curve.degree())
                .all(|i| cross(&curve.terms[i], &curve.terms[curve.degree()]).is_zero());
        if straight {
            return Err(unproved("a straight span has no curve equation"));
        }
    }
    let mut meetings = match a.change_to(&b) {
        Some(change) => shared(&a, change, dec)?,
        None => crossings(&a, &b, dec)?,
    };
    // In the order of the first span.
    let mut order = Vec::with_capacity(meetings.points.len());
    for point in meetings.points {
        let at = dec.enclose_budgeted_at(&point.at[0], 64)?.lo();
        order.push((at, point));
    }
    order.sort_by(|x, y| x.0.cmp(&y.0));
    meetings.points = order.into_iter().map(|(_, point)| point).collect();
    Ok(meetings)
}

/// Two pieces of one curve: `t = rate s + start` takes the first parameter to
/// the second. They share a stretch, a common end, or the curve's double point.
fn shared(
    a: &Powers,
    [rate, start]: [Rational; 2],
    dec: &mut Decider,
) -> Result<SpanMeetings, Refusal> {
    let (zero, one) = (Rational::zero(), Rational::one());
    let to = |s: &Rational| &(&rate * s) + &start;
    let from = |t: &Rational| &(t - &start) / &rate;
    let (p, q) = (from(&zero), from(&one));
    let lo = p.clone().min(q.clone()).max(zero.clone());
    let hi = p.max(q).min(one.clone());
    let mut meetings = SpanMeetings {
        stretch: None,
        points: Vec::new(),
    };
    if lo < hi {
        let second = [to(&lo), to(&hi)];
        meetings.stretch = Some([[lo, hi], second]);
    } else if lo == hi {
        meetings.points.push(SpanMeeting {
            at: [
                Real::from_rational(lo.clone()),
                Real::from_rational(to(&lo)),
            ],
            contact: Contact::Tangent,
            turn: Sign::Zero,
        });
    }
    // At a double point each piece may pass on its own branch.
    if let Some((_, parameters)) = double_point(a) {
        let [c, b, lead] = parameters.coefficients() else {
            return Ok(meetings);
        };
        // The other root of the quadratic is the sum of both less this one.
        let sum = &-b.clone() / lead;
        let gap = &(b * b) - &(&Rational::from_i64(4) * &(c * lead));
        if gap.sign() != Sign::Positive {
            return Ok(meetings);
        }
        let other = UPoly::new(vec![&(&rate * &sum) + &start, -rate.clone()]);
        let rest = &constant(&one) - &other;
        let slope = a.slope();
        let mut families = Families::new();
        for (mut place, _) in places(&parameters, &mut families, dec)? {
            if place.sign_of(&other, dec)? == Sign::Negative
                || place.sign_of(&rest, dec)? == Sign::Negative
            {
                continue;
            }
            // Both tangents, with the other parameter in terms of this one.
            let mirror = UPoly::new(vec![sum.clone(), -one.clone()]);
            let there = slope.each_ref().map(|p| p.compose(&mirror));
            let turn = &(&slope[0] * &there[1]) - &(&slope[1] * &there[0]);
            let turn = match (place.sign_of(&turn, dec)?, rate.sign()) {
                (Sign::Positive, Sign::Negative) => Sign::Negative,
                (Sign::Negative, Sign::Negative) => Sign::Positive,
                (sign, _) => sign,
            };
            let s = place.value(&mut families, dec)?;
            let t = &(&Real::from_rational(rate.clone())
                * &(&Real::from_rational(sum.clone()) - &s))
                + &Real::from_rational(start.clone());
            meetings.points.push(SpanMeeting {
                at: [s, t],
                contact: Contact::Crossing,
                turn,
            });
        }
    }
    Ok(meetings)
}

/// The meetings of two spans of different curves.
fn crossings(a: &Powers, b: &Powers, dec: &mut Decider) -> Result<SpanMeetings, Refusal> {
    let (along, share) = eliminated(&b.bezout(&a.axes));
    if along.is_zero() {
        return Err(unproved(
            "one curve holds the other but no change of parameter does",
        ));
    }
    let node = double_point(b);
    let mut families = Families::new();
    let mut points = Vec::new();
    let mut factors = None;
    let mut turned = None;
    for (mut place, multiplicity) in places(&along, &mut families, dec)? {
        dec.check_deadline()?;
        let under = place.sign_of(&share[1], dec)?;
        if under == Sign::Zero {
            // The first curve passes the second's double point.
            let Some((point, parameters)) = &node else {
                return Err(unproved("a curve point has no parameter"));
            };
            points.extend(at_double_point(
                a,
                b,
                (point, parameters),
                (place, multiplicity),
                &mut families,
                dec,
            )?);
            continue;
        }
        let turned = turned.get_or_insert_with(|| turning(a, b, &share));
        let share = if under == Sign::Negative {
            share.each_ref().map(|p| &UPoly::zero() - p)
        } else {
            share.clone()
        };
        let low = place.sign_of(&share[0], dec)?;
        let high = place.sign_of(&(&share[1] - &share[0]), dec)?;
        if low == Sign::Negative || high == Sign::Negative {
            continue;
        }
        // The tangents' cross product times a power of the denominator.
        let flip = under == Sign::Negative && b.degree().is_multiple_of(2);
        let turn = match (place.sign_of(turned, dec)?, flip) {
            (Sign::Positive, true) => Sign::Negative,
            (Sign::Negative, true) => Sign::Positive,
            (sign, _) => sign,
        };
        let other = match (low, high) {
            (Sign::Zero, _) => Place::At(Rational::zero()),
            (_, Sign::Zero) => Place::At(Rational::one()),
            _ => {
                let factors = factors.get_or_insert_with(|| {
                    let factors = eliminated(&a.bezout(&b.axes)).0.square_free_factors();
                    factors
                        .into_iter()
                        .map(|(p, _)| (p, None))
                        .collect::<Vec<Factor>>()
                });
                matched(&mut place, &share, factors, &mut families, dec)?
            }
        };
        points.push(SpanMeeting {
            at: [
                place.value(&mut families, dec)?,
                other.value(&mut families, dec)?,
            ],
            contact: if multiplicity % 2 == 0 {
                Contact::Tangent
            } else {
                Contact::Crossing
            },
            turn,
        });
    }
    Ok(SpanMeetings {
        stretch: None,
        points,
    })
}

/// The meetings where the first curve passes the second's double point: with
/// each branch whose parameter is on the second span.
fn at_double_point(
    a: &Powers,
    b: &Powers,
    (point, parameters): (&PlanePoint, &UPoly),
    (mut place, multiplicity): (Place, u32),
    families: &mut Families,
    dec: &mut Decider,
) -> Result<Vec<SpanMeeting>, Refusal> {
    // The first curve's parameter there is one of a few rational or square
    // roots, shared by both coordinates.
    let common = (&a.axes[0] - &constant(&point[0])).gcd(&(&a.axes[1] - &constant(&point[1])));
    if place.sign_of(&common, dec)? != Sign::Zero {
        return Err(unproved("a double point has no parameter"));
    }
    let mut found = Vec::new();
    let slope = b.slope();
    for (other, _) in places(parameters, families, dec)? {
        let s = place.value(families, dec)?;
        let t = other.value(families, dec)?;
        let along = a.slope().each_ref().map(|p| p.eval_real(&s));
        let across = slope.each_ref().map(|p| p.eval_real(&t));
        let turn = &(&along[0] * &across[1]) - &(&along[1] * &across[0]);
        let turn = crate::math::sign(&turn, dec)?;
        // The two branches have different tangents, so a curve that runs along
        // one crosses the other once.
        let own = if turn == Sign::Zero {
            multiplicity - 1
        } else {
            1
        };
        found.push(SpanMeeting {
            at: [s, t],
            contact: if own % 2 == 0 {
                Contact::Tangent
            } else {
                Contact::Crossing
            },
            turn,
        });
    }
    Ok(found)
}
