//! Volume and moments of a trimmed patch face whose weight separates.
//!
//! Where the patch's weight is a product `a(u) b(v)`, as a sweep's is, each
//! form is a sum of products `c(u) h(v)`: `c = N / a^k` from the
//! numerator's coefficient of one power `v^e`, and `h = v^e / b^k`. The
//! integral of the form from the first row is then the same sum with `c`
//! replaced by its integral `C`, so each boundary piece is one integral over
//! its own parameter, with no reach to integrate across.
//!
//! `C` comes from Taylor expansions of `c` about the middles of equal parts
//! of the span's first parameter. Each is certified on a disk round its
//! middle by Cauchy's bound on the coefficients past its order, with `|c|`
//! bounded on that disk by `|N|` over the least `|a|^k`, and the values at
//! the middles are chained from the first row, where `C` is zero.
//!
//! An area's form has a root, and is a sum of such products only to within a
//! bound: see [`area`].

use super::{Face, Source, Term};
use crate::integrate::section::{self, Along, Settled};
use crate::integrate::{Builder, Checked, Coefficients, Expr, GaussRule, Program, Stop, Work};
use crate::surface::Property;
use catallax_numbers::{Ball, Rational, Real, RealPoly};
use catallax_topology::Sense;
use std::collections::BTreeMap;

mod area;

/// Equal parts of a span's first parameter, each with its own expansion.
const PARTS: i64 = 8;
/// How many times a panel may halve along its piece.
const SPLITS: u32 = 40;

/// The radius of the disk round each part's middle on which the inner
/// forms are bounded: half the span, four parts.
fn radius() -> Rational {
    Rational::one().mul_pow2(-1)
}

/// One inner form about one part's middle: its integral there, the
/// coefficients of `x^1` up of the integral's polynomial, and the bound of
/// the form on the disk.
type Entry = (Ball, Vec<Ball>, Rational);

/// One factor of the weight, by power.
type Factor = Vec<(u32, Rational)>;

/// One inner form `N(u) / a(u)^k` and its outer form `s v^e / b(v)^k`.
struct Pair {
    output: usize,
    power: u32,
    numerator: Vec<(u32, Real)>,
    exponent: u32,
    constant: Rational,
}

/// The expansions of every inner form's integral, at one precision.
struct Expansions {
    precision: u32,
    order: usize,
    /// The radius of every part's disk.
    radius: Rational,
    /// Per part, per product.
    parts: Vec<Vec<Entry>>,
}

/// What [`SpanForms::settle`] did to an area's products.
#[derive(PartialEq, Eq)]
pub(super) enum Products {
    Kept,
    Changed,
    /// The form is not a sum of few enough products.
    Missing,
}

/// The separated forms of one span.
pub(super) struct SpanForms {
    a: Factor,
    b: Factor,
    pairs: Vec<Pair>,
    outputs: usize,
    /// The squared normal's numerator, for an area.
    square: Option<RealPoly>,
    /// Its products, for the tolerance they were last asked for.
    split: Option<area::Split>,
    expansions: Option<Expansions>,
}

fn univariate<'a>(k: &'a Builder, terms: &[(u32, Real)], x: Expr<'a>) -> Expr<'a> {
    let degree = terms.iter().map(|(power, _)| *power).max().unwrap_or(0);
    let mut by_power = vec![None; degree as usize + 1];
    for (power, value) in terms {
        by_power[*power as usize] = Some(value);
    }
    let mut sum = k.k(0);
    for value in by_power.iter().rev() {
        sum = sum * x;
        if let Some(value) = value {
            sum = sum + k.exact(value);
        }
    }
    sum
}

fn factor<'a>(k: &'a Builder, factor: &Factor, x: Expr<'a>) -> Expr<'a> {
    let terms: Vec<(u32, Real)> = factor
        .iter()
        .map(|(power, value)| (*power, Real::from_rational(value.clone())))
        .collect();
    univariate(k, &terms, x)
}

fn power<'a>(k: &'a Builder, x: Expr<'a>, exponent: u32) -> Expr<'a> {
    (0..exponent).fold(k.k(1), |product, _| product * x)
}

/// The coefficients of `p(middle + x)` from those of `p`, by power.
fn shifted(coefficients: &[Ball], middle: &Ball, work: &mut Work) -> Checked<Vec<Ball>> {
    // Horner's scheme on polynomials in x: p = (..(c_n (m + x) + c_{n-1}) ..).
    let zero = work.rational(&Rational::zero())?;
    let mut out = vec![zero.clone(); coefficients.len()];
    for coefficient in coefficients.iter().rev() {
        // out = out * (m + x) + coefficient
        let mut next = vec![zero.clone(); coefficients.len()];
        for (index, value) in out.iter().enumerate() {
            if value.is_exact_zero() {
                continue;
            }
            let scaled = work.mul(value, middle)?;
            next[index] = work.add(&next[index], &scaled)?;
            if index + 1 < next.len() {
                next[index + 1] = work.add(&next[index + 1], value)?;
            }
        }
        next[0] = work.add(&next[0], coefficient)?;
        out = next;
    }
    Ok(out)
}

/// A Cauchy bound on the terms past `order` of an integral's expansion, at
/// distance `r` from the middle, for an inner form bounded by `bound` on
/// the disk of radius `radius`.
fn tail(bound: &Rational, r: &Rational, radius: &Rational, order: usize) -> Option<Rational> {
    if r >= radius {
        return None;
    }
    let ratio = r / radius;
    let power = ratio.pow(i32::try_from(order + 1).ok()?)?;
    let denominator = &Rational::from_i64(order as i64 + 2) * &(&Rational::one() - &ratio);
    Some(&(&(bound * r) * &power) / &denominator)
}

impl SpanForms {
    /// The separated forms of a span whose weight is `a(u) b(v)`: every
    /// property whose form is a polynomial over a power of the weight, and
    /// an area, whose products [`Self::settle`] finds. `None` for the first
    /// moments of an area.
    pub(super) fn new(
        coordinates: &[RealPoly; 4],
        [a, b]: [Factor; 2],
        property: Property,
        sense: Sense,
    ) -> Option<Self> {
        let normal = crate::rational_patch::normal_numerator(coordinates);
        if property == Property::Area {
            let square = normal
                .iter()
                .fold(RealPoly::constant(2, Real::zero()), |sum, n| sum + n * n);
            return Some(Self {
                a,
                b,
                pairs: Vec::new(),
                outputs: 1,
                square: Some(square),
                split: None,
                expansions: None,
            });
        }
        let flux = (0..3).fold(RealPoly::constant(2, Real::zero()), |sum, i| {
            sum + &coordinates[i] * &normal[i]
        });
        // Each form's numerator, the power of the weight under it, and the
        // divisor of its field's divergence. A point has one weight under it
        // and the normal three.
        let volume = || (flux.clone(), 4, crate::rational_patch::moment_divisor(0));
        let forms = match property {
            Property::Volume => vec![volume()],
            Property::Centroid => std::iter::once(volume())
                .chain((0..3).map(|i| {
                    let square = &coordinates[i] * &coordinates[i];
                    let divisor = crate::rational_patch::moment_divisor(i + 1);
                    (&square * &normal[i], 5, divisor)
                }))
                .collect(),
            Property::SecondMoment(i, j) => {
                vec![(&(&coordinates[i] * &coordinates[j]) * &flux, 6, 5)]
            }
            Property::Area => unreachable!("an area has its own products"),
            Property::FaceCentroid => return None,
        };
        let outputs = forms.len();
        let sign = if sense == Sense::Same { 1 } else { -1 };
        let mut pairs = Vec::new();
        for (output, (numerator, exponent, divisor)) in forms.into_iter().enumerate() {
            let constant = Rational::from_ratio(sign, divisor)?;
            let mut by_power: BTreeMap<u32, Vec<(u32, Real)>> = BTreeMap::new();
            for (power, coefficient) in numerator.terms() {
                let exponents = power.exponents();
                by_power
                    .entry(exponents[1])
                    .or_default()
                    .push((exponents[0], coefficient));
            }
            for (power, numerator) in by_power {
                pairs.push(Pair {
                    output,
                    power,
                    numerator,
                    exponent,
                    constant: constant.clone(),
                });
            }
        }
        Some(Self {
            a,
            b,
            pairs,
            outputs,
            square: None,
            split: None,
            expansions: None,
        })
    }

    /// How many products the forms are.
    fn products(&self) -> usize {
        self.split
            .as_ref()
            .map_or(self.pairs.len(), area::Split::len)
    }

    /// The output a product belongs to.
    fn output(&self, index: usize) -> usize {
        self.pairs.get(index).map_or(0, |pair| pair.output)
    }

    /// Finds an area's products and their expansions where the ones at hand
    /// do not serve panels at `level`. Any other form's are exact.
    pub(super) fn settle(
        &mut self,
        base: &Rational,
        level: u32,
        work: &mut Work,
    ) -> Checked<Products> {
        let Some(square) = &self.square else {
            return Ok(Products::Kept);
        };
        let bits = area::bits(level, work);
        if self
            .split
            .as_ref()
            .is_some_and(|split| split.serves(bits, work))
        {
            return Ok(Products::Kept);
        }
        let found = area::Split::new(square, [&self.a, &self.b], base, bits, work)?;
        self.split = found;
        self.expansions = None;
        if self.split.is_none() || self.expansions(base, work)?.is_none() {
            return Ok(Products::Missing);
        }
        Ok(Products::Changed)
    }

    /// The program of one term over `(a0, a1, a2, middle)`: each pair's outer
    /// form times the rate of `v`, then `u - middle`, then the reach times
    /// the rate, whose integral is the loop's signed parameter area.
    pub(super) fn term_program(&self, face: &Face, term: &Term) -> Program {
        let k = Builder::default();
        let base = k.r(face.base.clone());
        let (u, v, rate) = face.chart(&k, &face.sources[term.source]);
        let u = match &term.u {
            Some(far) => k.exact(far),
            None => u,
        };
        let weight = factor(&k, &self.b, v);
        let mut outputs: Vec<_> = match &self.split {
            Some(split) => split.outer(&k, v, weight, rate),
            None => self
                .pairs
                .iter()
                .map(|pair| {
                    k.r(pair.constant.clone()) * power(&k, v, pair.power)
                        / power(&k, weight, pair.exponent)
                        * rate
                })
                .collect(),
        };
        outputs.push(u - k.input(3));
        outputs.push((u - base) * rate);
        k.finish(&outputs)
    }

    /// The expansions at this precision, computed on first use. `None` where
    /// an inner form is not bounded on a part's disk.
    fn expansions(&mut self, base: &Rational, work: &mut Work) -> Checked<Option<&Expansions>> {
        if self
            .expansions
            .as_ref()
            .is_none_or(|expansions| expansions.precision != work.precision)
        {
            let mut found = self.expand(base, radius(), work)?;
            // The first factor of an area can vanish nearer than a weight.
            if found.is_none() && self.split.is_some() {
                found = self.expand(base, radius().mul_pow2(-1), work)?;
            }
            self.expansions = found;
        }
        Ok(self.expansions.as_ref())
    }

    /// Every pair's inner form about one middle, with its integral there
    /// left zero. `numerators` and `weight` are the coefficients about zero.
    fn entries(
        &self,
        numerators: &[Vec<Ball>],
        weight: &[Ball],
        middle: &Rational,
        radius: &Rational,
        order: usize,
        work: &mut Work,
    ) -> Checked<Option<Vec<Entry>>> {
        let zero = work.rational(&Rational::zero())?;
        let middle = work.rational(middle)?;
        // The series of 1 / a(middle + x)^k for each power k in use, and
        // the least |a| on the disk: |a(middle)| less the other terms.
        let weight = shifted(weight, &middle, work)?;
        let Some(least) = least_on_disk(&weight, radius) else {
            return Ok(None);
        };
        let mut inverses: BTreeMap<u32, Vec<Ball>> = BTreeMap::new();
        for pair in &self.pairs {
            if inverses.contains_key(&pair.exponent) {
                continue;
            }
            let Some(series) = inverse_power(&weight, pair.exponent, order, work)? else {
                return Ok(None);
            };
            inverses.insert(pair.exponent, series);
        }
        let mut found = Vec::with_capacity(self.pairs.len());
        for (pair, numerator) in self.pairs.iter().zip(numerators) {
            let numerator = shifted(numerator, &middle, work)?;
            let bound =
                bound_on_disk(&numerator, &least, pair.exponent, radius).ok_or(Stop::Split)?;
            let series = &inverses[&pair.exponent];
            let integral = integral_coefficients(&numerator, series, order, work)?;
            found.push((zero.clone(), integral, bound));
        }
        Ok(Some(found))
    }

    /// The expansions on disks of one radius.
    fn expand(
        &self,
        base: &Rational,
        radius: Rational,
        work: &mut Work,
    ) -> Checked<Option<Expansions>> {
        let order = (work.precision / 2 + 8) as usize;
        let width = Rational::from_ratio(1, PARTS).expect("parts");
        let zero = work.rational(&Rational::zero())?;
        let mut numerators = Vec::with_capacity(self.pairs.len());
        for pair in &self.pairs {
            let degree = pair.numerator.iter().map(|(p, _)| *p).max().unwrap_or(0) as usize;
            let mut coefficients = vec![zero.clone(); degree + 1];
            for (p, value) in &pair.numerator {
                coefficients[*p as usize] = work.real(value)?;
            }
            numerators.push(coefficients);
        }
        let weight: Vec<Ball> = {
            let degree = self.a.iter().map(|(p, _)| *p).max().unwrap_or(0) as usize;
            let mut coefficients = vec![zero.clone(); degree + 1];
            for (p, value) in &self.a {
                coefficients[*p as usize] = work.rational(value)?;
            }
            coefficients
        };
        let mut parts = Vec::with_capacity(PARTS as usize);
        let mut previous: Option<Vec<Ball>> = None;
        for part in 0..PARTS {
            work.dec.check_deadline()?;
            let middle = base + &(&width * &Rational::from_ratio(2 * part + 1, 2).expect("half"));
            let found = match &self.split {
                Some(split) => split.entries(&self.a, &middle, &radius, order, work)?,
                None => self.entries(&numerators, &weight, &middle, &radius, order, work)?,
            };
            let Some(mut found) = found else {
                return Ok(None);
            };
            // The integral at this middle, from the first row or the last
            // middle.
            let step = if part == 0 {
                -(&width.mul_pow2(-1))
            } else {
                width.clone()
            };
            let reference = if part == 0 { None } else { previous.clone() };
            for (index, entry) in found.iter_mut().enumerate() {
                let value = match &reference {
                    None => {
                        // C(base) = 0 = C(middle) + T(base - middle).
                        let at = work.rational(&step)?;
                        let polynomial = evaluate(&entry.1, &at, work)?;
                        let rest =
                            tail(&entry.2, &step.abs(), &radius, order).ok_or(Stop::Split)?;
                        let rest = work.interval(&-rest.clone(), &rest)?;
                        let value = work.sub(&zero, &polynomial)?;
                        work.add(&value, &rest)?
                    }
                    Some(previous) => previous[index].clone(),
                };
                entry.0 = value;
            }
            // The integral at the next middle, from this part's expansion.
            let at = work.rational(&width)?;
            let mut next = Vec::with_capacity(found.len());
            for entry in &found {
                let polynomial = evaluate(&entry.1, &at, work)?;
                let rest = tail(&entry.2, &width, &radius, order).ok_or(Stop::Split)?;
                let rest = work.interval(&-rest.clone(), &rest)?;
                let value = work.add(&entry.0, &polynomial)?;
                next.push(work.add(&value, &rest)?);
            }
            previous = Some(next);
            parts.push(found);
        }
        Ok(Some(Expansions {
            precision: work.precision,
            order,
            radius,
            parts,
        }))
    }
}

/// The least `|a|` on the disk of radius `radius` round the middle, from
/// `a`'s coefficients there: `|a(middle)|` less the other terms' bounds.
fn least_on_disk(weight: &[Ball], radius: &Rational) -> Option<Rational> {
    let lead = weight.first()?;
    if lead.contains_zero() {
        return None;
    }
    let mut least = lead.lo().abs().min(lead.hi().abs());
    let mut scale = Rational::one();
    for coefficient in &weight[1..] {
        scale = &scale * radius;
        least = &least - &(&section::size(coefficient) * &scale);
    }
    (least.sign() == catallax_numbers::Sign::Positive).then_some(least)
}

/// A bound of `|N / a^k|` on that disk, from `N`'s coefficients there.
fn bound_on_disk(
    numerator: &[Ball],
    least: &Rational,
    exponent: u32,
    radius: &Rational,
) -> Option<Rational> {
    let mut top = Rational::zero();
    let mut scale = Rational::one();
    for coefficient in numerator {
        top = &top + &(&section::size(coefficient) * &scale);
        scale = &scale * radius;
    }
    Some(&top / &least.pow(i32::try_from(exponent).ok()?)?)
}

/// The series of `1 / a^k` through `order`, from `a`'s coefficients.
/// `None` where `a`'s constant term may be zero.
fn inverse_power(
    weight: &[Ball],
    exponent: u32,
    order: usize,
    work: &mut Work,
) -> Checked<Option<Vec<Ball>>> {
    let one = work.rational(&Rational::one())?;
    let zero = work.rational(&Rational::zero())?;
    let mut denominator = vec![one.clone()];
    for _ in 0..exponent {
        let mut product = vec![zero.clone(); denominator.len() + weight.len() - 1];
        for (i, x) in denominator.iter().enumerate() {
            for (j, y) in weight.iter().enumerate() {
                let term = work.mul(x, y)?;
                product[i + j] = work.add(&product[i + j], &term)?;
            }
        }
        denominator = product;
    }
    let lead = denominator[0].clone();
    if lead.contains_zero() {
        return Ok(None);
    }
    let mut series: Vec<Ball> = Vec::with_capacity(order + 1);
    series.push(work.div(&one, &lead)?);
    for n in 1..=order {
        let mut sum = zero.clone();
        for m in 1..denominator.len().min(n + 1) {
            let term = work.mul(&denominator[m], &series[n - m])?;
            sum = work.add(&sum, &term)?;
        }
        let quotient = work.div(&sum, &lead)?;
        series.push(work.sub(&zero, &quotient)?);
    }
    Ok(Some(series))
}

/// The coefficients of `x^1` up of the integral of `N S` from 0, through
/// `x^(order + 1)`: `(N S)_n / (n + 1)`.
fn integral_coefficients(
    numerator: &[Ball],
    series: &[Ball],
    order: usize,
    work: &mut Work,
) -> Checked<Vec<Ball>> {
    let zero = work.rational(&Rational::zero())?;
    let mut integral = Vec::with_capacity(order + 1);
    for n in 0..=order {
        let mut sum = zero.clone();
        for (i, value) in numerator.iter().enumerate().take(n + 1) {
            if value.is_exact_zero() {
                continue;
            }
            let term = work.mul(value, &series[n - i])?;
            sum = work.add(&sum, &term)?;
        }
        let index = work.rational(&Rational::from_i64(n as i64 + 1))?;
        integral.push(work.div(&sum, &index)?);
    }
    Ok(integral)
}

/// `sum_m c_m x^(m + 1)` for coefficients `c` of `x^1` up.
fn evaluate(coefficients: &[Ball], x: &Ball, work: &mut Work) -> Checked<Ball> {
    let mut sum = work.rational(&Rational::zero())?;
    for coefficient in coefficients.iter().rev() {
        sum = work.add(&sum, coefficient)?;
        sum = work.mul(&sum, x)?;
    }
    Ok(sum)
}

/// An upper bound of `sum_m |c_m| r^(m + 1)`.
fn magnitude(coefficients: &[Ball], r: &Rational) -> Rational {
    let mut sum = Rational::zero();
    for coefficient in coefficients.iter().rev() {
        sum = &(&sum + &section::size(coefficient)) * r;
    }
    sum
}

/// How many terms past the first an expansion needs at distance `r` from
/// its middle for a rest near `2^-bits` of its form's bound on the disk. The
/// rest itself is bounded at the order this gives, whatever that is.
fn order_at(r: &Rational, radius: &Rational, bits: u32) -> usize {
    let ratio = (r / radius).to_f64_nearest();
    if ratio <= 0. {
        return 0;
    }
    (f64::from(bits) / -ratio.min(0.99).log2()).ceil() as usize
}

/// The part whose middle is nearest `u`.
fn part_of(u: &Ball, base: &Rational) -> usize {
    let offset = (&u.mid() - base).to_f64_nearest() * PARTS as f64;
    offset.floor().clamp(0., (PARTS - 1) as f64) as usize
}

impl Face {
    /// One term of a separable span over its whole piece, at `level`.
    pub(super) fn separable_term(
        &self,
        forms: &mut SpanForms,
        term: &Term,
        program: &Program,
        level: u32,
        work: &mut Work,
    ) -> Checked<Vec<Ball>> {
        if forms.expansions(&self.base, work)?.is_none() {
            return Err(Stop::Split);
        }
        let rule = work.wide_gauss_rule()?;
        let section = match &self.sources[term.source] {
            Source::Section(section) => {
                Some(section.piece.section_piece().expect("a section source"))
            }
            Source::Line { .. } => None,
        };
        let zero = work.rational(&Rational::zero())?;
        let mut sums = vec![zero; forms.outputs + 1];
        let mut pending = vec![([Rational::zero(), Rational::one()], 0u32)];
        while let Some((t, split)) = pending.pop() {
            work.dec.check_deadline()?;
            let found = match Along::new(section, &t, &rule, work)? {
                Some(mut along) => {
                    panel(&self.base, forms, program, &mut along, level, &rule, work)?
                }
                None => None,
            };
            match found {
                Some(values) => {
                    for (sum, value) in sums.iter_mut().zip(values) {
                        *sum = work.add(sum, &value)?;
                    }
                }
                None if split < SPLITS => {
                    let middle = (&t[0] + &t[1]).mul_pow2(-1);
                    pending.push(([middle.clone(), t[1].clone()], split + 1));
                    pending.push(([t[0].clone(), middle], split + 1));
                }
                None => return Err(Stop::Split),
            }
        }
        Ok(sums)
    }
}

/// One panel of a separable term, or `None` where it must be shorter.
fn panel(
    base: &Rational,
    forms: &SpanForms,
    program: &Program,
    along: &mut Along,
    level: u32,
    rule: &GaussRule,
    work: &mut Work,
) -> Checked<Option<Vec<Ball>>> {
    let expansions = forms.expansions.as_ref().expect("expansions");
    let radius = &expansions.radius;
    let products = forms.products();
    let outputs = forms.outputs;
    let bits = section::tolerance_bits(level, work) + 24;
    // The part: from u at the middle node.
    let nodes = along.nodes().to_vec();
    let probe = &nodes[nodes.len() / 2];
    let zero = work.rational(&Rational::zero())?;
    let input = |node: &[Ball; 3], middle: &Ball| -> Vec<[Ball; 1]> {
        let mut input: Vec<[Ball; 1]> = node.iter().map(|value| [value.clone()]).collect();
        input.push([middle.clone()]);
        input
    };
    let Some(values) =
        section::shorter_on_split(program.evaluate(&input(probe, &zero), Coefficients::All, work))?
    else {
        return Ok(None);
    };
    let part = part_of(&values[products][0], base);
    let middle = base
        + &(&Rational::from_ratio(1, PARTS).expect("parts")
            * &Rational::from_ratio(2 * part as i64 + 1, 2).expect("half"));
    let middle_ball = work.rational(&middle)?;
    let entries = &expansions.parts[part];
    let mut sums = vec![zero.clone(); outputs + 1];
    let mut sizes = vec![Rational::zero(); outputs + 1];
    for (node, (_, weight)) in nodes.iter().zip(&rule.points) {
        let Some(values) = section::shorter_on_split(program.evaluate(
            &input(node, &middle_ball),
            Coefficients::All,
            work,
        ))?
        else {
            return Ok(None);
        };
        let x = values[products][0].clone();
        let reach = section::size(&x);
        let mut integrand = vec![zero.clone(); outputs + 1];
        if &reach >= radius {
            return Ok(None);
        }
        let order = order_at(&reach, radius, bits).min(expansions.order);
        for (index, (at_middle, coefficients, bound)) in entries.iter().enumerate() {
            let Some(rest) = tail(bound, &reach, radius, order) else {
                return Ok(None);
            };
            let rest = work.interval(&-rest.clone(), &rest)?;
            let polynomial = evaluate(&coefficients[..=order], &x, work)?;
            let inner = work.add(at_middle, &polynomial)?;
            let inner = work.add(&inner, &rest)?;
            let term = work.mul(&inner, &values[index][0])?;
            let output = forms.output(index);
            integrand[output] = work.add(&integrand[output], &term)?;
        }
        integrand[outputs] = values[products + 1][0].clone();
        for ((sum, largest), value) in sums.iter_mut().zip(&mut sizes).zip(integrand) {
            *largest = largest.clone().max(section::size(&value));
            let term = work.mul(&value, weight)?;
            *sum = work.add(sum, &term)?;
        }
    }
    let half = along.half().clone();
    let half_ball = work.rational(&half)?;
    let mut quadratures = Vec::with_capacity(sums.len());
    for sum in &sums {
        quadratures.push(work.mul(sum, &half_ball)?);
    }
    let allowed = section::allowed(&sizes, &half.mul_pow2(1), level, work);
    let points = rule.points.len();
    // Each output's bound on the ellipse rho round the panel.
    let mut bound = |rho: i64, work: &mut Work| -> Checked<Option<Vec<Rational>>> {
        let Some((disk, models)) = along.disk(rho, work)? else {
            return Ok(None);
        };
        let (disk, mut inputs) = (disk.clone(), models.to_vec());
        inputs.push(disk.constant(middle_ball.clone()));
        let Some(bounds) = section::shorter_on_split(program.disk_bounds(&inputs, &disk, work))?
        else {
            return Ok(None);
        };
        let reach = bounds[products].clone();
        let mut moduli = vec![Rational::zero(); outputs + 1];
        for (index, (at_middle, coefficients, bound)) in entries.iter().enumerate() {
            let Some(rest) = tail(bound, &reach, radius, expansions.order) else {
                return Ok(None);
            };
            let inner = &(&section::size(at_middle) + &magnitude(coefficients, &reach)) + &rest;
            let output = forms.output(index);
            moduli[output] = &moduli[output] + &(&inner * &bounds[index]);
        }
        moduli[outputs] = bounds[products + 1].clone();
        let rho = Rational::from_i64(rho);
        let mut errors: Vec<Rational> = moduli
            .iter()
            .map(|modulus| section::ellipse_error(&half, modulus, &rho, points))
            .collect();
        // An area's products miss it by a bounded amount at every point of
        // the reach, whose length times the rate is the last form.
        if let Some(split) = &forms.split {
            let swept = &half.mul_pow2(1) * &moduli[outputs];
            errors[0] = &errors[0] + &(&split.error * &swept);
        }
        Ok(Some(errors))
    };
    let within = |errors: &[Rational]| errors.iter().zip(&allowed).all(|(e, a)| e <= a);
    let settled = match bound(4, work)? {
        Some(mut errors) => {
            let mut rho = 4;
            while !within(&errors) && rho < section::LARGEST_ELLIPSE {
                rho *= 2;
                let Some(larger) = bound(rho, work)? else {
                    break;
                };
                if larger.iter().zip(&errors).all(|(new, old)| new >= old) {
                    break;
                }
                errors = larger
                    .into_iter()
                    .zip(errors)
                    .map(|(new, old)| new.min(old))
                    .collect();
            }
            if within(&errors) {
                Settled::Within(errors)
            } else {
                Settled::Over(errors)
            }
        }
        None => {
            let mut found = Settled::Open;
            for rho in [3, 2] {
                if let Some(errors) = bound(rho, work)? {
                    found = if within(&errors) {
                        Settled::Within(errors)
                    } else {
                        Settled::Over(errors)
                    };
                    break;
                }
            }
            found
        }
    };
    let Settled::Within(errors) = settled else {
        return Ok(None);
    };
    if !section::fits(&errors, &quadratures, &allowed) {
        return Ok(None);
    }
    let mut values = Vec::with_capacity(sums.len());
    for (quadrature, error) in quadratures.iter().zip(&errors) {
        values.push(section::with_error(quadrature, error, work)?);
    }
    Ok(Some(values))
}

#[cfg(test)]
mod tests;
