//! Definition-bound flux, area and moments of complete rational patch faces.

use crate::integrate::{Builder, Expr, NativeArea, Program, Stop, Work};
use crate::surface::Property;
use catallax_numbers::{Ball, Decider, Integer, Rational, Real, RealPoly, Refusal};
use catallax_shapes::{Curve, Point3, RPoint3, RationalAtlas, RationalPatch, Vector3};
use catallax_topology::{FaceId, Loop, Model, RationalPatchFace, Sense};
use std::cell::RefCell;
use std::collections::{BTreeMap, VecDeque};
use std::sync::Arc;

pub(crate) struct Band {
    spans: Vec<PatchProgram>,
    /// How many congruent faces each span's forms stand for, where that is
    /// not one each.
    copies: Option<Vec<u64>>,
    /// The grouped areas' last binary64 panels, with the panel depths they
    /// were read at and what they told the attempt: a later attempt at the
    /// same depths reads the same panels.
    kept: Option<Kept>,
    marginal: bool,
    fitted: bool,
    best: Option<Arc<[Ball]>>,
    cache: Option<FaceKey>,
}

struct Kept {
    depths: [u32; 2],
    precision: u32,
    values: Vec<Ball>,
    quadrature_dominates: bool,
    native_dominates: bool,
    tensor_error: [f64; 2],
}

#[derive(Clone)]
struct FaceKey {
    patch: RationalPatch,
    anchor: RPoint3,
    property: Property,
    sense: Sense,
}

struct Contribution {
    face: FaceKey,
    precision: u32,
    depth: u32,
    cost: u64,
    checkpoints: Option<u64>,
    values: Arc<[Ball]>,
}

const CACHE_CAPACITY: usize = 64;

thread_local! {
    static CONTRIBUTIONS: RefCell<VecDeque<Contribution>> = const { RefCell::new(VecDeque::new()) };
}

struct Panels {
    depths: [u32; 2],
    counts: [usize; 2],
    native: bool,
}

pub(crate) struct RecordedPanels {
    values: Vec<Ball>,
    cost: u64,
    quadrature_dominates: bool,
    charges: catallax_numbers::Charges,
}

impl FaceKey {
    fn matching<T>(
        &self,
        depth: u32,
        work: &Work,
        read: impl FnOnce(&Contribution) -> T,
    ) -> Option<T> {
        let budgeted = catallax_numbers::operation_budget_active();
        CONTRIBUTIONS.with_borrow(|cache| {
            cache
                .iter()
                .rev()
                .find(|entry| {
                    entry.precision == work.precision
                        && entry.depth == depth
                        && (!budgeted || entry.checkpoints.is_some())
                        && self.property == entry.face.property
                        && self.sense == entry.face.sense
                        && self.patch.shares_definition_nodes(&entry.face.patch)
                        && self.anchor == entry.face.anchor
                })
                .map(read)
        })
    }

    fn lookup(&self, depth: u32, work: &mut Work) -> Result<Option<Arc<[Ball]>>, Stop> {
        let found = self.matching(depth, work, |entry| {
            (entry.cost, entry.checkpoints, entry.values.clone())
        });
        if let Some((cost, checkpoints, values)) = found
            && work.reuse(cost, checkpoints)?
        {
            return Ok(Some(values));
        }
        Ok(None)
    }

    fn remember(
        &self,
        depth: u32,
        precision: u32,
        cost: u64,
        checkpoints: Option<u64>,
        values: Arc<[Ball]>,
    ) {
        CONTRIBUTIONS.with_borrow_mut(|cache| {
            if cache.len() == CACHE_CAPACITY {
                cache.pop_front();
            }
            cache.push_back(Contribution {
                face: self.clone(),
                precision,
                depth,
                cost,
                checkpoints,
                values,
            });
        });
    }
}

enum PatchProgram {
    Tensor(Program, Option<NativeArea>),
    Marginal(Program),
    /// Forms whose weight is a product of one factor in each parameter. Each
    /// form is then a sum of products of one integral along the profile and
    /// one along the travel: `terms` counts the products of each output,
    /// and the two programs give their factors in the same order.
    Separable {
        along: Program,
        across: Program,
        terms: Vec<usize>,
    },
}

/// Rational coefficients of one parameter's factor of a weight, by power.
pub(crate) type Factor = Vec<(u32, Rational)>;

/// The factors a(u) and b(v) of a weight that varies with v and is their
/// product, scaled so that the lowest term of b is one. `None` for any
/// other weight.
pub(crate) fn weight_factors(weight: &catallax_numbers::MPoly) -> Option<[Factor; 2]> {
    let terms: BTreeMap<[u32; 2], Rational> = weight
        .terms()
        .into_iter()
        .filter(|(_, coefficient)| !coefficient.is_zero())
        .map(|(power, coefficient)| {
            let exponents = power.exponents();
            ([exponents[0], exponents[1]], coefficient)
        })
        .collect();
    if terms.keys().all(|at| at[1] == 0) {
        return None;
    }
    let (&[first, lowest], pivot) = terms.iter().next()?;
    let a: Factor = terms
        .iter()
        .filter(|(at, _)| at[1] == lowest)
        .map(|(at, coefficient)| (at[0], coefficient.clone()))
        .collect();
    let b: Factor = terms
        .iter()
        .filter(|(at, _)| at[0] == first)
        .map(|(at, coefficient)| (at[1], coefficient / pivot))
        .collect();
    if a.len() * b.len() != terms.len() {
        return None;
    }
    for (i, x) in &a {
        for (j, y) in &b {
            if terms.get(&[*i, *j]) != Some(&(x * y)) {
                return None;
            }
        }
    }
    Some([a, b])
}

fn factor_expr<'a>(k: &'a Builder, factor: &Factor, variable: Expr<'a>) -> Expr<'a> {
    let one = k.k(1);
    factor.iter().fold(k.k(0), |sum, (exponent, coefficient)| {
        sum + k.r(coefficient.clone()) * power(variable, *exponent, one)
    })
}

fn power<'a>(mut value: Expr<'a>, mut exponent: u32, one: Expr<'a>) -> Expr<'a> {
    let mut result = one;
    while exponent != 0 {
        if exponent & 1 != 0 {
            result = result * value;
        }
        exponent >>= 1;
        if exponent != 0 {
            value = value.square();
        }
    }
    result
}

fn polynomial<'a>(k: &'a Builder, p: &RealPoly, parameters: [Expr<'a>; 2]) -> Expr<'a> {
    let one = k.k(1);
    p.terms()
        .into_iter()
        .fold(k.k(0), |sum, (monomial, coefficient)| {
            sum + k.exact(&coefficient)
                * power(parameters[0], monomial.exponents()[0], one)
                * power(parameters[1], monomial.exponents()[1], one)
        })
}

fn casteljau(mut values: Vec<[RealPoly; 4]>, axis: usize, centered: bool) -> [RealPoly; 4] {
    let variable = RealPoly::var(2, axis);
    let variable = if centered {
        variable + RealPoly::constant(2, Real::from_rational(Rational::one().mul_pow2(-1)))
    } else {
        variable
    };
    let complement = &RealPoly::constant(2, Real::one()) - &variable;
    for length in (1..values.len()).rev() {
        for i in 0..length {
            let (before, after) = values.split_at_mut(i + 1);
            for (value, next) in before[i].iter_mut().zip(&after[0]) {
                *value = &complement * &*value + &variable * next;
            }
        }
    }
    values.swap_remove(0)
}

pub(crate) fn unit_equations(
    controls: &[[Real; 4]],
    columns: usize,
    anchor: &[Real; 3],
    centered: bool,
) -> [RealPoly; 4] {
    let rows = controls
        .chunks(columns)
        .map(|row| {
            let values = row
                .iter()
                .map(|h| {
                    std::array::from_fn(|axis| {
                        let value = if axis == 3 {
                            h[3].clone()
                        } else {
                            &h[axis] - &(&anchor[axis] * &h[3])
                        };
                        RealPoly::constant(2, value)
                    })
                })
                .collect();
            casteljau(values, 1, centered)
        })
        .collect();
    casteljau(rows, 0, centered)
}

fn cross_polynomial(a: [&RealPoly; 3], b: [&RealPoly; 3]) -> [RealPoly; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

pub(crate) fn normal_numerator(h: &[RealPoly; 4]) -> [RealPoly; 3] {
    let du = h.each_ref().map(|p| p.partial(0));
    let dv = h.each_ref().map(|p| p.partial(1));
    let xyz = std::array::from_fn(|i| &h[i]);
    let u = std::array::from_fn(|i| &du[i]);
    let v = std::array::from_fn(|i| &dv[i]);
    let uv = cross_polynomial(u, v);
    let uh = cross_polynomial(u, xyz);
    let hv = cross_polynomial(xyz, v);
    // (W Hu - H Wu) cross (W Hv - H Wv) has a known factor W.
    // Cancel it symbolically before interval/Taylor evaluation; W is positive.
    std::array::from_fn(|i| &h[3] * &uv[i] - &dv[3] * &uh[i] - &du[3] * &hv[i])
}

fn oriented_flux<'a>(
    k: &'a Builder,
    position: [Expr<'a>; 3],
    normal: [Expr<'a>; 3],
    sense: Sense,
) -> Expr<'a> {
    (0..3).fold(k.k(0), |sum, i| sum + position[i] * normal[i])
        * k.k(if sense == Sense::Same { 1 } else { -1 })
}

fn forms(coordinates: &[RealPoly; 4], property: Property, sense: Sense) -> Program {
    let k = Builder::default();
    let outputs = form_outputs(&k, coordinates, property, sense, polynomial);
    k.finish(&outputs)
}

/// The forms of a trimmed patch along one boundary piece. The program reads
/// the point `(U, V)`, the reach `P` from the base row and the rate
/// `Q = dv/dt`, returns each form times `P Q`, and last `P Q` itself, whose
/// integral is the loop's signed parameter area.
pub(crate) fn boundary_forms(
    coordinates: &[RealPoly; 4],
    property: Property,
    sense: Sense,
) -> Program {
    let k = Builder::default();
    // Horner rows in the second parameter keep everything but the outer
    // steps in the first independent of the reach, and keep enclosures
    // over ranges and disks tighter than a sum of monomials.
    let forms = form_outputs(&k, coordinates, property, sense, horner);
    let scale = k.input(2) * k.input(3);
    let mut outputs: Vec<_> = forms.into_iter().map(|form| form * scale).collect();
    outputs.push(scale);
    k.finish(&outputs)
}

/// How a form reads a polynomial in the two parameters.
type Reader = for<'b> fn(&'b Builder, &RealPoly, [Expr<'b>; 2]) -> Expr<'b>;

fn form_outputs<'a>(
    k: &'a Builder,
    coordinates: &[RealPoly; 4],
    property: Property,
    sense: Sense,
    read: Reader,
) -> Vec<Expr<'a>> {
    let zero = k.k(0);
    let parameters = [k.input(0), k.input(1)];
    let weight = read(k, &coordinates[3], parameters);
    let denominator = weight.square() * weight;
    let normal = normal_numerator(coordinates)
        .each_ref()
        .map(|p| read(k, p, parameters) / denominator);
    let position = || std::array::from_fn(|i| read(k, &coordinates[i], parameters) / weight);
    match property {
        Property::Volume => {
            vec![oriented_flux(k, position(), normal, sense) / k.k(moment_divisor(0))]
        }
        Property::Area | Property::FaceCentroid => {
            let area = normal.iter().fold(zero, |sum, x| sum + x.square()).sqrt();
            if matches!(property, Property::Area) {
                vec![area]
            } else {
                let position = position();
                vec![
                    area,
                    position[0] * area,
                    position[1] * area,
                    position[2] * area,
                ]
            }
        }
        Property::Centroid => {
            let position = position();
            let orientation = k.k(if sense == Sense::Same { 1 } else { -1 });
            vec![
                oriented_flux(k, position, normal, sense) / k.k(moment_divisor(0)),
                position[0].square() * normal[0] * orientation / k.k(moment_divisor(1)),
                position[1].square() * normal[1] * orientation / k.k(moment_divisor(2)),
                position[2].square() * normal[2] * orientation / k.k(moment_divisor(3)),
            ]
        }
        Property::SecondMoment(i, j) => {
            let position = position();
            vec![position[i] * position[j] * oriented_flux(k, position, normal, sense) / k.k(5)]
        }
    }
}

pub(crate) fn moment_divisor(index: usize) -> i64 {
    if index == 0 { 3 } else { 2 }
}

fn over_weight<'a>(
    numerator: Expr<'a>,
    index: usize,
    inv4: Expr<'a>,
    inverse: Expr<'a>,
) -> Expr<'a> {
    let form = numerator * inv4;
    if index == 0 { form } else { form * inverse }
}

/// A marginal moment over its power of the weight: the flux over the
/// fourth, the centroid moments over the fifth, a second moment over the
/// sixth.
fn moment_over_weight<'a>(
    numerator: Expr<'a>,
    index: usize,
    second: bool,
    inv4: Expr<'a>,
    inverse: Expr<'a>,
) -> Expr<'a> {
    if second {
        numerator * inv4 * inverse.square()
    } else {
        over_weight(numerator, index, inv4, inverse)
    }
}

/// Whether a weight takes the marginal programs: rational, and either free
/// of the travel or a product of a profile and a travel factor.
fn reduced_weight(weight: &RealPoly) -> bool {
    weight.rational().is_some_and(|weight| {
        weight_factors(weight).is_some()
            || weight
                .terms()
                .into_iter()
                .all(|(power, _)| power.exponents()[1] == 0)
    })
}

fn marginal_divisor(index: usize, second: bool) -> i64 {
    if second { 5 } else { moment_divisor(index) }
}

fn horner<'a>(k: &'a Builder, p: &RealPoly, parameters: [Expr<'a>; 2]) -> Expr<'a> {
    let mut rows = BTreeMap::<u32, Vec<(u32, Real)>>::new();
    for (power, value) in p.terms() {
        let [u, v] = <[u32; 2]>::try_from(power.exponents()).expect("two parameters");
        rows.entry(u).or_default().push((v, value));
    }
    let fold = |terms: Vec<(u32, Expr<'a>)>, parameter| {
        let mut result = k.k(0);
        let mut previous = terms.last().map_or(0, |(power, _)| *power);
        for (degree, coefficient) in terms.into_iter().rev() {
            result = result * power(parameter, previous - degree, k.k(1)) + coefficient;
            previous = degree;
        }
        result * power(parameter, previous, k.k(1))
    };
    let rows = rows
        .into_iter()
        .map(|(u, mut row)| {
            row.sort_by_key(|(v, _)| *v);
            let terms = row.into_iter().map(|(v, c)| (v, k.exact(&c))).collect();
            (u, fold(terms, parameters[1]))
        })
        .collect();
    fold(rows, parameters[0])
}

fn integrate_travel(poly: RealPoly) -> RealPoly {
    // The centered travel coordinate runs from -1/2 to 1/2. Integrate
    // each monomial in that coordinate while holding the profile fixed.
    let terms = poly.terms().into_iter().filter_map(|(p, c)| {
        let [u, v] = <[u32; 2]>::try_from(p.exponents()).expect("two parameters");
        (v % 2 == 0).then(|| {
            let factor = Rational::from_ratio(1, i64::from(v) + 1)
                .unwrap()
                .mul_pow2(-i64::from(v));
            (vec![u, 0], c * Real::from_rational(factor))
        })
    });
    RealPoly::from_terms(2, terms.collect())
}

// All carried copies of a profile span have the same weight. Sum their
// signed polynomial moments before quadrature so small centroid coordinates
// retain the cancellation across faces.
#[derive(Default)]
pub(crate) struct Marginals(
    BTreeMap<Vec<(u32, Rational)>, Vec<RealPoly>>,
    /// Faces whose weight is a product of a profile factor and a travel
    /// factor, as a screw sweep's is: their summed numerators, in both
    /// parameters, by the two factors.
    BTreeMap<[Factor; 2], Vec<RealPoly>>,
    /// Area forms of such faces by the squared normal and the weight, with
    /// how many faces share them and whether binary64 panels may read them.
    /// A rigid motion keeps both polynomials, so the congruent spans of a
    /// screw sweep are integrated once.
    BTreeMap<[Terms; 2], (u64, bool)>,
    /// Whether the moments are a second moment's, over the sixth power of
    /// the weight, rather than flux and centroid moments.
    bool,
);

/// Rational coefficients of a polynomial in both parameters, by powers.
type Terms = Vec<(Vec<u32>, Rational)>;

fn terms(poly: &RealPoly) -> Option<Terms> {
    Some(
        poly.rational()?
            .terms()
            .into_iter()
            .filter(|(_, coefficient)| !coefficient.is_zero())
            .map(|(power, coefficient)| (power.exponents().to_vec(), coefficient))
            .collect(),
    )
}

fn area_program(square: &RealPoly, weight: &RealPoly, native_supported: bool) -> PatchProgram {
    let k = Builder::default();
    let parameters = [k.input(0), k.input(1)];
    let inverse = k.k(1) / horner(&k, weight, parameters);
    let area = horner(&k, square, parameters).sqrt() * inverse.square() * inverse;
    let native = if native_supported {
        let cube = &(weight * weight) * weight;
        NativeArea::new(square, &cube)
    } else {
        None
    };
    PatchProgram::Tensor(k.finish(&[area]), native)
}

fn accumulate_moments<K: Ord>(
    sums: &mut BTreeMap<K, Vec<RealPoly>>,
    key: K,
    numerators: Vec<RealPoly>,
) {
    match sums.entry(key) {
        std::collections::btree_map::Entry::Vacant(entry) => {
            entry.insert(numerators);
        }
        std::collections::btree_map::Entry::Occupied(mut entry) => {
            for (sum, term) in entry.get_mut().iter_mut().zip(numerators) {
                *sum = &*sum + &term;
            }
        }
    }
}

impl Marginals {
    /// Counts one face's area form with the faces congruent to it. `false`
    /// for a weight that is not a product with a travel factor, or forms
    /// that are not rational.
    pub(crate) fn add_area(
        &mut self,
        weight: &RealPoly,
        square: &RealPoly,
        native_supported: bool,
    ) -> bool {
        let Some(rational) = weight.rational() else {
            return false;
        };
        if weight_factors(rational).is_none() {
            return false;
        }
        let (Some(square), Some(weight)) = (terms(square), terms(weight)) else {
            return false;
        };
        let entry = self.2.entry([square, weight]).or_insert((0, false));
        entry.0 += 1;
        entry.1 |= native_supported;
        true
    }

    fn add(
        &mut self,
        weight: &RealPoly,
        coordinates: &[RealPoly; 4],
        normal: &[RealPoly; 3],
        property: Property,
        sense: Sense,
    ) -> bool {
        let Some(weight) = weight.rational() else {
            return false;
        };
        let orientation = Real::from_i64(if sense == Sense::Same { 1 } else { -1 });
        self.3 = matches!(property, Property::SecondMoment(..));
        let moments = || {
            let flux = (0..3).fold(RealPoly::constant(2, Real::zero()), |sum, i| {
                sum + &coordinates[i] * &normal[i]
            });
            // x_i x_j (x . n) is h_i h_j (h . N) over the weight's sixth power.
            if let Property::SecondMoment(i, j) = property {
                return vec![&(&coordinates[i] * &coordinates[j]) * &flux];
            }
            let mut moments = vec![flux];
            if property == Property::Centroid {
                for i in 0..3 {
                    let square = &coordinates[i] * &coordinates[i];
                    moments.push(&square * &normal[i]);
                }
            }
            moments
        };
        if let Some(factors) = weight_factors(weight) {
            let numerators = moments()
                .into_iter()
                .map(|moment| moment.scale(&orientation))
                .collect();
            accumulate_moments(&mut self.1, factors, numerators);
            return true;
        }
        let mut key = Vec::new();
        for (power, coefficient) in weight.terms() {
            if power.exponents()[1] != 0 {
                return false;
            }
            key.push((power.exponents()[0], coefficient));
        }
        let numerators = moments()
            .into_iter()
            .map(|moment| integrate_travel(moment).scale(&orientation))
            .collect();
        accumulate_moments(&mut self.0, key, numerators);
        true
    }

    pub(crate) fn finish(self) -> Vec<Band> {
        let second = self.3;
        let mut bands = Vec::new();
        if !self.2.is_empty() {
            let mut spans = Vec::with_capacity(self.2.len());
            let mut copies = Vec::with_capacity(self.2.len());
            for ([square, weight], (count, native_supported)) in self.2 {
                let poly = |terms: Terms| {
                    RealPoly::from_terms(
                        2,
                        terms
                            .into_iter()
                            .map(|(power, value)| (power, Real::from_rational(value)))
                            .collect(),
                    )
                };
                spans.push(area_program(&poly(square), &poly(weight), native_supported));
                copies.push(count);
            }
            bands.push(Band {
                spans,
                copies: Some(copies),
                kept: None,
                marginal: false,
                fitted: true,
                best: None,
                cache: None,
            });
        }
        let mut spans: Vec<_> = self
            .0
            .into_iter()
            .map(|(key, numerators)| {
                let weight = RealPoly::from_terms(
                    2,
                    key.into_iter()
                        .map(|(power, value)| (vec![power, 0], Real::from_rational(value)))
                        .collect(),
                );
                let k = Builder::default();
                let parameters = [k.input(0), k.input(1)];
                let inverse = k.k(1) / horner(&k, &weight, parameters);
                let inv4 = inverse.square().square();
                let outputs: Vec<_> = numerators
                    .iter()
                    .enumerate()
                    .map(|(i, numerator)| {
                        let numerator = horner(&k, numerator, parameters);
                        moment_over_weight(numerator, i, second, inv4, inverse)
                            / k.k(marginal_divisor(i, second))
                    })
                    .collect();
                PatchProgram::Marginal(k.finish(&outputs))
            })
            .collect();
        for ([a, b], numerators) in self.1 {
            // Along the profile: each numerator's coefficient of one power
            // of the travel, over the profile factor's power.
            let k = Builder::default();
            let parameters = [k.input(0), k.input(1)];
            let inverse = k.k(1) / factor_expr(&k, &a, parameters[0]);
            let inv4 = inverse.square().square();
            let mut powers = Vec::with_capacity(numerators.len());
            let mut outputs = Vec::new();
            for (i, numerator) in numerators.iter().enumerate() {
                let mut by_power = BTreeMap::<u32, Vec<(Vec<u32>, Real)>>::new();
                for (power, coefficient) in numerator.terms() {
                    let exponents = power.exponents();
                    by_power
                        .entry(exponents[1])
                        .or_default()
                        .push((vec![exponents[0], 0], coefficient));
                }
                for terms in by_power.values() {
                    let numerator = horner(&k, &RealPoly::from_terms(2, terms.clone()), parameters);
                    outputs.push(
                        moment_over_weight(numerator, i, second, inv4, inverse)
                            / k.k(marginal_divisor(i, second)),
                    );
                }
                powers.push(by_power.into_keys().collect::<Vec<_>>());
            }
            let along = k.finish(&outputs);
            // Along the travel: that power over the travel factor's power.
            let k = Builder::default();
            let travel = k.input(0);
            let inverse = k.k(1) / factor_expr(&k, &b, travel);
            let inv4 = inverse.square().square();
            let mut outputs = Vec::new();
            for (i, powers) in powers.iter().enumerate() {
                for &exponent in powers {
                    let numerator = power(travel, exponent, k.k(1));
                    outputs.push(moment_over_weight(numerator, i, second, inv4, inverse));
                }
            }
            let across = k.finish(&outputs);
            spans.push(PatchProgram::Separable {
                along,
                across,
                terms: powers.iter().map(Vec::len).collect(),
            });
        }
        if !spans.is_empty() {
            bands.push(Band {
                spans,
                copies: None,
                kept: None,
                marginal: true,
                fitted: true,
                best: None,
                cache: None,
            });
        }
        bands
    }
}

fn fitted_forms(
    coordinates: &[RealPoly; 4],
    property: Property,
    sense: Sense,
    marginals: &mut Marginals,
    native_supported: bool,
) -> Option<PatchProgram> {
    let weight_poly = &coordinates[3];
    let normal = normal_numerator(coordinates);
    if matches!(property, Property::Volume | Property::Centroid)
        && marginals.add(weight_poly, coordinates, &normal, property, sense)
    {
        return None;
    }
    if property != Property::Area {
        return Some(PatchProgram::Tensor(
            forms(coordinates, property, sense),
            None,
        ));
    }
    let square = normal
        .iter()
        .fold(RealPoly::constant(2, Real::zero()), |sum, n| sum + n * n);
    if marginals.add_area(weight_poly, &square, native_supported) {
        return None;
    }
    Some(area_program(&square, weight_poly, native_supported))
}

/// A span's controls rescaled to rational values, when that is possible.
///
/// Scaling the homogeneous control in row `i` and column `j` by `a^i b^j`,
/// for positive `a` and `b`, keeps the span's surface: the scaled span at
/// `(s, t)` is the original at `u = a s / (1 - s + a s)`, and likewise in
/// `t`, which maps the unit interval onto itself in order. Integrals over the
/// whole span are therefore unchanged. A circle or ellipse arc carries the
/// middle weight `sqrt(1/2)`, which makes every quadrature coefficient
/// algebraic; with `a = sqrt(2)` its weights are `1, 1, 2`. The ratios `a`
/// and `b` are those of the first two weights in each direction.
///
/// `None` leaves the span as it is: already rational, or not made rational
/// by these ratios.
fn rational_span(
    controls: &[[Real; 4]],
    columns: usize,
    dec: &mut Decider,
) -> Result<Option<Vec<[Real; 4]>>, Refusal> {
    if controls
        .iter()
        .flatten()
        .all(|value| value.rational_ref().is_some())
    {
        return Ok(None);
    }
    let rows = controls.len() / columns;
    let weight = |row: usize, column: usize| &controls[row * columns + column][3];
    let across = if rows > 1 {
        weight(0, 0) / weight(1, 0)
    } else {
        Real::one()
    };
    let along = if columns > 1 {
        weight(0, 0) / weight(0, 1)
    } else {
        Real::one()
    };
    let mut scaled = Vec::with_capacity(controls.len());
    let mut row_scale = Real::one();
    for row in 0..rows {
        let mut scale = row_scale.clone();
        for column in 0..columns {
            let mut control = std::array::from_fn(|_| Real::zero());
            for (target, value) in control.iter_mut().zip(&controls[row * columns + column]) {
                let Some(value) = dec.rational_value(&(&scale * value))? else {
                    return Ok(None);
                };
                *target = Real::from_rational(value);
            }
            // A positive weight keeps the parameter map increasing.
            if control[3]
                .rational_ref()
                .is_none_or(|w| w.sign() != catallax_numbers::Sign::Positive)
            {
                return Ok(None);
            }
            scaled.push(control);
            scale = &scale * &along;
        }
        row_scale = &row_scale * &across;
    }
    Ok(Some(scaled))
}

#[allow(clippy::too_many_arguments)]
fn spans_of(
    support: &RationalPatch,
    sense: Sense,
    anchor: &RPoint3,
    property: Property,
    fitted: bool,
    marginals: &mut Marginals,
    reuse_contributions: bool,
    dec: &mut Decider,
) -> Result<Vec<PatchProgram>, Refusal> {
    let degrees = support.carrier().degrees();
    let columns = degrees[1] + 1;
    // Bounded polynomial degrees keep a binary64 panel's working set small.
    let native_supported = degrees.iter().all(|&degree| degree <= 3);
    // Check the complete face domain even when a contribution is cached.
    let coordinates = [&anchor.x, &anchor.y, &anchor.z].map(|r| Real::from_rational(r.clone()));
    let mut compile = |controls: &[[Real; 4]]| {
        // An exact face whose rational weight does not vary along the travel,
        // or is a product of a profile and a travel factor, takes the same
        // marginal programs as a fitted sweep: the travel integral of each
        // moment is exact, so only the profile direction needs quadrature.
        if !fitted
            && matches!(
                property,
                Property::Volume | Property::Centroid | Property::SecondMoment(..)
            )
        {
            let centered = unit_equations(controls, columns, &coordinates, true);
            let normal = normal_numerator(&centered);
            if marginals.add(&centered[3], &centered, &normal, property, sense) {
                return None;
            }
        }
        let coordinates = unit_equations(controls, columns, &coordinates, fitted);
        // The same faces read their area from binary64 interval panels, as a
        // fitted sweep's do, when the degrees allow it.
        if !fitted
            && property == Property::Area
            && native_supported
            && reduced_weight(&coordinates[3])
        {
            let square = normal_numerator(&coordinates)
                .iter()
                .fold(RealPoly::constant(2, Real::zero()), |sum, n| sum + n * n);
            return Some(area_program(&square, &coordinates[3], true));
        }
        if fitted {
            fitted_forms(&coordinates, property, sense, marginals, native_supported)
        } else {
            Some(PatchProgram::Tensor(
                forms(&coordinates, property, sense),
                None,
            ))
        }
    };
    let spans: Vec<_> = if reuse_contributions {
        let mut programs = Vec::new();
        for (_, controls) in support.bezier_spans(dec)? {
            let rational = rational_span(controls, columns, dec)?;
            if let Some(program) = compile(rational.as_deref().unwrap_or(controls)) {
                programs.push(program);
            }
        }
        programs
    } else {
        // A full face-area request can be recorded only if it makes no
        // charged cache reads. Extract the same exact spans on every thread.
        let carrier = support.carrier();
        let mut programs = Vec::new();
        for span in carrier.span_indices() {
            dec.check_deadline()?;
            let controls = carrier.span_bezier_controls(span, dec)?;
            let rational = rational_span(&controls, columns, dec)?;
            if let Some(program) = compile(rational.as_deref().unwrap_or(&controls)) {
                programs.push(program);
            }
        }
        programs
    };
    Ok(spans)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn prepare(
    model: &Model,
    face: FaceId,
    anchor: &RPoint3,
    property: Property,
    fitted: bool,
    marginals: &mut Marginals,
    reuse_contributions: bool,
    dec: &mut Decider,
) -> Result<Option<Band>, Refusal> {
    let checked = RationalPatchFace::of_face(model, face, dec)?.ok_or_else(|| {
        Refusal::new(
            "measure.rational-patch-domain",
            "a rational face has no checked complete domain",
        )
    })?;
    let sense = model.face(face).sense;
    let spans = spans_of(
        checked.support(),
        sense,
        anchor,
        property,
        fitted,
        marginals,
        reuse_contributions,
        dec,
    )?;
    let cache = (reuse_contributions
        && !fitted
        && spans.iter().all(
            |span| matches!(span, PatchProgram::Tensor(program, None) if program.is_rational()),
        ))
    .then(|| FaceKey {
        patch: checked.support().clone(),
        anchor: anchor.clone(),
        property,
        sense,
    });
    Ok((!spans.is_empty()).then_some(Band {
        spans,
        copies: None,
        kept: None,
        marginal: false,
        fitted,
        best: None,
        cache,
    }))
}

/// Whether a face on an atlas is its whole source domain. Loop-free faces are;
/// so are revolved atlases whose two boundary loops are closed circles about
/// the revolution axis at the two source height ends, with no interior trim.
pub(crate) fn atlas_is_whole_face(
    model: &Model,
    face: FaceId,
    atlas: &RationalAtlas,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    if !atlas.covers_source() {
        return Ok(false);
    }
    let definition = model.face(face);
    if definition.loops.is_empty() {
        return Ok(true);
    }
    if definition.loops.len() != 2 {
        return Ok(false);
    }
    let Some(chart) = atlas.revolution() else {
        return Ok(false);
    };
    if !atlas.periodic_u() || atlas.periodic_v() {
        return Ok(false);
    }
    dec.charge_work(8)?;
    let rational_point = |p: &Point3| -> Option<[Rational; 3]> {
        Some([
            p.x.rational_ref()?.clone(),
            p.y.rational_ref()?.clone(),
            p.z.rational_ref()?.clone(),
        ])
    };
    let rational_vector = |v: &Vector3| -> Option<[Rational; 3]> {
        Some([
            v.x.rational_ref()?.clone(),
            v.y.rational_ref()?.clone(),
            v.z.rational_ref()?.clone(),
        ])
    };
    let (Some(origin), Some(axis)) = (rational_point(&chart.origin), rational_vector(&chart.axis))
    else {
        return Ok(false);
    };
    let dot = |a: &[Rational; 3], b: &[Rational; 3]| {
        &(&a[0] * &b[0]) + &(&(&a[1] * &b[1]) + &(&a[2] * &b[2]))
    };
    let sub = |a: &[Rational; 3], b: &[Rational; 3]| std::array::from_fn(|i| &a[i] - &b[i]);
    let axis_sq = dot(&axis, &axis);
    if axis_sq.is_zero() {
        return Ok(false);
    }
    let controls = atlas.source().controls();
    let [_, nv] = atlas.source().control_count();
    let height_of = |p: &[Rational; 3]| dot(&sub(p, &origin), &axis) / axis_sq.clone();
    let Some(low_point) = rational_point(&controls[0]) else {
        return Ok(false);
    };
    let Some(high_point) = rational_point(&controls[nv - 1]) else {
        return Ok(false);
    };
    let ends = [height_of(&low_point), height_of(&high_point)];
    let mut matched = [false, false];
    for loop_id in &definition.loops {
        let Loop::Coedges(coedges) = model.loop_(*loop_id) else {
            return Ok(false);
        };
        let [coedge] = coedges.as_slice() else {
            return Ok(false);
        };
        let edge = model.edge(model.coedge(*coedge).edge);
        if edge.start.is_some() || edge.end.is_some() {
            return Ok(false);
        }
        let Curve::Circle(circle) = model.geom().curve(edge.curve) else {
            return Ok(false);
        };
        let (Some(center), Some(normal)) = (
            rational_point(&circle.center),
            rational_vector(&circle.normal),
        ) else {
            return Ok(false);
        };
        let cross = [
            &normal[1] * &axis[2] - &normal[2] * &axis[1],
            &normal[2] * &axis[0] - &normal[0] * &axis[2],
            &normal[0] * &axis[1] - &normal[1] * &axis[0],
        ];
        if cross.iter().any(|value| !value.is_zero()) {
            return Ok(false);
        }
        let height = height_of(&center);
        let radial = sub(
            &center,
            &std::array::from_fn::<_, 3, _>(|i| &origin[i] + &(&axis[i] * &height)),
        );
        if radial.iter().any(|value| !value.is_zero()) {
            return Ok(false);
        }
        let mut found = false;
        for (index, end) in ends.iter().enumerate() {
            if !matched[index] && height == *end {
                matched[index] = true;
                found = true;
                break;
            }
        }
        if !found {
            return Ok(false);
        }
    }
    Ok(matched.iter().all(|&hit| hit))
}
#[allow(clippy::too_many_arguments)]
pub(crate) fn prepare_atlas(
    model: &Model,
    face: FaceId,
    atlas: &RationalAtlas,
    anchor: &RPoint3,
    property: Property,
    fitted: bool,
    marginals: &mut Marginals,
    dec: &mut Decider,
) -> Result<Option<Band>, Refusal> {
    let sense = model.face(face).sense;
    let mut spans = Vec::new();
    for chart in atlas.charts() {
        spans.extend(spans_of(
            chart.patch(),
            sense,
            anchor,
            property,
            fitted,
            marginals,
            false,
            dec,
        )?);
    }
    Ok((!spans.is_empty()).then_some(Band {
        spans,
        copies: None,
        kept: None,
        marginal: false,
        fitted,
        best: None,
        cache: None,
    }))
}

impl Band {
    /// Whether the band stands for grouped congruent wall areas.
    pub(crate) fn is_grouped(&self) -> bool {
        self.copies.is_some()
    }

    pub(crate) fn has_native_area(&self) -> bool {
        self.spans
            .iter()
            .any(|program| matches!(program, PatchProgram::Tensor(_, Some(_))))
    }

    pub(crate) fn integrate(
        &mut self,
        rest: &[Ball],
        depth: u32,
        rectangle: bool,
        work: &mut Work,
        recorded: Option<RecordedPanels>,
    ) -> Result<Vec<Ball>, Stop> {
        if !self.fitted
            && !rectangle
            && let Some(best) = &self.best
            && best.iter().zip(rest).all(|(own, other)| {
                (own.hi() - own.lo()) * Rational::from_i64(8) <= other.hi() - other.lo()
            })
        {
            return Ok(best.to_vec());
        }
        let plan = self.panel_plan(depth, rectangle, work)?;
        let grouped = self.copies.is_some() && plan.native && !rectangle;
        if grouped
            && let Some(kept) = &self.kept
            && kept.depths == plan.depths
            && kept.precision == work.precision
        {
            work.tensor_quadrature_dominates |= kept.quadrature_dominates;
            work.native_quadrature_dominates |= kept.native_dominates;
            for (total, error) in work.tensor_error.iter_mut().zip(kept.tensor_error) {
                *total += error;
            }
            return Ok(kept.values.clone());
        }
        self.affordable(&plan, work)?;
        let depths = plan.depths;
        let rule = if rectangle || self.marginal {
            None
        } else {
            Some(work.gauss_rule()?)
        };
        // The rule is shared by the whole attempt, including on a cache hit.
        // this attempt and it may be needed by other faces in the same sum.
        let cache = self.cache.as_ref().filter(|_| {
            !rectangle && work.dec.deadline().is_none() && catallax_numbers::shared_caches()
        });
        if let Some(face) = cache
            && let Some(values) = face.lookup(depth, work)?
        {
            let result = values.to_vec();
            self.best = Some(values);
            return Ok(result);
        }
        let remaining = work.remaining();
        // The only charges to the surrounding allowance in these rational
        // programs are single-unit deadline checks. Keep those too, so a warm
        // contribution does not turn an exhausted request into an answer.
        let before = (cache.is_some() && catallax_numbers::operation_budget_active())
            .then(catallax_numbers::current_operation_work);
        let prefix = grouped.then(|| {
            (
                std::mem::take(&mut work.tensor_quadrature_dominates),
                std::mem::take(&mut work.native_quadrature_dominates),
                std::mem::take(&mut work.tensor_error),
            )
        });
        let sums = match recorded {
            Some(recorded)
                if work.adopt_panels(
                    recorded.cost,
                    recorded.quadrature_dominates,
                    &recorded.charges,
                ) =>
            {
                Ok(recorded.values)
            }
            _ => self.integrate_panels(plan, rule.as_deref(), rectangle, work),
        };
        if let Some((prior_dominates, prior_native, prior_error)) = prefix {
            let quadrature_dominates = work.tensor_quadrature_dominates;
            let native_dominates = work.native_quadrature_dominates;
            let tensor_error = work.tensor_error;
            work.tensor_quadrature_dominates |= prior_dominates;
            work.native_quadrature_dominates |= prior_native;
            for (total, error) in work.tensor_error.iter_mut().zip(prior_error) {
                *total += error;
            }
            if let Ok(values) = &sums {
                self.kept = Some(Kept {
                    depths,
                    precision: work.precision,
                    values: values.clone(),
                    quadrature_dominates,
                    native_dominates,
                    tensor_error,
                });
            }
        }
        let sums = sums?;
        if !self.fitted && !rectangle {
            let values = Arc::from(sums.as_slice());
            if let Some(face) = cache {
                let checkpoints = before.and_then(|before| {
                    let after = catallax_numbers::current_operation_work();
                    (!before.exhausted && !after.exhausted).then(|| after.used - before.used)
                });
                if before.is_none() || checkpoints.is_some() {
                    face.remember(
                        depth,
                        work.precision,
                        remaining - work.remaining(),
                        checkpoints,
                        Arc::clone(&values),
                    );
                }
            }
            self.best = Some(values);
        }
        Ok(sums)
    }

    pub(crate) fn can_speculate(&self, depth: u32, rectangle: bool, work: &Work) -> bool {
        // The writer must make the first Gauss rule and decide reuse against
        // the actual prefix. Native panels add floating errors individually,
        // so they cannot be merged as a subtotal.
        rectangle
            || ((self.fitted || self.best.is_none())
                && (self.marginal || work.has_gauss_rule())
                && !(work.native_area && self.has_native_area())
                && (work.dec.deadline().is_some()
                    || self
                        .cache
                        .as_ref()
                        .is_none_or(|face| face.matching(depth, work, |_| ()).is_none())))
    }

    pub(crate) fn record_panels(
        &self,
        depth: u32,
        rectangle: bool,
        seed: &Work,
        dec: &Decider,
    ) -> Option<RecordedPanels> {
        let mut work = seed.panel_worker(dec);
        let plan = self.panel_plan(depth, rectangle, &work).ok()?;
        self.affordable(&plan, &work).ok()?;
        let (values, charges) = catallax_numbers::record(|| {
            let rule = if rectangle || self.marginal {
                None
            } else {
                Some(work.gauss_rule()?)
            };
            self.integrate_panels(plan, rule.as_deref(), rectangle, &mut work)
        });
        Some(RecordedPanels {
            values: values.ok()?,
            cost: seed.remaining() - work.remaining(),
            quadrature_dominates: work.quadrature_dominates,
            charges: charges?,
        })
    }

    fn affordable(&self, plan: &Panels, work: &Work) -> Result<(), Stop> {
        if plan.counts[0]
            .checked_mul(plan.counts[1])
            .and_then(|cells| cells.checked_mul(self.spans.len()))
            .is_none_or(|cells| cells as u64 > work.remaining())
        {
            return Err(Stop::Budget);
        }
        Ok(())
    }

    fn panel_plan(&self, depth: u32, rectangle: bool, work: &Work) -> Result<Panels, Stop> {
        let native = work.native_area && self.has_native_area();
        let depths = if native {
            if rectangle {
                [depth, depth.saturating_sub(1)]
            } else {
                work.tensor_depth
            }
        } else if self.marginal {
            [depth, 0]
        } else {
            [depth; 2]
        };
        let counts = [
            1usize.checked_shl(depths[0]).ok_or(Stop::Budget)?,
            1usize.checked_shl(depths[1]).ok_or(Stop::Budget)?,
        ];
        Ok(Panels {
            depths,
            counts,
            native,
        })
    }

    fn integrate_panels(
        &self,
        plan: Panels,
        rule: Option<&crate::integrate::GaussRule>,
        rectangle: bool,
        work: &mut Work,
    ) -> Result<Vec<Ball>, Stop> {
        self.affordable(&plan, work)?;
        let Panels {
            depths,
            counts,
            native,
        } = plan;
        let axis = |index| -> Vec<_> {
            (0..=counts[index])
                .map(|i| {
                    let value = Rational::from_integer(Integer::from_u64(i as u64))
                        .mul_pow2(-i64::from(depths[index]));
                    if self.fitted {
                        value - Rational::one().mul_pow2(-1)
                    } else {
                        value
                    }
                })
                .collect()
        };
        let profile = axis(0);
        let travel = (depths[0] != depths[1]).then(|| axis(1));
        let travel = travel.as_ref().unwrap_or(&profile);
        let mut sums: Option<Vec<Ball>> = None;
        for (index, program) in self.spans.iter().enumerate() {
            let copies = self.copies.as_ref().map(|copies| copies[index]);
            if let PatchProgram::Separable {
                along,
                across,
                terms,
            } = program
            {
                let (mut first, mut second) = (None, None);
                for u in profile.windows(2) {
                    let values = along.parameter_panel(&u[0], &u[1], rectangle, work)?;
                    accumulate(&mut first, values, work)?;
                    let values = across.parameter_panel(&u[0], &u[1], rectangle, work)?;
                    accumulate(&mut second, values, work)?;
                }
                let mut values = Vec::with_capacity(terms.len());
                let mut at = 0;
                for &count in terms {
                    let mut sum = work.rational(&Rational::zero())?;
                    if let (Some(first), Some(second)) = (&first, &second) {
                        for index in at..at + count {
                            let product = work.mul(&first[index], &second[index])?;
                            sum = work.add(&sum, &product)?;
                        }
                    }
                    at += count;
                    values.push(sum);
                }
                accumulate(&mut sums, values, work)?;
                continue;
            }
            for u in profile.windows(2) {
                match program {
                    PatchProgram::Marginal(program) => {
                        let values = program.parameter_panel(&u[0], &u[1], rectangle, work)?;
                        accumulate(&mut sums, values, work)?;
                    }
                    PatchProgram::Separable { .. } => unreachable!("handled above"),
                    PatchProgram::Tensor(program, area) => {
                        for v in travel.windows(2) {
                            let u = [&u[0], &u[1]];
                            let v = [&v[0], &v[1]];
                            let before = work.tensor_error;
                            let panel = match (rule, area) {
                                (Some(rule), Some(area)) if native => {
                                    area.integrate(u, v, rule, work)
                                }
                                (Some(rule), _) => program.parameter_tensor_panel(
                                    u,
                                    v,
                                    rule,
                                    self.fitted,
                                    native,
                                    work,
                                ),
                                (None, _) => {
                                    let levels = work.local_splits;
                                    program.parameter_tensor_rectangle_split(u, v, levels, work)
                                }
                            };
                            let values = match panel {
                                Err(Stop::Split) if native && copies.is_some() => {
                                    work.tensor_split = true;
                                    return Err(Stop::Split);
                                }
                                values => values?,
                            };
                            // Every congruent face has this panel's error.
                            if let Some(count) = copies.filter(|_| native) {
                                for (total, before) in work.tensor_error.iter_mut().zip(before) {
                                    *total = before + (*total - before) * count as f64;
                                }
                            }
                            let values = match copies {
                                Some(count) if count != 1 => {
                                    let count = work.rational(&Rational::from_integer(
                                        Integer::from_u64(count),
                                    ))?;
                                    values
                                        .iter()
                                        .map(|value| work.mul(value, &count))
                                        .collect::<Result<Vec<_>, _>>()?
                                }
                                _ => values,
                            };
                            accumulate(&mut sums, values, work)?;
                        }
                    }
                }
            }
        }
        sums.ok_or(Stop::Budget)
    }
}

fn accumulate(
    sums: &mut Option<Vec<Ball>>,
    values: Vec<Ball>,
    work: &mut Work,
) -> Result<(), Stop> {
    *sums = Some(match sums.take() {
        None => values,
        Some(previous) => previous
            .iter()
            .zip(values)
            .map(|(sum, value)| work.add(sum, &value))
            .collect::<Result<_, _>>()?,
    });
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mixed_band(copies: Option<Vec<u64>>) -> Band {
        fn power16(mut value: Expr<'_>) -> Expr<'_> {
            for _ in 0..4 {
                value = value.square();
            }
            value
        }
        let k = Builder::default();
        let unit = RealPoly::constant(2, Real::one());
        Band {
            spans: vec![
                PatchProgram::Tensor(k.finish(&[k.input(0)]), NativeArea::new(&unit, &unit)),
                PatchProgram::Tensor(k.finish(&[power16(k.input(0)) * power16(k.input(1))]), None),
            ],
            copies,
            kept: None,
            marginal: false,
            fitted: true,
            best: None,
            cache: None,
        }
    }

    #[test]
    fn an_ungrouped_ball_span_reports_to_the_grid_it_is_cut_on() {
        let mut band = mixed_band(None);
        let dec = Decider::default();
        let mut work = Work::new(dec.policy(), 128, dec.policy().max_work, &dec).unwrap();
        work.native_area = true;
        work.tensor_depth = [1, 1];
        band.integrate(&[], 0, false, &mut work, None).unwrap();
        assert!(work.tensor_quadrature_dominates);
        assert!(!work.quadrature_dominates);
        assert!(work.tensor_error.into_iter().all(|error| error > 1e-20));
    }

    #[test]
    fn a_grid_is_checked_before_and_after_rule_setup() {
        let dec = Decider::default();
        for (depths, allowance, builds_rule) in [([8, 8], 100_000, false), ([6, 6], 10_000, true)] {
            let mut band = mixed_band(None);
            let mut work = Work::new(dec.policy(), 128, allowance, &dec).unwrap();
            work.native_area = true;
            work.tensor_depth = depths;
            let mut expected = Work::new(dec.policy(), 128, allowance, &dec).unwrap();
            if builds_rule {
                expected.gauss_rule().unwrap();
            }
            let refused = band.integrate(&[], 0, false, &mut work, None);
            assert!(matches!(refused, Err(Stop::Budget)), "{depths:?}");
            assert_eq!(work.remaining(), expected.remaining(), "{depths:?}");
            assert_eq!(work.has_gauss_rule(), builds_rule, "{depths:?}");
        }
    }

    #[test]
    fn mixed_area_accounts_for_both_axes_and_reuses_paid_panels() {
        let mut band = mixed_band(Some(vec![1, 2]));
        let dec = Decider::default();
        let mut cold = Work::new(dec.policy(), 128, dec.policy().max_work, &dec).unwrap();
        cold.native_area = true;
        cold.tensor_depth = [1, 1];
        let integrated = band.integrate(&[], 0, false, &mut cold, None).unwrap();

        let mut cached = Work::new(dec.policy(), 128, 5, &dec).unwrap();
        cached.native_area = true;
        cached.tensor_depth = [1, 1];
        let reused = band.integrate(&[], 1, false, &mut cached, None).unwrap();
        let exact = Rational::one() + Rational::from_ratio(1, 17 * 17).unwrap().mul_pow2(-31);
        assert!(reused[0].contains(&exact));
        assert_eq!(reused[0].lo(), integrated[0].lo());
        assert_eq!(reused[0].hi(), integrated[0].hi());
        assert_eq!(cached.remaining(), 1);
        assert!(cached.tensor_quadrature_dominates);
        assert!(!cold.native_quadrature_dominates);
        assert!(!cached.native_quadrature_dominates);
        assert!(!cached.quadrature_dominates);
        assert!(cached.tensor_error.into_iter().all(|error| error > 1e-20));
        assert_eq!(cached.tensor_error, cold.tensor_error);
    }

    fn poly(terms: &[([u32; 2], i64)]) -> RealPoly {
        RealPoly::from_terms(
            2,
            terms
                .iter()
                .map(|(power, value)| (power.to_vec(), Real::from_i64(*value)))
                .collect(),
        )
    }

    #[test]
    fn a_group_reads_binary64_panels_whichever_face_comes_first() {
        let weight = poly(&[([0, 0], 2), ([0, 1], 1)]);
        let unit = poly(&[([0, 0], 1)]);
        for order in [[true, false], [false, true]] {
            let mut marginals = Marginals::default();
            for native_supported in order {
                assert!(marginals.add_area(&weight, &unit, native_supported));
            }
            let mut bands = marginals.finish();
            let [band] = bands.as_mut_slice() else {
                panic!("expected one congruent band for {order:?}");
            };
            assert_eq!(band.copies, Some(vec![2]));
            let dec = Decider::default();
            let mut work = Work::new(dec.policy(), 64, dec.policy().max_work, &dec).unwrap();
            work.native_area = true;
            let area = band.integrate(&[], 0, false, &mut work, None).unwrap();
            assert!(
                area[0].contains(&Rational::from_ratio(64, 225).unwrap()),
                "{order:?}: {area:?}"
            );
            assert!(work.native_quadrature_dominates, "{order:?}");
        }
    }

    #[test]
    fn a_coarse_binary64_panel_reports_its_dominance_and_kept_panels_repeat_it() {
        let mut marginals = Marginals::default();
        let weight = poly(&[([0, 0], 2), ([0, 1], 1)]);
        assert!(marginals.add_area(&weight, &poly(&[([0, 0], 1)]), true));
        let mut bands = marginals.finish();
        let dec = Decider::default();
        let mut cold = Work::new(dec.policy(), 64, dec.policy().max_work, &dec).unwrap();
        cold.native_area = true;
        bands[0].integrate(&[], 0, false, &mut cold, None).unwrap();
        assert!(cold.native_quadrature_dominates);
        assert!(cold.tensor_quadrature_dominates);

        let mut cached = Work::new(dec.policy(), 64, 5, &dec).unwrap();
        cached.native_area = true;
        bands[0]
            .integrate(&[], 0, false, &mut cached, None)
            .unwrap();
        assert!(cached.native_quadrature_dominates);
        assert!(cached.tensor_quadrature_dominates);
    }
}
