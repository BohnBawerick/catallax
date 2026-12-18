//! Exact full turns of polynomial B-spline meridians about an axis in their
//! plane.
//!
//! The meridian keeps a nonnegative radius and touches the axis at most at
//! one end, where the surface has a pole: a cone point, or a smooth pole where
//! the meridian meets the axis at a right angle. The full circle is four
//! rational quadratic arcs ([`turn`]), so every control and weight is
//! rational. The u parameter runs along the meridian, v along the turn, so
//! the row u = constant at a pole is one point.
//!
//! A span away from the axis can also carry a rational atlas, which answers
//! its exact point and line queries. Without one, a single Bezier span
//! answers its normal from the meridian, and the other queries refuse by
//! name.

use crate::{BSplineSurface, Isometry, Point3, Pose, RPoint3, RVector3, RationalAtlas, Vector3};
use catallax_numbers::{
    Ball, Decider, Outcome, Rational, Real, RealPoly, Refusal, Sign, StrictSign, ZeroProof,
};
use std::sync::Arc;

/// The full circle as four rational quadratic arcs with equal end weights,
/// so a reader that closes the turn into a periodic spline keeps every arc.
/// With alpha the angle whose cosine is 20/29 and sine 21/29, the arcs end
/// at 0, 2 alpha, 180 and 180 + 2 alpha degrees. Each arc's middle weight is
/// the cosine of its half angle, which is rational, and so is the meeting of
/// its end tangents. Each control is given in units of the radius along the
/// radial and the tangential direction, with its weight.
pub fn turn() -> [([Rational; 2], Rational); 9] {
    let q = |n: i64, d: i64| Rational::from_ratio(n, d).expect("nonzero");
    [
        ([q(1, 1), q(0, 1)], q(1, 1)),
        ([q(1, 1), q(21, 20)], q(20, 29)),
        ([q(-41, 841), q(840, 841)], q(1, 1)),
        ([q(-1, 1), q(20, 21)], q(21, 29)),
        ([q(-1, 1), q(0, 1)], q(1, 1)),
        ([q(-1, 1), q(-21, 20)], q(20, 29)),
        ([q(41, 841), q(-840, 841)], q(1, 1)),
        ([q(1, 1), q(-20, 21)], q(21, 29)),
        ([q(1, 1), q(0, 1)], q(1, 1)),
    ]
}

/// The knots of the full circle along v, one quarter of the range per arc.
pub fn turn_knots() -> Vec<Rational> {
    let q = |n: i64| Rational::from_ratio(n, 4).expect("nonzero");
    vec![
        q(0),
        q(0),
        q(0),
        q(1),
        q(1),
        q(2),
        q(2),
        q(3),
        q(3),
        q(4),
        q(4),
        q(4),
    ]
}

fn bad(detail: &str) -> Refusal {
    Refusal::new("shapes.spline-revolution", detail)
}

fn pole_query() -> Refusal {
    Refusal::new(
        "shapes.spline-revolution-query",
        "this revolved span answers only its normal away from the axis",
    )
}

#[derive(Debug, catallax_numbers::Transfer)]
struct Data {
    degree: usize,
    knots: Vec<Rational>,
    radii: Vec<Rational>,
    heights: Vec<Rational>,
    origin: Point3,
    axis: Vector3,
    radial: Vector3,
    carrier: BSplineSurface,
    poles: [bool; 2],
    atlas: Option<RationalAtlas>,
    // A copy whose carrier is a file's decimal rounding of this surface's.
    written: bool,
}

/// The full turn of a regular polynomial B-spline meridian about an axis in
/// its plane, with its exact rational carrier.
#[derive(Clone, Debug, catallax_numbers::Transfer)]
pub struct SplineRevolution {
    data: Arc<Data>,
}

impl SplineRevolution {
    /// Checks the meridian and builds the carrier. `meridian` holds each control
    /// as a radius from the axis and a height along it, over clamped `knots`;
    /// `axis` and `radial` are orthogonal unit vectors, `radial` pointing to the
    /// meridian's side. Every radius is nonnegative and every interior one
    /// positive, so only an end can touch the axis. On every span the hull of
    /// the derivative's controls misses the origin, which proves the meridian
    /// regular.
    pub fn new(
        degree: usize,
        knots: Vec<Rational>,
        meridian: Vec<[Rational; 2]>,
        origin: RPoint3,
        axis: RVector3,
        radial: RVector3,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        dec.check_deadline()?;
        let count = meridian.len();
        if degree == 0 || count <= degree || knots.len() != count + degree + 1 {
            return Err(bad("the meridian needs a clamped polynomial B-spline"));
        }
        if axis.norm_squared() != Rational::one()
            || radial.norm_squared() != Rational::one()
            || !axis.dot(&radial).is_zero()
        {
            return Err(bad(
                "the axis and the radial direction must be orthogonal units",
            ));
        }
        let last = count - 1;
        if meridian.iter().any(|c| c[0].sign() == Sign::Negative)
            || meridian[1..last]
                .iter()
                .any(|c| c[0].sign() != Sign::Positive)
        {
            return Err(bad(
                "the meridian must stay on one side of the axis and leave it at once",
            ));
        }
        let poles = [meridian[0][0].is_zero(), meridian[last][0].is_zero()];
        if poles[0] && poles[1] {
            return Err(bad("a meridian with both ends on the axis needs two poles"));
        }
        regular(degree, &knots, &meridian, dec)?;
        let tangential = axis.cross(&radial);
        let mut controls = Vec::with_capacity(9 * count);
        let mut weights = Vec::with_capacity(9 * count);
        let circle = turn();
        for [radius, height] in &meridian {
            let centre = origin.plus(&axis.scaled(height));
            for ([along, across], weight) in &circle {
                let offset = radial
                    .scaled(&(radius * along))
                    .plus(&tangential.scaled(&(radius * across)));
                controls.push(centre.plus(&offset).to_real());
                weights.push(Real::from(weight.clone()));
            }
        }
        let carrier = BSplineSurface::new(
            [degree, 2],
            [knots.clone(), turn_knots()],
            [count, 9],
            controls,
            weights,
            dec,
        )?;
        Ok(Self {
            data: Arc::new(Data {
                degree,
                knots,
                radii: meridian.iter().map(|c| c[0].clone()).collect(),
                heights: meridian.iter().map(|c| c[1].clone()).collect(),
                origin: origin.to_real(),
                axis: axis.to_real(),
                radial: radial.to_real(),
                carrier,
                poles,
                atlas: None,
                written: false,
            }),
        })
    }

    /// The surface as a file holds it: `carrier` is the decimal rounding of
    /// this carrier, whose knots a writer may round and whose redundant knots
    /// it may remove. The meridian and the frame stay the exact ones it was
    /// rounded from; queries that read them refuse on this copy. A pole row
    /// must still be one point.
    pub fn written(&self, carrier: BSplineSurface, dec: &mut Decider) -> Result<Self, Refusal> {
        if carrier.degrees() != self.data.carrier.degrees() {
            return Err(bad("a written revolution keeps its degrees"));
        }
        let [rows, columns] = carrier.control_count();
        for (pole, row) in self.data.poles.iter().zip([0, rows - 1]) {
            if !*pole {
                continue;
            }
            dec.charge_work(columns as u64)?;
            let at = |j: usize| carrier.controls()[row * columns + j].rational_components();
            let first = at(0).ok_or_else(|| bad("a written pole needs rational controls"))?;
            if (1..columns).any(|j| at(j) != Some(first)) {
                return Err(bad("rounding split a pole row"));
            }
        }
        let data = &self.data;
        Ok(Self {
            data: Arc::new(Data {
                degree: data.degree,
                knots: data.knots.clone(),
                radii: data.radii.clone(),
                heights: data.heights.clone(),
                origin: data.origin.clone(),
                axis: data.axis.clone(),
                radial: data.radial.clone(),
                carrier,
                poles: data.poles,
                atlas: None,
                written: true,
            }),
        })
    }

    /// The same surface with a rational atlas, which a span away from the
    /// axis needs for exact point and line queries.
    pub fn with_atlas(self, dec: &mut Decider) -> Result<Self, Refusal> {
        if self.data.poles.iter().any(|p| *p) || self.data.written {
            return Ok(self);
        }
        let mut atlases = RationalAtlas::partition_with_polynomial_bounds(
            self.data.carrier.clone(),
            [false, true],
            dec,
        )?;
        if atlases.len() != 1 {
            return Err(bad(
                "a revolved span away from the axis is not one regular face",
            ));
        }
        let data = &self.data;
        Ok(Self {
            data: Arc::new(Data {
                degree: data.degree,
                knots: data.knots.clone(),
                radii: data.radii.clone(),
                heights: data.heights.clone(),
                origin: data.origin.clone(),
                axis: data.axis.clone(),
                radial: data.radial.clone(),
                carrier: data.carrier.clone(),
                poles: data.poles,
                atlas: atlases.pop(),
                written: false,
            }),
        })
    }

    /// The exact rational carrier: the meridian along u, the turn along v
    /// from 0 to 1.
    pub fn carrier(&self) -> &BSplineSurface {
        &self.data.carrier
    }

    /// The meridian's degree, knots and controls as (radius, height) in the
    /// axis frame.
    pub fn meridian(&self) -> (usize, &[Rational], Vec<[Rational; 2]>) {
        (
            self.data.degree,
            &self.data.knots,
            self.data
                .radii
                .iter()
                .zip(&self.data.heights)
                .map(|(r, h)| [r.clone(), h.clone()])
                .collect(),
        )
    }

    /// The point on the axis at height zero, the unit axis and the unit
    /// radial direction of the meridian at v = 0.
    pub fn frame(&self) -> (&Point3, &Vector3, &Vector3) {
        (&self.data.origin, &self.data.axis, &self.data.radial)
    }

    /// Whether the meridian's start and end lie on the axis.
    pub fn poles(&self) -> [bool; 2] {
        self.data.poles
    }

    /// The exact atlas of a span away from the axis, when it was built.
    pub fn atlas(&self) -> Option<&RationalAtlas> {
        self.data.atlas.as_ref()
    }

    pub(crate) fn query_atlas(&self) -> Result<&RationalAtlas, Refusal> {
        self.atlas().ok_or_else(pole_query)
    }

    /// The single span's radius and height as exact polynomials in u on
    /// [0, 1], each less a constant.
    fn polynomials(&self, less: [&Real; 2]) -> Result<[RealPoly; 2], Refusal> {
        let n = self.data.degree;
        let unit = self.data.knots[0].is_zero() && self.data.knots[n + 1] == Rational::one();
        if self.data.radii.len() != n + 1 || !unit || self.data.written {
            return Err(pole_query());
        }
        let controls = [&self.data.radii, &self.data.heights];
        Ok(std::array::from_fn(|axis| {
            let mut terms: Vec<(Vec<u32>, Real)> = (0..=n)
                .map(|k| {
                    let mut coefficient = Rational::zero();
                    for (i, b) in controls[axis].iter().enumerate().take(k + 1) {
                        let sign = if (k - i) % 2 == 0 { 1 } else { -1 };
                        let scale = binomial(n, i) * binomial(n - i, k - i) * sign;
                        coefficient = &coefficient + &(b * &Rational::from_i64(scale));
                    }
                    (vec![k as u32], Real::from(coefficient))
                })
                .collect();
            terms.push((vec![0], -less[axis].clone()));
            RealPoly::from_terms(1, terms)
        }))
    }

    /// The meridian parameter of a point of the surface off the axis.
    fn parameter_at(&self, point: &Point3, dec: &mut Decider) -> Result<Real, Refusal> {
        let offset = point.minus(&self.data.origin);
        let height = offset.dot(&self.data.axis);
        let radius_sq = &offset.dot(&offset) - &(&height * &height);
        if exact_sign(&radius_sq, dec)? != Sign::Positive {
            return Err(pole_query());
        }
        let zero = Real::zero();
        let [radius, equation] = self.polynomials([&zero, &height])?;
        let mut found: Option<Real> = None;
        for u in equation.real_roots(dec)? {
            if exact_sign(&u, dec)? == Sign::Negative
                || exact_sign(&(&Real::one() - &u), dec)? == Sign::Negative
            {
                continue;
            }
            let r = radius.eval_real(std::slice::from_ref(&u));
            if exact_sign(&(&(&r * &r) - &radius_sq), dec)? != Sign::Zero {
                continue;
            }
            if let Some(previous) = &found {
                if exact_sign(&(&u - previous), dec)? != Sign::Zero {
                    return Err(bad("the point has two meridian parameters"));
                }
            } else {
                found = Some(u);
            }
        }
        found.ok_or_else(|| {
            Refusal::new(
                "shapes.spline-revolution-domain",
                "the point is not on the revolved span",
            )
        })
    }

    /// The carrier's normal, `S_u x S_v` up to a positive factor, at a point of
    /// the surface off the axis.
    pub fn normal_at(&self, point: &Point3, dec: &mut Decider) -> Result<Vector3, Refusal> {
        if let Some(atlas) = self.atlas() {
            return atlas.normal_at(point, dec);
        }
        let u = self.parameter_at(point, dec)?;
        let zero = Real::zero();
        let [radius, height] = self.polynomials([&zero, &zero])?;
        let at = std::slice::from_ref(&u);
        let dr = radius.partial(0).eval_real(at);
        let dh = height.partial(0).eval_real(at);
        let offset = point.minus(&self.data.origin);
        let along = offset.dot(&self.data.axis);
        let outward = offset.minus(&self.data.axis.scaled(&along));
        // With rho the unit radial direction at the point, S_u = h' a + r' rho
        // and S_v is a positive multiple of a x rho, so S_u x S_v is a
        // positive multiple of r' a - h' rho.
        let unit = outward.scaled(&(Real::one() / outward.dot(&outward).sqrt()));
        Ok(self.data.axis.scaled(&dr).minus(&unit.scaled(&dh)))
    }

    /// Exact rigid transport of the carrier, the frame and the atlas.
    pub fn transformed(&self, pose: &Pose) -> Self {
        self.mapped(&Isometry::from(pose))
    }

    pub(crate) fn mapped(&self, map: &Isometry) -> Self {
        let data = &self.data;
        Self {
            data: Arc::new(Data {
                degree: data.degree,
                knots: data.knots.clone(),
                radii: data.radii.clone(),
                heights: data.heights.clone(),
                origin: map.apply_point(&data.origin),
                axis: map.apply_vector(&data.axis),
                radial: map.apply_vector(&data.radial),
                carrier: data.carrier.mapped(map),
                poles: data.poles,
                atlas: data.atlas.as_ref().map(|atlas| atlas.mapped(map)),
                written: data.written,
            }),
        }
    }

    /// Positive retained-definition identity for geometric query caches.
    pub fn shares_definition_nodes(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.data, &other.data)
    }

    /// The parameter box of a point box, from the atlas of a span away from
    /// the axis.
    pub fn parameters_of_box(
        &self,
        point: &[Ball; 3],
        dec: &Decider,
    ) -> Result<Option<[Ball; 2]>, Refusal> {
        self.query_atlas()?.parameters_of_box(point, dec)
    }
}

/// Proves the meridian regular: on every span some direction has a positive
/// product with each control of the derivative there.
fn regular(
    degree: usize,
    knots: &[Rational],
    meridian: &[[Rational; 2]],
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let scale = Rational::from_i64(degree as i64);
    let mut derivative = Vec::with_capacity(meridian.len() - 1);
    for i in 0..meridian.len() - 1 {
        dec.charge_work(1)?;
        let width = &knots[i + degree + 1] - &knots[i + 1];
        if width.sign() != Sign::Positive {
            return Err(bad("the meridian knots repeat more than its degree"));
        }
        let factor = &scale / &width;
        derivative.push([
            &(&meridian[i + 1][0] - &meridian[i][0]) * &factor,
            &(&meridian[i + 1][1] - &meridian[i][1]) * &factor,
        ]);
    }
    let dot = |a: &[Rational; 2], b: &[Rational; 2]| &(&a[0] * &b[0]) + &(&a[1] * &b[1]);
    for span in degree..meridian.len() {
        if knots[span] == knots[span + 1] {
            continue;
        }
        let controls = &derivative[span - degree..span];
        let sum = controls
            .iter()
            .fold([Rational::zero(), Rational::zero()], |s, d| {
                [&s[0] + &d[0], &s[1] + &d[1]]
            });
        let candidates = std::iter::once(sum).chain(controls.iter().cloned());
        let mut proved = false;
        for direction in candidates {
            dec.charge_work(controls.len() as u64)?;
            if controls
                .iter()
                .all(|d| dot(&direction, d).sign() == Sign::Positive)
            {
                proved = true;
                break;
            }
        }
        if !proved {
            return Err(bad("the meridian has no proved regular span"));
        }
    }
    Ok(())
}

fn binomial(n: usize, k: usize) -> i64 {
    let mut value: i64 = 1;
    for i in 0..k {
        value = value * (n - i) as i64 / (i + 1) as i64;
    }
    value
}

fn exact_sign(value: &Real, dec: &mut Decider) -> Result<Sign, Refusal> {
    match dec.sign(value) {
        Outcome::Proven(StrictSign::Positive) => Ok(Sign::Positive),
        Outcome::Proven(StrictSign::Negative) => Ok(Sign::Negative),
        Outcome::ProvenCoincident(proof) if proof.proof != ZeroProof::SeparationBound => {
            Ok(Sign::Zero)
        }
        Outcome::ProvenCoincident(_) => Err(Refusal::new(
            "numbers.geometric-gap-unproven",
            "a revolved spline query needs an exact geometric decision",
        )),
        Outcome::NotExact(error) => Err(Refusal::from(error)),
        Outcome::Refused(error) => Err(error),
    }
}
