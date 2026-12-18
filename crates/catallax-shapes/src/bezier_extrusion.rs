//! Exact regular normal extrusions of monotone polynomial Bezier spans.

use crate::{
    BSplineCurve, BSplineSurface, Isometry, Point3, Pose, RPoint3, RVector3, SplineBoundary,
    Vector3, math,
};
use catallax_numbers::{Decider, Outcome, Rational, Real, Refusal, Sign, StrictSign, ZeroProof};
use std::sync::Arc;

mod inverse;
mod line;

#[derive(Debug, catallax_numbers::Transfer)]
struct Data {
    controls: Vec<Point3>,
    direction: Vector3,
    axis_sq: Real,
    chord: Vector3,
    chord_sq: Real,
    projection: Vec<Rational>,
    carrier: BSplineSurface,
    /// Points whose parameters are already known.
    #[transfer(skip)]
    placed: crate::rational_patch::Placed<(Real, Real)>,
}

/// A finite quadratic or cubic Bezier span extruded normally to its plane.
/// Monotone projection proves injectivity; endpoint tangents prove regularity
/// where the interior projection derivative may tend to zero.
#[derive(Clone, Debug, catallax_numbers::Transfer)]
pub struct BezierExtrusion {
    data: Arc<Data>,
}

impl BezierExtrusion {
    /// Checks coplanarity, normal extrusion, regularity and embedding exactly.
    /// A span whose chord projection cannot prove embedding is refused.
    pub fn new(
        controls: Vec<RPoint3>,
        direction: RVector3,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        dec.check_deadline()?;
        if !(3..=4).contains(&controls.len()) {
            return Err(Refusal::new(
                "shapes.bezier-extrusion-controls",
                "a quadratic or cubic span needs three or four controls",
            ));
        }
        if direction.is_zero() {
            return Err(Refusal::new(
                "shapes.bezier-extrusion-direction",
                "the extrusion vector must be nonzero",
            ));
        }
        let first = &controls[0];
        for point in &controls[1..] {
            if !point.minus(first).dot(&direction).is_zero() {
                return Err(Refusal::new(
                    "shapes.bezier-extrusion-plane",
                    "the controls must lie in a plane normal to the extrusion vector",
                ));
            }
        }
        let last = controls.last().expect("checked control count");
        let chord = last.minus(first);
        if chord.is_zero()
            || controls[1].minus(first).is_zero()
            || last.minus(&controls[controls.len() - 2]).is_zero()
        {
            return Err(Refusal::new(
                "shapes.bezier-extrusion-singular",
                "span endpoints and their first tangents must be distinct and nonzero",
            ));
        }
        // Nonnegative Bernstein coefficients and one positive coefficient make
        // the chord projection derivative positive throughout the open span.
        let slopes: Vec<_> = controls
            .windows(2)
            .map(|pair| pair[1].minus(&pair[0]).dot(&chord))
            .collect();
        if slopes.iter().any(|s| s.sign() == Sign::Negative) || slopes.iter().all(Rational::is_zero)
        {
            return Err(Refusal::new(
                "shapes.bezier-extrusion-embedding",
                "the span has no proved monotone chord projection",
            ));
        }
        let count = controls.len();
        let knots = std::iter::repeat_n(Rational::zero(), count)
            .chain(std::iter::repeat_n(Rational::one(), count))
            .collect();
        let net = controls
            .iter()
            .flat_map(|point| [point.to_real(), point.plus(&direction).to_real()])
            .collect();
        let carrier = BSplineSurface::new(
            [count - 1, 1],
            [
                knots,
                vec![
                    Rational::zero(),
                    Rational::zero(),
                    Rational::one(),
                    Rational::one(),
                ],
            ],
            [count, 2],
            net,
            vec![Real::one(); count * 2],
            dec,
        )?;
        Ok(Self {
            data: Arc::new(Data {
                controls: controls.iter().map(RPoint3::to_real).collect(),
                direction: direction.to_real(),
                axis_sq: direction.norm_squared().into(),
                chord: chord.to_real(),
                chord_sq: chord.norm_squared().into(),
                projection: controls
                    .iter()
                    .map(|point| point.minus(first).dot(&chord) / chord.norm_squared())
                    .collect(),
                carrier,
                placed: Default::default(),
            }),
        })
    }

    /// The exact polynomial ruled carrier on the unit parameter square.
    pub fn carrier(&self) -> &BSplineSurface {
        &self.data.carrier
    }

    /// The retained lower-boundary controls in parameter order.
    pub fn controls(&self) -> &[Point3] {
        &self.data.controls
    }

    /// The displacement from the lower boundary to the upper boundary.
    pub fn direction(&self) -> &Vector3 {
        &self.data.direction
    }

    /// The chord from the first control to the last. The profile is proved
    /// strictly monotone along it, and it is normal to the direction, so the
    /// chord and the direction chart the whole carrier one to one.
    pub fn chord(&self) -> &Vector3 {
        &self.data.chord
    }

    /// The carrier as one joined rational atlas face, or `None` where its
    /// charts do not join into one. The atlas keeps the carrier's
    /// parameters, the profile's and the height's.
    pub fn atlas(&self, dec: &mut Decider) -> Result<Option<crate::RationalAtlas>, Refusal> {
        let mut atlases = crate::RationalAtlas::partition_with_polynomial_bounds(
            self.carrier().clone(),
            [false; 2],
            dec,
        )?;
        Ok(if atlases.len() == 1 {
            atlases.pop()
        } else {
            None
        })
    }

    /// A boundary view sharing the lower control row with the ruled carrier.
    pub fn lower_edge(&self) -> BSplineCurve {
        BSplineCurve::boundary(self.carrier(), SplineBoundary::VMin)
    }

    /// A boundary view sharing the upper control row with the ruled carrier.
    pub fn upper_edge(&self) -> BSplineCurve {
        BSplineCurve::boundary(self.carrier(), SplineBoundary::VMax)
    }

    /// Recognizes a complete unit-interval section with matching polynomial controls.
    /// Returns its axial parameter and whether its direction follows increasing `u`.
    /// `None` leaves the section relationship unproved.
    pub fn section_parameter(
        &self,
        curve: &BSplineCurve,
        dec: &mut Decider,
    ) -> Result<Option<(Real, bool)>, Refusal> {
        let count = self.controls().len();
        if curve.control_count() != count
            || curve.degree() + 1 != count
            || curve.knots() != self.lower_edge().knots()
        {
            return Ok(None);
        }
        for weight in curve.weights() {
            if exact_sign(&(weight - &Real::one()), dec)? != Sign::Zero {
                return Ok(None);
            }
        }
        let height = &curve
            .control(0)
            .minus(&self.controls()[0])
            .dot(self.direction())
            / &self.data.axis_sq;
        if !in_unit(&height, dec)? {
            return Ok(None);
        }
        let offset = self.direction().scaled(&height);
        for reverse in [false, true] {
            let mut matches = true;
            for i in 0..count {
                let j = if reverse { count - 1 - i } else { i };
                let expected = self.controls()[j].plus(&offset);
                if exact_sign(&curve.control(i).minus(&expected).norm_squared(), dec)? != Sign::Zero
                {
                    matches = false;
                    break;
                }
            }
            if matches {
                return Ok(Some((height, !reverse)));
            }
        }
        Ok(None)
    }

    pub(crate) fn same_patch(&self, other: &Self, dec: &mut Decider) -> Result<bool, Refusal> {
        if self.carrier().same_definition(other.carrier()) {
            return Ok(true);
        }
        if let Some((lo, forward_lo)) = other.section_parameter(&self.lower_edge(), dec)?
            && let Some((hi, forward_hi)) = other.section_parameter(&self.upper_edge(), dec)?
            && forward_lo == forward_hi
            && ((exact_sign(&lo, dec)? == Sign::Zero
                && exact_sign(&(&Real::one() - &hi), dec)? == Sign::Zero)
                || (exact_sign(&hi, dec)? == Sign::Zero
                    && exact_sign(&(&Real::one() - &lo), dec)? == Sign::Zero))
        {
            return Ok(true);
        }
        // A single retained corner outside the other finite patch proves that
        // their point sets differ. Matching corners alone cannot prove equality.
        for (source, target) in [(self, other), (other, self)] {
            for point in [&source.controls()[0], source.controls().last().unwrap()] {
                for corner in [point.clone(), point.plus(source.direction())] {
                    if target.parameters_at(&corner, dec)?.is_none() {
                        return Ok(false);
                    }
                }
            }
        }
        Err(Refusal::new(
            "shapes.bezier-extrusion-equality",
            "matching finite patch corners do not prove the complete curved point sets equal",
        ))
    }

    /// Exact preimage of a point on the finite patch, or a proved miss.
    pub fn parameters_at(
        &self,
        point: &Point3,
        dec: &mut Decider,
    ) -> Result<Option<(Real, Real)>, Refusal> {
        math::validate_point(point, dec)?;
        if let Some(place) = self.data.placed.get(point, dec)? {
            return Ok(Some(place));
        }
        let direction = self.direction();
        let height = &point.minus(&self.controls()[0]).dot(direction) / &self.data.axis_sq;
        if exact_sign(&height, dec)? == Sign::Negative
            || exact_sign(&(&Real::one() - &height), dec)? == Sign::Negative
        {
            return Ok(None);
        }
        let projected = point.plus(&direction.scaled(&(-&height)));
        let curve = self.lower_edge();
        Ok(curve
            .unique_parameter_of(&projected, dec)?
            .map(|parameter| (parameter.value().clone(), height)))
    }

    /// The point at profile parameter `at[0]` and height `at[1]`, both in
    /// the closed unit interval, as on the carrier. Its parameters are kept,
    /// so a later `parameters_at` of this very point needs no solve.
    pub fn point_at_parameters(
        &self,
        at: &[Real; 2],
        dec: &mut Decider,
    ) -> Result<Point3, Refusal> {
        for value in at {
            if !in_unit(value, dec)? {
                return Err(query_domain(
                    "the parameters lie outside the finite Bezier chart",
                ));
            }
        }
        let point = self
            .lower_edge()
            .point_at(&at[0], dec)?
            .plus(&self.direction().scaled(&at[1]));
        self.data
            .placed
            .keep(&point, &(at[0].clone(), at[1].clone()), dec);
        Ok(point)
    }

    /// The natural chart normal at a point on the finite regular patch.
    /// Points off the patch return a domain refusal.
    pub fn normal_at(&self, point: &Point3, dec: &mut Decider) -> Result<Vector3, Refusal> {
        let Some((parameter, _)) = self.parameters_at(point, dec)? else {
            return Err(Refusal::new(
                "shapes.bezier-extrusion-domain",
                "the normal point is not on the finite Bezier extrusion",
            ));
        };
        Ok(self
            .lower_edge()
            .first_at(&parameter, dec)?
            .cross(self.direction()))
    }

    /// Natural oriented side inside the finite chord-projection chart.
    /// Off-patch points on a singular endpoint chart keep a domain refusal.
    pub fn side_at(&self, point: &Point3, dec: &mut Decider) -> Result<Sign, Refusal> {
        use catallax_numbers::RealPoly;
        math::validate_point(point, dec)?;
        let offset = point.minus(&self.controls()[0]);
        let height = &offset.dot(self.direction()) / &self.data.axis_sq;
        let along = offset.dot(&self.data.chord);
        if !in_unit(&height, dec)?
            || exact_sign(&along, dec)? == Sign::Negative
            || exact_sign(&(&self.data.chord_sq - &along), dec)? == Sign::Negative
        {
            return Err(query_domain(
                "the side point lies outside the finite Bezier chart",
            ));
        }
        let curve = self.lower_edge();
        let coordinates = curve.query_span_polynomials(curve.degree(), dec)?;
        let targets = [&point.x, &point.y, &point.z];
        let chord = [&self.data.chord.x, &self.data.chord.y, &self.data.chord.z];
        let mut equation = RealPoly::constant(1, Real::zero());
        for i in 0..3 {
            equation =
                equation + (&coordinates[i] - &coordinates[3].scale(targets[i])).scale(chord[i]);
        }
        let mut found: Option<Real> = None;
        for parameter in equation.real_roots(dec)? {
            if !in_unit(&parameter, dec)? {
                continue;
            }
            if let Some(previous) = &found {
                if exact_sign(&(&parameter - previous), dec)? != Sign::Zero {
                    return Err(query_domain("the finite graph parameter is ambiguous"));
                }
            } else {
                found = Some(parameter);
            }
        }
        let parameter =
            found.ok_or_else(|| query_domain("no finite graph parameter was proved"))?;
        let base = curve.point_at(&parameter, dec)?;
        let across = self.direction().cross(&self.data.chord);
        let residual = point.minus(&base).dot(&across);
        let sign = exact_sign(&residual, dec)?;
        if sign == Sign::Zero {
            return Ok(Sign::Zero);
        }
        let tangent = curve.first_at(&parameter, dec)?;
        if exact_sign(&tangent.dot(&self.data.chord), dec)? != Sign::Positive {
            return Err(query_domain(
                "the endpoint graph chart has no off-surface side proof",
            ));
        }
        Ok(match sign {
            Sign::Positive => Sign::Negative,
            Sign::Negative => Sign::Positive,
            Sign::Zero => unreachable!("incidence handled above"),
        })
    }

    /// Exact rigid transport of the carrier and its retained embedding proof.
    pub fn transformed(&self, pose: &Pose) -> Self {
        self.mapped(&Isometry::from(pose))
    }

    pub(crate) fn mapped(&self, map: &Isometry) -> Self {
        Self {
            data: Arc::new(Data {
                controls: self
                    .controls()
                    .iter()
                    .map(|point| map.apply_point(point))
                    .collect(),
                direction: map.apply_vector(self.direction()),
                axis_sq: self.data.axis_sq.clone(),
                chord: map.apply_vector(&self.data.chord),
                chord_sq: self.data.chord_sq.clone(),
                projection: self.data.projection.clone(),
                carrier: self.carrier().mapped(map),
                placed: Default::default(),
            }),
        }
    }

    /// Positive retained-definition identity for geometric query caches.
    pub fn shares_definition_nodes(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.data, &other.data)
    }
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
            "a finite Bezier query needs an exact geometric decision",
        )),
        Outcome::NotExact(error) => Err(Refusal::from(error)),
        Outcome::Refused(error) => Err(error),
    }
}

fn query_domain(detail: &str) -> Refusal {
    Refusal::new("shapes.bezier-extrusion-domain", detail)
}

fn in_unit(value: &Real, dec: &mut Decider) -> Result<bool, Refusal> {
    Ok(exact_sign(value, dec)? != Sign::Negative
        && exact_sign(&(&Real::one() - value), dec)? != Sign::Negative)
}
