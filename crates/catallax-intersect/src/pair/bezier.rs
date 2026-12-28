//! Exact sections of finite polynomial extrusion carriers by planes normal
//! to their generators, by planes that hold the generator direction, and by
//! each other where their generators are parallel.

use super::{Contact, CurveForm, Plan, Spec};
use crate::bezier_curve::pair::seen_along;
use catallax_numbers::{
    Decider, Outcome, Rational, Real, RealPoly, Refusal, Sign, StrictSign, ZeroProof,
};
use catallax_shapes::{BSplineCurve, BezierExtrusion, Plane, Surface};

fn sign(value: &Real, dec: &mut Decider) -> Result<Sign, Refusal> {
    match dec.sign(value) {
        Outcome::Proven(StrictSign::Positive) => Ok(Sign::Positive),
        Outcome::Proven(StrictSign::Negative) => Ok(Sign::Negative),
        Outcome::ProvenCoincident(p) if p.proof != ZeroProof::SeparationBound => Ok(Sign::Zero),
        Outcome::ProvenCoincident(_) => Err(Refusal::new(
            "numbers.geometric-gap-unproven",
            "a finite Bezier section needs an exact incidence decision",
        )),
        Outcome::NotExact(error) => Err(Refusal::from(error)),
        Outcome::Refused(error) => Err(error),
    }
}

enum Hull {
    Separated,
    Contact,
    Unproved,
}

fn hull(rows: &[Vec<Real>; 2], dec: &mut Decider) -> Result<Hull, Refusal> {
    let sides: [Vec<_>; 2] = [
        rows[0]
            .iter()
            .map(|value| sign(value, dec))
            .collect::<Result<_, _>>()?,
        rows[1]
            .iter()
            .map(|value| sign(value, dec))
            .collect::<Result<_, _>>()?,
    ];
    let last = rows[0].len() - 1;
    let corners = [sides[0][0], sides[0][last], sides[1][0], sides[1][last]];
    let side = corners[0];
    // These are actual patch points. A zero or opposite corner prevents a
    // complete separation proof, so genuine sections do not exhaust the budget.
    if side == Sign::Zero || corners.iter().any(|corner| *corner != side) {
        return Ok(Hull::Contact);
    }
    Ok(
        if sides
            .iter()
            .flatten()
            .all(|s| *s == Sign::Zero || *s == side)
        {
            Hull::Separated
        } else {
            Hull::Unproved
        },
    )
}

fn split_row(values: &[Real]) -> [Vec<Real>; 2] {
    let mut row = values.to_vec();
    let mut left = vec![row[0].clone()];
    let mut right = vec![row.last().unwrap().clone()];
    for count in (1..row.len()).rev() {
        for i in 0..count {
            row[i] = (&row[i] + &row[i + 1]) / Real::from_i64(2);
        }
        left.push(row[0].clone());
        right.push(row[count - 1].clone());
    }
    right.reverse();
    [left, right]
}

fn subdivided_separation(
    plane: &Plane,
    support: &BezierExtrusion,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let lower: Vec<_> = support
        .controls()
        .iter()
        .map(|point| point.minus(&plane.origin).dot(&plane.normal))
        .collect();
    let shift = support.direction().dot(&plane.normal);
    let upper = lower.iter().map(|value| value + &shift).collect();
    let mut pending = vec![([lower, upper], 0)];
    let mut cells = 0;
    while let Some((rows, depth)) = pending.pop() {
        dec.check_deadline()?;
        cells += 1;
        if cells > 4096 {
            return Ok(false);
        }
        match hull(&rows, dec)? {
            Hull::Separated => continue,
            Hull::Contact => return Ok(false),
            Hull::Unproved => {
                if depth >= 48 {
                    return Ok(false);
                }
                let [a, b] = split_row(&rows[0]);
                let [c, d] = split_row(&rows[1]);
                pending.push(([b, d], depth + 1));
                pending.push(([a, c], depth + 1));
            }
        }
    }
    Ok(true)
}

pub(super) fn plane(
    plane: &Plane,
    support: &BezierExtrusion,
    swap: bool,
    dec: &mut Decider,
) -> Result<Plan, Refusal> {
    let direction = support.direction();
    let mut sides = Vec::with_capacity(support.controls().len() * 2);
    for point in support
        .controls()
        .iter()
        .flat_map(|p| [p.clone(), p.plus(direction)])
    {
        sides.push(sign(&point.minus(&plane.origin).dot(&plane.normal), dec)?);
    }
    // Every point has a positive Bernstein weight at some corner. Strict
    // corner values and weakly same-sided controls exclude the whole patch.
    if let Some(side) = sides.iter().copied().find(|s| *s != Sign::Zero)
        && sides.iter().all(|s| *s == Sign::Zero || *s == side)
        && [0, 1, sides.len() - 2, sides.len() - 1]
            .into_iter()
            .all(|i| sides[i] == side)
    {
        return Ok(Plan::disjoint());
    }
    if sign(&plane.normal.cross(direction).norm_squared(), dec)? != Sign::Zero {
        if subdivided_separation(plane, support, dec)? {
            return Ok(Plan::disjoint());
        }
        // Only where the separation proof above does not settle the pair, so
        // that every pair it settled keeps its answer and its work.
        if sign(&plane.normal.dot(direction), dec)? == Sign::Zero {
            let equation = Surface::Plane(plane.clone())
                .implicit()
                .expect("a plane has an equation");
            return generators(&equation, support, swap, dec);
        }
        return Err(Refusal::new(
            "intersect.bezier-plane-oblique",
            "Bezier extrusion sections currently require a plane normal to the generators",
        ));
    }
    let denominator = plane.normal.dot(direction);
    let parameter = &plane
        .origin
        .minus(&support.controls()[0])
        .dot(&plane.normal)
        / &denominator;
    if sign(&parameter, dec)? == Sign::Negative
        || sign(&(&Real::one() - &parameter), dec)? == Sign::Negative
    {
        return Ok(Plan::disjoint());
    }
    let offset = direction.scaled(&parameter);
    let mut controls: Vec<_> = support.controls().iter().map(|p| p.plus(&offset)).collect();
    if (sign(&denominator, dec)? == Sign::Negative) != swap {
        controls.reverse();
    }
    let lower = support.lower_edge();
    let curve = BSplineCurve::new(
        lower.degree(),
        lower.knots().to_vec(),
        controls,
        vec![Real::one(); lower.control_count()],
        dec,
    )?;
    Ok(Plan::form(CurveForm::BSpline(curve), Contact::Crossing))
}

/// A cylinder, circular or elliptic, whose axis runs along the generators.
pub(super) fn cylinder(
    surface: &Surface,
    support: &BezierExtrusion,
    swap: bool,
    dec: &mut Decider,
) -> Result<Plan, Refusal> {
    let axis = match surface {
        Surface::Cylinder(cylinder) => &cylinder.axis,
        Surface::EllipticCylinder(cylinder) => &cylinder.axis,
        _ => return Err(super::refused_pair()),
    };
    if sign(&axis.cross(support.direction()).norm_squared(), dec)? != Sign::Zero {
        return Err(super::refused_pair());
    }
    let equation = surface.implicit().expect("a cylinder has an equation");
    generators(&equation, support, swap, dec)
}

/// The section by a surface that holds the generator direction `d` at each of
/// its points: the generators through the profile points `C(s)`, `s` in
/// `[0, 1]`, where `f(s)`, the surface's equation at `C(s)`, vanishes.
/// A simple root is a crossing. The equation's gradient `n` is the surface's
/// natural normal, and `n . d = 0`. The extrusion's is `C'(s) x d`, so along
/// the generator the first normal crossed with the second is `-f'(s) d` with
/// the surface first; a multiple root is a tangent contact along the whole
/// generator.
fn generators(
    equation: &RealPoly,
    support: &BezierExtrusion,
    swap: bool,
    dec: &mut Decider,
) -> Result<Plan, Refusal> {
    let lower = support.lower_edge();
    let distance = crate::bezier_curve::along(equation, &lower, dec)?;
    if distance.total_degree(dec)?.is_none() {
        return Err(Refusal::new(
            "intersect.bezier-plane-coincident",
            "a straight extrusion profile in the plane makes the surfaces coincide",
        ));
    }
    let slope = distance.partial(0);
    let mut plan = Plan::empty();
    for root in distance.unit_roots(dec)? {
        let (contact, forward) = match sign(&slope.eval_real(std::slice::from_ref(&root)), dec)? {
            Sign::Zero => (Contact::Tangent, true),
            side => (Contact::Crossing, (side == Sign::Positive) == swap),
        };
        let dir = if forward {
            support.direction().clone()
        } else {
            support.direction().scaled(&Real::from_i64(-1))
        };
        plan.curves.push(Spec {
            form: CurveForm::Line {
                origin: lower.point_at(&root, dec)?,
                dir,
            },
            witness: None,
            contact,
            singular: Vec::new(),
        });
    }
    Ok(if plan.curves.is_empty() {
        Plan::disjoint()
    } else {
        plan
    })
}

/// Two walls with parallel generators: the generators through the common
/// points of their profiles, seen along the generators. A pair whose profiles
/// run along part of one curve shares a patch of surface, which neither carrier
/// is; a caller gives such walls one carrier first.
pub(super) fn walls(
    a: &BezierExtrusion,
    b: &BezierExtrusion,
    dec: &mut Decider,
) -> Result<Plan, Refusal> {
    let (along, other) = (a.direction(), b.direction());
    if sign(&along.cross(other).norm_squared(), dec)? != Sign::Zero {
        return Err(super::refused_pair());
    }
    let square = along.norm_squared();
    let base = &b.controls()[0].minus(&a.controls()[0]).dot(along) / &square;
    let rise = &other.dot(along) / &square;
    let top = &base + &rise;
    let same_way = sign(&rise, dec)? == Sign::Positive;
    let (low, high) = if same_way { (base, top) } else { (top, base) };
    let gaps = [sign(&(&Real::one() - &low), dec)?, sign(&high, dec)?];
    if gaps.contains(&Sign::Negative) {
        return Ok(Plan::disjoint());
    }
    let (seen, about) = seen_along(along, [a.controls(), b.controls()], dec)?;
    let meetings = seen.meetings(dec)?;
    if let Some(stretch) = meetings.stretch {
        let unit = [Rational::zero(), Rational::one()];
        let whole = stretch
            .iter()
            .all(|ends| unit.iter().all(|end| ends.contains(end)));
        if whole
            && sign(&low, dec)? == Sign::Zero
            && sign(&(&Real::one() - &high), dec)? == Sign::Zero
        {
            return Ok(Plan::coincident(
                (stretch[1][0] < stretch[1][1]) == same_way,
            ));
        }
        return Err(Refusal::new(
            "intersect.bezier-wall-overlap",
            "two spline walls run along part of one curve and have no common carrier",
        ));
    }
    let touching = gaps.contains(&Sign::Zero);
    let level = if gaps[1] == Sign::Zero {
        Real::zero()
    } else {
        Real::one()
    };
    let lower = a.lower_edge();
    let mut plan = Plan::empty();
    for meeting in meetings.points {
        let origin = lower.point_at(&meeting.at[0], dec)?;
        lower.keep_unique_point(&origin, &meeting.at[0], dec);
        if touching {
            // Only the end of one wall is at the other's.
            plan.points.push(origin.plus(&along.scaled(&level)));
            continue;
        }
        // The first normal is C'(s) x d and the second D'(t) x k d, so the first
        // crossed with the second is k (d . (C' x D')) d.
        let forward = match meeting.turn {
            Sign::Zero => true,
            turn => ((turn == Sign::Positive) == about) == same_way,
        };
        plan.curves.push(Spec {
            form: CurveForm::Line {
                origin,
                dir: if forward {
                    along.clone()
                } else {
                    along.scaled(&Real::from_i64(-1))
                },
            },
            witness: None,
            contact: meeting.contact,
            singular: Vec::new(),
        });
    }
    Ok(if plan.curves.is_empty() && plan.points.is_empty() {
        Plan::disjoint()
    } else {
        plan
    })
}

/// The plan of [`walls`] with each line cut to the stretch that both walls reach,
/// as a spline of degree one. A wall's own section is a line that the faces on it
/// end, but a patch is finite, and so is every curve on it.
pub(super) fn within_both(
    mut plan: Plan,
    a: &BezierExtrusion,
    b: &BezierExtrusion,
    dec: &mut Decider,
) -> Result<Plan, Refusal> {
    let along = a.direction();
    let square = along.norm_squared();
    let base = &b.controls()[0].minus(&a.controls()[0]).dot(along) / &square;
    let top = &base + &(&b.direction().dot(along) / &square);
    let (mut low, mut high) = (Real::zero(), Real::one());
    let (from, to) = if sign(&(&top - &base), dec)? == Sign::Positive {
        (base, top)
    } else {
        (top, base)
    };
    if sign(&from, dec)? == Sign::Positive {
        low = from;
    }
    if sign(&(&Real::one() - &to), dec)? == Sign::Positive {
        high = to;
    }
    for spec in &mut plan.curves {
        // Each line starts on the first wall's lower edge.
        let CurveForm::Line { origin, dir } = &spec.form else {
            continue;
        };
        let mut ends = [&low, &high].map(|height| origin.plus(&along.scaled(height)));
        if sign(&dir.dot(along), dec)? == Sign::Negative {
            ends.reverse();
        }
        let knots = [0, 0, 1, 1].map(Rational::from_i64).to_vec();
        spec.form = CurveForm::BSpline(BSplineCurve::new(
            1,
            knots,
            ends.to_vec(),
            vec![Real::one(); 2],
            dec,
        )?);
    }
    Ok(plan)
}
