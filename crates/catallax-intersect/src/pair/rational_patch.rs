//! Complete finite analytic sections from the checked rational chart definition.

use super::{Contact, CurveForm, Plan, Spec};
use crate::math::sign;
use catallax_numbers::{Decider, Real, Refusal, Sign};
use catallax_shapes::{
    AtlasPairMeeting, BSplineCurve, PatchSectionBranch, RationalAtlas, RationalPatch,
    SectionSurface, Surface,
};

mod circular_section;

fn reversed(curve: &BSplineCurve, dec: &mut Decider) -> Result<BSplineCurve, Refusal> {
    let mut controls = curve.controls().cloned().collect::<Vec<_>>();
    let mut weights = curve.weights().cloned().collect::<Vec<_>>();
    controls.reverse();
    weights.reverse();
    let [lo, hi] = curve.domain();
    let sum = lo + hi;
    let knots = curve.knots().iter().rev().map(|knot| &sum - knot).collect();
    // The reversed curve is the same patch rows, met in the other direction.
    let rows = curve.rows().iter().map(|row| row.reflected(&sum)).collect();
    Ok(BSplineCurve::new(curve.degree(), knots, controls, weights, dec)?.with_rows(rows))
}

/// Sections by a plane, cylinder or sphere. With `swap` false the analytic
/// surface is the pair's first surface.
pub(super) fn section(
    surface: &SectionSurface,
    patch: &RationalPatch,
    swap: bool,
    dec: &mut Decider,
) -> Result<Plan, Refusal> {
    let section = match patch.sections(surface, dec) {
        Ok(section) => section,
        Err(reason) => {
            if let Some(plane) = surface.plane_at_cell_search_limit(&reason)
                && let Some(circle) = circular_section::prove(plane, patch, swap, dec)
            {
                return Ok(Plan::form(circle, Contact::Crossing));
            }
            return Err(reason);
        }
    };
    let mut plan = Plan::empty();
    plan.points.extend_from_slice(section.points());
    push_branches(&mut plan, section.branches(), swap, dec)?;
    let known: Vec<_> = section
        .curve_middles()
        .iter()
        .map(|middle| middle.clone().map(|at| (patch, at, None)))
        .collect();
    rational_curves(
        plan,
        surface,
        &Surface::BSpline(patch.clone().into()),
        section.curves(),
        &known,
        swap,
        dec,
    )
}

/// Where a section curve's chart parameters are known: the chart, its
/// parameters, and the curve parameter there, or the curve's middle.
type Known<'a> = Option<(&'a RationalPatch, [Real; 2], Option<Real>)>;

fn rational_curves<'a>(
    mut plan: Plan,
    surface: &SectionSurface,
    patch: &Surface,
    curves: impl Iterator<Item = (&'a BSplineCurve, bool)>,
    // Per curve, a chart point the section knows on it: its normal then
    // needs no point inverse.
    known: &[Known<'_>],
    swap: bool,
    dec: &mut Decider,
) -> Result<Plan, Refusal> {
    let carrier = surface.surface();
    for (index, (curve, crossing)) in curves.enumerate() {
        let [lo, hi] = curve.domain();
        let hint = known.get(index).and_then(Option::as_ref);
        let middle = hint
            .and_then(|(_, _, parameter)| parameter.clone())
            .unwrap_or_else(|| Real::from_rational((lo + hi).mul_pow2(-1)));
        let reverse = if crossing {
            let point = curve.point_at(&middle, dec)?;
            let normal = match hint {
                Some((chart, at, _)) => chart.normal_at_parameters(at, dec)?,
                None => patch.normal_at(&point, dec)?,
            };
            let analytic = carrier.normal_at(&point, dec)?;
            let along = if swap {
                normal.cross(&analytic)
            } else {
                analytic.cross(&normal)
            };
            let tangent = curve.first_at(&middle, dec)?;
            match sign(&tangent.dot(&along), dec)? {
                Sign::Positive => false,
                Sign::Negative => true,
                Sign::Zero => {
                    return Err(Refusal::new(
                        "intersect.rational-patch-section",
                        "a higher-order crossing has no certified pair-normal orientation",
                    ));
                }
            }
        } else {
            swap
        };
        let curve = if reverse {
            reversed(curve, dec)?
        } else {
            curve.clone()
        };
        plan.curves.push(Spec {
            form: CurveForm::BSpline(curve),
            witness: None,
            contact: if crossing {
                Contact::Crossing
            } else {
                Contact::Tangent
            },
            singular: Vec::new(),
        });
    }
    if plan.curves.is_empty() && plan.points.is_empty() {
        Ok(Plan::disjoint())
    } else {
        Ok(plan)
    }
}

/// Oriented exact branches: the first surface's normal cross the second's.
pub(super) fn push_branches(
    plan: &mut Plan,
    branches: &[PatchSectionBranch],
    swap: bool,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    for branch in branches {
        let branch = if branch.follows_surface_first(dec)? != swap {
            branch.clone()
        } else {
            branch.reversed()
        };
        plan.curves.push(Spec {
            form: CurveForm::PatchSection(branch),
            witness: None,
            contact: Contact::Crossing,
            singular: Vec::new(),
        });
    }
    Ok(())
}

/// Sections of a joined atlas face, retaining finite rational components,
/// cell-cover branches and isolated contacts.
pub(super) fn atlas(
    surface: &SectionSurface,
    atlas: &RationalAtlas,
    swap: bool,
    dec: &mut Decider,
) -> Result<Plan, Refusal> {
    let section = atlas.sections(surface, dec)?;
    let mut plan = Plan::empty();
    plan.points.extend_from_slice(section.points());
    push_branches(&mut plan, section.branches(), swap, dec)?;
    // A curve found as chart rows is at a known chart point at parameter 1/2.
    let half = Real::from_rational(catallax_numbers::Rational::from_ratio(1, 2).expect("nonzero"));
    let known: Vec<_> = section
        .curve_middles()
        .iter()
        .map(|middle| {
            middle
                .clone()
                .map(|(chart, at)| (atlas.charts()[chart].patch(), at, Some(half.clone())))
        })
        .collect();
    rational_curves(
        plan,
        surface,
        &Surface::BSpline(atlas.clone().into()),
        section.curves(),
        &known,
        swap,
        dec,
    )
}

pub(super) fn atlas_pair(
    first: &RationalAtlas,
    second: &RationalAtlas,
    dec: &mut Decider,
) -> Result<Plan, Refusal> {
    let meeting = match first.patch_meeting_with_border(second, dec) {
        Ok(AtlasPairMeeting::Cells(meeting)) => meeting,
        Ok(AtlasPairMeeting::StraightBorder(curve)) => {
            return Ok(Plan::form(CurveForm::BSpline(curve), Contact::Crossing));
        }
        Ok(AtlasPairMeeting::Touch { point, .. }) => return Ok(Plan::point(point)),
        // The exact pair search needs rational coefficients. Atlases with
        // algebraic ones can still be proved apart by their chart hulls.
        Err(refusal) if refusal.code == "intersect.spline-pair-irrational" => {
            return if first.proves_apart_from(second, dec)? {
                Ok(Plan::disjoint())
            } else {
                Err(refusal)
            };
        }
        Err(refusal) => return Err(refusal),
    };
    let mut plan = Plan::empty();
    for index in 0..meeting.branches().len() {
        let curve = meeting.curve_branch(index, dec)?;
        let mut singular = Vec::new();
        if !curve.is_closed() {
            for point in curve.endpoints() {
                singular.push(plan.points.len());
                plan.points.push(point);
            }
        }
        plan.curves.push(Spec {
            form: CurveForm::PatchPair(curve),
            witness: None,
            contact: Contact::Crossing,
            singular,
        });
    }
    if plan.curves.is_empty() {
        Ok(Plan::disjoint())
    } else {
        Ok(plan)
    }
}
