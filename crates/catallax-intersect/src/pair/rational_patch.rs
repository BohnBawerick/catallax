//! Complete finite analytic sections from the checked rational chart definition.

use super::{Contact, CurveForm, Plan, Spec};
use crate::math::sign;
use catallax_numbers::{Decider, Real, Refusal, Sign};
use catallax_shapes::{
    AtlasPairMeeting, BSplineCurve, BezierExtrusion, PatchSectionBranch, RationalAtlas,
    RationalPatch, SectionSurface, Surface,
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
    BSplineCurve::new(curve.degree(), knots, controls, weights, dec)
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
        .map(|middle| middle.as_ref().map(|at| (patch, at)))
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

fn rational_curves<'a>(
    mut plan: Plan,
    surface: &SectionSurface,
    patch: &Surface,
    curves: impl Iterator<Item = (&'a BSplineCurve, bool)>,
    // Per curve, the chart and its parameters at the curve's middle point
    // where the section knows them: its normal then needs no point inverse.
    known: &[Option<(&RationalPatch, &[Real; 2])>],
    swap: bool,
    dec: &mut Decider,
) -> Result<Plan, Refusal> {
    let carrier = surface.surface();
    for (index, (curve, crossing)) in curves.enumerate() {
        let [lo, hi] = curve.domain();
        let middle = Real::from_rational((lo + hi).mul_pow2(-1));
        let reverse = if crossing {
            let point = curve.point_at(&middle, dec)?;
            let normal = match known.get(index).copied().flatten() {
                Some((chart, at)) => chart.normal_at_parameters(at, dec)?,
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
    let known: Vec<_> = section
        .curve_middles()
        .iter()
        .map(|middle| middle.as_ref().map(|(chart, at)| (chart, at)))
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

/// A Bezier extrusion's exact polynomial carrier, admitted as one joined
/// atlas face so that the exact atlas pair search can meet it. The carrier
/// and its parameters are unchanged, so its natural normal `C'(u) x d` is the
/// atlas normal and branch orientation needs no correction.
pub(super) fn extrusion_atlas(
    extrusion: &BezierExtrusion,
    dec: &mut Decider,
) -> Result<RationalAtlas, Refusal> {
    let mut atlases = RationalAtlas::partition_with_polynomial_bounds(
        extrusion.carrier().clone(),
        [false; 2],
        dec,
    )?;
    if atlases.len() != 1 {
        return Err(Refusal::new(
            "intersect.extrusion-atlas",
            "a Bezier extrusion's carrier must admit as one joined atlas face",
        ));
    }
    Ok(atlases.pop().expect("one atlas was checked"))
}

pub(super) fn atlas_pair(
    first: &RationalAtlas,
    second: &RationalAtlas,
    dec: &mut Decider,
) -> Result<Plan, Refusal> {
    let meeting = match first.patch_meeting_with_border(second, dec)? {
        AtlasPairMeeting::Cells(meeting) => meeting,
        AtlasPairMeeting::StraightBorder(curve) => {
            return Ok(Plan::form(CurveForm::BSpline(curve), Contact::Crossing));
        }
        AtlasPairMeeting::Touch { point, .. } => return Ok(Plan::point(point)),
    };
    meeting_plan(&meeting, false, dec)
}

/// An atlas face against a Bezier extrusion, in the pair's order. The cell
/// search runs on both faces' original tensor spans, with every certified
/// chart kept as cover and ownership authority: a smooth loft's side then
/// meets the extrusion in one arc per source span, not one per chart cell,
/// and each join is a border point of a source span.
pub(super) fn atlas_extrusion(
    atlas: &RationalAtlas,
    extrusion: &BezierExtrusion,
    swap: bool,
    dec: &mut Decider,
) -> Result<Plan, Refusal> {
    let other = extrusion_atlas(extrusion, dec)?;
    let meeting = if swap {
        other.patch_meeting_with_original_spans(atlas, dec)?
    } else {
        atlas.patch_meeting_with_original_spans(&other, dec)?
    };
    // Whole source spans are far too wide for one contraction: each branch
    // is refined once into parameter tubes.
    meeting_plan(&meeting, true, dec)
}

fn meeting_plan(
    meeting: &catallax_shapes::PatchPairIntersection,
    refine: bool,
    dec: &mut Decider,
) -> Result<Plan, Refusal> {
    let mut plan = Plan::empty();
    for index in 0..meeting.branches().len() {
        let curve = if refine {
            meeting.refined_curve_branch(index, dec)?
        } else {
            meeting.curve_branch(index, dec)?
        };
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
