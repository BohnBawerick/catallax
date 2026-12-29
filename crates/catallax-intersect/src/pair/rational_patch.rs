//! Complete finite analytic sections from the checked rational chart definition.

use super::{Contact, CurveForm, Plan, Spec};
use crate::math::sign;
use catallax_numbers::{Decider, Rational, Real, Refusal, Sign};
use catallax_shapes::{
    AtlasPairMeeting, BSplineCurve, BezierExtrusion, PatchSectionBranch, RationalAtlas,
    RationalPatch, SectionSurface, SplineBoundary, Surface,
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

/// A Bezier extrusion's exact polynomial carrier, admitted as one joined
/// atlas face so that the exact atlas pair search can meet it. The carrier
/// and its parameters are unchanged, so its natural normal `C'(u) x d` is the
/// atlas normal and branch orientation needs no correction.
pub(super) fn extrusion_atlas(
    extrusion: &BezierExtrusion,
    dec: &mut Decider,
) -> Result<RationalAtlas, Refusal> {
    extrusion.atlas(dec)?.ok_or_else(|| {
        Refusal::new(
            "intersect.extrusion-atlas",
            "a Bezier extrusion's carrier must admit as one joined atlas face",
        )
    })
}

/// Whether two splines are one curve by what defines them: one degree, the
/// same controls and weights, and knots at the same shares of their ranges,
/// read the same way or the other. `false` says only that they are not
/// written as one curve.
fn one_curve(a: &BSplineCurve, b: &BSplineCurve) -> bool {
    if a.degree() != b.degree() || a.control_count() != b.control_count() {
        return false;
    }
    // Each knot as a share of the curve's range, and each control with its
    // weight as rational numbers.
    let shares = |curve: &BSplineCurve| -> Option<Vec<Rational>> {
        let [low, high] = curve.domain();
        let long = high - low;
        (!long.is_zero()).then(|| {
            curve
                .knots()
                .iter()
                .map(|knot| &(knot - low) / &long)
                .collect()
        })
    };
    let points = |curve: &BSplineCurve| -> Option<Vec<[Rational; 4]>> {
        curve
            .controls()
            .zip(curve.weights())
            .map(|(point, weight)| {
                Some([
                    point.x.as_rational()?,
                    point.y.as_rational()?,
                    point.z.as_rational()?,
                    weight.as_rational()?,
                ])
            })
            .collect()
    };
    let (Some(knots), Some(other)) = (shares(a), shares(b)) else {
        return false;
    };
    let (Some(first), Some(second)) = (points(a), points(b)) else {
        return false;
    };
    let turned: Vec<Rational> = other
        .iter()
        .rev()
        .map(|share| &Rational::one() - share)
        .collect();
    knots == other && first == second || knots == turned && first.iter().eq(second.iter().rev())
}

/// A side of each of two patches that is one curve with the other's
/// ([`one_curve`]): two faces drawn to one edge, as a wall and the face it
/// is drawn from.
fn shared_border(first: &RationalPatch, second: &RationalPatch) -> Option<[SplineBoundary; 2]> {
    const SIDES: [SplineBoundary; 4] = [
        SplineBoundary::UMin,
        SplineBoundary::UMax,
        SplineBoundary::VMin,
        SplineBoundary::VMax,
    ];
    SIDES.into_iter().find_map(|a| {
        let one = first.boundary(a);
        SIDES
            .into_iter()
            .find(|b| one_curve(&one, &second.boundary(*b)))
            .map(|b| [a, b])
    })
}

/// Two single patches. Control nets that stay apart settle most pairs of one
/// body's copies. Two walls along one direction meet in straight lines, by
/// their profiles, as far as both patches reach. Two patches written with
/// one border curve meet along that border, which the cell search does not
/// certify: it refuses such a meeting, and where the border has several
/// spans it has no end of its own before it does, so the pair is refused
/// here with the search's own words. Any other pair takes the complete cell
/// search.
pub(super) fn patch_pair(
    first: &RationalPatch,
    second: &RationalPatch,
    dec: &mut Decider,
) -> Result<Plan, Refusal> {
    if first.proves_apart_from(second, dec)? {
        return Ok(Plan::disjoint());
    }
    if let (Some(a), Some(b)) = (
        BezierExtrusion::of_patch(first, dec)?,
        BezierExtrusion::of_patch(second, dec)?,
    ) {
        match super::bezier::walls(&a, &b, dec) {
            Err(refusal) if refusal.code == super::refused_pair().code => {}
            answer => return super::bezier::within_both(answer?, &a, &b, dec),
        }
    }
    if let Some(sides) = shared_border(first, second) {
        return Err(Refusal::new(
            "intersect.spline-pair-boundary-overlap",
            format!(
                "the meeting runs along a patch border: the {:?} side of the first patch and the {:?} side of the second are one curve, and no branch along a border is certified yet",
                sides[0], sides[1]
            ),
        ));
    }
    meeting_plan(&first.patch_meeting(second, dec)?, false, dec)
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
