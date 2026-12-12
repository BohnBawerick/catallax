//! Interior witnesses of a rational patch face from a section arc on it: a
//! straight step in the patch's own parameters to a rational point, kept
//! clear of the boundary by certified parameter boxes of the section arcs.

use super::bezier::{Straight, ends_search, swept};
use crate::geometry::natural_ends;
use catallax_numbers::{Ball, Decider, Rational, Real, Refusal, StrictSign};
use catallax_shapes::{
    Curve, CurveId, Point3, RationalPatch, SplineBoundary, SplineSupport, Surface, SurfaceId,
    Vector3,
};
use catallax_topology::{EdgeId, Model};

/// What a step from a section arc found.
pub(crate) enum ChartProbe {
    /// The exact probe must decide.
    Declined,
    /// The chart rejected this step. The exact probe takes another path and
    /// is asked next, at the same step.
    Blocked,
    /// A rational point of the patch strictly left of the source arc.
    Found(Point3),
}

fn dyadic(value: &Rational, digits: i64) -> Rational {
    Rational::from_integer(value.mul_pow2(digits).floor()).mul_pow2(-digits)
}

fn on_patch(branch: &catallax_shapes::PatchSectionBranch, patch: &RationalPatch) -> bool {
    matches!(branch.charts(), [chart] if chart.shares_definition_nodes(patch))
}

/// A rational point of the patch reached from `p` on the source arc by a
/// straight path in the patch's parameters that leaves the arc to its left
/// and meets no barrier after its start.
pub(crate) fn probe(
    model: &Model,
    (surface_id, surface): (SurfaceId, &Surface),
    (p, source): (&Point3, CurveId),
    left: &Vector3,
    step: &Real,
    barriers: &[EdgeId],
    dec: &mut Decider,
) -> Result<ChartProbe, Refusal> {
    let Surface::BSpline(SplineSupport::RationalPatch(patch)) = surface else {
        return Ok(ChartProbe::Declined);
    };
    let source_curve = model.geom().curve(source);
    let Curve::PatchSection(branch) = source_curve else {
        return Ok(ChartProbe::Declined);
    };
    if !on_patch(branch, patch) {
        return Ok(ChartProbe::Declined);
    }
    let carrier = patch.carrier();
    // Every barrier is a boundary row of the patch, which a path ending
    // strictly inside the parameter rectangle never meets after its start,
    // or a section arc in this patch's parameters.
    let mut sections = Vec::new();
    for &edge in barriers {
        match model.geom().curve(model.edge(edge).curve) {
            Curve::BSpline(row)
                if [
                    SplineBoundary::UMin,
                    SplineBoundary::UMax,
                    SplineBoundary::VMin,
                    SplineBoundary::VMax,
                ]
                .into_iter()
                .any(|side| row.is_boundary_of(carrier, side)) => {}
            Curve::BSpline(_)
                if crate::curve_pair::PatchWalls::is_row(
                    model,
                    surface_id,
                    model.edge(edge).curve,
                ) => {}
            Curve::PatchSection(other) if on_patch(other, patch) => sections.push(edge),
            _ => return Ok(ChartProbe::Declined),
        }
    }
    let bits = dec.policy().max_precision_bits.min(128);
    if bits == 0 {
        return Ok(ChartProbe::Declined);
    }
    let Some((_, at)) = branch.parameters_of(p, dec)? else {
        return Ok(ChartProbe::Declined);
    };
    let at = [
        dec.enclose_budgeted_at(&at[0], bits)?,
        dec.enclose_budgeted_at(&at[1], bits)?,
    ];
    // One knot rectangle holds the start, and the end with it.
    let knots = carrier.knots();
    let mut spans = carrier.span_indices().filter(|span| {
        (0..2).all(|axis| {
            at[axis].lo() >= knots[axis][span[axis]] && at[axis].hi() <= knots[axis][span[axis] + 1]
        })
    });
    let (Some(span), None) = (spans.next(), spans.next()) else {
        return Ok(ChartProbe::Declined);
    };
    let homogeneous = carrier.span_polynomials(span, dec)?;
    if homogeneous
        .iter()
        .any(|coordinate| coordinate.rational().is_none())
    {
        return Ok(ChartProbe::Declined);
    }
    // The patch's two parameter derivatives at the start.
    let weight = homogeneous[3].eval_ball(&at, dec)?;
    let mut derivatives: [Vec<Ball>; 2] = [Vec::new(), Vec::new()];
    for (axis, derivative) in derivatives.iter_mut().enumerate() {
        let weight_slope = homogeneous[3].partial(axis).eval_ball(&at, dec)?;
        for coordinate in &homogeneous[..3] {
            let value = coordinate.eval_ball(&at, dec)?;
            let slope = coordinate.partial(axis).eval_ball(&at, dec)?;
            let Some(quotient) =
                (&(&slope * &weight) - &(&value * &weight_slope)).checked_div(&(&weight * &weight))
            else {
                return Ok(ChartProbe::Declined);
            };
            derivative.push(quotient);
        }
    }
    let left = [
        dec.enclose_budgeted_at(&left.x, bits)?,
        dec.enclose_budgeted_at(&left.y, bits)?,
        dec.enclose_budgeted_at(&left.z, bits)?,
    ];
    let dot = |a: &[Ball], b: &[Ball]| &(&(&a[0] * &b[0]) + &(&a[1] * &b[1])) + &(&a[2] * &b[2]);
    let [du, dv] = &derivatives;
    let (a, b, c) = (dot(du, du), dot(du, dv), dot(dv, dv));
    let (u, v) = (dot(du, &left), dot(dv, &left));
    let determinant = &(&a * &c) - &(&b * &b);
    let step = dec.enclose_budgeted_at(step, bits)?;
    let (Some(first), Some(second)) = (
        (&(&(&c * &u) - &(&b * &v)) * &step).checked_div(&determinant),
        (&(&(&a * &v) - &(&b * &u)) * &step).checked_div(&determinant),
    ) else {
        return Ok(ChartProbe::Declined);
    };
    // The end is a dyadic point near the step's own, fine against the step.
    let moves = [first.mid(), second.mid()];
    let reach = moves[0].abs().max(moves[1].abs());
    if reach.is_zero() {
        return Ok(ChartProbe::Declined);
    }
    // The grid follows the step however small the parameter domain is. A
    // grid finer than the start's own enclosure would mean nothing.
    let mut digits = 8_i64;
    while Rational::one().mul_pow2(-digits) > reach.mul_pow2(-6) {
        digits += 4;
        if digits > i64::from(bits) {
            return Ok(ChartProbe::Declined);
        }
    }
    let target = std::array::from_fn(|axis| at[axis].mid() + moves[axis].clone());
    let to = target.each_ref().map(|value| dyadic(value, digits));
    let domain = patch.domain();
    let leaves_rectangle = |end: &[Rational; 2]| {
        (0..2).any(|axis| {
            end[axis] <= domain[axis][0]
                || end[axis] >= domain[axis][1]
                || end[axis] < knots[axis][span[axis]]
                || end[axis] > knots[axis][span[axis] + 1]
        })
    };
    if leaves_rectangle(&to) {
        return Ok(if leaves_rectangle(&target) {
            ChartProbe::Blocked
        } else {
            ChartProbe::Declined
        });
    }
    let along: [Ball; 2] =
        std::array::from_fn(|axis| &Ball::from_rational(&to[axis], bits) - &at[axis]);
    // The path leaves the arc to its left.
    let velocity: Vec<Ball> = (0..3)
        .map(|axis| &(&du[axis] * &along[0]) + &(&dv[axis] * &along[1]))
        .collect();
    match dot(&velocity, &left).sign() {
        Some(StrictSign::Positive) => {}
        Some(StrictSign::Negative) => return Ok(ChartProbe::Blocked),
        None => return Ok(ChartProbe::Declined),
    }
    let path = Straight {
        origin: at,
        across: [-&along[1], along[0].clone()],
        along,
    };
    for edge in sections {
        let curve = model.edge(edge).curve;
        let on_source = curve == source || model.geom().curve(curve).same_definition(source_curve);
        let (from, to) = natural_ends(model, edge);
        let traced = catallax_intersect::trace(model.geom(), curve, from, to, dec)?;
        if !traced.marks.is_empty() {
            return Ok(ChartProbe::Declined);
        }
        let clear = swept(
            traced.value.pieces(),
            &path,
            bits,
            |piece, dec| {
                if on_source {
                    piece.section_parameter_of(p, dec)
                } else {
                    Ok(None)
                }
            },
            |piece, t, order, dec| match piece.section_parameters(t, order, dec) {
                Ok(jets) => Ok(jets),
                Err(refusal) if ends_search(&refusal) => Err(refusal),
                Err(_) => Ok(None),
            },
            dec,
        )?;
        match clear {
            Some(false) => {}
            Some(true) => return Ok(ChartProbe::Blocked),
            None => return Ok(ChartProbe::Declined),
        }
    }
    // The patch keeps the end with its parameters, so that placing it on the
    // face afterwards solves nothing.
    Ok(ChartProbe::Found(patch.point_kept(span, &to, dec)?))
}
