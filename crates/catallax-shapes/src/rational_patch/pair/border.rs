//! Complete border meetings of a narrow class of rational extrusions.

use super::*;
use net::{add, cross, mul, sub};

type V3 = [Rational; 3];

fn declined() -> Refusal {
    Refusal::new(
        "intersect.spline-pair-border-unproven",
        "no complete straight border was proved",
    )
}

pub(super) fn prove(
    atlases: [&RationalAtlas; 2],
    ctx: &Context,
    dec: &Decider,
) -> Option<AtlasPairMeeting> {
    let sources = atlases.map(RationalAtlas::source);
    if !catallax_numbers::operation_budget_active()
        || atlases
            .iter()
            .any(|atlas| atlas.periodic_u() || atlas.periodic_v())
        || sources
            .iter()
            .any(|s| s.degrees() != [2, 1] || s.control_count() != [3, 2])
    {
        return None;
    }
    catallax_numbers::capped_attempt(|| {
        catallax_numbers::cap_attempt(100_000);
        let mut proof = Decider::new(*dec.policy());
        proof.set_deadline(dec.deadline());
        certify(sources, &ctx.sides, &mut proof)
    })
    .ok()
}

fn delta(a: &Point3, b: &Point3, dec: &mut Decider) -> Result<V3, Refusal> {
    let [a0, a1, a2] = a.rational_components().ok_or_else(declined)?;
    let [b0, b1, b2] = b.rational_components().ok_or_else(declined)?;
    Ok([sub(a0, b0, dec)?, sub(a1, b1, dec)?, sub(a2, b2, dec)?])
}

fn dot(a: &V3, b: &V3, dec: &mut Decider) -> Result<Rational, Refusal> {
    let mut result = Rational::zero();
    for (a, b) in a.iter().zip(b) {
        result = add(&result, &mul(a, b, dec)?, dec)?;
    }
    Ok(result)
}

fn same(a: &Point3, b: &Point3, dec: &mut Decider) -> Result<bool, Refusal> {
    Ok(delta(a, b, dec)?.iter().all(Rational::is_zero))
}

fn extrusion(source: &BSplineSurface, dec: &mut Decider) -> Result<V3, Refusal> {
    let points = source.controls();
    let direction = delta(&points[1], &points[0], dec)?;
    for (row, weights) in points
        .as_chunks::<2>()
        .0
        .iter()
        .zip(source.weights().as_chunks::<2>().0)
    {
        let a = weights[0].rational_ref().ok_or_else(declined)?;
        let b = weights[1].rational_ref().ok_or_else(declined)?;
        dec.reserve_uncounted_arithmetic(a, b, true)?;
        if a != b || delta(&row[1], &row[0], dec)? != direction {
            return Err(declined());
        }
    }
    Ok(direction)
}

fn corner<'a>(
    side: &'a Side,
    high_u: bool,
    high_v: bool,
    dec: &mut Decider,
) -> Result<&'a Cell, Refusal> {
    for span in &side.spans {
        dec.charge_traversal(1)?;
        if span.physical[usize::from(high_u)] && span.physical[2 + usize::from(high_v)] {
            return Ok(&span.root);
        }
    }
    Err(declined())
}

fn certify(
    sources: [&BSplineSurface; 2],
    sides: &[Side; 2],
    dec: &mut Decider,
) -> Result<AtlasPairMeeting, Refusal> {
    // One clamped span per direction, so this logical atlas covers the
    // entire tensor rectangle even if admission needed several charts.
    let [a, b] = sources.map(BSplineSurface::controls);
    for i in [0, 4] {
        for j in [0, 4] {
            let reversed = if same(&a[i], &b[j], dec)? && same(&a[i + 1], &b[j + 1], dec)? {
                false
            } else if same(&a[i], &b[j + 1], dec)? && same(&a[i + 1], &b[j], dec)? {
                true
            } else {
                continue;
            };
            // Test the same closed boxes as the cell search, starting with
            // the charts at the candidate endpoint, not every chart pair.
            let left = corner(&sides[0], i == 4, false, dec)?;
            let right = corner(&sides[1], j == 4, reversed, dec)?;
            if net::disjoint(&left.bbox, &right.bbox, dec)? {
                continue;
            }
            let [da, db] = [extrusion(sources[0], dec)?, extrusion(sources[1], dec)?];
            // Project the middle controls' difference normal to the ruling.
            // Since the other column is a translation along that ruling,
            // testing one control per row proves the whole signed hull.
            let across = delta(&a[2], &b[2], dec)?;
            let normal = cross(&da, &cross(&across, &da, dec)?, dec)?;
            for (points, edge, side) in [(a, i, Sign::Positive), (b, j, Sign::Negative)] {
                for row in [0, 2, 4].into_iter().filter(|&row| row != edge) {
                    if dot(&normal, &delta(&points[row], &a[i], dec)?, dec)?.sign() != side {
                        return Err(declined());
                    }
                }
            }
            // Positive Bernstein weights make the signs strict away from
            // the matched row. The meeting is therefore the entire row and
            // nothing else. Along it the native normals are positive multiples
            // of (middle - edge) × ruling, negated at the high-u edge.
            let na = cross(&delta(&a[2], &a[i], dec)?, &da, dec)?;
            let nb = cross(&delta(&b[2], &b[j], dec)?, &db, dec)?;
            let orientation = dot(&cross(&na, &nb, dec)?, &da, dec)?.sign();
            let crossing = orientation != Sign::Zero;
            let mut ends = [a[i].clone(), a[i + 1].clone()];
            if crossing && ((orientation == Sign::Negative) ^ ((i == 4) != (j == 4))) {
                ends.reverse();
            }
            let [lo, hi] = [Rational::zero(), Rational::one()];
            let curve = BSplineCurve::new(
                1,
                vec![lo.clone(), lo, hi.clone(), hi],
                Vec::from(ends),
                vec![Real::one(); 2],
                dec,
            )?;
            return Ok(AtlasPairMeeting::StraightBorder { curve, crossing });
        }
    }
    Err(declined())
}
