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

/// Most work one attempt may charge: the two source spans' root cells, their
/// root exclusion and the border proof.
const BORDER_WORK: u64 = 250_000;

/// The shared straight border of two single-span rational extrusions, when
/// it is their whole meeting and they cross along it.
///
/// The attempt reads the faces as their original tensor spans, one cell
/// each, and reads no chart, so it does not depend on how many charts
/// admission cut them into. It asks the existing root exclusion about that
/// one pair first and proves the border only if the pair survives. Its
/// arithmetic is charged inside the cap, by the size of its numbers. Every
/// charge of a declined attempt goes back, and the caller's search starts
/// with the allowance it had.
pub(super) fn prove(atlases: [&RationalAtlas; 2], dec: &mut Decider) -> Option<BSplineCurve> {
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
        catallax_numbers::cap_attempt(BORDER_WORK);
        let first = root(sources[0], dec)?;
        let second = root(sources[1], dec)?;
        // A whole physical span leaves no border to a neighbour.
        if face::excluded_passing(&first, &second, |_, _| Vec::new(), dec)? {
            return Err(declined());
        }
        certify(sources, dec)
    })
    .ok()
}

/// One face as the root cell of its single tensor span, in the face's own
/// frame, with the position nets that root exclusion reads and nothing else.
///
/// No chart is read and no cover is checked again. Atlas admission cuts a
/// tensor span into a grid of charts and joins neighbours cut from the same
/// span without a further test. The one atlas of a nonperiodic source with a
/// single span is therefore that whole grid: the face is its whole tensor
/// rectangle, and all four borders are physical.
fn root(source: &BSplineSurface, dec: &mut Decider) -> Result<Cell, Refusal> {
    // One clamped span per direction, so its knot index is the degree.
    let homogeneous = source.rational_span_polynomials(source.degrees(), dec)?;
    let [u, v] = source.domain();
    let domain = [
        [dec.exact_clone(u[0])?, dec.exact_clone(u[1])?],
        [dec.exact_clone(v[0])?, dec.exact_clone(v[1])?],
    ];
    Cell::position_span(0, domain, &homogeneous, dec)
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
        if a != b {
            return Err(declined());
        }
        for (step, along) in delta(&row[1], &row[0], dec)?.iter().zip(&direction) {
            if !dec.exact_eq(step, along)? {
                return Err(declined());
            }
        }
    }
    Ok(direction)
}

fn certify(sources: [&BSplineSurface; 2], dec: &mut Decider) -> Result<BSplineCurve, Refusal> {
    // One clamped span per direction, and each face is its whole tensor
    // rectangle, whatever charts admission cut (see `root`).
    let [a, b] = sources.map(BSplineSurface::controls);
    for (i, j) in [(0, 4), (4, 0)] {
        if !same(&a[i], &b[j], dec)? || !same(&a[i + 1], &b[j + 1], dec)? {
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
        let mut ends = [a[i].clone(), a[i + 1].clone()];
        match orientation {
            Sign::Zero => return Err(declined()),
            Sign::Positive => ends.reverse(),
            Sign::Negative => (),
        }
        let [lo, hi] = [Rational::zero(), Rational::one()];
        return BSplineCurve::new(
            1,
            vec![lo.clone(), lo, hi.clone(), hi],
            Vec::from(ends),
            vec![Real::one(); 2],
            dec,
        );
    }
    Err(declined())
}
