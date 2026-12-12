//! Complete border meetings of a narrow class of rational extrusions.

use super::*;
use net::{Root, add, cross, disjoint, limbs, mul, sub};

type V3 = [Rational; 3];

const CODE: &str = "intersect.spline-pair-border-unproven";

fn declined() -> Refusal {
    Refusal::new(CODE, "no complete straight border was proved")
}

fn excluded() -> Refusal {
    Refusal::new(CODE, "root exclusion separates the two faces")
}

/// Most work one attempt may charge: the two faces' controls and bounds,
/// their root exclusion, the border proof and the segment.
const BORDER_WORK: u64 = 250_000;

/// Units charged for each limb of the segment's end coordinates, before they
/// become reals.
const END_REALS: u64 = 16;

/// The shared straight border of two single-span rational extrusions, when
/// it is their whole meeting and they cross along it.
///
/// The attempt reads the faces as their original tensor spans, one root
/// each, and reads no chart, so it does not depend on how many charts
/// admission cut them into. It asks the box and slab tests of the existing
/// root exclusion about that one pair first and proves the border only if the
/// pair survives. It reads the controls once, with charged reads. The cap
/// includes the reservations in `Root::new` and `segment` for copies and
/// binary64 conversions. A decline refunds the attempt's charges before
/// the caller starts the cell search.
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
    catallax_numbers::capped_attempt(|| attempt(sources, dec)).ok()
}

/// One attempt, inside the caller's capped attempt. A refusal says where it
/// declined.
fn attempt(sources: [&BSplineSurface; 2], dec: &mut Decider) -> Result<BSplineCurve, Refusal> {
    catallax_numbers::cap_attempt(BORDER_WORK);
    let first = root(sources[0], dec)?;
    let second = root(sources[1], dec)?;
    // A whole physical span leaves no border to a neighbour, so the touch
    // rule of the search's exclusion could drop nothing here.
    if disjoint(&first.bbox, &second.bbox, dec)? {
        return Err(excluded());
    }
    let first_slabs = first.slabs(dec)?;
    let second_slabs = second.slabs(dec)?;
    if face::slabs_separated(first.hull(&first_slabs), second.hull(&second_slabs), dec)? {
        return Err(excluded());
    }
    let ends = certify([&first, &second], dec)?;
    segment(ends, dec)
}

/// The proved segment as a curve.
///
/// The curve keeps its six end coordinates as reals. Making a real from a
/// fraction takes the fraction's binary64 enclosure, and the curve's
/// validation reads the reals again, with no charge where they run. So the
/// limbs of all six coordinates are charged first.
fn segment(ends: [V3; 2], dec: &mut Decider) -> Result<BSplineCurve, Refusal> {
    let width = ends.iter().flatten().map(limbs).sum::<u64>();
    dec.charge_work(width.saturating_mul(END_REALS))?;
    let [lo, hi] = [Rational::zero(), Rational::one()];
    BSplineCurve::new(
        1,
        vec![lo.clone(), lo, hi.clone(), hi],
        ends.map(|[x, y, z]| Point3::new(x.into(), y.into(), z.into()))
            .into(),
        vec![Real::one(); 2],
        dec,
    )
}

/// One face as the root of its single tensor span, in the face's own frame:
/// its exact controls and their box.
///
/// No chart is read and no cover is checked again. Atlas admission cuts a
/// tensor span into a grid of charts and joins neighbours cut from the same
/// span without a further test. The one atlas of a nonperiodic source with a
/// single span is therefore that whole grid: the face is its whole tensor
/// rectangle, and all four borders are physical.
fn root(source: &BSplineSurface, dec: &mut Decider) -> Result<Root, Refusal> {
    // One clamped span per direction: its knot index is the degree, and its
    // Bezier net is the control net, read here with charged reads.
    let net =
        source
            .value_net()
            .rational_bezier_controls_on(source.degrees(), source.domain(), dec)?;
    Root::new(net, source.degrees(), dec)
}

fn delta(a: &V3, b: &V3, dec: &mut Decider) -> Result<V3, Refusal> {
    Ok([
        sub(&a[0], &b[0], dec)?,
        sub(&a[1], &b[1], dec)?,
        sub(&a[2], &b[2], dec)?,
    ])
}

fn dot(a: &V3, b: &V3, dec: &mut Decider) -> Result<Rational, Refusal> {
    let mut result = Rational::zero();
    for (a, b) in a.iter().zip(b) {
        result = add(&result, &mul(a, b, dec)?, dec)?;
    }
    Ok(result)
}

fn same(a: &V3, b: &V3, dec: &mut Decider) -> Result<bool, Refusal> {
    Ok(delta(a, b, dec)?.iter().all(Rational::is_zero))
}

fn extrusion(root: &Root, dec: &mut Decider) -> Result<V3, Refusal> {
    let points = &root.points;
    let direction = delta(&points[1], &points[0], dec)?;
    for (row, weights) in points
        .as_chunks::<2>()
        .0
        .iter()
        .zip(root.weights.as_chunks::<2>().0)
    {
        if !dec.exact_eq(&weights[0], &weights[1])? {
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

/// The ends of the shared border, ordered along the first normal cross the
/// second.
fn certify(roots: [&Root; 2], dec: &mut Decider) -> Result<[V3; 2], Refusal> {
    // One clamped span per direction, and each face is its whole tensor
    // rectangle, whatever charts admission cut (see `root`).
    let [a, b] = roots.map(|root| &root.points);
    for (i, j) in [(0, 4), (4, 0)] {
        if !same(&a[i], &b[j], dec)? || !same(&a[i + 1], &b[j + 1], dec)? {
            continue;
        }
        let [da, db] = [extrusion(roots[0], dec)?, extrusion(roots[1], dec)?];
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
        let mut ends = [&a[i], &a[i + 1]];
        match orientation {
            Sign::Zero => return Err(declined()),
            Sign::Positive => ends.reverse(),
            Sign::Negative => (),
        }
        let mut copies = Vec::with_capacity(2);
        for [x, y, z] in ends {
            copies.push([
                dec.exact_clone(x)?,
                dec.exact_clone(y)?,
                dec.exact_clone(z)?,
            ]);
        }
        return Ok(copies.try_into().expect("two ends"));
    }
    Err(declined())
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_numbers::{capped_attempt, with_operation_budget};

    const FIRST: [[(i64, i64); 2]; 3] = [[(1, 1), (0, 1)], [(1, 1), (99, 100)], [(0, 1), (1, 1)]];
    const SECOND: [[(i64, i64); 2]; 3] = [[(0, 1), (1, 1)], [(-1, 1), (1, 1)], [(-1, 1), (0, 1)]];

    /// A quarter-turn rational extrusion of one span, from `z` to `z + 2`,
    /// moved by `shift` in x.
    fn extrusion_face(
        rows: [[(i64, i64); 2]; 3],
        shift: &Rational,
        z: i64,
        dec: &mut Decider,
    ) -> BSplineSurface {
        let q = |(n, d): (i64, i64)| Rational::from_ratio(n, d).unwrap();
        let points = rows
            .iter()
            .flat_map(|&[x, y]| {
                [z, z + 2].map(|z| {
                    Point3::new(
                        (&q(x) + shift).into(),
                        q(y).into(),
                        Rational::from_i64(z).into(),
                    )
                })
            })
            .collect();
        let knots = |degree: usize| {
            [0, 1]
                .into_iter()
                .flat_map(|k| std::iter::repeat_n(Rational::from_i64(k), degree + 1))
                .collect()
        };
        let weights = [(1, 1), (1, 1), (7, 10), (7, 10), (1, 1), (1, 1)]
            .map(|w| q(w).into())
            .into();
        BSplineSurface::new([2, 1], [knots(2), knots(1)], [3, 2], points, weights, dec).unwrap()
    }

    #[test]
    fn a_lifted_face_declines_at_root_exclusion_and_a_slid_face_at_the_border() {
        let mut dec = Decider::default();
        let still = Rational::zero();
        let a = extrusion_face(FIRST, &still, 0, &mut dec);
        // Three up, the second face is clear of the first. One up, the two
        // still meet along half of the old border, but share no whole border.
        for (lift, reason) in [
            (3, "root exclusion separates the two faces"),
            (1, "no complete straight border was proved"),
        ] {
            let b = extrusion_face(SECOND, &still, lift, &mut dec);
            let (answer, work) =
                with_operation_budget(1_000_000, || capped_attempt(|| attempt([&a, &b], &mut dec)));
            assert_eq!(answer.unwrap_err().detail, reason, "lift {lift}");
            assert!(!work.exhausted);
        }
        let b = extrusion_face(SECOND, &still, 0, &mut dec);
        let (answer, _) =
            with_operation_budget(1_000_000, || capped_attempt(|| attempt([&a, &b], &mut dec)));
        assert!(answer.is_ok());
    }

    #[test]
    fn a_wide_shift_is_certified_and_its_segment_ends_are_charged_first() {
        let mut dec = Decider::default();
        // A shift close to 1/3 whose numerator and denominator have three
        // limbs each.
        let ten = Rational::from_i64(10_000_000_000);
        let big = (0..4).fold(Rational::one(), |power, _| &power * &ten);
        let shift = &(&big + &Rational::one())
            / &(&(&big * &Rational::from_i64(3)) + &Rational::from_i64(7));
        assert_eq!(limbs(&shift), 6);
        let a = extrusion_face(FIRST, &shift, 0, &mut dec);
        let b = extrusion_face(SECOND, &shift, 0, &mut dec);
        let (answer, work) =
            with_operation_budget(1_000_000, || capped_attempt(|| attempt([&a, &b], &mut dec)));
        let curve = answer.unwrap();
        assert!(!work.exhausted);
        for point in curve.controls() {
            assert_eq!(point.x.rational_ref(), Some(&shift));
        }
        // The six end coordinates have twenty limbs, at sixteen units each.
        // The charge comes before the curve is built: one unit short of it,
        // nothing is spent and nothing is built.
        let ends = [0, 2].map(|z| [shift.clone(), Rational::one(), Rational::from_i64(z)]);
        let (short, spent) = with_operation_budget(319, || segment(ends.clone(), &mut dec));
        assert!(short.is_err());
        assert_eq!(spent.used, 0);
        let (built, spent) = with_operation_budget(1_320, || segment(ends, &mut dec));
        assert!(built.is_ok());
        assert!(spent.used > 320);
    }
}
