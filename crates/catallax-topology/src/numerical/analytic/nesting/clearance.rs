//! Separation of the whole allowed witness disk, not just its declared centre.

use super::*;

fn dot(a: &Box2, b: &Box2) -> Ball {
    &a[0] * &b[0] + &a[1] * &b[1]
}

// The minimum squared distance to a segment, compared without a division.
pub(super) fn segment_clear(a: &Point, b: &Point, p: &Point, gap: &Rational) -> bool {
    let d = [&b[0] - &a[0], &b[1] - &a[1]];
    let v = [&p[0] - &a[0], &p[1] - &a[1]];
    let along = &d[0] * &v[0] + &d[1] * &v[1];
    let len = &d[0] * &d[0] + &d[1] * &d[1];
    let g2 = gap * gap;
    if along.sign() != Sign::Positive {
        &v[0] * &v[0] + &v[1] * &v[1] > g2
    } else if along >= len {
        let (x, y) = (&p[0] - &b[0], &p[1] - &b[1]);
        &x * &x + &y * &y > g2
    } else {
        let area = &d[0] * &v[1] - &d[1] * &v[0];
        &area * &area > len * g2
    }
}

pub(super) fn line_clears_disk(
    [a, b]: &[Point; 2],
    chords: &[NumericalTrim],
    p: &Point,
    gap: &Rational,
) -> bool {
    let direction: Point = std::array::from_fn(|i| &b[i] - &a[i]);
    let offset: Point = std::array::from_fn(|i| &p[i] - &a[i]);
    let dot = |a: &Point, b: &Point| &a[0] * &b[0] + &a[1] * &b[1];
    let len_sq = dot(&direction, &direction);
    let along = dot(&offset, &direction)
        .max(Rational::zero())
        .min(len_sq.clone());
    let normal = if len_sq.is_zero() {
        offset
    } else {
        let t = along.checked_div(&len_sq).unwrap();
        std::array::from_fn(|i| &offset[i] - &(&t * &direction[i]))
    };
    let normal_sq = dot(&normal, &normal);
    let gap_sq = gap * gap;
    let min_projection_sq = &normal_sq * &gap_sq;
    normal_sq > gap_sq.mul_pow2(2)
        && chords.iter().all(|chord| {
            let offset = std::array::from_fn(|i| &p[i] - &chord.uv[1][i]);
            let projection = dot(&offset, &normal);
            projection.sign() == Sign::Positive && &projection * &projection > min_projection_sq
        })
}

impl Arc {
    pub(super) fn clears_disk(
        &self,
        p: &Point,
        gap: &Rational,
        parameters: &[Rational; 2],
        reverse: bool,
    ) -> bool {
        let box_p = p
            .each_ref()
            .map(|x| ball(&(x - gap)).hull(&ball(&(x + gap))));
        let v = difference(&box_p, &self.center);
        if self.outside_box(&v) || certain(&self.disk_equation(&v)) != Sign::Zero {
            return true;
        }

        // The ellipse can enter the bounding square without entering the disk,
        // or enter the disk on the complement of this finite arc. Test the
        // trimmed distance polynomial on four spans shorter than a quadrant.
        let [start, end] = if reverse {
            [&parameters[1], &parameters[0]]
        } else {
            parameters.each_ref()
        };
        let delta = (end - start).mul_pow2(-2);
        let half = ball(&delta.mul_pow2(-1));
        let k = half
            .sin()
            .checked_div(&half.cos())
            .expect("sub-quadrant half-angle");
        let k2 = k.square();
        let g2 = ball(&(gap * gap));
        let d = difference(&self.center, &p.each_ref().map(ball));
        let two = ball(&Rational::from_i64(2));
        (0..4).all(|i| {
            let t = ball(&(start + &(&delta * &Rational::from_i64(i))));
            let (c, s) = (t.cos(), t.sin());
            let u: Box2 = std::array::from_fn(|i| &self.x[i] * &c + &self.y[i] * &s);
            let v: Box2 = std::array::from_fn(|i| &self.y[i] * &c - &self.x[i] * &s);
            // With z in [0,1], tan((t'-t)/2) = k*z. The offset from the
            // witness is (a+b*z+c*z²)/(1+k²*z²), whose denominator is positive.
            let a = std::array::from_fn(|i| &d[i] + &u[i]);
            let b = v.map(|v| &(&two * &k) * &v);
            let c = std::array::from_fn(|i| &k2 * &(&d[i] - &u[i]));
            let f = [
                dot(&a, &a) - g2.clone(),
                &two * &dot(&a, &b),
                dot(&b, &b) + &two * &dot(&a, &c) - &(&two * &k2) * &g2,
                &two * &dot(&b, &c),
                dot(&c, &c) - &k2.square() * &g2,
            ];
            let [f0, f1, f2, f3, f4] = &f;
            let quarter = ball(&Rational::one().mul_pow2(-2));
            let half = ball(&Rational::one().mul_pow2(-1));
            let sixth = ball(&Rational::from_ratio(1, 6).unwrap());
            positive(
                [
                    f0.clone(),
                    f0 + &(f1 * &quarter),
                    f0 + &(f1 * &half) + f2 * &sixth,
                    f0 + &(f1 * &(&quarter + &half)) + f2 * &half + f3 * &quarter,
                    f0 + f1 + f2.clone() + f3.clone() + f4.clone(),
                ],
                BITS,
            )
        })
    }
}

// Bernstein coefficients enclose each subinterval's range. A nonpositive
// or unresolved endpoint cannot prove strict clearance. Subdivide only when
// the coefficients, but not the endpoints, still straddle zero.
fn positive(b: [Ball; 5], depth: u32) -> bool {
    if b.iter().all(|x| certain(x) == Sign::Positive) {
        return true;
    }
    if depth == 0 || certain(&b[0]) != Sign::Positive || certain(&b[4]) != Sign::Positive {
        return false;
    }
    let half = ball(&Rational::one().mul_pow2(-1));
    let mid = |a: &Ball, b: &Ball| &(a + b) * &half;
    let c: [Ball; 4] = std::array::from_fn(|i| mid(&b[i], &b[i + 1]));
    let d: [Ball; 3] = std::array::from_fn(|i| mid(&c[i], &c[i + 1]));
    let e: [Ball; 2] = std::array::from_fn(|i| mid(&d[i], &d[i + 1]));
    let f = mid(&e[0], &e[1]);
    positive(
        [
            b[0].clone(),
            c[0].clone(),
            d[0].clone(),
            e[0].clone(),
            f.clone(),
        ],
        depth - 1,
    ) && positive(
        [f, e[1].clone(), d[2].clone(), c[3].clone(), b[4].clone()],
        depth - 1,
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn clearance_uses_the_finite_arc_and_the_disk_not_its_bounding_square() {
        let q = |s| Rational::parse(s).unwrap();
        let point = |x, y| [q(x), q(y)];
        let enclose = |x, y| point(x, y).each_ref().map(ball);
        let mut arc = Arc {
            center: enclose("0", "0"),
            x: enclose("1", "0"),
            y: enclose("0", "1"),
            det: ball(&q("1")),
            ends: [enclose("1", "0"), enclose("0", "1")],
            forward: true,
            shared_end: Cell::new(None),
        };
        let quarter = [q("0"), Ball::pi(BITS).mid().mul_pow2(-1)];
        let gap = q("0.001");
        for (r, clear) in [("1.0011", true), ("1.0009", false)] {
            let radial = point("3/5", "4/5").map(|v| v * q(r));
            assert_eq!(arc.clears_disk(&radial, &gap, &quarter, false), clear);
        }
        assert!(arc.clears_disk(&point("-0.6", "-0.8"), &gap, &quarter, false));

        // An edge-on carrier lies on the ray's line, but its whole
        // projection is far to the right of the witness.
        arc.center = enclose("5", "0");
        arc.y = enclose("0", "0");
        arc.det = ball(&q("0"));
        arc.ends = [enclose("6", "0"), enclose("5", "0")];
        assert_eq!(
            arc.crossing(
                &[point("6", "0"), point("5", "0")],
                &point("0", "0"),
                &quarter,
                |_| Ok(None)
            )
            .unwrap(),
            Some(false)
        );
        assert!(arc.clears_disk(&point("0", "0"), &gap, &quarter, false));
    }
}
