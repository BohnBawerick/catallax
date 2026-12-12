//! True-arc winding for planar boundaries without a complete rim.

use super::*;
use catallax_shapes::Plane;

mod clearance;

type Box2 = [Ball; 2];
type Point = [Rational; 2];

fn ball(x: &Rational) -> Ball {
    Ball::from_rational(x, BITS)
}

fn cross(a: &Box2, b: &Box2) -> Ball {
    &a[0] * &b[1] - &a[1] * &b[0]
}

fn difference(a: &Box2, b: &Box2) -> Box2 {
    std::array::from_fn(|i| &a[i] - &b[i])
}

// The representative segment can move anywhere between the endpoint boxes.
// Moving it does not change a winding if it cannot pass through the witness.
fn misses(a: &Box2, b: &Box2, p: &Point, orientation: impl FnOnce() -> Sign) -> bool {
    (0..2).any(|i| a[i].hi() < p[i] && b[i].hi() < p[i] || a[i].lo() > p[i] && b[i].lo() > p[i])
        || orientation() != Sign::Zero
}

// Axis 1 counts crossings to the right, axis 0 downwards (a rotated chart).
// Use the same infinitesimal move in both charts, including on a declared
// chord: the difference between an arc and its declared chord is a closed walk.
fn crosses(a: &Point, b: &Point, p: &Point, axis: usize) -> bool {
    (a[axis] > p[axis]) != (b[axis] > p[axis])
        && (side(a, b, p) == Sign::Positive) == (b[axis] > a[axis])
}

/// The projected carrier is `center + x cos(t) + y sin(t)`. Keep both axes:
/// the inscribed and enclosing disks of a leaning circle are not its ellipse.
struct Arc {
    center: Box2,
    x: Box2,
    y: Box2,
    det: Ball,
    ends: [Box2; 2],
    forward: bool,
}

impl Arc {
    fn new(
        [center, x, y]: [Box2; 3],
        edge: &NumericalEdge,
        trim: &NumericalTrim,
        gap: &Rational,
    ) -> Self {
        let det = cross(&x, &y);
        let mut t = edge.parameters.each_ref();
        if trim.sense == Sense::Reversed {
            t.swap(0, 1);
        }
        let ends = std::array::from_fn(|end| {
            let angle = ball(t[end]);
            let (cos, sin) = (angle.cos(), angle.sin());
            std::array::from_fn(|i| {
                let evaluated = &center[i] + &(&(&x[i] * &cos) + &(&y[i] * &sin));
                // A huge absolute parameter can lose its phase at 128 bits.
                // Each true end is also within two admitted gaps of its UV end.
                if evaluated.rad() <= *gap {
                    return evaluated;
                }
                let uv = &trim.uv[end][i];
                let lo = evaluated.lo().max(uv - gap);
                let hi = evaluated.hi().min(uv + gap);
                if lo <= hi {
                    ball(&lo).hull(&ball(&hi))
                } else {
                    evaluated
                }
            })
        });
        Self {
            center,
            x,
            y,
            det,
            ends,
            forward: t[1] > t[0],
        }
    }

    fn outside_box(&self, v: &Box2) -> bool {
        // The exact extent along chart axis i is hypot(X_i,Y_i), even
        // when the ellipse collapses to a segment and det is zero.
        (0..2).any(|i| v[i].square().lo() > (self.x[i].square() + self.y[i].square()).hi())
    }

    fn disk_equation(&self, v: &Box2) -> Ball {
        cross(v, &self.y).square() + cross(&self.x, v).square() - self.det.square()
    }

    fn crossing<'a>(
        &self,
        declared: &[Point; 2],
        p: &Point,
        parameters: &[Rational; 2],
        common_end: impl Fn(usize) -> Option<&'a Box2>,
    ) -> Option<bool> {
        let pb = p.each_ref().map(ball);
        let v = difference(&pb, &self.center);
        // Cramer's rule without division: the preimage is in the unit disk
        // iff its two squared numerators sum to less than det squared.
        let disk = certain(&self.disk_equation(&v));
        let [a, b] = &self.ends;
        let mut mids = self.ends.each_ref().map(|e| e.each_ref().map(Ball::mid));
        for (index, (own, end)) in self.ends.iter().zip(declared).enumerate() {
            if let Some(other) = common_end(index) {
                // Opposite joins must use one representative even when
                // equivalent parameterizations rounded to different boxes.
                for i in 0..2 {
                    if mids[index][i] != other[i].mid() {
                        let lo = own[i].lo().max(other[i].lo());
                        let hi = own[i].hi().min(other[i].hi());
                        if lo > hi {
                            return None;
                        }
                        mids[index][i] = (lo + hi).mul_pow2(-1);
                    }
                }
            } else {
                let fixed = end.each_ref().map(ball);
                if !misses(&fixed, own, p, || {
                    certain(&cross(&difference(own, &fixed), &difference(&pb, &fixed)))
                }) {
                    return None;
                }
            }
        }
        let orientation = || certain(&cross(&difference(b, a), &difference(&pb, a)));
        let ccw = (certain(&self.det) == Sign::Positive) == self.forward;
        // On the extension of the carrier, the radius can tie even far
        // from this trim. If the chord excludes the circular segment, its
        // crossing suffices on either side of the ellipse.
        let use_chord = match disk {
            Sign::Positive => true,
            Sign::Negative => false,
            Sign::Zero if self.outside_box(&v) => true,
            Sign::Zero
                if certain(&self.det) != Sign::Zero
                    && orientation() == if ccw { Sign::Positive } else { Sign::Negative } =>
            {
                true
            }
            Sign::Zero => return self.finite_crossing(parameters, &mids, declared, p),
        };
        for axis in [1, 0] {
            // Outside the carrier, the arc is equivalent to its own chord.
            // Inside, it also encloses the circular segment on the right of
            // that chord for a counterclockwise arc (left for clockwise).
            // This works for a major arc as well as a minor one.
            let arc = if use_chord {
                if !misses(a, b, p, orientation) {
                    return self.finite_crossing(parameters, &mids, declared, p);
                }
                crosses(&mids[0], &mids[1], p, axis)
            } else if a[axis].hi() < p[axis] && b[axis].lo() > p[axis] {
                ccw
            } else if b[axis].hi() < p[axis] && a[axis].lo() > p[axis] {
                !ccw
            } else {
                // If the ends straddle the ray's line, a change of chord
                // side flips both the chord crossing and the segment test.
                // Otherwise its side must be settled at clearance precision.
                let sign = orientation();
                if sign == Sign::Zero {
                    continue;
                }
                crosses(&mids[0], &mids[1], p, axis) ^ ((sign == Sign::Negative) == ccw)
            };
            let joins =
                crosses(&declared[0], &mids[0], p, axis) ^ crosses(&mids[1], &declared[1], p, axis);
            return Some(
                arc ^ joins
                    ^ crosses(&declared[0], &declared[1], p, axis)
                    ^ crosses(&declared[0], &declared[1], p, 1),
            );
        }
        self.finite_crossing(parameters, &mids, declared, p)
    }

    // A finite arc in an open half-plane missing the witness can be
    // contracted to its endpoint chord there, even when its whole carrier
    // spans the witness or has no certifiable determinant. Bisect only
    // spans that fail this certificate. The two joins at each new midpoint
    // run in opposite directions and use exactly the same representative.
    fn finite_crossing(
        &self,
        parameters: &[Rational; 2],
        mids: &[Point; 2],
        declared: &[Point; 2],
        p: &Point,
    ) -> Option<bool> {
        let mut t = parameters.each_ref();
        if (t[1] > t[0]) != self.forward {
            t.swap(0, 1);
        }
        let step = (t[1] - t[0]).mul_pow2(-2);
        let half_step = step.mul_pow2(-1);
        let weight = ball(&half_step).cos();
        let offset = difference(&self.center, &p.each_ref().map(ball));
        // The homogeneous quadratic for an arc shorter than a quadrant
        // has positive weights [1, cos(half_step), 1]. Its numerator
        // alone has the same angle about the witness as the finite arc.
        let control = |t: &Rational, w: &Ball| {
            let t = ball(t);
            let (c, s) = (t.cos(), t.sin());
            std::array::from_fn(|i| &offset[i] * w + &self.x[i] * &c + &self.y[i] * &s)
        };
        let relative = |a: &Point| std::array::from_fn(|i| &a[i] - &p[i]);
        let one = ball(&Rational::one());
        let mut angle = t[0].clone();
        let mut a = control(&angle, &one);
        let mut from = relative(&mids[0]);
        let mut winding =
            crosses(&declared[0], &mids[0], p, 1) ^ crosses(&mids[1], &declared[1], p, 1);
        for i in 0..4 {
            let b = control(&(&angle + &half_step), &weight);
            angle = &angle + &step;
            let c = control(&angle, &one);
            let to = if i == 3 {
                relative(&mids[1])
            } else {
                c.each_ref().map(Ball::mid)
            };
            winding ^= quad_crossing([&a, &b, &c], [&from, &to], BITS)?;
            a = c;
            from = to;
        }
        Some(winding)
    }
}

fn quad_crossing([a, b, c]: [&Box2; 3], [from, to]: [&Point; 2], depth: u32) -> Option<bool> {
    for i in 0..2 {
        let sign = from[i].sign();
        if sign != Sign::Zero
            && to[i].sign() == sign
            && [a, b, c].iter().all(|p| certain(&p[i]) == sign)
        {
            return Some(crosses(from, to, &[Rational::zero(), Rational::zero()], 1));
        }
    }
    // If either end can be the witness, subdividing cannot separate it.
    if depth == 0
        || [a, c]
            .iter()
            .any(|p| p.iter().all(|v| certain(v) == Sign::Zero))
    {
        return None;
    }
    let half = ball(&Rational::one().mul_pow2(-1));
    let mean = |a: &Box2, b: &Box2| std::array::from_fn(|i| &(&a[i] + &b[i]) * &half);
    let left = mean(a, b);
    let right = mean(b, c);
    let mid = mean(&left, &right);
    let point = mid.each_ref().map(Ball::mid);
    Some(
        quad_crossing([a, &left, &mid], [from, &point], depth - 1)?
            ^ quad_crossing([&mid, &right, c], [&point, to], depth - 1)?,
    )
}

// Circle frames normalize their directions. Positive rescaling has no
// geometric effect; the normal may also reverse if the parameter reverses.
fn same_direction(
    a: &catallax_shapes::Vector3,
    b: &catallax_shapes::Vector3,
    reverse: bool,
) -> bool {
    if let (Some(a), Some(b)) = (a.rational_components(), b.rational_components()) {
        let Some(i) = a.iter().position(|v| !v.is_zero()) else {
            return false;
        };
        return !b[i].is_zero()
            && ((a[i].sign() != b[i].sign()) == reverse)
            && (0..3).all(|j| a[i] * b[j] == b[i] * a[j]);
    }
    [(&a.x, &b.x), (&a.y, &b.y), (&a.z, &b.z)]
        .into_iter()
        .all(|(a, b)| {
            if reverse {
                a.same_definition(&-b)
            } else {
                a.same_definition(b)
            }
        })
}

pub(super) struct Arcs<'a> {
    face: &'a NumericalFace,
    plane: &'a Plane,
    edges: &'a [NumericalEdge],
    eligible: Vec<bool>,
    holes: usize,
    gap: Rational,
    by_trim: BTreeMap<(usize, usize), Arc>,
}

impl<'a> Arcs<'a> {
    pub(super) fn for_face(
        face: &'a NumericalFace,
        edges: &'a [NumericalEdge],
        ends: &Rational,
    ) -> Option<Self> {
        let Surface::Plane(plane) = &face.surface else {
            return None;
        };
        if face.loops.len() < 2 {
            return None;
        }
        let eligible: Vec<_> = face
            .loops
            .iter()
            .map(|trims| {
                complete_circle(trims, edges).is_none()
                    && trims.iter().all(|t| {
                        edges
                            .get(t.edge)
                            .is_some_and(|e| matches!(e.curve, Curve::Line(_) | Curve::Circle(_)))
                    })
            })
            .collect();
        let holes = eligible[1..].iter().filter(|&&yes| yes).count();
        if holes == 0 || !eligible[0] && holes == 1 {
            return None;
        }
        Some(Self {
            face,
            plane,
            edges,
            eligible,
            holes,
            gap: ends.mul_pow2(1),
            by_trim: BTreeMap::new(),
        })
    }

    // Capture coefficients from the first ordinary polygon sample. Computing
    // a second enclosure of the same real-valued frame would charge the
    // request again and could lose an admission at its original allowance.
    pub(super) fn sample(
        &mut self,
        boundary: usize,
        index: usize,
        t: &Rational,
        dec: &Decider,
    ) -> Result<Option<Point>, Refusal> {
        if !self.eligible[boundary] || boundary != 0 && self.holes < 2 {
            return Ok(None);
        }
        let trim = &self.face.loops[boundary][index];
        let edge = &self.edges[trim.edge];
        let Curve::Circle(circle) = &edge.curve else {
            return Ok(None);
        };
        let [uv, center, x, y] = circle.sample_with_planar_carrier(&ball(t), self.plane, dec)?;
        self.by_trim.insert(
            (boundary, index),
            Arc::new([center, x, y], edge, trim, &self.gap),
        );
        Ok(Some(uv.each_ref().map(Ball::mid)))
    }

    // The two joins at a split arc are the same segment traversed in
    // opposite directions. Overlapping endpoint boxes alone are not proof:
    // require an exact common point or equal evaluated circle endpoints.
    fn common_end(&self, boundary: usize, index: usize, end: usize) -> Option<&Box2> {
        let trims = &self.face.loops[boundary];
        let next = if end == 0 {
            (index + trims.len() - 1) % trims.len()
        } else {
            (index + 1) % trims.len()
        };
        let trim_a = &trims[index];
        let trim_b = &trims[next];
        if trim_a.uv[end] != trim_b.uv[1 - end] {
            return None;
        }
        let neighbour = &self.by_trim.get(&(boundary, next))?.ends[1 - end];
        let own = &self.by_trim[&(boundary, index)].ends[end];
        if (0..2).all(|i| {
            own[i].rad().is_zero()
                && neighbour[i].rad().is_zero()
                && own[i].mid() == neighbour[i].mid()
        }) {
            return Some(neighbour);
        }
        let (a, b) = (&self.edges[trim_a.edge], &self.edges[trim_b.edge]);
        let endpoint = |end: usize, sense| if sense == Sense::Same { end } else { 1 - end };
        let ta = &a.parameters[endpoint(end, trim_a.sense)];
        let tb = &b.parameters[endpoint(1 - end, trim_b.sense)];
        let (Curve::Circle(a), Curve::Circle(b)) = (&a.curve, &b.curve) else {
            return None;
        };
        if !a.radius_sq.same_definition(&b.radius_sq)
            || ![
                (&a.center.x, &b.center.x),
                (&a.center.y, &b.center.y),
                (&a.center.z, &b.center.z),
            ]
            .iter()
            .all(|(a, b)| a.same_definition(b))
            || !same_direction(&a.ref_dir, &b.ref_dir, false)
        {
            return None;
        }
        // X = unit(reference); Y = unit(normal × reference). At zero,
        // Y drops out. Otherwise reversing both normal and t preserves
        // X cos(t) + Y sin(t), including at a nonzero split parameter.
        ((ta == tb && (ta.is_zero() || same_direction(&a.normal, &b.normal, false)))
            || (ta == &-tb && same_direction(&a.normal, &b.normal, true)))
        .then_some(neighbour)
    }

    fn clears_witness(&self, boundary: usize, p: &Point, sampled: &[NumericalTrim]) -> bool {
        self.face.loops[boundary]
            .iter()
            .enumerate()
            .all(|(i, trim)| {
                if let Some(arc) = self.by_trim.get(&(boundary, i)) {
                    arc.clears_disk(
                        p,
                        &self.gap,
                        &self.edges[trim.edge].parameters,
                        trim.sense == Sense::Reversed,
                    ) && arc
                        .ends
                        .iter()
                        .zip(&trim.uv)
                        .enumerate()
                        .all(|(end, (own, declared))| {
                            // Every possible segment lies within this endpoint
                            // error of the midpoint segment (linear interpolation).
                            let error = own[0].rad() + own[1].rad();
                            clearance::segment_clear(
                                declared,
                                &own.each_ref().map(Ball::mid),
                                p,
                                &(&self.gap + &error),
                            ) || self.common_end(boundary, i, end).is_some()
                        })
                } else {
                    let first = i * SUBDIVISIONS as usize;
                    sampled[first..first + SUBDIVISIONS as usize]
                        .iter()
                        .all(|s| clearance::segment_clear(&s.uv[0], &s.uv[1], p, &self.gap))
                }
            })
    }

    fn contradicts(
        &self,
        boundary: usize,
        p: &Point,
        sampled: &[NumericalTrim],
        expected: bool,
    ) -> bool {
        self.inside(boundary, p, sampled) == Some(!expected)
            && self.clears_witness(boundary, p, sampled)
    }

    pub(super) fn inside(
        &self,
        boundary: usize,
        p: &Point,
        sampled: &[NumericalTrim],
    ) -> Option<bool> {
        let trims = &self.face.loops[boundary];
        self.by_trim
            .range((boundary, 0)..=(boundary, usize::MAX))
            .next()?;
        let mut inside = false;
        for (i, trim) in trims.iter().enumerate() {
            if let Some(arc) = self.by_trim.get(&(boundary, i)) {
                count_uncharged_work(1);
                inside ^= arc.crossing(&trim.uv, p, &self.edges[trim.edge].parameters, |end| {
                    self.common_end(boundary, i, end)
                })?;
            } else {
                let first = i * SUBDIVISIONS as usize;
                for chord in &sampled[first..first + SUBDIVISIONS as usize] {
                    count_uncharged_work(1);
                    inside ^= super::super::crosses_ray(&chord.uv, p);
                }
            }
        }
        Some(inside)
    }

    pub(super) fn check(&self, sampled: &NumericalFace) -> Result<(), Refusal> {
        for (i, hole) in self
            .face
            .loops
            .iter()
            .enumerate()
            .skip(1)
            .filter(|(i, _)| self.eligible[*i])
        {
            for (j, other) in self.face.loops[..i]
                .iter()
                .enumerate()
                .filter(|(j, _)| self.eligible[*j])
            {
                let wrong = self.contradicts(j, &hole[0].uv[0], &sampled.loops[j], j == 0);
                if j == 0 {
                    if wrong {
                        return Err(bad("trim", "hole is not strictly inside the outer loop"));
                    }
                } else if wrong || self.contradicts(i, &other[0].uv[0], &sampled.loops[i], false) {
                    return Err(bad("trim", "interior holes overlap or nest"));
                }
            }
        }
        Ok(())
    }
}
