//! True-arc winding for planar boundaries without a complete rim.

use super::*;
use catallax_shapes::{Circle, Plane};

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
        plane: &Plane,
        circle: &Circle,
        edge: &NumericalEdge,
        trim: &NumericalTrim,
        gap: &Rational,
        dec: &Decider,
    ) -> Result<Self, Refusal> {
        let v = plane.normal.cross(&plane.ref_dir);
        let axes = [&plane.ref_dir, &v];
        let offset = circle.center.minus(&plane.origin);
        let project = |axis: &catallax_shapes::Vector3| {
            dec.enclose_at(&(offset.dot(axis) / axis.norm_squared().sqrt()), BITS)
        };
        let center = [project(axes[0])?, project(axes[1])?];
        let radius_vector = |direction: &catallax_shapes::Vector3| -> Result<Box2, Refusal> {
            let sq = direction.norm_squared();
            let component = |axis: &catallax_shapes::Vector3| {
                let scale = (&circle.radius_sq / &(&sq * &axis.norm_squared())).sqrt();
                dec.enclose_at(&(direction.dot(axis) * scale), BITS)
            };
            Ok([component(axes[0])?, component(axes[1])?])
        };
        let x = radius_vector(&circle.ref_dir)?;
        let y = radius_vector(&circle.normal.cross(&circle.ref_dir))?;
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
        Ok(Self {
            center,
            x,
            y,
            det,
            ends,
            forward: t[1] > t[0],
        })
    }

    fn crossing(&self, declared: &[Point; 2], p: &Point) -> Option<bool> {
        let pb = p.each_ref().map(ball);
        let v = difference(&pb, &self.center);
        // Cramer's rule without division: the preimage is in the unit disk
        // iff its two squared numerators sum to less than det squared.
        let disk = certain(
            &(cross(&v, &self.y).square() + cross(&self.x, &v).square() - self.det.square()),
        );
        let [a, b] = &self.ends;
        let mids = self.ends.each_ref().map(|e| e.each_ref().map(Ball::mid));
        for (own, end) in self.ends.iter().zip(declared) {
            let fixed = end.each_ref().map(ball);
            if !misses(&fixed, own, p, || {
                certain(&cross(&difference(own, &fixed), &difference(&pb, &fixed)))
            }) {
                return None;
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
            Sign::Zero
                if certain(&self.det) != Sign::Zero
                    && orientation() == if ccw { Sign::Positive } else { Sign::Negative } =>
            {
                true
            }
            Sign::Zero => return None,
        };
        for axis in [1, 0] {
            // Outside the carrier, the arc is equivalent to its own chord.
            // Inside, it also encloses the circular segment on the right of
            // that chord for a counterclockwise arc (left for clockwise).
            // This works for a major arc as well as a minor one.
            let arc = if use_chord {
                if !misses(a, b, p, orientation) {
                    return None;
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
        None
    }
}

struct Arcs<'a> {
    face: &'a NumericalFace,
    plane: &'a Plane,
    edges: &'a [NumericalEdge],
    gap: Rational,
    // A boundary may be tested against many holes. Enclose each trim once.
    by_trim: BTreeMap<(usize, usize), Option<Arc>>,
}

impl Arcs<'_> {
    fn inside(
        &mut self,
        boundary: usize,
        p: &Point,
        sampled: &[NumericalTrim],
        dec: &Decider,
    ) -> Result<Option<bool>, Refusal> {
        let trims = &self.face.loops[boundary];
        if !trims
            .iter()
            .any(|t| matches!(self.edges[t.edge].curve, Curve::Circle(_)))
        {
            return Ok(None);
        }
        let mut inside = false;
        for (i, trim) in trims.iter().enumerate() {
            let edge = &self.edges[trim.edge];
            match &edge.curve {
                Curve::Line(_) => {
                    let first = i * SUBDIVISIONS as usize;
                    for chord in &sampled[first..first + SUBDIVISIONS as usize] {
                        count_uncharged_work(1);
                        inside ^= super::super::crosses_ray(&chord.uv, p);
                    }
                }
                Curve::Circle(circle) => {
                    count_uncharged_work(1);
                    let arc = match self.by_trim.entry((boundary, i)) {
                        std::collections::btree_map::Entry::Occupied(hit) => hit.into_mut(),
                        std::collections::btree_map::Entry::Vacant(slot) => {
                            let enclosure =
                                Arc::new(self.plane, circle, edge, trim, &self.gap, dec);
                            // A carrier that cannot be enclosed at this precision
                            // supplies no winding certificate. Preserve the deadline.
                            if enclosure.is_err() {
                                dec.check_deadline_if_set()?;
                            }
                            slot.insert(enclosure.ok())
                        }
                    };
                    let Some(crossing) = arc.as_ref().and_then(|arc| arc.crossing(&trim.uv, p))
                    else {
                        return Ok(None);
                    };
                    inside ^= crossing;
                }
                _ => return Ok(None),
            }
        }
        Ok(Some(inside))
    }
}

pub(super) fn check(
    face: &NumericalFace,
    edges: &[NumericalEdge],
    sampled: &NumericalFace,
    ends: &Rational,
    dec: &Decider,
) -> Result<(), Refusal> {
    let Surface::Plane(plane) = &face.surface else {
        return Ok(());
    };
    let eligible = |trims: &[NumericalTrim]| {
        complete_circle(trims, edges).is_none()
            && trims
                .iter()
                .all(|t| matches!(edges[t.edge].curve, Curve::Line(_) | Curve::Circle(_)))
    };
    if face
        .loops
        .iter()
        .filter(|trims| eligible(trims))
        .take(2)
        .count()
        < 2
    {
        return Ok(());
    }
    let mut arcs = Arcs {
        face,
        plane,
        edges,
        gap: ends.mul_pow2(1),
        by_trim: BTreeMap::new(),
    };
    for (i, hole) in face
        .loops
        .iter()
        .enumerate()
        .skip(1)
        .filter(|(_, h)| eligible(h))
    {
        for (j, other) in face.loops[..i]
            .iter()
            .enumerate()
            .filter(|(_, h)| eligible(h))
        {
            let inside = arcs.inside(j, &hole[0].uv[0], &sampled.loops[j], dec)?;
            if j == 0 {
                if inside == Some(false) {
                    return Err(bad("trim", "hole is not strictly inside the outer loop"));
                }
            } else if inside == Some(true)
                || arcs.inside(i, &other[0].uv[0], &sampled.loops[i], dec)? == Some(true)
            {
                return Err(bad("trim", "interior holes overlap or nest"));
            }
        }
    }
    Ok(())
}
