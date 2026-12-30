//! The surfaces a body is made of, each as a function with its slope and bend.
//!
//! Values are binary64. Every formula takes a few operations on numbers no larger than
//! the part, so its error is a few units in the last place; the margin the distance
//! bound keeps for binary32 rounding is a hundred million times that.
use super::{V, add, dot, length, mul, sub};
use crate::gyroid::Gyroid;
use catallax_numbers::Interval;

/// A gyroid is divided by `k √(3/2)`, the least slope of its level zero, so that values
/// near the surface are close to distances. `|∇g| <= k √3` everywhere.
pub(super) const WAVE_SLOPE: f64 = std::f64::consts::SQRT_2;

#[derive(Clone)]
pub(super) enum Shape<'a> {
    /// `normal · p - offset` for a unit normal.
    Plane { normal: V, offset: f64 },
    /// The distance to a line less a radius.
    Line { point: V, along: V, radius: f64 },
    /// The distance to a point less a radius.
    Ball { centre: V, radius: f64 },
    /// The distance to a cone's surface, measured square to it.
    Cone {
        apex: V,
        along: V,
        sine: f64,
        cosine: f64,
    },
    /// The distance to a circle less a radius.
    Ring {
        centre: V,
        along: V,
        major: f64,
        minor: f64,
    },
    /// A gyroid less its level, scaled.
    Wave(&'a Gyroid),
}

/// A shape, or its complement for a negative sign.
#[derive(Clone)]
pub(super) struct Atom<'a> {
    pub shape: Shape<'a>,
    pub sign: f64,
}

/// The distance from a line and the unit vector away from it.
pub(super) fn from_line(point: V, along: V, p: V) -> (f64, V) {
    let q = sub(p, point);
    let away = sub(q, mul(along, dot(q, along)));
    let distance = length(away);
    if distance > 0.0 {
        (distance, mul(away, 1.0 / distance))
    } else {
        (0.0, [0.0; 3])
    }
}

/// A gyroid's scaled value and gradient.
pub(super) fn wave(gyroid: &Gyroid, p: V) -> (f64, V) {
    let at = p.map(|x| Interval::point(x).expect("finite print coordinate"));
    let Some(jet) = gyroid.affine_jet(at) else {
        return (f64::NAN, [f64::NAN; 3]);
    };
    let scale = 1.0 / (wave_number(gyroid) * 1.5_f64.sqrt());
    (
        jet.value.mid() * scale,
        jet.gradient.map(|g| g.mid() * scale),
    )
}
fn wave_number(gyroid: &Gyroid) -> f64 {
    std::f64::consts::TAU / gyroid.period().to_f64_nearest()
}

impl Atom<'_> {
    pub(super) fn value(&self, p: V) -> f64 {
        self.sign
            * match self.shape {
                Shape::Plane { normal, offset } => dot(normal, p) - offset,
                Shape::Line {
                    point,
                    along,
                    radius,
                } => from_line(point, along, p).0 - radius,
                Shape::Ball { centre, radius } => length(sub(p, centre)) - radius,
                Shape::Cone {
                    apex,
                    along,
                    sine,
                    cosine,
                } => {
                    let from = from_line(apex, along, p).0;
                    from * cosine - dot(sub(p, apex), along) * sine
                }
                Shape::Ring {
                    centre,
                    along,
                    major,
                    minor,
                } => {
                    let from = from_line(centre, along, p).0 - major;
                    let height = dot(sub(p, centre), along);
                    (from * from + height * height).sqrt() - minor
                }
                Shape::Wave(gyroid) => wave(gyroid, p).0,
            }
    }

    pub(super) fn gradient(&self, p: V) -> V {
        let gradient = match self.shape {
            Shape::Plane { normal, .. } => normal,
            Shape::Line { point, along, .. } => from_line(point, along, p).1,
            Shape::Ball { centre, .. } => {
                let q = sub(p, centre);
                mul(q, 1.0 / length(q).max(f64::MIN_POSITIVE))
            }
            Shape::Cone {
                apex,
                along,
                sine,
                cosine,
            } => sub(mul(from_line(apex, along, p).1, cosine), mul(along, sine)),
            Shape::Ring {
                centre,
                along,
                major,
                ..
            } => {
                let (from, away) = from_line(centre, along, p);
                let q = add(
                    mul(away, from - major),
                    mul(along, dot(sub(p, centre), along)),
                );
                mul(q, 1.0 / length(q).max(f64::MIN_POSITIVE))
            }
            Shape::Wave(gyroid) => wave(gyroid, p).1,
        };
        mul(gradient, self.sign)
    }

    /// A bound on the slope.
    pub(super) fn slope(&self) -> f64 {
        match self.shape {
            Shape::Wave(_) => WAVE_SLOPE,
            _ => 1.0,
        }
    }

    /// A bound on the second derivative within `reach` of `p`. A distance bends by the
    /// inverse of the distance itself; each row of the gyroid's Hessian sums to at most
    /// `2k²`, since `|sin X| (|cos Y| + |cos Z|) + |cos X| (|sin Y| + |sin Z|) <= 2`.
    pub(super) fn bend(&self, p: V, reach: f64) -> f64 {
        let inverse = |distance: f64| {
            if distance > 0.0 {
                1.0 / distance
            } else {
                f64::INFINITY
            }
        };
        match self.shape {
            Shape::Plane { .. } => 0.0,
            Shape::Line { point, along, .. } => inverse(from_line(point, along, p).0 - reach),
            Shape::Ball { centre, .. } => inverse(length(sub(p, centre)) - reach),
            Shape::Cone {
                apex,
                along,
                cosine,
                ..
            } => cosine * inverse(from_line(apex, along, p).0 - reach),
            Shape::Ring {
                centre,
                along,
                minor,
                ..
            } => {
                let from = from_line(centre, along, p).0;
                let tube = self.sign * self.value(p) + minor;
                inverse((tube - reach).min(from - reach))
            }
            Shape::Wave(gyroid) => 2.0 * wave_number(gyroid) / 1.5_f64.sqrt(),
        }
    }
}
