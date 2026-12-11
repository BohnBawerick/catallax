//! The recipe's warp on interval power series: the map the refit proof
//! measures every fit against (docs/evidence/p21-bend-twist.md).
//!
//! [`super::Warp`] is the binary64 copy that proposes the fits. This is the
//! map of RECIPE.md section 4.20 itself: the axis, the direction across it,
//! the rate and the radius are intervals round their exact values, so an
//! enclosure made here holds the exact warp of every point it is given.

use super::jet::{I, Jet3, cross, dot, rational};
use catallax_numbers::{Ball, Rational, Refusal};
use catallax_recipe::{Axis, Number, Operation};

const PI_BITS: u32 = 64;

#[derive(Clone, Debug)]
pub(crate) enum WarpBounds {
    Twist {
        origin: [I; 3],
        axis: [I; 3],
        /// Radians of turn per millimetre along the axis.
        rate: I,
    },
    Bend {
        origin: [I; 3],
        axis: [I; 3],
        mid: [I; 3],
        binormal: [I; 3],
        /// One over the radius.
        curvature: I,
    },
}

/// The unit vector along an exact one. The largest component is divided out
/// first, which keeps the squared length between one and three.
fn unit(v: &[Rational; 3]) -> Option<[I; 3]> {
    let largest = v
        .iter()
        .map(Rational::abs)
        .fold(Rational::zero(), |largest, x| largest.max(x));
    let inverse = largest.recip()?;
    let scaled = v.each_ref().map(|x| x * &inverse);
    let squared = scaled
        .iter()
        .fold(Rational::zero(), |sum, x| &sum + &(x * x));
    let length = rational(&squared).sqrt()?;
    Some(scaled.each_ref().map(|x| rational(x) / length))
}

fn exact(v: &[Number; 3]) -> [Rational; 3] {
    v.each_ref().map(|n| n.value().clone())
}

impl WarpBounds {
    /// The enclosure of the warp a bend or twist step states. The step has
    /// passed [`super::Warp::of`], which refuses the definitions that have
    /// no map.
    pub(crate) fn of(op: &Operation) -> Result<Option<Self>, Refusal> {
        let bad = |what: &str| super::bad(format!("the {what} has no enclosure"));
        Ok(Some(match op {
            Operation::Twist {
                axis: Axis { point, direction },
                angle,
                length,
                ..
            } => {
                let per_mm = angle
                    .value()
                    .checked_div(length.value())
                    .ok_or_else(|| bad("twist rate"))?;
                let degrees = &per_mm * &Rational::from_ratio(1, 180).expect("constant");
                Self::Twist {
                    origin: exact(&point.0).each_ref().map(rational),
                    axis: unit(&exact(&direction.0)).ok_or_else(|| bad("twist axis"))?,
                    rate: rational(&degrees) * Ball::pi(PI_BITS).to_interval(),
                }
            }
            Operation::Bend {
                axis: Axis { point, direction },
                toward,
                radius,
                ..
            } => {
                // The part of `toward` across the axis, times |a|^2, as
                // `Warp::of` takes it.
                let (a, t) = (exact(&direction.0), exact(&toward.0));
                let inner = |x: &[Rational; 3], y: &[Rational; 3]| {
                    &(&(&x[0] * &y[0]) + &(&x[1] * &y[1])) + &(&x[2] * &y[2])
                };
                let (aa, at) = (inner(&a, &a), inner(&a, &t));
                let across: [Rational; 3] =
                    std::array::from_fn(|i| &(&t[i] * &aa) - &(&a[i] * &at));
                let axis = unit(&a).ok_or_else(|| bad("bend axis"))?;
                let mid = unit(&across).ok_or_else(|| bad("bend direction"))?;
                let binormal = std::array::from_fn(|i| {
                    let (j, k) = ((i + 1) % 3, (i + 2) % 3);
                    axis[j] * mid[k] - axis[k] * mid[j]
                });
                Self::Bend {
                    origin: exact(&point.0).each_ref().map(rational),
                    axis,
                    mid,
                    binormal,
                    curvature: rational(&radius.value().recip().ok_or_else(|| bad("bend radius"))?),
                }
            }
            _ => return Ok(None),
        }))
    }

    /// The warp of a point given as three series.
    pub(super) fn map(&self, p: &Jet3) -> Jet3 {
        match self {
            Self::Twist { origin, axis, rate } => {
                let d: Jet3 = std::array::from_fn(|i| p[i].offset(-origin[i]));
                let w = dot(&d, axis);
                let across: Jet3 = std::array::from_fn(|i| d[i].sub(&w.scale(axis[i])));
                let turned = cross(axis, &across);
                let (sin, cos) = w.scale(*rate).sin_cos();
                std::array::from_fn(|i| {
                    w.scale(axis[i])
                        .offset(origin[i])
                        .add(&cos.mul(&across[i]))
                        .add(&sin.mul(&turned[i]))
                })
            }
            Self::Bend {
                origin,
                axis,
                mid,
                binormal,
                curvature,
            } => {
                let d: Jet3 = std::array::from_fn(|i| p[i].offset(-origin[i]));
                let (u, v, w) = (dot(&d, mid), dot(&d, binormal), dot(&d, axis));
                let (sin, cos) = v.scale(*curvature).sin_cos();
                let (along_mid, along_binormal) = (u.mul(&cos), u.mul(&sin));
                std::array::from_fn(|i| {
                    along_mid
                        .scale(mid[i])
                        .add(&along_binormal.scale(binormal[i]))
                        .add(&w.scale(axis[i]))
                        .offset(origin[i])
                })
            }
        }
    }

    /// For a bend, enclosures of a point's distance from the axis on the
    /// neutral plane's side (`u`) and of its length along the binormal
    /// (`v`). `None` for a twist, which has no domain rule.
    pub(super) fn bend_coordinates(&self, p: &[I; 3]) -> Option<[I; 2]> {
        let Self::Bend {
            origin,
            mid,
            binormal,
            ..
        } = self
        else {
            return None;
        };
        let d: [I; 3] = std::array::from_fn(|i| p[i] - origin[i]);
        let along = |e: &[I; 3]| d[0] * e[0] + d[1] * e[1] + d[2] * e[2];
        Some([along(mid), along(binormal)])
    }

    /// An upper bound on the warp's stretch near a box of points: the largest
    /// factor by which it lengthens a short segment with one end in `p` and
    /// the other within `margin` of it.
    ///
    /// A twist is a rotation and a shear of `rate x r` at the distance `r`
    /// from the axis, so its derivative has norm `1 + |rate| r` at most. A
    /// bend's derivative has orthogonal columns of lengths one, `|u| / R`
    /// and one.
    pub(super) fn stretch(&self, p: &[I; 3], margin: f64) -> f64 {
        use super::jet::{magnitude, one, point};
        match self {
            Self::Twist { origin, axis, rate } => {
                let d: [I; 3] = std::array::from_fn(|i| p[i] - origin[i]);
                let w = d[0] * axis[0] + d[1] * axis[1] + d[2] * axis[2];
                let squared = (0..3).fold(point(0.0), |sum, i| sum + (d[i] - w * axis[i]).square());
                let Some(radius) = squared.sqrt() else {
                    return f64::INFINITY;
                };
                let reach = point(radius.hi()) + point(margin);
                (one() + point(magnitude(rate)) * reach).hi()
            }
            Self::Bend { curvature, .. } => {
                let [u, _] = self.bend_coordinates(p).expect("a bend has coordinates");
                let reach = point(magnitude(&u)) + point(margin);
                (reach * point(magnitude(curvature))).hi().max(1.0)
            }
        }
    }

    /// For a bend, an enclosure of the radius.
    pub(super) fn bend_radius(&self) -> Option<I> {
        match self {
            Self::Bend { curvature, .. } => Some(super::jet::one() / *curvature),
            Self::Twist { .. } => None,
        }
    }
}
