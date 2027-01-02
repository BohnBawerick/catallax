//! Conics in their own plane.
//!
//! The nearest point of a conic lies in the quadrant of the point it is asked
//! for, since a mirror image across an axis is no nearer. There the condition
//! that the way to it is square to the curve has one root, so a bracket finds
//! it and nothing can be missed.

use super::{Frame, Strand};

/// A conic about its axes.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Conic {
    /// `(a cos t, b sin t)`.
    Ellipse([f64; 2]),
    /// `(a cosh t, b sinh t)`.
    Hyperbola([f64; 2]),
    /// `(f t^2, 2 f t)`.
    Parabola(f64),
}

/// Halvings that take any bracket down to neighbours.
const HALVINGS: usize = 1100;
/// The greatest root of a function between zero, where it is not positive, and
/// a place where it is not negative. Past that root it has to rise. Newton's
/// steps, or halves where one leaves what is left.
fn greatest_root(from: f64, value: impl Fn(f64) -> [f64; 2]) -> f64 {
    let (mut low, mut high) = (0.0, from);
    let mut t = from;
    for _ in 0..HALVINGS {
        let [h, slope] = value(t);
        if h > 0.0 {
            high = t;
        } else {
            low = t;
        }
        let step = t - h / slope;
        let next = if low < step && step < high {
            step
        } else {
            low + 0.5 * (high - low)
        };
        if next <= low || next >= high {
            break;
        }
        t = next;
    }
    high
}

impl Conic {
    /// The point, and its first and second derivative.
    pub fn jet(&self, t: f64) -> [[f64; 2]; 3] {
        match *self {
            Self::Ellipse([a, b]) => {
                let (s, c) = libm::sincos(t);
                [[a * c, b * s], [-a * s, b * c], [-a * c, -b * s]]
            }
            Self::Hyperbola([a, b]) => {
                let (s, c) = (libm::sinh(t), libm::cosh(t));
                [[a * c, b * s], [a * s, b * c], [a * c, b * s]]
            }
            Self::Parabola(f) => [
                [f * t * t, 2.0 * f * t],
                [2.0 * f * t, 2.0 * f],
                [2.0 * f, 0.0],
            ],
        }
    }
    /// The parameter of a point of the conic.
    pub fn parameter(&self, [x, y]: [f64; 2]) -> f64 {
        match *self {
            Self::Ellipse([a, b]) => libm::atan2(y / b, x / a),
            Self::Hyperbola([_, b]) => libm::asinh(y / b),
            Self::Parabola(f) => y / (2.0 * f),
        }
    }
    /// The part between two parameters as a rational spline of the second degree
    /// ("The NURBS Book", section 7.3), in a frame's first two directions. It
    /// has the same points at the same knots and runs between them at a speed
    /// of its own. `None` for a part of no length.
    pub fn strand(&self, f: &Frame, [low, high]: [f64; 2]) -> Option<Strand> {
        let step = match self {
            Self::Ellipse(_) => std::f64::consts::FRAC_PI_2,
            Self::Hyperbola(_) => 1.0,
            Self::Parabola(_) => f64::INFINITY,
        };
        let parts = ((high - low) / step).ceil().max(1.0);
        if !(low < high && parts < 4096.0) {
            return None;
        }
        let count = parts as usize;
        // The last part ends at the end itself, which the quotient may miss.
        let at = |k: usize| {
            if k == count {
                high
            } else {
                low + (high - low) * k as f64 / parts
            }
        };
        let place = |[x, y]: [f64; 2], w: f64| {
            let p = f.point([x / w, y / w, 0.0]);
            [p[0] * w, p[1] * w, p[2] * w, w]
        };
        let mut knots = vec![low; 3];
        let mut controls = vec![place(self.jet(low)[0], 1.0)];
        for k in 1..=count {
            let (s, t) = (at(k - 1), at(k));
            let (middle, half) = (0.5 * (s + t), 0.5 * (t - s));
            // Where the tangents at both ends meet, times the weight.
            let (corner, w) = match *self {
                Self::Ellipse(_) => (self.jet(middle)[0], libm::cos(half)),
                Self::Hyperbola(_) => (self.jet(middle)[0], libm::cosh(half)),
                Self::Parabola(f) => ([f * s * t, f * (s + t)], 1.0),
            };
            controls.extend([place(corner, w), place(self.jet(t)[0], 1.0)]);
            knots.extend([t; 2]);
        }
        knots.push(high);
        Strand::new(2, knots, controls)
    }
    /// The parameter of the point that [`Self::strand`] has at `x`, between two
    /// of its knots.
    pub fn between(&self, [s, t]: [f64; 2], x: f64) -> f64 {
        let share = (x - s) / (t - s);
        let half = 0.5 * (t - s);
        // About the middle of the part, where it is its own mirror image.
        let (ahead, ends) = (
            2.0 * share - 1.0,
            share * share + (1.0 - share) * (1.0 - share),
        );
        let turn = match self {
            Self::Ellipse(_) => {
                libm::atan2(ahead * libm::sin(half), ends * libm::cos(half) + 1.0 - ends)
            }
            Self::Hyperbola(_) => {
                libm::atanh(ahead * libm::sinh(half) / (ends * libm::cosh(half) + 1.0 - ends))
            }
            Self::Parabola(_) => return x,
        };
        s + half + turn
    }
    /// The conic's own parameter at a parameter `x` of [`Self::strand`]: the
    /// knots of the strand say which of its parts `x` is in. In a part of no
    /// length it is `x` itself.
    pub fn of_strand(&self, strand: &Strand, x: f64) -> f64 {
        let breaks = strand.breaks();
        let after = breaks.partition_point(|knot| *knot <= x);
        let [low, high] = strand.domain();
        let from = if after == 0 { low } else { breaks[after - 1] };
        let to = breaks.get(after).copied().unwrap_or(high);
        if from < to {
            self.between([from, to], x)
        } else {
            x
        }
    }
    /// The parameter of the nearest point of the whole conic.
    pub fn foot(&self, [x, y]: [f64; 2]) -> f64 {
        match *self {
            Self::Ellipse([a, b]) => {
                let flip = [x * a, y * b].map(|side| if side < 0.0 { -1.0 } else { 1.0 });
                let [c, s] = quadrant([a.abs(), b.abs()], [x.abs(), y.abs()]);
                libm::atan2(flip[1] * s, flip[0] * c)
            }
            Self::Hyperbola([a, b]) => {
                let side = if y * b < 0.0 { -1.0 } else { 1.0 };
                let (x, y) = (x * a, (y * b).abs());
                let size = a * a + b * b;
                let from = libm::asinh((x.abs() + y) / size);
                side * greatest_root(from, |t| {
                    let c = libm::cosh(t);
                    [
                        size * libm::sinh(t) - x * libm::tanh(t) - y,
                        size * c - x / (c * c),
                    ]
                })
            }
            Self::Parabola(f) => {
                let side = if y * f < 0.0 { -1.0 } else { 1.0 };
                let (x, y) = (x / f - 2.0, (y / f).abs());
                let from = x.max(0.0).sqrt() + libm::cbrt(y);
                side * greatest_root(from, |t| [t * (t * t - x) - y, 3.0 * t * t - x])
            }
        }
    }
}

/// The nearest point of an ellipse in the first quadrant to one there, as the
/// cosine and sine of its parameter. Source: Eberly, "Distance from a point to
/// an ellipse, an ellipsoid, or a hyperellipsoid", 2013, section 2.
fn quadrant([a, b]: [f64; 2], [x, y]: [f64; 2]) -> [f64; 2] {
    if a < b {
        let [s, c] = quadrant([b, a], [y, x]);
        return [c, s];
    }
    if y <= 0.0 {
        let (over, spread) = (a * x, (a - b) * (a + b));
        return if over < spread {
            let c = over / spread;
            [c, ((1.0 - c) * (1.0 + c)).sqrt()]
        } else {
            [1.0, 0.0]
        };
    }
    if x <= 0.0 {
        return [0.0, 1.0];
    }
    // The unknown is Eberly's plus one. Near the long axis it is as small as the
    // point is close to it, and the difference from one would have no digits.
    let (ratio, [p, q]) = ((a / b) * (a / b), [x / a, y / b]);
    let spread = ((a - b) / b) * ((a + b) / b);
    let sides = |w: f64| [ratio * p / (w + spread), q / w];
    let (mut low, mut high) = (q, (ratio * p).hypot(q));
    for _ in 0..HALVINGS {
        let middle = low + 0.5 * (high - low);
        if middle <= low || middle >= high {
            break;
        }
        let [c, s] = sides(middle);
        if c.hypot(s) > 1.0 {
            low = middle;
        } else {
            high = middle;
        }
    }
    sides(high)
}
