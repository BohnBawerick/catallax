//! The curve where two fitted surfaces meet, chosen beside a chain of mesh edges.

use super::linalg::{V, add, cross, dot, mul, norm, perpendicular, solve, sub, unit};
use super::surface::{FittedSurface, cylindrical};
use FittedSurface::{Cone, Cylinder, Plane, Sphere, Torus};
use catallax_shapes::binary64::{Axis, Conic, Knot, blend};

/// An edge's curve. Angles run counter-clockwise about `axis` from `x`.
#[derive(Clone, Debug)]
pub(super) enum Curve {
    Line {
        origin: V,
        dir: V,
    },
    Circle {
        center: V,
        axis: V,
        x: V,
        radius: f64,
    },
    Ellipse {
        center: V,
        axis: V,
        x: V,
        major: f64,
        minor: f64,
    },
    /// A cubic spline through points of both surfaces, built once its ends are known.
    Traced,
}

use Curve::{Circle, Ellipse, Line, Traced};

/// Directions and positions of settled surfaces agree far closer than this.
const ANGLE: f64 = 1e-9;

fn circle_about(center: V, axis: V, radius: f64) -> Curve {
    Circle {
        center,
        axis,
        x: perpendicular(axis),
        radius,
    }
}

impl Curve {
    /// The nearest point of the curve; `None` for a traced curve.
    pub fn nearest(&self, p: V) -> Option<V> {
        match *self {
            Line { origin, dir } => Some(add(origin, mul(dir, dot(sub(p, origin), dir)))),
            Circle {
                center,
                axis,
                radius,
                ..
            } => {
                let (_, _, u) = cylindrical(p, center, axis);
                Some(add(center, mul(u, radius)))
            }
            Ellipse {
                center,
                axis,
                x,
                major,
                minor,
            } => {
                let y = cross(axis, x);
                let d = sub(p, center);
                let (a, b) = (dot(d, x), dot(d, y));
                let conic = Conic::Ellipse([major, minor]);
                let [[a, b], ..] = conic.jet(conic.foot([a, b]));
                Some(add(center, add(mul(x, a), mul(y, b))))
            }
            Traced => None,
        }
    }

    /// The angle of a point on a circle or ellipse, from 0 to a full turn.
    pub fn angle(&self, p: V) -> f64 {
        let (center, axis, x, a, b) = match *self {
            Circle {
                center, axis, x, ..
            } => (center, axis, x, 1.0, 1.0),
            Ellipse {
                center,
                axis,
                x,
                major,
                minor,
            } => (center, axis, x, major, minor),
            Line { .. } | Traced => return 0.0,
        };
        let d = sub(p, center);
        let t = libm::atan2(dot(d, cross(axis, x)) / b, dot(d, x) / a);
        if t < 0.0 {
            t + 2.0 * std::f64::consts::PI
        } else {
            t
        }
    }

    /// Points along a circle or an ellipse from one point of it to the next, the way it
    /// runs. They can go round its tip where the nearest points of a chord do not.
    pub fn arc(&self, from: V, to: V) -> Vec<V> {
        const PARTS: usize = 32;
        let (center, axis, x, a, b) = match *self {
            Circle {
                center,
                axis,
                x,
                radius,
            } => (center, axis, x, radius, radius),
            Ellipse {
                center,
                axis,
                x,
                major,
                minor,
            } => (center, axis, x, major, minor),
            Line { .. } | Traced => return Vec::new(),
        };
        let y = cross(axis, x);
        let start = self.angle(from);
        let whole = 2.0 * std::f64::consts::PI;
        let turn = (self.angle(to) - start).rem_euclid(whole);
        (1..PARTS)
            .map(|k| {
                let t = start + turn * k as f64 / PARTS as f64;
                let along = add(mul(x, a * libm::cos(t)), mul(y, b * libm::sin(t)));
                add(center, along)
            })
            .collect()
    }

    /// The same curve run the other way.
    pub fn reversed(self) -> Self {
        match self {
            Line { origin, dir } => Line {
                origin,
                dir: mul(dir, -1.0),
            },
            Circle {
                center,
                axis,
                x,
                radius,
            } => Circle {
                center,
                axis: mul(axis, -1.0),
                x,
                radius,
            },
            Ellipse {
                center,
                axis,
                x,
                major,
                minor,
            } => Ellipse {
                center,
                axis: mul(axis, -1.0),
                x,
                major,
                minor,
            },
            Traced => Traced,
        }
    }
}

/// A profile element in the half plane through a common axis: distance from
/// the axis first, then height.
enum Profile {
    Straight { at: [f64; 2], dir: [f64; 2] },
    Round { center: [f64; 2], radius: f64 },
}

fn profile(s: &FittedSurface, origin: V, axis: V, near: f64) -> Option<Profile> {
    let on_axis = |p: V| {
        let (h, rho, _) = cylindrical(p, origin, axis);
        (rho <= near).then_some(h)
    };
    let along = |a: V| norm(cross(a, axis)) < ANGLE;
    Some(match *s {
        Cylinder {
            origin: o,
            axis: a,
            radius,
        } if along(a) && on_axis(o).is_some() => Profile::Straight {
            at: [radius, 0.0],
            dir: [0.0, 1.0],
        },
        Cone {
            apex,
            axis: a,
            half_angle,
        } if along(a) => Profile::Straight {
            at: [0.0, on_axis(apex)?],
            dir: [
                libm::sin(half_angle),
                libm::cos(half_angle) * dot(a, axis).signum(),
            ],
        },
        Sphere { center, radius } => Profile::Round {
            center: [0.0, on_axis(center)?],
            radius,
        },
        Torus {
            center,
            axis: a,
            major,
            minor,
        } if along(a) => Profile::Round {
            center: [major, on_axis(center)?],
            radius: minor,
        },
        Plane {
            origin: o, normal, ..
        } if along(normal) => Profile::Straight {
            at: [0.0, dot(sub(o, origin), axis)],
            dir: [1.0, 0.0],
        },
        _ => return None,
    })
}

/// Meeting points of two profile elements; a touch gives one point.
fn meet_flat(a: &Profile, b: &Profile) -> Vec<[f64; 2]> {
    // The offsets either side of the foot of a circle's centre; a touch that
    // misses or overlaps by rounding counts as one point.
    let half = |r: f64, d: f64| {
        let q = r * r - d * d;
        if q.abs() <= 1e-9 * r * r {
            Some(0.0)
        } else if q > 0.0 {
            Some(q.sqrt())
        } else {
            None
        }
    };
    let pair = |at: [f64; 2], dir: [f64; 2], h: f64| {
        let end = |s: f64| [at[0] + s * h * dir[0], at[1] + s * h * dir[1]];
        if h == 0.0 {
            vec![at]
        } else {
            vec![end(1.0), end(-1.0)]
        }
    };
    match (a, b) {
        (Profile::Straight { at: p, dir: d }, Profile::Straight { at: q, dir: e }) => {
            let w = d[0] * e[1] - d[1] * e[0];
            if w.abs() < ANGLE {
                return Vec::new();
            }
            let t = ((q[0] - p[0]) * e[1] - (q[1] - p[1]) * e[0]) / w;
            vec![[p[0] + t * d[0], p[1] + t * d[1]]]
        }
        (Profile::Straight { at, dir }, Profile::Round { center, radius })
        | (Profile::Round { center, radius }, Profile::Straight { at, dir }) => {
            let t = (center[0] - at[0]) * dir[0] + (center[1] - at[1]) * dir[1];
            let foot = [at[0] + t * dir[0], at[1] + t * dir[1]];
            let d = ((foot[0] - center[0]).powi(2) + (foot[1] - center[1]).powi(2)).sqrt();
            half(*radius, d).map_or(Vec::new(), |h| pair(foot, *dir, h))
        }
        (
            Profile::Round {
                center: c,
                radius: r,
            },
            Profile::Round {
                center: e,
                radius: s,
            },
        ) => {
            let (dx, dy) = (e[0] - c[0], e[1] - c[1]);
            let d = (dx * dx + dy * dy).sqrt();
            if d < 1e-300 {
                return Vec::new();
            }
            let u = [dx / d, dy / d];
            let x = (d * d + r * r - s * s) / (2.0 * d);
            let foot = [c[0] + x * u[0], c[1] + x * u[1]];
            half(*r, x).map_or(Vec::new(), |h| pair(foot, [-u[1], u[0]], h))
        }
    }
}

fn plane_cylinder(plane: (V, V), origin: V, axis: V, radius: f64) -> Vec<Curve> {
    let (o, n) = plane;
    let lean = dot(n, axis);
    if lean.abs() < ANGLE {
        // Lines where the plane cuts the wall, or one line where it touches.
        let offset = dot(sub(origin, o), n);
        let across = unit(cross(axis, n)).unwrap_or(axis);
        let q = radius * radius - offset * offset;
        let foot = sub(origin, mul(n, offset));
        if q.abs() <= 1e-9 * radius * radius {
            return vec![Line {
                origin: foot,
                dir: axis,
            }];
        }
        if q < 0.0 {
            return Vec::new();
        }
        return [1.0, -1.0]
            .map(|s| Line {
                origin: add(foot, mul(across, s * q.sqrt())),
                dir: axis,
            })
            .into();
    }
    let center = add(origin, mul(axis, dot(sub(o, origin), n) / lean));
    let across = cross(n, axis);
    if norm(across) < ANGLE {
        return vec![circle_about(center, axis, radius)];
    }
    let minor = unit(across).expect("checked above");
    vec![Ellipse {
        center,
        axis: n,
        x: cross(minor, n),
        major: radius / lean.abs(),
        minor: radius,
    }]
}

/// Closed-form candidates for the curve where `a` meets `b`.
fn candidates(a: &FittedSurface, b: &FittedSurface, near: f64) -> Vec<Curve> {
    // Surfaces about one axis meet in circles about it.
    for (s, t) in [(a, b), (b, a)] {
        if let Some((origin, axis)) = s.axis()
            && let (Some(p), Some(q)) = (
                profile(s, origin, axis, near),
                profile(t, origin, axis, near),
            )
        {
            return meet_flat(&p, &q)
                .into_iter()
                .filter(|p| p[0] > near)
                .map(|[rho, h]| circle_about(add(origin, mul(axis, h)), axis, rho))
                .collect();
        }
    }
    match (a.clone(), b.clone()) {
        (
            Plane {
                origin: o,
                normal: n,
            },
            Plane {
                origin: p,
                normal: m,
            },
        ) => {
            let Some(dir) = unit(cross(n, m)) else {
                return Vec::new();
            };
            if norm(cross(n, m)) < 1e-6 {
                return Vec::new();
            }
            let rows = vec![n.to_vec(), m.to_vec(), dir.to_vec()];
            let Some(x) = solve(rows, vec![dot(o, n), dot(p, m), 0.0]) else {
                return Vec::new();
            };
            vec![Line {
                origin: [x[0], x[1], x[2]],
                dir,
            }]
        }
        (
            Plane {
                origin: o,
                normal: n,
            },
            Cylinder {
                origin,
                axis,
                radius,
            },
        )
        | (
            Cylinder {
                origin,
                axis,
                radius,
            },
            Plane {
                origin: o,
                normal: n,
            },
        ) => plane_cylinder((o, n), origin, axis, radius),
        (
            Plane {
                origin: o,
                normal: n,
            },
            Sphere { center, radius },
        )
        | (
            Sphere { center, radius },
            Plane {
                origin: o,
                normal: n,
            },
        ) => {
            let d = dot(sub(center, o), n);
            let q = radius * radius - d * d;
            if q <= 0.0 {
                return Vec::new();
            }
            vec![circle_about(sub(center, mul(n, d)), n, q.sqrt())]
        }
        (
            Plane {
                origin: o,
                normal: n,
            },
            Cone {
                apex,
                axis,
                half_angle,
            },
        )
        | (
            Cone {
                apex,
                axis,
                half_angle,
            },
            Plane {
                origin: o,
                normal: n,
            },
        ) if dot(sub(apex, o), n).abs() <= near && dot(n, axis).abs() < ANGLE => {
            let across = cross(n, axis);
            [1.0, -1.0]
                .map(|s| Line {
                    origin: apex,
                    dir: add(
                        mul(axis, libm::cos(half_angle)),
                        mul(across, s * libm::sin(half_angle)),
                    ),
                })
                .into()
        }
        (
            Plane {
                origin: o,
                normal: n,
            },
            Torus {
                center,
                axis,
                major,
                minor,
            },
        )
        | (
            Torus {
                center,
                axis,
                major,
                minor,
            },
            Plane {
                origin: o,
                normal: n,
            },
        ) if dot(sub(center, o), n).abs() <= near && dot(n, axis).abs() < ANGLE => {
            let across = cross(n, axis);
            [1.0, -1.0]
                .map(|s| circle_about(add(center, mul(across, s * major)), n, minor))
                .into()
        }
        (
            Sphere {
                center: c,
                radius: r,
            },
            Sphere {
                center: d,
                radius: s,
            },
        ) => {
            let Some(axis) = unit(sub(d, c)) else {
                return Vec::new();
            };
            let gap = norm(sub(d, c));
            let x = (gap * gap + r * r - s * s) / (2.0 * gap);
            let q = r * r - x * x;
            if q <= 0.0 {
                return Vec::new();
            }
            vec![circle_about(add(c, mul(axis, x)), axis, q.sqrt())]
        }
        (
            Cylinder {
                origin: o,
                axis: u,
                radius: r,
            },
            Cylinder {
                origin: p,
                axis: v,
                radius: s,
            },
        ) => {
            if norm(cross(u, v)) < ANGLE {
                let d = sub(p, o);
                let d = sub(d, mul(u, dot(d, u)));
                let Some(e) = unit(d) else {
                    return Vec::new();
                };
                let f = cross(u, e);
                return meet_flat(
                    &Profile::Round {
                        center: [0.0, 0.0],
                        radius: r,
                    },
                    &Profile::Round {
                        center: [norm(d), 0.0],
                        radius: s,
                    },
                )
                .into_iter()
                .map(|[x, y]| Line {
                    origin: add(o, add(mul(e, x), mul(f, y))),
                    dir: u,
                })
                .collect();
            }
            // Equal cylinders with crossing axes meet in two plane ellipses.
            let w = cross(u, v);
            if (r - s).abs() > near || (dot(sub(p, o), w) / norm(w)).abs() > near {
                return Vec::new();
            }
            let Some(x) = solve(
                vec![vec![1.0, -dot(u, v)], vec![dot(u, v), -1.0]],
                vec![dot(sub(p, o), u), dot(sub(p, o), v)],
            ) else {
                return Vec::new();
            };
            let at = add(o, mul(u, x[0]));
            [add(u, v), sub(u, v)]
                .into_iter()
                .filter_map(unit)
                .flat_map(|n| plane_cylinder((at, n), o, u, r))
                .collect()
        }
        // A rounded edge runs on from a straight or ball-shaped round into a
        // bent one of the same radius: they share the round's cross-section.
        (
            Cylinder {
                origin,
                axis: u,
                radius,
            },
            Torus {
                center,
                axis,
                major,
                minor,
            },
        )
        | (
            Torus {
                center,
                axis,
                major,
                minor,
            },
            Cylinder {
                origin,
                axis: u,
                radius,
            },
        ) => {
            let foot = add(origin, mul(u, dot(sub(center, origin), u)));
            if (radius - minor).abs() <= near
                && dot(u, axis).abs() < ANGLE
                && dot(sub(foot, center), axis).abs() <= near
                && (norm(sub(foot, center)) - major).abs() <= near
            {
                vec![circle_about(foot, u, minor)]
            } else {
                Vec::new()
            }
        }
        (
            Sphere { center: c, radius },
            Torus {
                center,
                axis,
                major,
                minor,
            },
        )
        | (
            Torus {
                center,
                axis,
                major,
                minor,
            },
            Sphere { center: c, radius },
        ) => {
            let (h, rho, u) = cylindrical(c, center, axis);
            if (radius - minor).abs() <= near && h.abs() <= near && (rho - major).abs() <= near {
                vec![circle_about(c, cross(axis, u), minor)]
            } else {
                Vec::new()
            }
        }
        _ => Vec::new(),
    }
}

/// The nearest point to `p` on both surfaces.
pub(super) fn onto(surfaces: &[&FittedSurface], mut p: V) -> V {
    let mut best = (f64::INFINITY, p);
    for _ in 0..200 {
        let rows: Vec<(V, f64)> = surfaces
            .iter()
            .map(|s| (s.gradient(p), s.distance(p)))
            .collect();
        let miss = rows.iter().map(|r| r.1.abs()).fold(0.0, f64::max);
        if miss < best.0 {
            best = (miss, p);
        }
        if miss < 1e-15 * (1.0 + norm(p)) {
            break;
        }
        // The least step that meets every tangent plane.
        let mut m = vec![vec![0.0; 3]; 3];
        let mut b = vec![0.0; 3];
        for (g, d) in &rows {
            for i in 0..3 {
                b[i] -= g[i] * d;
                for j in 0..3 {
                    m[i][j] += g[i] * g[j];
                }
            }
        }
        for (i, row) in m.iter_mut().enumerate() {
            row[i] += 1e-12;
        }
        let Some(step) = solve(m, b) else { break };
        let step = [step[0], step[1], step[2]];
        p = add(p, step);
        if norm(step) < 1e-16 * (1.0 + norm(p)) {
            break;
        }
    }
    best.1
}

/// The curve beside `chain` where the two surfaces meet, and how far the
/// chain's vertices lie from it.
pub(super) fn meet(
    a: &FittedSurface,
    b: &FittedSurface,
    chain: &[V],
    near: f64,
    limit: f64,
) -> Option<(Curve, f64)> {
    let miss = |c: &Curve| {
        chain
            .iter()
            .map(|&p| c.nearest(p).map_or(f64::INFINITY, |q| norm(sub(p, q))))
            .fold(0.0, f64::max)
    };
    let closed = candidates(a, b, near)
        .into_iter()
        .map(|c| {
            let d = miss(&c);
            (c, d)
        })
        .min_by(|x, y| x.1.total_cmp(&y.1));
    if let Some((c, d)) = closed
        && d <= limit
    {
        return Some((c, d));
    }
    if matches!((a, b), (Plane { .. }, Plane { .. })) {
        return None;
    }
    // Elsewhere the curve is traced, which needs the surfaces to cross clearly.
    let mut worst = 0.0f64;
    for &p in chain {
        let q = onto(&[a, b], p);
        if norm(cross(a.gradient(q), b.gradient(q))) < 0.05 {
            return None;
        }
        worst = worst.max(norm(sub(p, q)));
    }
    (worst <= limit).then_some((Traced, worst))
}

/// A cubic spline curve.
#[derive(Clone, Debug)]
pub(super) struct Spline {
    pub poles: Vec<V>,
    /// Distinct knots, the ends with multiplicity four and the rest with one.
    pub knots: Vec<f64>,
}

impl Spline {
    /// The knot vector with every multiplicity written out.
    pub fn full_knots(&self) -> Vec<f64> {
        let (a, b) = (self.knots[0], self.knots[self.knots.len() - 1]);
        let mut all = vec![a; 3];
        all.extend(&self.knots);
        all.extend([b; 3]);
        all
    }

    pub fn at(&self, u: f64) -> V {
        blend(&self.full_knots(), &self.poles, u).expect("knots in order for the poles")
    }

    /// The point at a share of its parameters, from 0 to 1.
    pub fn part(&self, share: f64) -> V {
        let (a, b) = (self.knots[0], self.knots[self.knots.len() - 1]);
        self.at(a + (b - a) * share)
    }

    /// The cubic through `points` by chord length, with knots that skip the
    /// second and last-but-one points.
    pub fn through(points: &[V]) -> Option<(Self, Vec<f64>)> {
        let mut at = vec![0.0];
        for w in points.windows(2) {
            at.push(at[at.len() - 1] + norm(sub(w[1], w[0])));
        }
        let n = points.len();
        let mut knots = vec![at[0]];
        knots.extend(&at[2..n - 2]);
        knots.push(at[n - 1]);
        let mut spline = Self {
            poles: vec![[0.0; 3]; n],
            knots,
        };
        let flat = spline.full_knots();
        let axis = Axis::new(3, &flat, n)?;
        let rows: Vec<Vec<f64>> = at
            .iter()
            .map(|&u| {
                let s = axis.span(u, Knot::Starts);
                let [shares] = axis.rows::<1>(s, u);
                let mut row = vec![0.0; n];
                row[s - 3..=s].copy_from_slice(&shares[..4]);
                row
            })
            .collect();
        for axis in 0..3 {
            let x = solve(rows.clone(), points.iter().map(|p| p[axis]).collect())?;
            for (pole, x) in spline.poles.iter_mut().zip(x) {
                pole[axis] = x;
            }
        }
        spline.poles[0] = points[0];
        spline.poles[n - 1] = points[n - 1];
        Some((spline, at))
    }
}

/// A spline within `accuracy` of the meeting curve of the two surfaces, along
/// the chain and ending at its first and last points.
pub(super) fn trace(
    a: &FittedSurface,
    b: &FittedSurface,
    chain: &[V],
    accuracy: f64,
) -> Option<Spline> {
    let last = chain.len() - 1;
    let mut parts = (8usize).div_ceil(last).max(1);
    loop {
        let mut points = Vec::new();
        for w in chain.windows(2) {
            for k in 0..parts {
                let p = add(w[0], mul(sub(w[1], w[0]), k as f64 / parts as f64));
                points.push(onto(&[a, b], p));
            }
        }
        points[0] = chain[0];
        points.push(chain[last]);
        if points.len() > 400 {
            return None;
        }
        let (spline, at) = Spline::through(&points)?;
        let good = at.windows(2).all(|w| {
            let p = spline.at((w[0] + w[1]) / 2.0);
            a.distance(p).abs().max(b.distance(p).abs()) <= accuracy
        });
        if good {
            return Some(spline);
        }
        parts *= 2;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A plane almost along a cylinder cuts it in a long thin ellipse. From a point short of
    /// its tip to one just past it the edge runs round the tip, which no nearest point of
    /// the chord shows.
    #[test]
    fn an_arc_goes_round_the_tip_of_a_thin_ellipse() {
        let ellipse = Ellipse {
            center: [0.0; 3],
            axis: [0.0, 0.0, 1.0],
            x: [1.0, 0.0, 0.0],
            major: 100.0,
            minor: 1.0,
        };
        let at = |t: f64| [100.0 * libm::cos(t), libm::sin(t), 0.0];
        let (from, to) = (at(-0.5), at(0.06));
        let far = ellipse.arc(from, to);
        let most = far.iter().map(|p| p[0]).fold(0.0, f64::max);
        assert!(most > to[0] + 0.17, "{most}");
        let chord = (0..=8).map(|k| add(from, mul(sub(to, from), f64::from(k) / 8.0)));
        let most = chord.filter_map(|p| ellipse.nearest(p)).map(|p| p[0]);
        assert!(most.fold(0.0, f64::max) < to[0] + 0.05);
    }
}
