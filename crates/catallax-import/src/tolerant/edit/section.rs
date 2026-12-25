//! The curves two surfaces share: a line, a circle or an ellipse where it is
//! one, and otherwise a curve walked on both and fitted once.

use catallax_numbers::{Decider, Refusal};

use super::geom::{
    Bounds, Curve, Foot, Frame, Held, Node, Spline, Surface, V, add, along, aslant, cross, dist,
    dot, mid, mul, norm, square_to, sub, unit,
};
use super::roots::{bisect, crossings};
use super::solid::refuse;

/// What two surfaces share inside a box.
#[derive(Clone, Debug, Default)]
pub(crate) struct Shared {
    pub curves: Vec<Section>,
    /// Where curves meet: points at which both surfaces have one normal, and
    /// the apex of a cone. A curve that was walked ends at each.
    pub corners: Vec<V>,
    /// Points where the surfaces only touch.
    pub touch: Vec<V>,
}

/// A shared curve and the part of it that was found. A closed one starts and
/// ends at one point.
#[derive(Clone, Debug)]
pub(crate) struct Section {
    pub curve: Curve,
    pub range: [f64; 2],
    pub closed: bool,
}

impl Section {
    fn round(f: Frame, a: f64, b: f64) -> Self {
        Self {
            curve: Curve::Ellipse { f, a, b },
            range: [0.0, std::f64::consts::TAU],
            closed: true,
        }
    }
    /// The nearest point of the curve.
    fn near(&self, p: V) -> V {
        let t = self.curve.project(p, 0.5 * (self.range[0] + self.range[1]));
        self.curve.point(t)
    }
    fn line(o: V, d: V, bounds: &Bounds) -> Option<Self> {
        let d = unit(d)?;
        Some(Self {
            curve: Curve::Line { o, d },
            range: bounds.clip(o, d)?,
            closed: false,
        })
    }
}

/// How far two directions or axes may differ, over the size of the place
/// they are compared in, and count as one.
const SAME: f64 = 1e-7;

/// Surfaces that go no deeper into each other than this touch, and share no
/// curve there. Edges that keep within the same distance have one contact, so
/// every pair has a curve or a contact and never both.
const TOUCH: f64 = super::boolean::CONTACT;

/// The half plane section of a surface of revolution.
enum Profile {
    /// All radii at one height.
    Level(f64),
    /// A radius that changes evenly with the height.
    Slant {
        r: f64,
        slope: f64,
    },
    Round {
        r: f64,
        h: f64,
        radius: f64,
    },
}

fn profile(s: &Surface, o: V, z: V, size: f64) -> Option<Profile> {
    let one = |f: &Frame| {
        let s = norm(cross(f.z, z));
        let off = sub(f.o, o);
        s * size < SAME && norm(cross(off, z)) < SAME
    };
    let height = |f: &Frame| dot(sub(f.o, o), z);
    Some(match s {
        Surface::Plane(f) if norm(cross(f.z, z)) * size < SAME => Profile::Level(height(f)),
        Surface::Cylinder { f, r } if one(f) => Profile::Slant { r: *r, slope: 0.0 },
        Surface::Cone { f, r, slope } if one(f) => {
            let slope = if dot(f.z, z) > 0.0 { *slope } else { -slope };
            Profile::Slant {
                r: r - slope * height(f),
                slope,
            }
        }
        Surface::Sphere { f, r } if norm(cross(sub(f.o, o), z)) < SAME => Profile::Round {
            r: 0.0,
            h: height(f),
            radius: *r,
        },
        Surface::Torus { f, major, minor } if one(f) => Profile::Round {
            r: *major,
            h: height(f),
            radius: *minor,
        },
        _ => return None,
    })
}

/// The radii and heights two profiles share.
fn shared(a: &Profile, b: &Profile) -> Vec<[f64; 2]> {
    let mut out = Vec::new();
    match (a, b) {
        (Profile::Level(h), Profile::Slant { r, slope })
        | (Profile::Slant { r, slope }, Profile::Level(h)) => out.push([r + slope * h, *h]),
        (Profile::Level(at), Profile::Round { r, h, radius })
        | (Profile::Round { r, h, radius }, Profile::Level(at)) => {
            let d = at - h;
            let half = radius * radius - d * d;
            if d.abs() < radius - TOUCH {
                out.extend([[r + half.sqrt(), *at], [r - half.sqrt(), *at]]);
            }
        }
        (Profile::Slant { r, slope }, Profile::Slant { r: q, slope: t }) => {
            if (slope - t).abs() > 1e-9 {
                let h = (q - r) / (slope - t);
                out.push([r + slope * h, h]);
            }
        }
        (Profile::Slant { r: q, slope }, Profile::Round { r, h, radius })
        | (Profile::Round { r, h, radius }, Profile::Slant { r: q, slope }) => {
            // (q + slope x - r)^2 + (x - h)^2 = radius^2
            let e = q - r;
            let a = slope * slope + 1.0;
            let b = 2.0 * (e * slope - h);
            let c = e * e + h * h - radius * radius;
            let d = b * b - 4.0 * a * c;
            if (e + slope * h).abs() / a.sqrt() < radius - TOUCH && d > 0.0 {
                for s in [d.sqrt(), -d.sqrt()] {
                    let x = (s - b) / (2.0 * a);
                    out.push([q + slope * x, x]);
                }
            }
        }
        (
            Profile::Round { r, h, radius },
            Profile::Round {
                r: q,
                h: k,
                radius: s,
            },
        ) => {
            let (dr, dh) = (q - r, k - h);
            let d = dr.hypot(dh);
            if d > 1e-9 && d < radius + s - TOUCH && d > (radius - s).abs() + TOUCH {
                let x = (d * d + radius * radius - s * s) / (2.0 * d);
                let y = radius * radius - x * x;
                if y > 0.0 {
                    let (ur, uh) = (dr / d, dh / d);
                    for y in [y.sqrt(), -y.sqrt()] {
                        out.push([r + x * ur - y * uh, h + x * uh + y * ur]);
                    }
                }
            }
        }
        (Profile::Level(_), Profile::Level(_)) => {}
    }
    out.retain(|[r, _]| *r > 1e-9);
    out
}

fn closed_form(a: &Surface, b: &Surface, bounds: &Bounds) -> Option<Vec<Section>> {
    let size = bounds.size().max(1.0);
    let center = super::geom::mid(bounds.low, bounds.high);
    if let (Surface::Plane(f), Surface::Plane(g)) = (a, b) {
        let d = cross(f.z, g.z);
        let s = norm(d);
        if s < 1e-9 {
            return Some(Vec::new());
        }
        // The point of the line nearest the middle of the place.
        let (ha, hb) = (dot(sub(center, f.o), f.z), dot(sub(center, g.o), g.z));
        let c = dot(f.z, g.z);
        let det = 1.0 - c * c;
        let (x, y) = ((ha - c * hb) / det, (hb - c * ha) / det);
        let o = along(along(center, f.z, -x), g.z, -y);
        return Some(Section::line(o, d, bounds).into_iter().collect());
    }
    // One axis for both.
    let axis = a.axis().or_else(|| b.axis()).or_else(|| match (a, b) {
        (Surface::Sphere { f, .. }, Surface::Sphere { f: g, .. }) => {
            unit(sub(g.o, f.o)).map(|z| (f.o, z))
        }
        (Surface::Sphere { f, .. }, Surface::Plane(g))
        | (Surface::Plane(g), Surface::Sphere { f, .. }) => Some((f.o, g.z)),
        _ => None,
    });
    if let Some((o, z)) = axis
        && let (Some(p), Some(q)) = (profile(a, o, z, size), profile(b, o, z, size))
    {
        return Some(
            shared(&p, &q)
                .into_iter()
                .filter_map(|[r, h]| {
                    Some(Section::round(Frame::new(along(o, z, h), z, None)?, r, r))
                })
                .collect(),
        );
    }
    match (a, b) {
        (Surface::Plane(p), Surface::Cylinder { f, r })
        | (Surface::Cylinder { f, r }, Surface::Plane(p)) => {
            let c = dot(p.z, f.z);
            if c.abs() * size < SAME {
                let n = unit(along(p.z, f.z, -c))?;
                let d = dot(sub(p.o, f.o), n);
                if d.abs() >= *r - TOUCH {
                    return Some(Vec::new());
                }
                let foot = along(f.o, n, d);
                let side = mul(cross(n, f.z), (r * r - d * d).sqrt());
                return Some(
                    [add(foot, side), sub(foot, side)]
                        .into_iter()
                        .filter_map(|o| Section::line(o, f.z, bounds))
                        .collect(),
                );
            }
            let o = along(f.o, f.z, dot(sub(p.o, f.o), p.z) / c);
            // Long thin ellipses are walked instead: their ends are far away.
            if c.abs() < 0.02 {
                return None;
            }
            let x = unit(along(f.z, p.z, -c))?;
            Some(vec![Section::round(
                Frame::new(o, p.z, Some(x))?,
                r / c.abs(),
                *r,
            )])
        }
        (Surface::Plane(p), Surface::Torus { f, major, minor })
        | (Surface::Torus { f, major, minor }, Surface::Plane(p))
            if dot(p.z, f.z).abs() * size < SAME && dot(sub(p.o, f.o), p.z).abs() < SAME =>
        {
            let x = unit(cross(p.z, f.z))?;
            Some(
                [1.0, -1.0]
                    .into_iter()
                    .filter_map(|s| {
                        Some(Section::round(
                            Frame::new(along(f.o, x, s * major), p.z, Some(x))?,
                            *minor,
                            *minor,
                        ))
                    })
                    .collect(),
            )
        }
        (Surface::Plane(p), Surface::Cone { f, r, slope })
        | (Surface::Cone { f, r, slope }, Surface::Plane(p)) => {
            // Through the apex: two generators.
            let apex = along(f.o, f.z, -r / slope);
            if dot(sub(p.o, apex), p.z).abs() >= SAME {
                return None;
            }
            let c = dot(p.z, f.z);
            let n = unit(along(p.z, f.z, -c))?;
            let flat = (1.0 - c * c).max(0.0).sqrt();
            // A generator at angle w from n: slope cos(w) flat + c = 0.
            let cos = -c / (slope * flat);
            if cos.abs() >= 1.0 {
                return Some(Vec::new());
            }
            let sin = (1.0 - cos * cos).sqrt();
            let m = cross(f.z, n);
            Some(
                [sin, -sin]
                    .into_iter()
                    .filter_map(|s| {
                        let e = add(mul(n, cos), mul(m, s));
                        Section::line(apex, add(f.z, mul(e, *slope)), bounds)
                    })
                    .collect(),
            )
        }
        (Surface::Cylinder { f, r }, Surface::Cylinder { f: g, r: s })
            if norm(cross(f.z, g.z)) * size < SAME =>
        {
            let off = sub(g.o, f.o);
            let off = along(off, f.z, -dot(off, f.z));
            let d = norm(off);
            if d >= r + s - TOUCH || d <= (r - s).abs() + TOUCH || d < 1e-12 {
                return Some(Vec::new());
            }
            let u = mul(off, 1.0 / d);
            let x = (d * d + r * r - s * s) / (2.0 * d);
            let y = (r * r - x * x).max(0.0).sqrt();
            let w = cross(f.z, u);
            Some(
                [y, -y]
                    .into_iter()
                    .filter_map(|y| Section::line(add(along(f.o, u, x), mul(w, y)), f.z, bounds))
                    .collect(),
            )
        }
        _ => None,
    }
}

/// Points where two surfaces touch without going through each other, inside a
/// box: several along a line or a circle. Pairs with no closed form are read
/// by [`sections`].
fn touches(a: &Surface, b: &Surface, bounds: &Bounds) -> Vec<V> {
    let size = bounds.size().max(1.0);
    let center = super::geom::mid(bounds.low, bounds.high);
    let near = |x: f64| x.abs() <= TOUCH;
    let along_line = |o: V, d: V| -> Vec<V> {
        bounds.clip(o, d).map_or(Vec::new(), |[from, to]| {
            (0..=8)
                .map(|k| {
                    along(
                        o,
                        d,
                        from + (to - from) * (0.03 + 0.94 * f64::from(k) / 8.0),
                    )
                })
                .collect()
        })
    };
    // One axis for both: the half plane sections touch at a radius and height.
    let axis = a.axis().or_else(|| b.axis()).or_else(|| match (a, b) {
        (Surface::Sphere { f, .. }, Surface::Sphere { f: g, .. }) => {
            unit(sub(g.o, f.o)).map(|z| (f.o, z))
        }
        (Surface::Sphere { f, .. }, Surface::Plane(g))
        | (Surface::Plane(g), Surface::Sphere { f, .. }) => Some((f.o, g.z)),
        _ => None,
    });
    if let Some((o, z)) = axis
        && let (Some(p), Some(q)) = (profile(a, o, z, size), profile(b, o, z, size))
    {
        let mut at: Vec<[f64; 2]> = Vec::new();
        match (&p, &q) {
            (Profile::Level(level), Profile::Round { r, h, radius })
            | (Profile::Round { r, h, radius }, Profile::Level(level))
                if near((level - h).abs() - radius) =>
            {
                at.push([*r, *level]);
            }
            (Profile::Slant { r: q, slope }, Profile::Round { r, h, radius })
            | (Profile::Round { r, h, radius }, Profile::Slant { r: q, slope }) => {
                // The foot of the round's center on the line, on both sides
                // of the axis.
                let long = slope * slope + 1.0;
                for r in [*r, -r] {
                    let x = (h - slope * (q - r)) / long;
                    let foot = [q + slope * x, x];
                    if near((foot[0] - r).hypot(foot[1] - h) - radius) {
                        at.push(foot);
                    }
                }
            }
            (
                Profile::Round { r, h, radius },
                Profile::Round {
                    r: q,
                    h: k,
                    radius: s,
                },
            ) => {
                let (dr, dh) = (q - r, k - h);
                let d = dr.hypot(dh);
                if d > 1e-9 && (near(d - radius - s) || near(d - (radius - s).abs())) {
                    let way = if near(d - radius - s) || radius > s {
                        1.0
                    } else {
                        -1.0
                    };
                    at.push([r + way * radius * dr / d, h + way * radius * dh / d]);
                }
            }
            _ => {}
        }
        return at
            .into_iter()
            .filter_map(|[r, h]| Some((r, Frame::new(along(o, z, h), z, None)?)))
            .flat_map(|(r, f)| {
                (0..16).map(move |k| {
                    let (s, c) = libm::sincos(0.3 + f64::from(k) * std::f64::consts::PI / 8.0);
                    f.point([r * c, r * s, 0.0])
                })
            })
            .collect();
    }
    match (a, b) {
        (Surface::Plane(p), Surface::Cylinder { f, r })
        | (Surface::Cylinder { f, r }, Surface::Plane(p))
            if dot(p.z, f.z).abs() * size < SAME =>
        {
            let d = dot(sub(p.o, f.o), p.z);
            if near(d.abs() - r) {
                return along_line(along(f.o, p.z, d), f.z);
            }
        }
        (Surface::Plane(p), Surface::Cone { f, r, slope })
        | (Surface::Cone { f, r, slope }, Surface::Plane(p)) => {
            // Along a generator: the plane holds the apex, and leans from the
            // axis as the cone does.
            let apex = along(f.o, f.z, -r / slope);
            let c = dot(p.z, f.z);
            let lean = slope.abs() / slope.hypot(1.0);
            if near(dot(sub(p.o, apex), p.z))
                && ((c.abs() - lean) * size).abs() < TOUCH
                && let Some(d) = unit(along(f.z, p.z, -c))
            {
                return along_line(along(center, p.z, dot(sub(apex, center), p.z)), d)
                    .into_iter()
                    .map(|q| along(apex, d, dot(sub(q, apex), d)))
                    .collect();
            }
        }
        (Surface::Cylinder { f, r }, Surface::Cylinder { f: g, r: s })
            if norm(cross(f.z, g.z)) * size < SAME =>
        {
            let off = sub(g.o, f.o);
            let off = along(off, f.z, -dot(off, f.z));
            let d = norm(off);
            if d > 1e-9 && (near(d - r - s) || near(d - (r - s).abs())) {
                let way = if near(d - r - s) || r > s { 1.0 } else { -1.0 };
                return along_line(along(f.o, off, way * r / d), f.z);
            }
        }
        _ => {}
    }
    Vec::new()
}

/// The points at which a surface comes to a tip, and has no normal.
fn apexes(s: &Surface) -> Vec<V> {
    match s {
        Surface::Cone { f, r, slope } => vec![along(f.o, f.z, -r / slope)],
        Surface::Revolution { curve, f, range } => range
            .iter()
            .filter(|v| super::geom::on_axis(curve, f, **v))
            .filter(|v| {
                let way = curve.tangent(**v);
                way.is_some_and(|way| dot(way, f.z).abs() > 1e-6)
            })
            .map(|v| curve.point(*v))
            .collect(),
        _ => Vec::new(),
    }
}

/// Two surfaces while a point is walked on both.
struct Walk<'a> {
    surfaces: [&'a Surface; 2],
    /// The size of the place.
    size: f64,
    seeds: [Option<[f64; 2]>; 2],
}

/// A point on both surfaces with the direction of their shared curve.
#[derive(Clone, Copy, Debug)]
struct Step {
    p: V,
    t: V,
    /// The sine of the angle the surfaces meet at. It is signed: along one
    /// curve it changes sign where the surfaces have one normal.
    sine: f64,
}
impl Step {
    /// The step with its direction on the side of another.
    fn facing(self, way: V) -> Self {
        if dot(self.t, way) < 0.0 {
            Self {
                t: mul(self.t, -1.0),
                sine: -self.sine,
                ..self
            }
        } else {
            self
        }
    }
}

impl Walk<'_> {
    fn feet(&mut self, p: V) -> [super::geom::Foot; 2] {
        std::array::from_fn(|i| {
            let patch = matches!(self.surfaces[i], Surface::Patch(_));
            let foot = self.surfaces[i].foot(p, self.seeds[i].filter(|_| patch));
            self.seeds[i] = Some(foot.uv);
            foot
        })
    }

    /// Whether the shared curve runs from one point to the next, and has not
    /// been left for another branch: near a place where the surfaces nearly
    /// touch, two branches pass each other closely.
    fn follows(&mut self, from: Step, to: Step, way: f64) -> bool {
        self.runs_on(from, to, way, 0)
    }

    /// [`Self::follows`] at a depth of halving. Where the curve is not where the
    /// ends of the step say, both halves of it have to follow: two loops that
    /// nearly meet have a gap between them that one point does not show.
    fn runs_on(&mut self, from: Step, to: Step, way: f64, depth: u32) -> bool {
        let long = dist(from.p, to.p);
        let bend = if dot(to.t, from.t) < 0.0 {
            add(from.t, to.t)
        } else {
            sub(from.t, to.t)
        };
        let middle = along(mid(from.p, to.p), bend, way * long / 8.0);
        let Some(step) = self.settle(middle, Some(from.t)) else {
            return false;
        };
        let off = dist(step.p, middle);
        if off > 0.05 * long || dot(step.t, from.t).abs() <= 0.99 {
            return false;
        }
        let step = step.facing(from.t);
        off <= 1e-3 * long + TOUCH
            || depth < 8
                && self.runs_on(from, step, way, depth + 1)
                && self.runs_on(step, to, way, depth + 1)
    }

    /// The point near another where both surfaces have one normal: where the
    /// distance between them neither grows nor falls. `Some(None)` where they
    /// are more than a touch apart there, and `None` where no such point was
    /// come to. Their curves cross at such a point or it is alone
    /// (Patrikalakis and Maekawa, "Shape Interrogation for Computer Aided
    /// Design and Manufacturing", 2002, section 5.8). Gauss-Newton steps bring
    /// the distance from the first surface and the cross product of the normals
    /// to nothing, no farther than `reach` away.
    fn still(&mut self, start: V, reach: f64) -> Option<Option<V>> {
        let size = self.size;
        let mut read = |p: V| -> Option<(f64, V, V, f64)> {
            let [a, b] = self.feet(p);
            (!a.border && !b.border)
                .then(|| (a.signed, a.normal, cross(a.normal, b.normal), b.signed))
        };
        let h = 1e-5 * size;
        let mut p = start;
        for _ in 0..40 {
            let (off, n, turn, _) = read(p)?;
            // The rows of the derivative: the distance, then the product's
            // three parts as lengths over the size of the place.
            let mut rows: Vec<(V, f64)> = vec![(n, off)];
            let mut slopes = [[0.0; 3]; 3];
            for (k, slope) in slopes.iter_mut().enumerate() {
                let mut e = [0.0; 3];
                e[k] = h;
                let (more, less) = (read(add(p, e))?.2, read(sub(p, e))?.2);
                *slope = mul(sub(more, less), 0.5 * size / h);
            }
            for i in 0..3 {
                rows.push((slopes.map(|slope| slope[i]), size * turn[i]));
            }
            let mut m = [[0.0; 3]; 3];
            let mut rhs = [0.0; 3];
            for (row, value) in &rows {
                for i in 0..3 {
                    rhs[i] -= row[i] * value;
                    for j in 0..3 {
                        m[i][j] += row[i] * row[j];
                    }
                }
            }
            // Along a line of contact every point will do, so the nearest does.
            let least = 1e-12 * (m[0][0] + m[1][1] + m[2][2]);
            for (i, row) in m.iter_mut().enumerate() {
                row[i] += least;
            }
            let det = dot(m[0], cross(m[1], m[2]));
            if det.is_nan() || det <= 0.0 {
                return None;
            }
            let columns = [cross(m[1], m[2]), cross(m[2], m[0]), cross(m[0], m[1])];
            let step: V =
                std::array::from_fn(|i| (0..3).map(|k| columns[k][i] * rhs[k]).sum::<f64>() / det);
            p = add(p, step);
            if dist(p, start) > reach {
                return None;
            }
            if norm(step) < 1e-12 {
                break;
            }
        }
        let (off, n, turn, gap) = read(p)?;
        if off.abs() > TOUCH || norm(turn) * size > TOUCH {
            return None;
        }
        // Halfway between the two surfaces.
        Some((gap.abs() <= TOUCH).then(|| along(p, n, -0.5 * (off + gap))))
    }

    /// The point near another where both surfaces have one normal, if they
    /// touch there.
    fn one_normal(&mut self, start: V, reach: f64) -> Option<V> {
        self.still(start, reach).flatten()
    }

    /// The point at which the surfaces touch round a point of both, if its
    /// place is no more than a touch.
    ///
    /// The surfaces part as the square of the way from such a point, and the
    /// sine of their angle grows evenly. So where the way is more than twice the
    /// touch over the sine, they are more than a touch apart in between.
    fn touching(&mut self, step: &Step) -> Option<V> {
        self.one_normal(step.p, 2.0 * TOUCH / step.sine.abs())
    }

    /// The point with one normal that a step runs into or over. The sine of
    /// the angle between the surfaces falls evenly to nothing there and goes on
    /// past it with the other sign, so two readings say where it is.
    fn corner_ahead(&mut self, from: Step, to: Step) -> Option<V> {
        let fall = 1.0 - to.sine / from.sine;
        if fall < 0.5 {
            return None;
        }
        let long = dist(from.p, to.p);
        let start = along(from.p, sub(to.p, from.p), 1.0 / fall);
        let p = self.one_normal(start, long)?;
        // The curve has hardly turned on the way to it.
        let way = unit(sub(p, from.p))?;
        let straight = dot(way, from.t).abs() > 0.98;
        (straight && dot(way, unit(sub(to.p, from.p))?) > 0.98).then_some(p)
    }

    /// The steps that the shared curves take away from a point at which both
    /// surfaces have one normal.
    ///
    /// On a small circle about the point, one surface's height over the other
    /// changes sign once for each. The circle is as wide as it must be for the
    /// height to be more than a touch on both sides.
    fn arms(&mut self, p: V) -> Vec<Step> {
        let size = self.size;
        // The surface whose apex the point is has no normal there.
        let sharp = |s: &Surface| apexes(s).iter().any(|q| dist(*q, p) <= TOUCH);
        if sharp(self.surfaces[0]) && !sharp(self.surfaces[1]) {
            self.surfaces.swap(0, 1);
            let mut out = self.arms(p);
            self.surfaces.swap(0, 1);
            self.seeds = [None, None];
            for step in &mut out {
                step.sine = -step.sine;
            }
            return out;
        }
        let n = self.feet(p)[0].normal;
        let x = square_to(n);
        let y = cross(n, x);
        let ray = |angle: f64| {
            let (s, c) = libm::sincos(angle);
            add(mul(x, c), mul(y, s))
        };
        const TURN: f64 = std::f64::consts::TAU;
        const N: usize = 16;
        let mut radius = 1e-3 * size;
        let (angles, radius) = loop {
            // Nothing that is no number is within it either.
            if radius.is_nan() || radius <= 0.0 || radius > 0.125 * size {
                return Vec::new();
            }
            let mut height = |angle: f64| self.height(along(p, ray(angle), radius));
            let even: Vec<f64> = (0..N).map(|k| TURN * k as f64 / N as f64).collect();
            let read: Vec<Option<f64>> = even.iter().map(|a| height(*a)).collect();
            // The height goes twice up and down round the circle; where it is
            // greatest and least, however narrow, follows from its second
            // harmonic.
            let part = |of: fn(f64) -> f64| -> f64 {
                even.iter()
                    .zip(&read)
                    .map(|(a, h)| h.unwrap_or(0.0) * of(2.0 * a))
                    .sum()
            };
            let top = 0.5 * libm::atan2(part(libm::sin), part(libm::cos));
            let mut angles = even;
            angles.extend((0..4).map(|k| (top + 0.25 * TURN * f64::from(k)).rem_euclid(TURN)));
            angles.sort_by(f64::total_cmp);
            let all: Vec<f64> = angles.iter().filter_map(|a| height(*a)).collect();
            let most = all.iter().copied().fold(0.0, f64::max);
            let least = all.iter().copied().fold(0.0, f64::min);
            if most >= 10.0 * TOUCH && least <= -10.0 * TOUCH {
                break (angles, radius);
            }
            radius *= 2.0;
        };
        let mut out = Vec::new();
        for (k, a) in angles.iter().enumerate() {
            let b = angles.get(k + 1).copied().unwrap_or(angles[0] + TURN);
            let mut height = |angle: f64| self.height(along(p, ray(angle), radius));
            let Some(angle) = bisect(&mut height, [*a, b]) else {
                continue;
            };
            let way = ray(angle);
            self.seeds = [None, None];
            if let Some(step) = self.settle(along(p, way, radius), Some(way)) {
                out.push(step.facing(way));
            }
        }
        out
    }

    /// The height of the first surface over the second, near a point.
    fn height(&mut self, p: V) -> Option<f64> {
        let [a, _] = self.feet(p);
        let [on, b] = self.feet(along(p, a.normal, -a.signed));
        (!on.border && !b.border).then_some(b.signed)
    }

    /// Whether a step along a curve goes over a point of the same curve that is
    /// travelled the same way: the point is between the step's ends, not across
    /// a narrow loop from them. The arc of the step only says where to look, as
    /// the curve may bend more than its ends tell.
    fn goes_over(&mut self, from: &Step, to: &Step, way: f64, p: &Step) -> bool {
        let chord = sub(to.p, from.p);
        let long = norm(chord);
        let s = dot(sub(p.p, from.p), chord) / (long * long);
        if !(s > 0.0 && s <= 1.0 + 1e-9)
            || dot(p.t, from.t) <= 0.0
            || dist(p.p, from.p) > 1.1 * long
        {
            return false;
        }
        let node = |t: f64, step: &Step| Node {
            t,
            p: step.p,
            d: [mul(step.t, way); 2],
        };
        let arc = Curve::Spline(Spline::hermite(&[node(0.0, from), node(long, to)]));
        let t = arc.refine(p.p, s * long, Some([0.0, long]));
        // The point is in the plane square to the arc there.
        self.settle(arc.point(t), arc.tangent(t))
            .is_some_and(|on| dist(on.p, p.p) <= TOUCH / p.sine.abs().max(1e-3))
    }

    /// The nearest point of both surfaces in the plane through `p` square to
    /// `t`, or square to the shared direction.
    fn settle(&mut self, start: V, t: Option<V>) -> Option<Step> {
        let mut p = start;
        for _ in 0..25 {
            let [a, b] = self.feet(p);
            if a.border || b.border {
                return None;
            }
            let shared = cross(a.normal, b.normal);
            let s = norm(shared);
            if s < 1e-5 {
                return None;
            }
            let w = t.unwrap_or(mul(shared, 1.0 / s));
            // Solve a.normal.x = -a.signed, b.normal.x = -b.signed,
            // w.x = w.(start - p).
            let rhs = [-a.signed, -b.signed, dot(w, sub(start, p))];
            let (m0, m1, m2) = (a.normal, b.normal, w);
            let det = dot(m0, cross(m1, m2));
            if det.abs() < 1e-9 {
                return None;
            }
            let step = mul(
                add(
                    add(mul(cross(m1, m2), rhs[0]), mul(cross(m2, m0), rhs[1])),
                    mul(cross(m0, m1), rhs[2]),
                ),
                1.0 / det,
            );
            p = add(p, step);
            if norm(step) < 1e-12 {
                break;
            }
        }
        let [a, b] = self.feet(p);
        if a.border || b.border || a.signed.abs() > 1e-8 || b.signed.abs() > 1e-8 {
            return None;
        }
        let shared = cross(a.normal, b.normal);
        Some(Step {
            p,
            t: unit(shared)?,
            sine: norm(shared),
        })
    }
}

/// Walks from a point until the curve closes, comes to a corner or leaves the
/// box. A corner that is not in `corners` yet is added.
fn trace(
    walk: &mut Walk<'_>,
    start: Step,
    bounds: &Bounds,
    largest: f64,
    corners: &mut Vec<V>,
    dec: &mut Decider,
) -> Result<(Vec<Step>, bool), Refusal> {
    const MOST: usize = 4000;
    let mut whole: Vec<Step> = vec![start];
    for way in [1.0, -1.0] {
        let mut path = Vec::new();
        let mut at = start;
        let mut h = largest / 4.0;
        loop {
            dec.charge_work(8)?;
            if path.len() > MOST {
                return Err(refuse(
                    "tolerant.section",
                    "a curve two faces share does not end",
                ));
            }
            let mut next = None;
            let mut corner = None;
            while h > 1e-7 {
                let ahead = along(at.p, at.t, way * h);
                if let Some(step) = walk.settle(ahead, Some(at.t)) {
                    let step = step.facing(at.t);
                    corner = walk.corner_ahead(at, step);
                    if corner.is_some() {
                        break;
                    }
                    // A direction that turned back with no such point between
                    // is that of the other half of a cone.
                    let turn = dot(step.t, at.t);
                    if turn > 0.995 && step.sine * at.sine > 0.0 && walk.follows(at, step, way) {
                        next = Some((step, turn));
                        break;
                    }
                }
                walk.seeds = [None, None];
                h *= 0.5;
            }
            // A curve that can go no farther, with both surfaces going on, has
            // come to a corner of one of them.
            if next.is_none() && corner.is_none() {
                walk.seeds = [None, None];
                let ahead = walk.feet(along(at.p, at.t, way * 1e-6));
                if ahead.iter().all(|foot| !foot.border) {
                    corner = Some(at.p);
                }
            }
            if let Some(p) = corner {
                let p = match corners.iter().find(|q| dist(**q, p) <= 10.0 * TOUCH) {
                    Some(known) => *known,
                    None => {
                        corners.push(p);
                        p
                    }
                };
                if dist(p, at.p) <= 10.0 * TOUCH && !path.is_empty() {
                    path.pop();
                    at = path.last().copied().unwrap_or(start);
                }
                // The tangent of the arc that leaves the last step.
                let chord = unit(sub(p, at.p)).unwrap_or(at.t);
                let t = sub(mul(chord, 2.0 * dot(chord, at.t)), at.t);
                path.push(Step {
                    p,
                    t: unit(t).unwrap_or(at.t),
                    sine: 0.0,
                });
                break;
            }
            let Some((step, turn)) = next else { break };
            if way > 0.0 && path.len() > 2 && walk.goes_over(&at, &step, way, &start) {
                whole.extend(path);
                whole.push(start);
                return Ok((whole, true));
            }
            // The way back may come to where the way on left the box.
            let far = whole[whole.len() - 1];
            if way < 0.0 && path.len() > 2 && walk.goes_over(&at, &step, way, &far) {
                path.push(far);
                path.reverse();
                path.extend(whole);
                return Ok((path, true));
            }
            path.push(step);
            at = step;
            if !bounds.holds(step.p) {
                break;
            }
            if turn > 0.9995 {
                h = (h * 1.6).min(largest);
            }
        }
        if way > 0.0 {
            whole.extend(path);
        } else {
            path.reverse();
            path.extend(whole);
            whole = path;
        }
    }
    Ok((whole, false))
}

/// The cubic through walked points, with points added until its middles lie
/// on both surfaces.
fn fit(
    walk: &mut Walk<'_>,
    mut steps: Vec<Step>,
    closed: bool,
    bound: f64,
    dec: &mut Decider,
) -> Result<Option<Section>, Refusal> {
    steps.dedup_by(|b, a| dist(a.p, b.p) < 1e-9);
    if steps.len() < 2 {
        return Ok(None);
    }
    // Each round halves what is not close enough, down to any corner the
    // surfaces have.
    for _ in 0..24 {
        let mut nodes = Vec::with_capacity(steps.len());
        let mut t = 0.0;
        for (i, s) in steps.iter().enumerate() {
            if i > 0 {
                // The arc's length from its chord and the turn over it.
                let chord = dist(s.p, steps[i - 1].p);
                let c = dot(s.t, steps[i - 1].t).clamp(-1.0, 1.0);
                let half = 0.5 * libm::acos(c);
                t += if half > 1e-6 {
                    chord * half / libm::sin(half)
                } else {
                    chord
                };
            }
            nodes.push(Node {
                t,
                p: s.p,
                d: [s.t, s.t],
            });
        }
        let curve = Curve::Spline(Spline::hermite(&nodes));
        let mut more = Vec::with_capacity(steps.len());
        let mut grown = false;
        for i in 0..nodes.len() - 1 {
            more.push(steps[i]);
            let middle = 0.5 * (nodes[i].t + nodes[i + 1].t);
            let q = curve.point(middle);
            let off = [0.25, 0.5, 0.75]
                .map(|s| {
                    let q = curve.point(nodes[i].t + s * (nodes[i + 1].t - nodes[i].t));
                    let far = |[a, b]: [Foot; 2]| a.signed.abs().max(b.signed.abs());
                    let gap = far(walk.feet(q));
                    if gap <= bound {
                        return gap;
                    }
                    // A foot that goes on from the last one stops at a crease
                    // it would have to cross. The nearest point of the whole
                    // surface is what counts.
                    walk.seeds = [None, None];
                    far(walk.feet(q))
                })
                .into_iter()
                .fold(0.0, f64::max);
            if off > bound {
                let Some(mut step) = walk.settle(q, curve.tangent(middle)) else {
                    return Ok(None);
                };
                if dot(step.t, steps[i].t) < 0.0 {
                    step.t = mul(step.t, -1.0);
                }
                more.push(step);
                grown = true;
            }
        }
        more.push(steps[steps.len() - 1]);
        dec.charge_work(4 * (more.len() - steps.len()) as u64)?;
        if !grown {
            return Ok(Some(Section {
                range: [0.0, t],
                curve,
                closed,
            }));
        }
        steps = more;
    }
    Ok(None)
}

/// A part of a surface this small is asked of its middle alone.
const LEAST: f64 = 0.25 * TOUCH;

/// How near a side of a part comes to the other surface where the two count
/// as meeting there.
const SEEN: f64 = 1e-7;

/// What a search of one surface found of another.
#[derive(Default)]
struct Found {
    /// Points near which a shared curve goes through a side of a part.
    starts: Vec<V>,
    /// Middles of parts that keep within a touch of the other surface all
    /// over, and of the smallest parts that nothing told: the surfaces come
    /// within a touch there with one normal, or at a rim or a tip. With each,
    /// how far the part reaches and whether both surfaces are smooth there.
    tips: Vec<(V, f64, bool)>,
    /// Points found on a side that is a break of the surface, where it may
    /// have a crease and no curve can be followed from. A curve that crosses
    /// such a side crosses a line just inside the part too, and that point is
    /// among `starts`.
    late: Vec<V>,
}

/// The order surfaces are searched in: the distance from an earlier one is the
/// simpler to bound.
fn rank(s: &Surface) -> u8 {
    match s {
        Surface::Plane(_) => 0,
        Surface::Cylinder { .. } | Surface::Sphere { .. } => 1,
        Surface::Cone { .. } => 2,
        Surface::Torus { .. } => 3,
        Surface::Revolution { .. } => 4,
        Surface::Patch(_) => 5,
    }
}

/// Looks all over the part of one surface in a box for the curves it shares
/// with another, and gives a point of each.
///
/// The surface is cut into parts, and each part is one of four things.
///
/// - Clear. A distance changes no faster than the way between two points, so
///   a part whose middle is farther from the other surface, or from the box,
///   than the part reaches has nothing of a shared curve.
/// - Even. Where no normal of the part is along a normal of the other surface
///   near it, the distance has no turning point on the part. A closed curve
///   goes round one, and so does a point where the surfaces only touch
///   (Sederberg and Meyers, "Loop detection in surface patch intersections",
///   1988; Sederberg, Christiansen and Katz, "An improved test for closed
///   loops in surface intersections", 1989). So every curve in such a part
///   leaves it through a side, and the sides are searched as edges are.
/// - Near. Where the distance and the largest angle between the normals keep
///   the whole part within a touch, it is one contact.
/// - Halved, down to a part so small that only its middle is asked.
///
/// So what is done follows the size of the box and what is in it, and no
/// feature is too small to be found. `wide` is the box a curve is followed in.
fn cover(
    over: &Surface,
    other: &Surface,
    place: &Bounds,
    wide: &Bounds,
    dec: &mut Decider,
) -> Result<Found, Refusal> {
    const MOST: usize = 400_000;
    let mut found = Found::default();
    let mut held = Held::default();
    let mut searched: std::collections::HashSet<[u64; 4]> = std::collections::HashSet::new();
    let mut stack = over.parts_in(place);
    let mut read = 0;
    while let Some(part) = stack.pop() {
        dec.charge_work(1)?;
        read += 1;
        let (middle, reach, cone) = over.hold(part);
        if read > MOST || !reach.is_finite() {
            return Err(refuse(
                "tolerant.section",
                format!(
                    "two faces run along each other near ({:.4}, {:.4}, {:.4}), too close to tell apart",
                    middle[0], middle[1], middle[2]
                ),
            ));
        }
        let out: V =
            std::array::from_fn(|i| (place.low[i] - middle[i]).max(middle[i] - place.high[i]));
        if norm(out.map(|x| x.max(0.0))) > reach {
            continue;
        }
        let foot = other.foot(middle, None);
        if foot.signed.abs() > reach + TOUCH {
            continue;
        }
        // At a border of the other surface its foot is held there, and the
        // distance bends round the border. The surface is taken to run on
        // past it: what the two share is then one curve through the part, and
        // the piece of it that is on the surface itself either leaves by a
        // side of the part, where it is found, or ends at the border, which is
        // an edge of the face there and gave a corner before this search.
        let turn = other.turns_near(middle, reach, foot.signed, foot.normal, &mut held);
        let smooth = cone.is_some() && turn.is_some_and(|(_, rim)| !rim) && !foot.border;
        let within =
            (0..3).all(|i| middle[i] - reach >= wide.low[i] && middle[i] + reach <= wide.high[i]);
        let mut even = false;
        if let (Some((axis, lean)), Some((turn, _))) = (cone, turn) {
            let apart = aslant(axis, foot.normal);
            even = apart > lean + turn + 1e-9;
            if even && within {
                let sides = [
                    (0, part[1][0]),
                    (0, part[1][1]),
                    (1, part[0][0]),
                    (1, part[0][1]),
                ];
                for (way, at) in sides {
                    // The two halves of a part share the side between them.
                    let key = [way as f64, at, part[way][0], part[way][1]].map(f64::to_bits);
                    if !searched.insert(key) {
                        continue;
                    }
                    let Some(curve) = over.iso(way, at) else {
                        continue;
                    };
                    let hits = crossings(&curve, part[way], other, SEEN, dec)?;
                    if hits.is_empty() || !over.breaks_at(1 - way, at) {
                        found
                            .starts
                            .extend(hits.iter().map(|hit| curve.point(hit.t)));
                        continue;
                    }
                    found.late.extend(hits.iter().map(|hit| curve.point(hit.t)));
                    let [low, high] = part[1 - way];
                    let inward = if at <= low { 1.0 } else { -1.0 };
                    let inset = at + inward * 1e-3 * (high - low);
                    if let Some(inner) = over.iso(way, inset) {
                        for hit in crossings(&inner, part[way], other, SEEN, dec)? {
                            found.starts.push(inner.point(hit.t));
                        }
                    }
                }
                continue;
            }
            let most = libm::sin((apart + lean + turn).min(1.5));
            if !even && smooth && foot.signed.abs() + reach * most <= TOUCH {
                found.tips.push((middle, reach, true));
                continue;
            }
        }
        // The longer way is halved.
        // Along its two sides and its middle: round a pole one side of a part
        // is a point.
        let long = |i: usize| {
            let [low, high] = part[1 - i];
            let across = [low, 0.5 * (low + high), high].map(|other| {
                let mut ends = [[other; 2]; 2];
                (ends[0][i], ends[1][i]) = (part[i][0], part[i][1]);
                dist(over.point(ends[0]), over.point(ends[1]))
            });
            across.into_iter().fold(0.0, f64::max)
        };
        let i = usize::from(long(1) > long(0));
        let m = 0.5 * (part[i][0] + part[i][1]);
        if reach <= LEAST || !(m > part[i][0] && m < part[i][1]) {
            // A part this small with no turning point on it is at the side of
            // the box, and its curve is found from the parts inside.
            if !even {
                found.tips.push((middle, reach, smooth));
            }
            continue;
        }
        for half in [[part[i][0], m], [m, part[i][1]]] {
            let mut next = part;
            next[i] = half;
            stack.push(next);
        }
    }
    Ok(found)
}

/// What two surfaces share inside a box. `known` are points already found on
/// both.
pub(crate) fn sections(
    a: &Surface,
    b: &Surface,
    bounds: &Bounds,
    known: &[V],
    dec: &mut Decider,
) -> Result<Shared, Refusal> {
    dec.charge_work(4)?;
    if let Some(curves) = closed_form(a, b, bounds) {
        let apex = |s: &Surface| match s {
            Surface::Cone { f, r, slope } => Some(along(f.o, f.z, -r / slope)),
            _ => None,
        };
        // Lines of one plane and one cone meet at its apex.
        let corners = if curves.len() > 1 {
            let on = |p: &V| (0..2).all(|i| dist(curves[i].near(*p), *p) <= TOUCH);
            [a, b].into_iter().filter_map(apex).filter(on).collect()
        } else {
            Vec::new()
        };
        return Ok(Shared {
            curves,
            corners,
            touch: touches(a, b, bounds),
        });
    }
    let mut touch = Vec::new();
    let size = bounds.size();
    let bound = (1e-4 * size).clamp(5e-7, super::boolean::FIT);
    let mut walk = Walk {
        surfaces: [a, b],
        seeds: [None, None],
        size,
    };
    let wide = bounds.grown(1e-3 * size + 1e-6);
    // A curve that no edge crosses is found on the surface that is searched,
    // by its distance from the other.
    let (over, other) = if rank(a) >= rank(b) { (a, b) } else { (b, a) };
    let Found {
        starts: seen,
        tips,
        late,
    } = cover(over, other, bounds, &wide, dec)?;
    let mut starts: Vec<V> = known.to_vec();
    // One crossing is found from each part beside it.
    starts.extend(apart(seen.into_iter().chain(late), 4.0 * SEEN));
    let largest = (size / 12.0).max(1e-4);
    let mut out: Vec<Section> = Vec::new();
    let mut followed: Vec<Option<Followed>> = Vec::new();
    let mut corners: Vec<V> = Vec::new();
    // The curves from a new corner come next.
    let mut arms: Vec<Step> = Vec::new();
    // The tip of one surface on the other is a corner of every curve there.
    for (s, other) in [(a, b), (b, a)] {
        for p in apexes(s) {
            if bounds.holds(p)
                && other.foot(p, None).signed.abs() <= TOUCH
                && corners.iter().all(|q| dist(*q, p) > 10.0 * TOUCH)
            {
                dec.charge_work(64)?;
                walk.seeds = [None, None];
                arms.extend(walk.arms(p));
                corners.push(p);
            }
        }
    }
    let sharp = corners.clone();
    starts.retain(|p| sharp.iter().all(|q| dist(*q, *p) > 10.0 * TOUCH));
    // A place that keeps within a touch, or is too small to halve: the
    // surfaces touch there, or go through each other from there, or come no
    // nearer than a touch. One point stands for the parts of a contact that
    // lie together.
    let spread = (1e-2 * size).max(10.0 * TOUCH);
    let mut asked: Vec<V> = Vec::new();
    for (tip, reach, smooth) in tips {
        if corners
            .iter()
            .any(|q| dist(*q, tip) <= 10.0 * TOUCH + reach)
            || touch.iter().any(|q| dist(*q, tip) <= spread)
            || asked.iter().any(|q| dist(*q, tip) <= 10.0 * TOUCH)
        {
            continue;
        }
        dec.charge_work(16)?;
        walk.seeds = [None, None];
        // Where no one point with one normal is come to, the surfaces keep
        // within a touch and nearly level over the place, as along a line or
        // an area of contact, and the place itself stands for it.
        let still = match walk.still(tip, 1e-3 * size + 8.0 * reach) {
            None if smooth => Some(Some(tip)),
            other => other,
        };
        match still {
            Some(Some(p)) => {
                if corners
                    .iter()
                    .chain(&touch)
                    .all(|q| dist(*q, p) > 10.0 * TOUCH)
                {
                    dec.charge_work(64)?;
                    let found = walk.arms(p);
                    if found.is_empty() {
                        touch.push(p);
                    } else {
                        corners.push(p);
                        arms.extend(found);
                    }
                }
            }
            // More than a touch apart there. At a rim or a tip of a surface
            // a curve ends, and is found from the parts beside it.
            Some(None) | None => asked.push(tip),
        }
    }
    let mut starts = starts.into_iter();
    loop {
        walk.seeds = [None, None];
        let step = match arms.pop() {
            Some(step) => step,
            None => {
                let Some(start) = starts.next() else { break };
                // Most points lie on a curve that was followed from an
                // earlier one. Such a point is on both surfaces to less than
                // a fifth of the bound, so it settles within the reach below.
                if on_one(&out, &followed, start, bound) {
                    continue;
                }
                let Some(step) = walk.settle(start, None) else {
                    continue;
                };
                // Where the surfaces go no deeper into each other than a touch,
                // what leaves the point is found from the point.
                if let Some(p) = walk.touching(&step) {
                    if corners
                        .iter()
                        .chain(&touch)
                        .all(|q| dist(*q, p) > 10.0 * TOUCH)
                    {
                        dec.charge_work(64)?;
                        let found = walk.arms(p);
                        if found.is_empty() {
                            touch.push(p);
                        } else {
                            corners.push(p);
                            arms.extend(found);
                        }
                    }
                    continue;
                }
                step
            }
        };
        if !wide.holds(step.p) {
            continue;
        }
        // A curve that is off the surfaces by its bound is off to the side by
        // that much over the sine of their angle.
        let aside = 2.5 * bound / step.sine.abs();
        if on_one(&out, &followed, step.p, aside) {
            continue;
        }
        let known = corners.len();
        let (steps, closed) = trace(&mut walk, step, &wide, largest, &mut corners, dec)?;
        for corner in &corners[known..] {
            dec.charge_work(64)?;
            arms.extend(walk.arms(*corner));
        }
        // A point at which one of the surfaces ends, and no curve.
        if steps.len() < 2 {
            continue;
        }
        let Some(found) = fit(&mut walk, steps, closed, bound, dec)? else {
            return Err(refuse(
                "tolerant.section",
                "two faces meet along a curve that could not be followed closely enough",
            ));
        };
        followed.push(Followed::of(&found.curve));
        out.push(found);
        if out.len() > 64 {
            return Err(refuse(
                "tolerant.section",
                "two faces meet along too many curves",
            ));
        }
    }
    Ok(Shared {
        curves: out,
        corners,
        touch,
    })
}

/// Points that are farther than `least` from every one before them.
fn apart(points: impl Iterator<Item = V>, least: f64) -> Vec<V> {
    let mut cells: std::collections::BTreeMap<[i64; 3], Vec<V>> = std::collections::BTreeMap::new();
    let mut out = Vec::new();
    for p in points {
        let cell = p.map(|x| (x / least).floor() as i64);
        let mut beside = (-1..=1i64)
            .flat_map(|i| (-1..=1i64).flat_map(move |j| (-1..=1i64).map(move |k| [i, j, k])));
        let known = beside.any(|d| {
            cells
                .get(&[cell[0] + d[0], cell[1] + d[1], cell[2] + d[2]])
                .is_some_and(|all| all.iter().any(|q| dist(*q, p) <= least))
        });
        if !known {
            cells.entry(cell).or_default().push(p);
            out.push(p);
        }
    }
    out
}

/// A curve that was followed, with the places from which its nearest point to
/// another is looked for. [`Curve::project`] reads the same places each time
/// it is asked. Here they are read once for all the points that ask.
struct Followed {
    at: Vec<(f64, V)>,
    /// The longest way from one place to the next.
    step: f64,
}

impl Followed {
    fn of(curve: &Curve) -> Option<Self> {
        let Curve::Spline(spline) = curve else {
            return None;
        };
        let mut at = Vec::new();
        for pair in spline.breaks(spline.domain()).windows(2) {
            for k in 0..=6 {
                let t = pair[0] + (pair[1] - pair[0]) * f64::from(k) / 6.0;
                at.push((t, curve.point(t)));
            }
        }
        let step = at
            .windows(2)
            .map(|w| dist(w[0].1, w[1].1))
            .fold(0.0, f64::max);
        Some(Self { at, step })
    }

    /// Whether a point is nearer the curve than `most`.
    fn near(&self, curve: &Curve, p: V, most: f64) -> bool {
        let Curve::Spline(spline) = curve else {
            return false;
        };
        let nearest = self
            .at
            .iter()
            .map(|(t, q)| (dist(*q, p), *t))
            .min_by(|a, b| a.0.total_cmp(&b.0));
        let Some((far, t)) = nearest else {
            return false;
        };
        // The curve's nearest point is no more than a step along it from one
        // of the places, half a step if it ran straight between them.
        if far - self.step > most {
            return false;
        }
        let range = spline.domain();
        let gap = |start: f64| dist(curve.point(curve.refine(p, start, Some(range))), p);
        if gap(t) < most {
            return true;
        }
        // A closed curve goes on past its joint.
        let closed = dist(self.at[0].1, self.at[self.at.len() - 1].1) <= 1e-9;
        let step = 1e-3 * (range[1] - range[0]);
        closed && (gap(range[0] + step) < most || gap(range[1] - step) < most)
    }
}

/// Whether a point is nearer one of the curves than `most`.
fn on_one(curves: &[Section], followed: &[Option<Followed>], p: V, most: f64) -> bool {
    curves.iter().zip(followed).any(|(s, table)| match table {
        Some(table) => table.near(&s.curve, p, most),
        None => {
            let t = s.curve.project(p, s.range[0]);
            dist(s.curve.point(t), p) < most
        }
    })
}

/// The curve two surfaces share from one point to another, by way of a third.
pub(crate) fn between(
    a: &Surface,
    b: &Surface,
    [p, q]: [V; 2],
    near: V,
    dec: &mut Decider,
) -> Result<Option<Section>, Refusal> {
    let mut walk = Walk {
        surfaces: [a, b],
        seeds: [None, None],
        size: dist(p, near) + dist(near, q),
    };
    let Some(mut start) = walk.settle(p, None) else {
        return Ok(None);
    };
    let whole = dist(p, near) + dist(near, q);
    if dot(start.t, sub(near, p)) < 0.0 {
        start.t = mul(start.t, -1.0);
    }
    let mut steps = vec![start];
    let mut at = start;
    let mut h = whole / 12.0;
    let mut length = 0.0;
    loop {
        dec.charge_work(8)?;
        if length > 6.0 * whole || steps.len() > 2000 {
            return Ok(None);
        }
        // Past the end point: finish there.
        let left = sub(q, at.p);
        if norm(left) <= 1.2 * h && dot(left, at.t) > 0.0 {
            let Some(mut last) = walk.settle(q, None) else {
                return Ok(None);
            };
            if dot(last.t, at.t) < 0.0 {
                last.t = mul(last.t, -1.0);
            }
            steps.push(last);
            return fit(&mut walk, steps, false, 1e-6, dec);
        }
        let mut next = None;
        while h > 1e-7 * (1.0 + whole) {
            if let Some(mut step) = walk.settle(along(at.p, at.t, h), Some(at.t)) {
                if dot(step.t, at.t) < 0.0 {
                    step.t = mul(step.t, -1.0);
                }
                if dot(step.t, at.t) > 0.98 {
                    next = Some(step);
                    break;
                }
            }
            walk.seeds = [None, None];
            h *= 0.5;
        }
        let Some(step) = next else {
            return Ok(None);
        };
        length += dist(step.p, at.p);
        steps.push(step);
        at = step;
        h = (1.5 * h).min(whole / 6.0);
    }
}

/// Whether two surfaces share a curve with a closed form.
pub(crate) fn has_closed_form(a: &Surface, b: &Surface, bounds: &Bounds) -> bool {
    closed_form(a, b, bounds).is_some()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn axis(o: V) -> Frame {
        Frame::new(o, [0.0, 0.0, 1.0], None).unwrap()
    }

    /// A ball that dips into a far larger wall shares one closed curve with
    /// it, at any size and anywhere round the wall: no row of points over the
    /// wall has to fall in the dip. A ball that stops short of the wall by a
    /// tenth of its size shares nothing, and one that just reaches it touches.
    #[test]
    fn a_dip_of_any_size_in_a_large_wall_is_found() {
        let dec = &mut Decider::default();
        for (wall, r) in [(50.0, 2.0), (50.0, 0.5), (50.0, 0.05), (1000.0, 1.0)] {
            let rod = Surface::Cylinder {
                f: axis([0.0; 3]),
                r: wall,
            };
            for k in 0..8 {
                let (s, c) = libm::sincos(0.37 + 0.81 * f64::from(k));
                for (out, curves, touches) in [(0.3, 1, 0), (1.1, 0, 0), (1.0, 0, 1)] {
                    let q = wall + out * r;
                    let o = [q * c, q * s, 4.0 + 2.9 * f64::from(k)];
                    let ball = Surface::Sphere { f: axis(o), r };
                    let bounds = Bounds {
                        low: o.map(|x| x - r),
                        high: o.map(|x| x + r),
                    }
                    .grown(1e-3);
                    for (a, b) in [(&rod, &ball), (&ball, &rod)] {
                        let shared = sections(a, b, &bounds, &[], dec).unwrap();
                        let name = format!("wall {wall}, ball {r}, place {k}, out {out}");
                        assert_eq!(shared.curves.len(), curves, "{name}");
                        assert!(shared.curves.iter().all(|curve| curve.closed), "{name}");
                        assert_eq!(shared.touch.len(), touches, "{name}");
                    }
                }
            }
        }
    }

    /// A ring that stands in a wall shares two closed curves with it, and so
    /// does a spline wall with a ball in it.
    #[test]
    fn a_ring_in_a_wall_is_found() {
        let dec = &mut Decider::default();
        let rod = Surface::Cylinder {
            f: axis([0.0; 3]),
            r: 30.0,
        };
        let (s, c) = libm::sincos(13f64.to_radians());
        let o = [30.0 * c, 30.0 * s, 10.0];
        let ring = Surface::Torus {
            f: Frame::new(o, [-s, c, 0.0], None).unwrap(),
            major: 1.05,
            minor: 0.45,
        };
        let bounds = Bounds {
            low: o.map(|x| x - 1.5),
            high: o.map(|x| x + 1.5),
        };
        for (a, b) in [(&rod, &ring), (&ring, &rod)] {
            let shared = sections(a, b, &bounds, &[], dec).unwrap();
            assert_eq!(shared.curves.len(), 2);
            assert!(shared.curves.iter().all(|curve| curve.closed));
        }
    }

    /// A ring whose tube comes to its own axis is a point there, however far
    /// round a part of it goes. A flat wall well away from that point shares
    /// one closed curve with the ring, and the search comes to an end.
    #[test]
    fn a_ring_that_closes_on_its_axis_is_searched() {
        let dec = &mut Decider::default();
        let ring = Surface::Torus {
            f: axis([0.0; 3]),
            major: 3.5,
            minor: 3.5,
        };
        let wall = Surface::Plane(Frame::new([5.0, 0.0, 0.0], [1.0, 0.0, 0.0], None).unwrap());
        let bounds = Bounds {
            low: [-8.0; 3],
            high: [8.0; 3],
        };
        let half = std::f64::consts::PI;
        let (_, reach, _) = ring.hold([[0.0, 1.5], [half - 5e-4, half + 5e-4]]);
        assert!(reach < 0.01, "{reach}");
        let shared = sections(&ring, &wall, &bounds, &[], dec).unwrap();
        assert_eq!(shared.curves.len(), 1);
        assert!(shared.curves[0].closed);
    }
}
