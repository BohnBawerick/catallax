//! The curves two surfaces share: a line, a circle or an ellipse where it is
//! one, and otherwise a curve walked on both and fitted once.

use catallax_numbers::{Decider, Refusal};

use super::bound::{Gap, agree, gap};
use super::geom::{
    Bounds, Curve, Foot, Frame, Node, Part, Spline, Surface, V, add, along, aslant, cross, dist,
    dot, mid, mul, norm, on_axis, square_to, sub, turn_about, unit,
};
use super::roots::{bisect, crossings, crossings_known_to};
use super::series::ORDER;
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
    pub fn round(f: Frame, a: f64, b: f64) -> Self {
        Self {
            curve: Curve::Ellipse { f, a, b },
            range: [0.0, std::f64::consts::TAU],
            closed: true,
        }
    }
    /// The nearest point of the curve.
    pub fn near(&self, p: V) -> V {
        let t = self.curve.project(p, 0.5 * (self.range[0] + self.range[1]));
        self.curve.point(t)
    }
    pub fn line(o: V, d: V, bounds: &Bounds) -> Option<Self> {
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

/// Half the least distance at which two curves that two surfaces share are
/// two curves.
///
/// A surface that goes into another by a depth d, where the two bend from
/// each other by a radius r, shares two curves with it that are
/// 2 sqrt(2 r d) apart: a thousand times d and more for the depths of a
/// touch. Those curves are placed as well as any others, and an edge that
/// passes there goes through the surface twice, at two corners on the two
/// curves. So what decides between a touch and two curves is how far apart
/// the curves are, and not how deep the surfaces go: where the edges get two
/// corners the faces get two curves, in every pair. Under this distance the
/// two would end at corners too close to keep apart, and the surfaces touch.
pub(super) const APART: f64 = 4.0 * TOUCH;

/// The least depth at which one surface goes into another, however well the
/// two are known: half of the least distance a STEP file states its points
/// are good to, and of what OpenCASCADE takes for one place. Faces that are
/// drawn to touch, as a rounded edge and its wall, miss each other by the
/// last digits of their file, far under this.
pub(super) const KNOWN_TO: f64 = 0.05 * super::boolean::JOIN;

/// Whether two surfaces go through each other along two curves. `half` is
/// the square of half the distance of the curves, `part` the most the two
/// surfaces are apart, `depth` how far the one goes into the other, and
/// `least` the depth the two bodies are known to.
///
/// Surfaces that agree all over, as two rings a hair apart, also share two
/// curves on paper. They are nowhere more than a touch apart, and are one
/// contact. So are two that go into each other by less than they are known
/// to: nothing says that they do.
fn two(half: f64, part: f64, depth: f64, least: f64) -> bool {
    half > APART * APART && part > TOUCH && depth > least
}

/// The point of an axis beside a place. Two axes, or an axis and a plane,
/// that pass for parallel over a place are compared there and not at their
/// own origins: the angle that passes times the distance to a far origin is
/// more than a touch.
fn beside(f: &Frame, place: V) -> V {
    along(f.o, f.z, dot(sub(place, f.o), f.z))
}

/// A plane through a cone's apex, read where the place is farthest from the
/// apex, which is where the two are farthest apart.
struct Lean {
    /// The direction square to the cone's axis that the plane's normal
    /// leans to.
    n: V,
    /// The cosine of the angle from `n`, round the axis, at which the plane
    /// holds a generator of the cone. Past one it holds none.
    cos: f64,
    /// The radius of the cone at that end of the place.
    far: f64,
    /// How deep the plane goes into the cone there, square to the cone.
    /// Negative where it stays clear of it.
    depth: f64,
}

impl Lean {
    fn of(p: &Frame, f: &Frame, apex: V, slope: f64, bounds: &Bounds) -> Option<Self> {
        let c = dot(p.z, f.z);
        let n = unit(along(p.z, f.z, -c))?;
        let flat = (1.0 - c * c).max(0.0).sqrt();
        // A generator at angle w from n: slope cos(w) flat + c = 0.
        let cos = -c / (slope * flat);
        let high = bounds
            .corners()
            .iter()
            .map(|q| dot(sub(*q, apex), f.z).abs())
            .fold(0.0, f64::max);
        let far = slope.abs() * high;
        Some(Self {
            n,
            cos,
            far,
            depth: far * (1.0 - cos.abs()) / slope.hypot(1.0),
        })
    }

    /// Whether the plane goes through the cone along two generators, by the
    /// rule every pair that can touch is held to ([`two`]). The two are
    /// farthest apart, and the plane deepest in the cone, at the far end.
    fn two(&self, least: f64) -> bool {
        let half = self.far * self.far * (1.0 - self.cos * self.cos);
        two(half, self.far * (1.0 + self.cos.abs()), self.depth, least)
    }
}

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

/// A surface as a profile about an axis. `o` is the point of the axis where
/// the place is, and everything is read there: axes that pass for one over
/// the place are not quite parallel, so a distance taken at a surface's own
/// origin is off by the angle times how far away that origin is.
fn profile(s: &Surface, o: V, z: V, size: f64) -> Option<Profile> {
    let one = |f: &Frame| {
        let s = norm(cross(f.z, z));
        // The other axis where it passes `o`.
        let beside = along(f.o, f.z, dot(sub(o, f.o), f.z));
        s * size < SAME && norm(cross(sub(beside, o), z)) < SAME
    };
    let height = |f: &Frame| dot(sub(f.o, o), z);
    Some(match s {
        // The height at which the axis goes through the plane.
        Surface::Plane(f) if norm(cross(f.z, z)) * size < SAME => {
            Profile::Level(dot(sub(f.o, o), f.z) / dot(z, f.z))
        }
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
fn shared(a: &Profile, b: &Profile, least: f64) -> Vec<[f64; 2]> {
    let mut out = Vec::new();
    match (a, b) {
        (Profile::Level(h), Profile::Slant { r, slope })
        | (Profile::Slant { r, slope }, Profile::Level(h)) => out.push([r + slope * h, *h]),
        (Profile::Level(at), Profile::Round { r, h, radius })
        | (Profile::Round { r, h, radius }, Profile::Level(at)) => {
            let d = at - h;
            let half = radius * radius - d * d;
            if two(half, radius + d.abs(), radius - d.abs(), least) {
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
            let off = (e + slope * h).abs() / a.sqrt();
            let half = radius * radius - off * off;
            if two(half, radius + off, radius - off, least) && d > 0.0 {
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
            if d > 1e-9 && d < radius + s && d > (radius - s).abs() {
                let x = (d * d + radius * radius - s * s) / (2.0 * d);
                let y = radius * radius - x * x;
                let depth = (radius + s - d).min(d - (radius - s).abs());
                if two(y, d + (radius - s).abs(), depth, least) {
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

fn closed_form(a: &Surface, b: &Surface, bounds: &Bounds, least: f64) -> Option<Vec<Section>> {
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
    let axis = axis.map(|(o, z)| (along(o, z, dot(sub(center, o), z)), z));
    if let Some((o, z)) = axis
        && let (Some(p), Some(q)) = (profile(a, o, z, size), profile(b, o, z, size))
    {
        return Some(
            shared(&p, &q, least)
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
                // How far the plane is from the axis where the place is.
                let o = beside(f, center);
                let d = dot(sub(p.o, o), p.z) / dot(n, p.z);
                let half = r * r - d * d;
                if !two(half, r + d.abs(), r - d.abs(), least) {
                    return Some(Vec::new());
                }
                let foot = along(o, n, d);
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
            // Through the apex: two generators, where the plane goes into
            // the cone as two curves do.
            let apex = along(f.o, f.z, -r / slope);
            if dot(sub(p.o, apex), p.z).abs() >= SAME {
                return None;
            }
            let lean = Lean::of(p, f, apex, *slope, bounds)?;
            if !lean.two(least) {
                return Some(Vec::new());
            }
            let (n, cos) = (lean.n, lean.cos);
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
            // The two axes where the place is.
            let o = beside(f, center);
            let off = sub(beside(g, center), o);
            let off = along(off, f.z, -dot(off, f.z));
            let d = norm(off);
            if d >= r + s || d <= (r - s).abs() || d < 1e-12 {
                return Some(Vec::new());
            }
            let u = mul(off, 1.0 / d);
            let x = (d * d + r * r - s * s) / (2.0 * d);
            let half = r * r - x * x;
            if !two(
                half,
                d + (r - s).abs(),
                (r + s - d).min(d - (r - s).abs()),
                least,
            ) {
                return Some(Vec::new());
            }
            let y = (r * r - x * x).max(0.0).sqrt();
            let w = cross(f.z, u);
            Some(
                [y, -y]
                    .into_iter()
                    .filter_map(|y| Section::line(add(along(o, u, x), mul(w, y)), f.z, bounds))
                    .collect(),
            )
        }
        _ => None,
    }
}

/// The two curves that a plane through the axis of a turned surface shares with
/// it: the curve the surface is turned from, on either side of the axis. So a
/// curve that ends on the axis ends there to the last digit, where one that is
/// followed step by step passes the axis by what it may be off. `None` for any
/// other two, and where the curve does not lie in one plane with the axis.
fn through_axis(a: &Surface, b: &Surface, bounds: &Bounds) -> Option<Shared> {
    let ((Surface::Plane(p), Surface::Revolution { curve, f, range })
    | (Surface::Revolution { curve, f, range }, Surface::Plane(p))) = (a, b)
    else {
        return None;
    };
    let size = bounds.size().max(1.0);
    let o = beside(f, mid(bounds.low, bounds.high));
    if dot(p.z, f.z).abs() * size >= SAME || dot(sub(p.o, o), p.z).abs() >= SAME {
        return None;
    }
    // The way from the axis to the curve, where it is farthest from it.
    let times = curve.samples(*range).into_iter();
    let places: Vec<V> = times.map(|t| f.local(curve.point(t))).collect();
    let wide = |l: &V| l[0].hypot(l[1]);
    let far = places.iter().max_by(|l, m| wide(l).total_cmp(&wide(m)))?;
    let r = wide(far);
    if r <= SAME {
        return None;
    }
    let way = [far[0] / r, far[1] / r];
    let level = |l: &V| {
        (l[0] * way[1] - l[1] * way[0]).abs() <= 1e-9 * (1.0 + r)
            && l[0] * way[0] + l[1] * way[1] >= -1e-9 * (1.0 + r)
    };
    if !places.iter().all(level) {
        return None;
    }
    let across = unit(cross(f.z, p.z))?;
    let closed = dist(curve.point(range[0]), curve.point(range[1])) <= 1e-9;
    let curves: Vec<Section> = [1.0, -1.0]
        .into_iter()
        .map(|side| {
            let angle = (side * dot(across, f.y)).atan2(side * dot(across, f.x));
            let map = turn_about(f, angle - way[1].atan2(way[0]));
            Section {
                curve: map.curve(curve),
                range: *range,
                closed,
            }
        })
        .collect();
    let ends = range.iter().filter(|t| on_axis(curve, f, **t));
    Some(Shared {
        corners: ends.map(|t| curve.point(*t)).collect(),
        curves,
        touch: Vec::new(),
    })
}

/// The circles two surfaces share that are turned about one axis, at least one
/// of them from a curve of any kind. Such a surface holds the whole circle
/// through each of its points, so all is told by the curve it is turned from:
/// the two share a circle where the curve goes through the other surface.
/// `None` for any other two.
fn turned_about_one(
    a: &Surface,
    b: &Surface,
    bounds: &Bounds,
    least: f64,
    dec: &mut Decider,
) -> Result<Option<Shared>, Refusal> {
    let (own, other) = match (a, b) {
        (Surface::Revolution { .. }, _) => (a, b),
        (_, Surface::Revolution { .. }) => (b, a),
        _ => return Ok(None),
    };
    let Surface::Revolution { curve, f, range } = own else {
        return Ok(None);
    };
    let size = bounds.size().max(1.0);
    let o = beside(f, super::geom::mid(bounds.low, bounds.high));
    let one = match other {
        Surface::Revolution { f: g, .. } => {
            norm(cross(g.z, f.z)) * size < SAME && dist(beside(g, o), o) < SAME
        }
        _ => profile(other, o, f.z, size).is_some(),
    };
    if !one {
        return Ok(None);
    }
    let round = |p: V| {
        let l = f.local(p);
        let ring = Frame::new(along(f.o, f.z, l[2]), f.z, None)?;
        Some(Section::round(ring, l[0].hypot(l[1]), l[0].hypot(l[1])))
    };
    let mut out = Shared::default();
    let side = |t: f64| {
        let t = t.clamp(range[0], range[1]);
        other.foot(curve.point(t), None).signed
    };
    for hit in crossings_known_to(curve, *range, other, TOUCH, least, dec)? {
        let step = 1e-6 * (range[1] - range[0]);
        let ends = [side(hit.over[0] - step), side(hit.over[1] + step)];
        // One that keeps near over a stretch goes through where it comes out
        // on the other side.
        let through = hit.through || hit.over[0] < hit.over[1] && ends[0] * ends[1] < 0.0;
        let p = curve.point(hit.t);
        let l = f.local(p);
        let wide = l[0].hypot(l[1]);
        if through && wide > 1e-9 {
            out.curves.extend(round(p));
        } else if !through {
            let turned = (0..8).map(|k| {
                let (s, c) = libm::sincos(f64::from(k) * std::f64::consts::FRAC_PI_4);
                f.point([l[0] * c - l[1] * s, l[0] * s + l[1] * c, l[2]])
            });
            out.touch.extend(turned.filter(|p| bounds.holds(*p)));
        }
    }
    Ok(Some(out))
}

/// Points where two surfaces touch without going through each other, inside a
/// box: several along a line or a circle. Pairs with no closed form are read
/// by [`sections`].
fn touches(a: &Surface, b: &Surface, bounds: &Bounds, least: f64) -> Vec<V> {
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
    let axis = axis.map(|(o, z)| (along(o, z, dot(sub(center, o), z)), z));
    if let Some((o, z)) = axis
        && let (Some(p), Some(q)) = (profile(a, o, z, size), profile(b, o, z, size))
    {
        let mut at: Vec<[f64; 2]> = Vec::new();
        match (&p, &q) {
            (Profile::Level(level), Profile::Round { r, h, radius })
            | (Profile::Round { r, h, radius }, Profile::Level(level))
                if near((level - h).abs() - radius)
                    && !two(
                        radius * radius - (level - h) * (level - h),
                        radius + (level - h).abs(),
                        radius - (level - h).abs(),
                        least,
                    ) =>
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
                    let off = (foot[0] - r).hypot(foot[1] - h);
                    let half = radius * radius - off * off;
                    if near(off - radius) && !two(half, radius + off, radius - off, least) {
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
                let x = (d * d + radius * radius - s * s) / (2.0 * d);
                if d > 1e-9
                    && (near(d - radius - s) || near(d - (radius - s).abs()))
                    && !two(
                        radius * radius - x * x,
                        d + (radius - s).abs(),
                        (radius + s - d).min(d - (radius - s).abs()),
                        least,
                    )
                {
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
            let o = beside(f, center);
            let d = dot(sub(p.o, o), p.z);
            let half = r * r - d * d;
            if near(d.abs() - r) && !two(half, r + d.abs(), r - d.abs(), least) {
                return along_line(along(o, p.z, d), f.z);
            }
        }
        (Surface::Plane(p), Surface::Cone { f, r, slope })
        | (Surface::Cone { f, r, slope }, Surface::Plane(p)) => {
            // Along a generator: the plane holds the apex, and leans from the
            // axis as the cone does, so that it neither stays clear of the
            // cone nor goes into it as two curves do.
            let apex = along(f.o, f.z, -r / slope);
            let c = dot(p.z, f.z);
            if near(dot(sub(p.o, apex), p.z))
                && let Some(lean) = Lean::of(p, f, apex, *slope, bounds)
                && near(lean.depth)
                && !lean.two(least)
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
            let o = beside(f, center);
            let off = sub(beside(g, center), o);
            let off = along(off, f.z, -dot(off, f.z));
            let d = norm(off);
            let x = (d * d + r * r - s * s) / (2.0 * d);
            let half = r * r - x * x;
            if d > 1e-9
                && (near(d - r - s) || near(d - (r - s).abs()))
                && !two(
                    half,
                    d + (r - s).abs(),
                    (r + s - d).min(d - (r - s).abs()),
                    least,
                )
            {
                let way = if near(d - r - s) || r > s { 1.0 } else { -1.0 };
                return along_line(along(o, off, way * r / d), f.z);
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

    /// The feet of a point on both surfaces, each taken to run on past its
    /// border along the tangents there, as the search takes it.
    fn feet_on(&mut self, p: V) -> [super::geom::Foot; 2] {
        let mut feet = self.feet(p);
        for (foot, surface) in feet.iter_mut().zip(self.surfaces) {
            if foot.border {
                foot.signed = dot(sub(p, surface.point(foot.uv)), foot.normal);
                foot.border = false;
            }
        }
        feet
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
            catallax_numbers::tick();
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
    /// `t`, or square to the shared direction. On the way there a surface goes
    /// on past its border: a step along a curve that runs along the border
    /// starts beside it. The point itself is on both.
    fn settle(&mut self, start: V, t: Option<V>) -> Option<Step> {
        let mut p = start;
        for _ in 0..25 {
            let [a, b] = self.feet_on(p);
            let shared = cross(a.normal, b.normal);
            let s = norm(shared);
            if s < LEVEL {
                return None;
            }
            let w = t.unwrap_or(mul(shared, 1.0 / s));
            // Solve a.normal.x = -a.signed, b.normal.x = -b.signed,
            // w.x = w.(start - p).
            let rhs = [-a.signed, -b.signed, dot(w, sub(start, p))];
            let (m0, m1, m2) = (a.normal, b.normal, w);
            let det = dot(m0, cross(m1, m2));
            if det.abs() < 0.1 * LEVEL {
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

/// What a walk comes to next: a point of the curve with how little the
/// curve turned on the way to it, a corner, or nothing where a surface ends.
enum Ahead {
    Step(Step, f64),
    Corner(V),
    End,
}

impl Walk<'_> {
    /// The next point of the curve from one, `way` along it, a step of `h`
    /// on or as much less as the curve needs: `h` is left at what was taken.
    fn ahead(&mut self, at: Step, way: f64, h: &mut f64) -> Ahead {
        let mut next = None;
        let mut corner = None;
        while *h > 1e-7 {
            catallax_numbers::tick();
            let ahead = along(at.p, at.t, way * *h);
            if let Some(step) = self.settle(ahead, Some(at.t)) {
                let step = step.facing(at.t);
                corner = self.corner_ahead(at, step);
                if corner.is_some() {
                    break;
                }
                // A direction that turned back with no such point between
                // is that of the other half of a cone.
                let turn = dot(step.t, at.t);
                if turn > 0.995 && step.sine * at.sine > 0.0 && self.follows(at, step, way) {
                    next = Some((step, turn));
                    break;
                }
            }
            self.seeds = [None, None];
            *h *= 0.5;
        }
        // A curve that can go no farther, with both surfaces going on, has
        // come to a corner of one of them.
        if next.is_none() && corner.is_none() {
            self.seeds = [None, None];
            let ahead = self.feet(along(at.p, at.t, way * 1e-6));
            if ahead.iter().all(|foot| !foot.border) {
                corner = Some(at.p);
            }
        }
        match (corner, next) {
            (Some(p), _) => Ahead::Corner(p),
            (None, Some((step, turn))) => Ahead::Step(step, turn),
            (None, None) => Ahead::End,
        }
    }
}

/// How a walk along an edge ended.
enum Stop {
    /// At the point it was sent to.
    There,
    /// Back at its start, all the way round.
    Round,
    /// At a point where both surfaces have one normal, or one of them a tip.
    Corner(V),
    /// Where a surface ends.
    End,
    /// Nowhere: the walk went as far as it may.
    Far,
}

/// Walks one way from a point of the curve until it comes to `to`, closes on
/// its start, comes to a corner or can go no farther. Nothing bounds the walk
/// but the curve: it is as long as the curve is from the one point to the
/// other, unless the one who asks knows a length it cannot pass (`reach`).
/// The points after the start are returned, the last of them the place the
/// walk ended at.
///
/// This is the one way a curve of two surfaces is followed from a point: the
/// edges of an exact body ([`edge`]) and the edges that a round's strip
/// shares with its neighbours ([`between`]) are both walked here, by the
/// steps the sections of a Boolean take ([`Walk::ahead`]).
fn follow(
    walk: &mut Walk<'_>,
    start: Step,
    way: f64,
    to: Option<Step>,
    largest: f64,
    reach: f64,
    dec: &mut Decider,
) -> Result<(Vec<Step>, Stop), Refusal> {
    const MOST: usize = 4000;
    let mut path: Vec<Step> = Vec::new();
    let mut at = start;
    let mut h = largest / 4.0;
    let mut length = 0.0;
    loop {
        dec.charge_work(8)?;
        if path.len() > MOST || length > reach {
            return Ok((path, Stop::Far));
        }
        match walk.ahead(at, way, &mut h) {
            Ahead::End => return Ok((path, Stop::End)),
            Ahead::Corner(p) => {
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
                return Ok((path, Stop::Corner(p)));
            }
            Ahead::Step(step, turn) => {
                if let Some(end) = to {
                    let end = end.facing(at.t);
                    if walk.goes_over(&at, &step, way, &end) {
                        path.push(end);
                        return Ok((path, Stop::There));
                    }
                }
                if path.len() > 2 && walk.goes_over(&at, &step, way, &start) {
                    path.push(start);
                    return Ok((path, Stop::Round));
                }
                length += dist(step.p, at.p);
                path.push(step);
                at = step;
                if turn > 0.9995 {
                    h = (h * 1.6).min(largest);
                }
            }
        }
    }
}

/// The curve of an edge where two surfaces meet, as [`edge`] found it.
pub(crate) struct EdgeCurve {
    pub curve: Curve,
    /// The stretch of the curve that is the edge, where the edge was walked:
    /// all of the curve. A line or a conic is the whole of its kind, and the
    /// edge's ends say where on it the edge is.
    pub range: Option<[f64; 2]>,
    /// Whether the edge runs with the curve's parameter.
    pub along: bool,
}

/// A length of the surface's own at a point: how tightly it bends there.
fn bend(s: &Surface, p: V) -> Option<f64> {
    let from_axis = |f: &Frame| {
        let l = f.local(p);
        l[0].hypot(l[1])
    };
    let size = match s {
        Surface::Plane(_) => return None,
        Surface::Cylinder { r, .. } | Surface::Sphere { r, .. } => *r,
        Surface::Torus { minor, .. } => *minor,
        Surface::Cone { f, .. } | Surface::Revolution { f, .. } => from_axis(f),
        Surface::Patch(_) => s.scale(),
    };
    (size > 0.0 && size.is_finite()).then_some(size)
}

/// The curve of an edge that is where two surfaces meet, from the edge's
/// start to its end. `ends` are the edge's two vertices in the direction it
/// is travelled, where it has them; `own` is a point of the curve the edge
/// lies on; `with` says that the edge runs the way the cross product of the
/// two surfaces' normals points, the first surface's first.
///
/// The edge is bounded by what it is. A pair of surfaces with a line or a
/// conic between them gives the whole of it, and the ends say where on it the
/// edge is. Any other edge is walked: from its start vertex, the way it
/// runs, to its end vertex, or all the way round back to the start where it
/// has one vertex or none. No box is laid round a guess of where the edge
/// might be, so nothing of it can be cut off, and an edge that goes round
/// its curve the long way is not taken for the short way. A vertex at which
/// the two surfaces have one normal, where two branches of their curve
/// cross, has no direction to leave it in, and neither has one where a
/// surface ends: such an edge is walked from its other end, or from its own
/// point both ways to its two ends.
pub(crate) fn edge(
    a: &Surface,
    b: &Surface,
    ends: [Option<V>; 2],
    own: V,
    with: bool,
    dec: &mut Decider,
) -> Result<EdgeCurve, Refusal> {
    let lost = |detail: &str| refuse("tolerant.geometry", detail.to_string());
    dec.charge_work(4)?;
    let known: Vec<V> = ends.iter().flatten().copied().chain([own]).collect();
    let mut place = Bounds::EMPTY;
    for p in &known {
        place.take(*p);
    }
    let span = place.size();
    // A line or a conic. The place only says which of the pair's curves are
    // near: the one through all the edge's points is the edge's.
    if let Some(curves) = closed_form(a, b, &place.grown(1e-3 * (1.0 + span)), TOUCH) {
        let through = |s: &Section| {
            known
                .iter()
                .all(|p| dist(s.curve.point(s.curve.project(*p, 0.0)), *p) < 1e-5)
        };
        let Some(found) = curves.into_iter().find(through) else {
            return Err(lost("a tool edge could not be followed"));
        };
        // The curve has a direction of its own, which may be either. The two
        // are held against each other where the normals stand farthest
        // apart, of the edge's ends and its own point.
        let mut told: Option<(f64, bool)> = None;
        for p in &known {
            let way = cross(a.foot(*p, None).normal, b.foot(*p, None).normal);
            let Some(d) = found.curve.tangent(found.curve.project(*p, 0.0)) else {
                continue;
            };
            if told.is_none_or(|(clear, _)| norm(way) > clear) {
                told = Some((norm(way), dot(d, way) < 0.0));
            }
        }
        return match told {
            Some((clear, against)) if clear > 1e-9 => Ok(EdgeCurve {
                curve: found.curve,
                range: None,
                along: with != against,
            }),
            _ => Err(lost(
                "an edge lies where its two surfaces touch, and neither tells which way it runs",
            )),
        };
    }
    // The walk's steps are in the surfaces' own measure where the edge
    // starts, and no shorter than the edge's points are apart.
    let from = ends[0].unwrap_or(own);
    let size = [bend(a, from), bend(b, from)]
        .into_iter()
        .flatten()
        .fold(f64::INFINITY, f64::min);
    let size = if size.is_finite() {
        size.max(span)
    } else {
        span
    };
    if size.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
        return Err(lost("a tool edge could not be followed"));
    }
    let largest = size / 12.0;
    let mut walk = Walk {
        surfaces: [a, b],
        seeds: [None, None],
        size,
    };
    // A point of the edge as a place to walk from: one where the surfaces
    // go through each other, so that their curve has one direction.
    let mut regular = |p: V| -> Option<Step> {
        walk.seeds = [None, None];
        walk.settle(p, None)
            .filter(|step| dist(step.p, p) <= 10.0 * TOUCH)
    };
    let own_step = regular(own);
    let at_ends = ends.map(|end| end.and_then(&mut regular));
    let sign = if with { 1.0 } else { -1.0 };
    let near = |p: V, q: V| dist(p, q) <= 10.0 * TOUCH;
    // Whether a walk that was sent to no point ended at a vertex: at a
    // corner of the curve there, or where a surface ends there.
    let ended_at = |stop: &Stop, path: &[Step], vertex: V| match stop {
        Stop::Corner(p) => near(*p, vertex),
        Stop::End => path.last().is_some_and(|last| near(last.p, vertex)),
        Stop::There | Stop::Round | Stop::Far => false,
    };
    // The steps from the edge's start to its end, and whether the edge goes
    // all the way round.
    let (mut steps, round, along): (Vec<Step>, bool, bool) = match ends {
        [Some(s), Some(e)] => {
            let same = near(s, e);
            match at_ends {
                [Some(start), end] => {
                    let to = end.filter(|_| !same);
                    let (path, stop) =
                        follow(&mut walk, start, sign, to, largest, f64::INFINITY, dec)?;
                    let came = match stop {
                        Stop::There => true,
                        Stop::Round => same,
                        Stop::Corner(_) | Stop::End => to.is_none() && ended_at(&stop, &path, e),
                        Stop::Far => false,
                    };
                    if !came {
                        return Err(lost(
                            "an edge where two surfaces meet does not come to its end",
                        ));
                    }
                    let mut steps = vec![start];
                    steps.extend(path);
                    (steps, same, true)
                }
                [None, Some(start)] => {
                    // From its end against its direction, to the corner it
                    // starts at.
                    let (path, stop) =
                        follow(&mut walk, start, -sign, None, largest, f64::INFINITY, dec)?;
                    if !ended_at(&stop, &path, s) {
                        return Err(lost(
                            "an edge where two surfaces meet does not come to its start",
                        ));
                    }
                    let mut steps = vec![start];
                    steps.extend(path);
                    steps.reverse();
                    (steps, false, true)
                }
                _ => {
                    // Both ends are corners of the curve, and the edge is
                    // all of the curve between them: from its own point
                    // both ways.
                    let Some(start) = own_step else {
                        return Err(lost("a tool edge could not be followed"));
                    };
                    let (on, to_end) =
                        follow(&mut walk, start, sign, None, largest, f64::INFINITY, dec)?;
                    let (back, to_start) =
                        follow(&mut walk, start, -sign, None, largest, f64::INFINITY, dec)?;
                    if !ended_at(&to_end, &on, e) || !ended_at(&to_start, &back, s) {
                        return Err(lost(
                            "an edge where two surfaces meet does not end at its corners",
                        ));
                    }
                    let mut steps = back;
                    steps.reverse();
                    steps.push(start);
                    steps.extend(on);
                    (steps, same, true)
                }
            }
        }
        _ => {
            // No vertex: all the way round from its own point, the way the
            // surfaces give.
            let Some(start) = own_step else {
                return Err(lost("a tool edge could not be followed"));
            };
            let (path, stop) = follow(&mut walk, start, 1.0, None, largest, f64::INFINITY, dec)?;
            if !matches!(stop, Stop::Round) {
                return Err(lost(
                    "an edge that goes all the way round does not come back to its start",
                ));
            }
            let mut steps = vec![start];
            steps.extend(path);
            (steps, true, with)
        }
    };
    // The ends are the vertices themselves, and every step looks the way the
    // edge is travelled.
    if let [Some(s), Some(e)] = ends {
        let last = steps.len() - 1;
        steps[0].p = s;
        steps[last].p = e;
        if !with {
            for step in &mut steps {
                step.t = mul(step.t, -1.0);
                step.sine = -step.sine;
            }
        }
    }
    // The fit is as close as the edge is large: the box is the curve's own.
    let mut extent = Bounds::EMPTY;
    for step in &steps {
        extent.take(step.p);
    }
    let bound = (1e-4 * extent.size()).clamp(5e-7, super::boolean::FIT);
    let Some(found) = fit(&mut walk, steps, round, bound, dec)? else {
        return Err(refuse(
            "tolerant.section",
            "two faces meet along a curve that could not be followed closely enough",
        ));
    };
    Ok(EdgeCurve {
        curve: found.curve,
        range: Some(found.range),
        along,
    })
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
            let (next, corner) = match walk.ahead(at, way, &mut h) {
                Ahead::Step(step, turn) => (Some((step, turn)), None),
                Ahead::Corner(p) => (None, Some(p)),
                Ahead::End => (None, None),
            };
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
    steps.dedup_by(|b, a| dist(a.p, b.p) < ONE_STEP);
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

/// Two steps of a curve nearer than this are one.
const ONE_STEP: f64 = 1e-9;

/// The sine of the least angle that surfaces go through each other at. Over a
/// metre two that lean less from each other part by a hundredth of a touch.
const LEVEL: f64 = 1e-8;

/// A part that keeps within this is one contact. Between a touch and this, near
/// and clear are both right: where two surfaces are a touch apart and level, no
/// part of them would be told as either.
const NEAR: f64 = 1.25 * TOUCH;

/// A part of a surface this small is asked of its middle alone.
const LEAST: f64 = 0.25 * TOUCH;

/// How near a side of a part comes to the other surface where the two count
/// as meeting there.
const SEEN: f64 = 1e-7;

/// The order of the polynomials that tell a part with a slope, or one that
/// keeps clear.
const ROUGH: usize = 3;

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
    /// Whether the surfaces may go deeper than a touch on both sides of each
    /// other. If not, no curve goes through any of the contacts.
    deep: bool,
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
///   near it, or the distance as a whole ([`gap`]) grows one way all over the
///   part, the distance has no turning point there. A closed curve goes round
///   one, and so does a point where the surfaces only touch (Sederberg and Meyers, "Loop detection in surface patch intersections",
///   1988; Sederberg, Christiansen and Katz, "An improved test for closed
///   loops in surface intersections", 1989). So every curve in such a part
///   leaves it through a side, and the sides are searched as edges are.
/// - Near. Where the distance as a whole keeps within a touch, the part is one
///   contact, at any size: surfaces that agree to a high order over an area or
///   along a band have a small distance there however bent they are.
/// - Halved, down to a part so small that only its middle is asked.
///
/// So what is done follows the size of the box and what is in it, and no
/// feature is too small to be found. `wide` is the box a curve is followed in.
fn cover(
    over: &Surface,
    other: &Surface,
    place: &Bounds,
    wide: &Bounds,
    parts: Vec<Part>,
    dec: &mut Decider,
) -> Result<Found, Refusal> {
    const MOST: usize = 400_000;
    let mut found = Found::default();
    let mut searched: std::collections::HashSet<[u64; 4]> = std::collections::HashSet::new();
    let mut stack = parts;
    // Parts whose sides are searched, and what stands for one that keeps within
    // a touch all over. Whether the surface goes deeper than a touch on either
    // side of the other.
    let mut even_parts = Vec::new();
    let mut deep = [false; 2];
    // Parts within a touch all over, and what stands for each. They are looked
    // at again where the surfaces go deeper on both sides of them.
    let mut level_parts: Vec<(Part, (V, f64, bool))> = Vec::new();
    let mut again = false;
    let mut read = 0;
    loop {
        let Some(part) = stack.pop() else {
            if again || !(deep[0] && deep[1]) || level_parts.is_empty() {
                break;
            }
            again = true;
            stack.extend(level_parts.drain(..).map(|(part, _)| part));
            continue;
        };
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
        if out_of(place, middle) > reach {
            continue;
        }
        let foot = other.foot(middle, None);
        if foot.signed.abs() > reach + TOUCH {
            deep[usize::from(foot.signed > 0.0)] = true;
            continue;
        }
        // At a border of the other surface its foot is held there, and the
        // distance bends round the border. The surface is taken to run on
        // past it: what the two share is then one curve through the part, and
        // the piece of it that is on the surface itself either leaves by a
        // side of the part, where it is found, or ends at the border, which is
        // an edge of the face there and gave a corner before this search.
        let near = other.turns_near(middle, reach, foot.signed, foot.normal);
        // Where the middle is a touch from the other surface the part may be one
        // contact, which takes the distance closely.
        let order = if foot.signed.abs() <= TOUCH {
            ORDER
        } else {
            ROUGH
        };
        let gap = gap(over, part, middle, other, foot.uv, &near, order);
        let apart = |[low, high]: [f64; 2], tol: f64| low > tol || high < -tol;
        if gap.is_some_and(|gap| apart(gap.range, TOUCH)) {
            deep[usize::from(foot.signed > 0.0)] = true;
            continue;
        }
        let within =
            (0..3).all(|i| middle[i] - reach >= wide.low[i] && middle[i] + reach <= wide.high[i]);
        // The normals keep apart, or the distance as a whole has a slope.
        let even = gap.is_some_and(|gap| gap.even)
            || cone
                .zip(near.turn)
                .is_some_and(|((axis, lean), turn)| aslant(axis, foot.normal) > lean + turn + 1e-9);
        // At a border of the other surface the two are one contact only as far
        // as the surface is taken to run on.
        let smooth =
            !near.rim && !foot.border && (gap.is_some() || cone.is_some() && near.turn.is_some());
        // All of the part within a touch, at any slope.
        let level = gap.is_some_and(|gap| gap.range[0] >= -NEAR && gap.range[1] <= NEAR);
        if even {
            // A part that is not told may go to either side.
            deep[0] |= gap.is_none_or(|gap| gap.range[0] < -TOUCH);
            deep[1] |= gap.is_none_or(|gap| gap.range[1] > TOUCH);
            if gap.is_some_and(|gap| apart(gap.range, SEEN)) {
                continue;
            }
            if within {
                even_parts.push((part, gap, level.then_some((middle, reach, smooth))));
                continue;
            }
        }
        // A curve may go through a contact that has a slope. One that makes up
        // less over the part than the search sees is the last digits of a file
        // and no slope, and a curve that is there is walked in from beside it.
        // It is what the slope makes up and not its angle, which is all digits
        // on a sliver of a part.
        let slope = gap.map_or(0.0, |gap| gap.slope);
        if level && !(again && slope > SEEN) {
            if again {
                found.tips.push((middle, reach, smooth));
            } else {
                level_parts.push((part, (middle, reach, smooth)));
            }
            continue;
        }
        // The way that bends the distance is halved: along a band of contact a
        // part may be as long as the band. Where that is not told, the longer.
        let way = gap.filter(|_| !even).and_then(|gap| gap.way);
        // A part this small with no turning point on it is at the side of the
        // box, and its curve is found from the parts inside.
        if (reach <= LEAST || !halve(over, part, way, &mut stack)) && !even {
            deep = [true; 2];
            found.tips.push((middle, reach, smooth));
        }
    }
    found
        .tips
        .extend(level_parts.into_iter().map(|(_, tip)| tip));
    found.deep = deep[0] && deep[1];
    for (part, gap, contact) in even_parts {
        // Surfaces that go no deeper into each other than a touch share no
        // curve, whatever their distance does within the contact.
        if let Some(tip) = contact.filter(|_| !found.deep) {
            found.tips.push(tip);
            continue;
        }
        let sides = [
            (0, part[1][0]),
            (0, part[1][1]),
            (1, part[0][0]),
            (1, part[0][1]),
        ];
        for (k, (way, at)) in sides.into_iter().enumerate() {
            if gap.is_some_and(|gap| gap.sides[k][0] > SEEN || gap.sides[k][1] < -SEEN) {
                continue;
            }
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
                    catallax_numbers::tick();
                    found.starts.push(inner.point(hit.t));
                }
            }
        }
    }
    Ok(found)
}

/// What is known of a ball about a point of a surface against a face on it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Held {
    /// The point is in the face.
    In,
    /// All of the ball is outside.
    Out,
    /// The point is outside, and the face's boundary goes through the ball.
    Beside,
}

/// Whether a face lies in another surface as far as that surface goes: whether
/// every part of the face in a box keeps within a touch of it. `place` tells
/// a ball about a point of the face's surface against the face.
///
/// Points say only that a face does not lie there. That it does is told by
/// [`gap`] for whole parts, and a part that is not told is halved. Two splines
/// that share their parameters are told from their controls alone. Where parts are still
/// not told after `MOST` of them the answer is no, which leaves the two to the
/// search for the curves they share: that is slower and never drops one.
pub(crate) fn lies_in(
    over: &Surface,
    other: &Surface,
    bounds: &Bounds,
    place: &dyn Fn(V, f64) -> Held,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    const MOST: usize = 30_000;
    let least = 1e-2 * bounds.size();
    if agree(over, other, TOUCH) {
        return Ok(true);
    }
    let mut stack = over.parts_in(bounds);
    let mut any = false;
    let mut read = 0;
    while let Some(part) = stack.pop() {
        dec.charge_work(1)?;
        read += 1;
        let (middle, reach, _) = over.hold(part);
        if read > MOST || !reach.is_finite() {
            return Ok(false);
        }
        if out_of(bounds, middle) > reach {
            continue;
        }
        let held = place(middle, reach);
        if held == Held::Out {
            continue;
        }
        let foot = other.foot(middle, None);
        let far = foot.signed.abs();
        if held == Held::In && !foot.border && far > TOUCH {
            return Ok(false);
        }
        // Past the border of the other surface nothing is said.
        if far > reach + TOUCH || reach <= LEAST {
            continue;
        }
        let near = other.turns_near(middle, reach, foot.signed, foot.normal);
        let gap = gap(over, part, middle, other, foot.uv, &near, ORDER);
        if gap.is_some_and(|gap| gap.range[0] >= -NEAR && gap.range[1] <= NEAR) {
            any |= held == Held::In && !foot.border;
            continue;
        }
        // The two go through each other here, as a wall that stands on the
        // border of another does.
        let crosses = |gap: Gap| gap.even && gap.range[0] < -NEAR && gap.range[1] > NEAR;
        if (held == Held::In || reach <= least) && gap.is_some_and(crosses) {
            return Ok(false);
        }
        halve(over, part, gap.and_then(|gap| gap.way), &mut stack);
    }
    Ok(any)
}

/// How far a point is outside a box.
fn out_of(bounds: &Bounds, p: V) -> f64 {
    let off: V = std::array::from_fn(|i| (bounds.low[i] - p[i]).max(p[i] - bounds.high[i]));
    norm(off.map(|x| x.max(0.0)))
}

/// Halves a part of a surface along one of its parameters, or the longer way.
/// Whether it could be halved.
fn halve(over: &Surface, part: Part, way: Option<usize>, stack: &mut Vec<Part>) -> bool {
    // Along the two sides and the middle: round a pole one side of a part is a
    // point.
    let long = |i: usize| {
        let [low, high] = part[1 - i];
        let across = [low, 0.5 * (low + high), high].map(|other| {
            let mut ends = [[other; 2]; 2];
            (ends[0][i], ends[1][i]) = (part[i][0], part[i][1]);
            dist(over.point(ends[0]), over.point(ends[1]))
        });
        across.into_iter().fold(0.0, f64::max)
    };
    let i = way.unwrap_or_else(|| usize::from(long(1) > long(0)));
    let [low, high] = part[i];
    let m = 0.5 * (low + high);
    if !(m > low && m < high) {
        return false;
    }
    for half in [[low, m], [m, high]] {
        let mut next = part;
        next[i] = half;
        stack.push(next);
    }
    true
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
    sections_known_to(a, b, bounds, known, TOUCH, dec)
}

/// [`sections`] of the faces of two bodies that are known to `least`: one
/// that goes into the other by more than that goes through it.
pub(crate) fn sections_known_to(
    a: &Surface,
    b: &Surface,
    bounds: &Bounds,
    known: &[V],
    least: f64,
    dec: &mut Decider,
) -> Result<Shared, Refusal> {
    sections_in(a, b, bounds, known, least, None, dec)
}

/// [`sections_known_to`] of surfaces that are proved to keep apart but for some
/// parts of each. A curve is found from those parts, and followed as far as it
/// goes.
pub(crate) fn sections_in(
    a: &Surface,
    b: &Surface,
    bounds: &Bounds,
    known: &[V],
    least: f64,
    open: Option<&[Vec<Part>; 2]>,
    dec: &mut Decider,
) -> Result<Shared, Refusal> {
    dec.charge_work(4)?;
    if let Some(shared) = turned_about_one(a, b, bounds, least, dec)? {
        return Ok(shared);
    }
    if let Some(shared) = through_axis(a, b, bounds) {
        return Ok(shared);
    }
    if let Some(curves) = closed_form(a, b, bounds, least) {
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
            touch: touches(a, b, bounds, least),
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
    let first = rank(a) >= rank(b);
    let (over, other) = if first { (a, b) } else { (b, a) };
    let parts = match open {
        Some(open) => open[usize::from(!first)].clone(),
        None => over.parts_in(bounds),
    };
    let Found {
        starts: seen,
        tips,
        late,
        deep,
    } = cover(over, other, bounds, &wide, parts, dec)?;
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
        if !deep && smooth {
            touch.push(tip);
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
        // A point at which one of the surfaces ends, and no curve. A trace may
        // give such a point more than once.
        if steps.iter().all(|step| dist(step.p, steps[0].p) < ONE_STEP) {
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
///
/// The third point says which way the curve leaves the first, and how long
/// the way may be: six times the way through the three points. From there the
/// curve is walked as an edge of an exact body is ([`follow`]), until the
/// walk passes the second point. `None` where it comes to a corner of the
/// curve first, back to its start, or to where a surface ends.
pub(crate) fn between(
    a: &Surface,
    b: &Surface,
    [p, q]: [V; 2],
    near: V,
    dec: &mut Decider,
) -> Result<Option<Section>, Refusal> {
    let whole = dist(p, near) + dist(near, q);
    let mut walk = Walk {
        surfaces: [a, b],
        seeds: [None, None],
        size: whole,
    };
    let Some(start) = walk.settle(p, None) else {
        return Ok(None);
    };
    let start = start.facing(sub(near, p));
    walk.seeds = [None, None];
    let Some(end) = walk.settle(q, None) else {
        return Ok(None);
    };
    walk.seeds = [None, None];
    let (path, stop) = follow(
        &mut walk,
        start,
        1.0,
        Some(end),
        whole / 6.0,
        6.0 * whole,
        dec,
    )?;
    if !matches!(stop, Stop::There) {
        return Ok(None);
    }
    let mut steps = vec![start];
    steps.extend(path);
    fit(&mut walk, steps, false, 1e-6, dec)
}

/// Whether two surfaces share a curve with a closed form.
pub(crate) fn has_closed_form(a: &Surface, b: &Surface, bounds: &Bounds) -> bool {
    closed_form(a, b, bounds, TOUCH).is_some()
}

/// The curves two surfaces share where they are told without a search: those
/// with a closed form, and circles about one axis.
pub(crate) fn told(
    a: &Surface,
    b: &Surface,
    bounds: &Bounds,
    dec: &mut Decider,
) -> Result<Option<Vec<Section>>, Refusal> {
    if let Some(shared) = turned_about_one(a, b, bounds, TOUCH, dec)? {
        return Ok(Some(shared.curves));
    }
    Ok(closed_form(a, b, bounds, TOUCH))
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

    /// A wall that passes for parallel to a rod's axis is not quite parallel
    /// in its file. Far along the axis from where the two were drawn, the
    /// lines they share are where the wall is there, and whether they share
    /// any is decided there.
    #[test]
    fn a_wall_beside_a_rod_is_read_where_the_place_is() {
        let dec = &mut Decider::default();
        let rod = Surface::Cylinder {
            f: axis([0.0; 3]),
            r: 3.0,
        };
        for (at, lines) in [(2.5, 2), (3.0 + 4e-5, 2), (3.0 + 6e-5, 0)] {
            let frame = Frame::new([at, 0.0, 0.0], [1.0, 0.0, 5e-8], None).unwrap();
            let wall = Surface::Plane(frame);
            // A thousand millimetres on, the wall is 0.00005 mm nearer the axis.
            let bounds = Bounds {
                low: [0.0, -4.0, 999.5],
                high: [4.0, 4.0, 1000.5],
            };
            for (a, b) in [(&rod, &wall), (&wall, &rod)] {
                let shared = sections(a, b, &bounds, &[], dec).unwrap();
                assert_eq!(shared.curves.len(), lines, "wall at {at}");
                for curve in &shared.curves {
                    let p = curve.curve.point(0.5 * (curve.range[0] + curve.range[1]));
                    let off = dot(sub(p, frame.o), frame.z);
                    assert!(off.abs() < 2e-7, "wall at {at}: {off:e}");
                    assert!((p[0].hypot(p[1]) - 3.0).abs() < 1e-9);
                }
            }
        }
        // Two rods a touch apart at their origins and through each other
        // at the place.
        let other = Surface::Cylinder {
            f: Frame::new([5.0 + 4e-5, 0.0, 0.0], [-8e-8, 0.0, 1.0], None).unwrap(),
            r: 2.0,
        };
        let bounds = Bounds {
            low: [2.0, -2.0, 999.5],
            high: [4.0, 2.0, 1000.5],
        };
        let shared = sections(&rod, &other, &bounds, &[], dec).unwrap();
        assert_eq!(shared.curves.len(), 2);
    }

    /// A flat wall drawn tangent to a cone, through its tip, touches it along
    /// one line, whichever way the last digits of its normal lean. A wall
    /// that leans a thousandth into the cone goes through it along two lines,
    /// and one that leans as far off it shares nothing.
    #[test]
    fn a_wall_tangent_to_a_cone_touches_it() {
        let dec = &mut Decider::default();
        let cone = Surface::Cone {
            f: axis([0.0; 3]),
            r: 5.0,
            slope: 0.5,
        };
        let apex = [0.0, 0.0, -10.0];
        let long = 0.5f64.hypot(1.0);
        let (out, up) = (
            [1.0 / long, 0.0, -0.5 / long],
            [0.5 / long, 0.0, 1.0 / long],
        );
        let bounds = Bounds {
            low: [4.0, -1.0, 0.0],
            high: [11.0, 1.0, 10.0],
        };
        for (lean, lines, touch) in [
            (1e-10, 0, true),
            (-1e-10, 0, true),
            (1e-3, 2, false),
            (-1e-3, 0, false),
        ] {
            // Leaning the normal up the generator turns the wall into the cone.
            let wall = Surface::Plane(Frame::new(apex, along(out, up, lean), None).unwrap());
            for (a, b) in [(&cone, &wall), (&wall, &cone)] {
                let shared = sections(a, b, &bounds, &[], dec).unwrap();
                assert_eq!(shared.curves.len(), lines, "lean {lean:e}");
                assert_eq!(!shared.touch.is_empty(), touch, "lean {lean:e}");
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

    /// A cubic spline wall over the square from 0 to 10, from its controls'
    /// heights.
    fn wall(count: usize, lift: impl Fn(usize, usize) -> f64) -> Surface {
        let mut knots = vec![0.0; 4];
        knots.extend((1..count - 3).map(|k| k as f64 / (count - 3) as f64));
        knots.extend([1.0; 4]);
        // Controls at the means of the knots keep a level wall evenly spaced.
        let at = |i: usize| 10.0 * (knots[i + 1] + knots[i + 2] + knots[i + 3]) / 3.0;
        let row = |i: usize| (0..count).map(|j| [at(i), at(j), lift(i, j)]).collect();
        Surface::Patch(crate::tolerant::edit::geom::Patch {
            degree: [3, 3],
            controls: (0..count).map(row).collect(),
            knots: [knots.clone(), knots],
            weights: None,
            samples: Default::default(),
        })
    }

    const SQUARE: Bounds = Bounds {
        low: [0.0, 0.0, -1.0],
        high: [10.0, 10.0, 1.0],
    };

    /// A level spline wall lies in a plane, and one with a dent anywhere, or a
    /// step far smaller than the wall, does not, whatever points of it do.
    #[test]
    fn a_wall_with_a_dent_does_not_lie_in_a_plane() {
        let dec = &mut Decider::default();
        let plane = Surface::Plane(axis([0.0; 3]));
        let all = |_: V, _: f64| Held::In;
        let mut lies = |lift: &dyn Fn(usize, usize) -> f64, other: &Surface| {
            lies_in(&wall(24, lift), other, &SQUARE, &all, dec).unwrap()
        };
        assert!(lies(&|_, _| 0.0, &plane));
        assert!(lies(&|_, _| 1.5e-6, &plane));
        assert!(lies(
            &|i, j| 1e-6 * ((i + j) % 2) as f64,
            &wall(24, |_, _| 0.0)
        ));
        for (i, j) in [(3, 3), (12, 4), (20, 17), (0, 9)] {
            for deep in [-1.5, 1e-3, 2e-5] {
                let dent = move |a: usize, b: usize| if (a, b) == (i, j) { deep } else { 0.0 };
                assert!(!lies(&dent, &plane), "{i} {j} {deep}");
                assert!(!lies(&dent, &wall(24, |_, _| 0.0)), "{i} {j} {deep}");
            }
        }
    }

    /// A surface carried on past its borders is the one it was made from as far as
    /// that goes, and the two are told to be one from their controls. A dent
    /// anywhere, however shallow, is told too, and so is what only one of them has.
    #[test]
    fn a_surface_carried_on_is_the_one_it_was_made_from() {
        let lift = |i: usize, j: usize| 0.2 * ((3 * i + 5 * j) % 7) as f64;
        let own = wall(9, lift);
        let longer = own.carried_on(1.0).unwrap();
        assert!(agree(&own, &longer, TOUCH));
        assert!(!agree(&longer, &own, TOUCH));
        for at in [(0, 0), (4, 6), (8, 3)] {
            let dent = |i: usize, j: usize| if (i, j) == at { 1e-4 } else { 0.0 };
            let other = wall(9, |i, j| lift(i, j) + dent(i, j));
            assert!(!agree(&other, &longer, TOUCH), "{at:?}");
        }
    }

    /// A rod that goes into a flat wall by more than the two bodies are known
    /// to shares two lines with it, however little that is, and the lines are
    /// where the rod leaves the wall. One that goes in by less, reaches it, or
    /// stays a hair off, touches it along one line and shares none.
    #[test]
    fn a_rod_into_a_wall_by_next_to_nothing_shares_two_lines() {
        let dec = &mut Decider::default();
        let rod = Surface::Cylinder {
            f: axis([0.0; 3]),
            r: 3.0,
        };
        let bounds = Bounds {
            low: [-5.0; 3],
            high: [5.0; 3],
        };
        for (deep, lines) in [
            (1e-3, 2),
            (1e-6, 2),
            (1e-7, 2),
            (4e-8, 0),
            (0.0, 0),
            (-1e-7, 0),
        ] {
            let wall =
                Surface::Plane(Frame::new([3.0 - deep, 0.0, 0.0], [1.0, 0.0, 0.0], None).unwrap());
            let shared = sections_known_to(&wall, &rod, &bounds, &[], KNOWN_TO, dec).unwrap();
            assert_eq!(shared.curves.len(), lines, "{deep:e}");
            // A touch is found where the two share no curve and are within
            // one of each other.
            assert_eq!(shared.touch.is_empty(), lines == 2, "{deep:e}");
            if let [one, other] = &shared.curves[..] {
                let at = |s: &Section| s.curve.point(0.5 * (s.range[0] + s.range[1]));
                let half = (9.0 - (3.0 - deep) * (3.0 - deep)).sqrt();
                assert!(
                    (dist(at(one), at(other)) - 2.0 * half).abs() < 1e-9,
                    "{deep:e}"
                );
            }
        }
        // Asked with the depth of a touch, as a loose part is, the same rod
        // shares nothing until it is that deep.
        let wall =
            Surface::Plane(Frame::new([3.0 - 1e-6, 0.0, 0.0], [1.0, 0.0, 0.0], None).unwrap());
        let shared = sections(&wall, &rod, &bounds, &[], dec).unwrap();
        assert!(shared.curves.is_empty() && !shared.touch.is_empty());
    }

    /// Walls that agree over a wide strip and part slowly beside it, and thin
    /// rings that run within a touch of each other all the way round, are one
    /// contact with no curve, and the search does not grow with how closely
    /// they agree.
    #[test]
    fn walls_that_agree_along_a_band_are_one_contact() {
        use catallax_numbers::with_operation_budget;
        // Controls beyond a strip are lifted by the cube of the way from it.
        let bent = |lift: f64| {
            move |i: usize, _: usize| {
                let beyond = (i as f64 - 6.0).max(0.0);
                0.3 * libm::sin(0.4 * i as f64) + lift * beyond.powi(3)
            }
        };
        let (first, second) = (wall(13, bent(0.0)), wall(13, bent(0.01)));
        let ring = |major: f64, z: f64| Surface::Torus {
            f: axis([0.0, 0.0, z]),
            major,
            minor: 0.092,
        };
        let round = Bounds {
            low: [-7.0, -7.0, -0.2],
            high: [7.0, 7.0, 0.2],
        };
        let tilted = Surface::Torus {
            f: Frame::new([0.0; 3], [2e-7, 0.0, 1.0], None).unwrap(),
            major: 6.0,
            minor: 0.092,
        };
        for (name, a, b, bounds) in [
            ("a strip", first, second, SQUARE),
            ("rings", ring(6.0, 0.0), ring(6.000_000_5, 1e-6), round),
            ("a tilted ring", ring(6.0, 0.0), tilted, round),
        ] {
            let (shared, work) = with_operation_budget(60_000, || {
                sections(&a, &b, &bounds, &[], &mut Decider::default())
            });
            let shared = shared.unwrap_or_else(|why| panic!("{name}: {why:?} {work:?}"));
            assert_eq!(shared.curves.len(), 0, "{name}");
            assert!(!shared.touch.is_empty(), "{name}");
        }
    }

    /// Rods that lean from each other by a few millionths go through each other
    /// far beyond a touch over their length, along curves that are all found.
    #[test]
    fn rods_that_hardly_lean_go_through_each_other() {
        let dec = &mut Decider::default();
        let rod = |z: V| Surface::Cylinder {
            f: Frame::new([0.0; 3], z, None).unwrap(),
            r: 50.0,
        };
        let bounds = Bounds {
            low: [-51.0, -51.0, -50.0],
            high: [51.0, 51.0, 50.0],
        };
        for lean in [2e-6, 1e-5, 1e-3] {
            let (a, b) = (rod([0.0, 0.0, 1.0]), rod([lean, 0.0, 1.0]));
            let shared = sections(&a, &b, &bounds, &[], dec).unwrap();
            // An ellipse square to both and one along both, which cross at two
            // corners: two halves, and four lines away from the corners.
            assert_eq!(shared.corners.len(), 2, "{lean}");
            assert_eq!(shared.curves.len(), 6, "{lean}");
        }
    }

    /// A curve that runs along the border of a spline wall is followed to its
    /// end: a step beside the border is still beside the wall.
    #[test]
    fn a_curve_along_a_border_is_followed() {
        let dec = &mut Decider::default();
        let wall = wall(8, |i, j| 0.4 * libm::sin((2 * i + 3 * j) as f64));
        let floor = Surface::Plane(Frame::new([0.0; 3], [0.0, 1.0, 0.0], None).unwrap());
        let known = wall.point([0.5, 0.0]);
        let shared = sections(&wall, &floor, &SQUARE, &[known], dec).unwrap();
        assert_eq!(shared.curves.len(), 1);
        let section = &shared.curves[0];
        let ends = section.range.map(|t| section.curve.point(t)[0]);
        assert!(ends[0].min(ends[1]) < 1e-3 && ends[0].max(ends[1]) > 10.0 - 1e-3);
    }
}
