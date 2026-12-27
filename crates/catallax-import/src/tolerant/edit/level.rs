//! The surface at one distance from some faces of a body.
//!
//! A wall is what lies within its thickness of the faces that are kept
//! (RECIPE.md section 4.7), and a body grown or shrunk is what lies within a
//! distance of it, or clear of it by one (section 4.8). Both end at the points
//! whose nearest kept point is exactly that far, so both are one question. The
//! answer has three kinds of sheet:
//!
//! - over the inside of a face, the face moved along its normal;
//! - round an edge that the moved faces of its sides part at, a pipe about the
//!   edge, and at the end of a wall that leans over an opening the same;
//! - about a corner where such pipes end, a ball.
//!
//! Neighbours are tangent there and share an edge. At every other edge the
//! moved faces run through each other, and nothing is known beforehand of what
//! is left of them: a rounding tighter than the wall leaves nothing, and its
//! neighbours meet instead. So the sheets are all cut along each other
//! ([`super::boolean::arrange`]), and a part of one stays where a step away
//! from the body from it is a step away from every kept face. That test knows
//! nothing of how the sheets were made. A sheet too many does no harm, and one
//! too few leaves the result open, which is refused.
//!
//! The openings are cut in the same go. What is clear of the wall closes the
//! hollow, and what is left is the wall's rim. So the wall is the body's own
//! faces, the rims and the hollow's faces turned over, and no surface is cut a
//! second time where it touches what it was moved from.
//!
//! A point where a face is curved more tightly than the distance has nearer
//! points of the same face beside its own foot (do Carmo, "Differential
//! Geometry of Curves and Surfaces", 1976, section 3.5), so a face that is so
//! all over has no sheet. A spline face that is so in a part would need its
//! sheet cut along itself. [`skin::move_skin`] proves that none is, or names
//! the place and the largest distance that has none.

use std::cell::OnceCell;
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, TAU};
use std::sync::Arc;

use catallax_numbers::{Decider, Refusal};
use catallax_recipe::{EdgeName, Origin, Role, StepId, VertexName};
use catallax_topology::numerical::surface::skin;

use super::boolean::{Arranged, Stay, arrange};
use super::geom::{
    Bounds, Curve, Frame, Map, Node, Patch, Spline, Surface, V, add, along, cross, dist, dot, mul,
    norm, sub, unit,
};
use super::solid::{Edge, Face, Place, Read, Solid, Use, Vertex, patch_range, refuse};

/// How far the moved faces of two neighbours may part at their edge, in mm.
/// Neighbours that part by less are one skin.
const JOINED: f64 = 5e-3;

/// How closely a new curve or pipe follows its definition, in mm.
const FIT: f64 = 1e-6;

/// Refusal code of a wall or an offset that has no room.
const THICK: &str = "tolerant.too-thick";

fn at(p: V) -> String {
    format!("({:.2}, {:.2}, {:.2})", p[0], p[1], p[2])
}

/// Three digits, never more than the number.
fn cut(x: f64) -> f64 {
    let scale = 10f64.powi(2 - x.log10().floor() as i32);
    (x * scale).floor() / scale
}

fn thick(why: &str, largest: Option<f64>) -> Refusal {
    let most = largest
        .filter(|most| *most > 1e-3)
        .map_or(String::new(), |most| {
            format!("; the largest that works is {} mm", cut(most))
        });
    refuse(THICK, format!("too thick: {why}{most}"))
}

fn tight(p: V, largest: Option<f64>) -> Refusal {
    thick(
        &format!("the shape is curved too tightly at {}", at(p)),
        largest,
    )
}

/// A face's outward normal at a point of it.
fn outward(face: &Face, p: V) -> V {
    let n = face.surface.foot(p, None).normal;
    if face.same { n } else { mul(n, -1.0) }
}

/// The faces that count, and how far a point is from them.
struct Kept<'a> {
    read: &'a Read<'a>,
    faces: Vec<usize>,
    /// Points of each spline face, from which its nearest one is searched too:
    /// the nearest of the whole surface may be past the face's border.
    seeds: Vec<OnceCell<Vec<([f64; 2], V)>>>,
}

impl Kept<'_> {
    fn seeds(&self, k: usize) -> &[([f64; 2], V)] {
        self.seeds[k].get_or_init(|| {
            let face = self.faces[k];
            let f = &self.read.solid.faces[face];
            let Surface::Patch(p) = &*f.surface else {
                return Vec::new();
            };
            let [us, vs] = patch_range(self.read.solid, &self.read.chords, f, p);
            let domain = p.domain();
            let mut out = Vec::new();
            for i in 0..8 {
                for j in 0..8 {
                    let share = |[a, b]: [f64; 2], [low, high]: [f64; 2], k: i32| {
                        (a + (b - a) * (f64::from(k) + 0.5) / 8.0).clamp(low, high)
                    };
                    let uv = [share(us, domain[0], i), share(vs, domain[1], j)];
                    let q = f.surface.point(uv);
                    if self.read.place(face, q, 1e-7) != Place::Out {
                        out.push((uv, q));
                    }
                }
            }
            out
        })
    }

    /// The distance of a point from one of the faces.
    fn from_face(&self, k: usize, p: V) -> f64 {
        let face = self.faces[k];
        let read = self.read;
        let f = &read.solid.faces[face];
        let mut best = f64::INFINITY;
        let mut feet = vec![f.surface.foot(p, None).uv];
        if let Surface::Cone { f, r, slope } = &*f.surface {
            // The nearest of both halves is found. The face is on one, and a
            // point past its tip may be nearer to the other.
            let l = f.local(p);
            let (q, long) = (l[0].hypot(l[1]), slope.hypot(1.0));
            feet = [1.0, -1.0]
                .map(|side| {
                    let off = (side * q - (r + l[2] * slope)) / long;
                    let turn = libm::atan2(side * l[1], side * l[0]);
                    [turn, l[2] + off * slope / long]
                })
                .to_vec();
        }
        if matches!(*f.surface, Surface::Patch(_)) {
            let mut near: Vec<(f64, [f64; 2])> = self
                .seeds(k)
                .iter()
                .map(|(uv, q)| (dist(*q, p), *uv))
                .collect();
            near.sort_by(|a, b| a.0.total_cmp(&b.0));
            best = near.first().map_or(best, |n| n.0);
            feet.extend(
                near.iter()
                    .take(2)
                    .map(|(_, uv)| f.surface.foot(p, Some(*uv)).uv),
            );
        }
        for uv in feet {
            let q = f.surface.point(uv);
            let gap = dist(q, p);
            if gap < best && read.place(face, q, 1e-7) != Place::Out {
                best = gap;
            }
        }
        for u in f.loops.iter().flatten() {
            if !read.is_seam(face, u.edge) {
                let (gap, _) = read.chords[u.edge].nearest(p);
                if gap <= best + 4.0 * read.chords[u.edge].sag {
                    best = best.min(read.nearest_on(u.edge, p).gap);
                }
            }
        }
        for v in &f.points {
            best = best.min(dist(read.solid.vertices[*v].p, p));
        }
        best
    }

    /// The distance of a point from the nearest of the faces.
    fn nearest(&self, p: V, dec: &mut Decider) -> Result<f64, Refusal> {
        let mut order: Vec<(f64, usize)> = self
            .faces
            .iter()
            .enumerate()
            .map(|(k, face)| (from_box(&self.read.boxes[*face], p), k))
            .collect();
        order.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut best = f64::INFINITY;
        for (least, k) in order {
            if least >= best {
                break;
            }
            dec.charge_work(4)?;
            best = best.min(self.from_face(k, p));
        }
        Ok(best)
    }
}

fn from_box(b: &Bounds, p: V) -> f64 {
    norm(std::array::from_fn(|i| {
        (b.low[i] - p[i]).max(p[i] - b.high[i]).max(0.0)
    }))
}

/// A cubic through the points of a function, halved until it follows it.
fn fitted(of: &dyn Fn(f64) -> V, stops: &[f64], tol: f64) -> Result<Curve, Refusal> {
    let lift = |t: f64| Some(of(t));
    fit::<3>(&lift, stops, tol, 16)
        .map(Curve::Spline)
        .ok_or_else(|| refuse("tolerant.geometry", "a moved edge could not be followed"))
}

/// [`fitted`] for points of any size.
fn fit<const D: usize>(
    of: &dyn Fn(f64) -> Option<[f64; D]>,
    stops: &[f64],
    tol: f64,
    deep: usize,
) -> Option<Spline<D>> {
    let (low, high) = (stops[0], stops[stops.len() - 1]);
    let node = |t: f64, step: f64| -> Option<Node<D>> {
        let p = of(t)?;
        // Wide enough that the last digits of a point found on a spline do not
        // count, and still far inside the span: what this leaves out of the
        // slope goes down with the third power of the span, as the cubic does.
        let h = 5e-3 * step;
        let side = |h: f64| -> Option<[f64; D]> {
            if t + 2.0 * h < low || t + 2.0 * h > high {
                return None;
            }
            let (q, r) = (of(t + h)?, of(t + 2.0 * h)?);
            Some(std::array::from_fn(|k| {
                (4.0 * q[k] - 3.0 * p[k] - r[k]) / (2.0 * h)
            }))
        };
        let (before, after) = (side(-h), side(h));
        let mut d = [before.or(after)?, after.or(before)?];
        // The two readings of one derivative differ in the last digits.
        let size: f64 = d[0].iter().map(|x| x.abs()).sum();
        if (0..D).all(|k| (d[0][k] - d[1][k]).abs() <= 1e-4 * size) {
            let mean = std::array::from_fn(|k| 0.5 * (d[0][k] + d[1][k]));
            d = [mean, mean];
        }
        Some(Node { t, p, d })
    };
    let step = |i: usize, stops: &[f64]| {
        let before = if i > 0 {
            stops[i] - stops[i - 1]
        } else {
            f64::INFINITY
        };
        let after = stops.get(i + 1).map_or(f64::INFINITY, |t| t - stops[i]);
        before.min(after)
    };
    let mut nodes = (0..stops.len())
        .map(|i| node(stops[i], step(i, stops)))
        .collect::<Option<Vec<_>>>()?;
    for _ in 0..deep {
        let curve = Spline::hermite(&nodes);
        let mut next = Vec::with_capacity(nodes.len());
        let mut grown = false;
        for pair in nodes.windows(2) {
            next.push(pair[0]);
            let (a, b) = (pair[0].t, pair[1].t);
            let mut off = 0.0f64;
            for s in [0.25, 0.5, 0.75] {
                let t = a + s * (b - a);
                let (have, want) = (curve.at(t).0, of(t)?);
                off = (0..D).fold(off, |off, k| off.max((have[k] - want[k]).abs()));
            }
            if off > tol {
                next.push(node(0.5 * (a + b), 0.5 * (b - a))?);
                grown = true;
            }
        }
        next.push(nodes[nodes.len() - 1]);
        if !grown {
            return Some(curve);
        }
        nodes = next;
    }
    None
}

/// Where what is made from an edge and its faces may bend at a point: the
/// knots of the edge, and where it crosses a knot line at which a face's normal
/// turns with no even speed.
fn stops(e: &Edge, faces: &[&Face]) -> Vec<f64> {
    let [low, high] = e.range;
    let mut out = match &*e.curve {
        Curve::Spline(s) => s.breaks(e.range),
        _ => (0..=4)
            .map(|k| low + (high - low) * f64::from(k) / 4.0)
            .collect(),
    };
    for face in faces {
        let Surface::Patch(p) = &*face.surface else {
            continue;
        };
        let domain = p.domain();
        let lines: Vec<(usize, f64)> = (0..2)
            .flat_map(|i| {
                let knots = &p.knots[i];
                let inner = knots.iter().enumerate().filter(move |(k, t)| {
                    **t > domain[i][0] && **t < domain[i][1] && (*k == 0 || knots[k - 1] < **t)
                });
                inner.filter_map(move |(k, t)| {
                    let times = knots[k..].iter().take_while(|s| *s <= t).count();
                    (times + 1 >= p.degree[i]).then_some((i, *t))
                })
            })
            .collect();
        if lines.is_empty() {
            continue;
        }
        let foot = |t: f64, seed| face.surface.foot_on(e.curve.point(t), seed, e.tol).uv;
        let mut before: Option<(f64, [f64; 2])> = None;
        for t in e.curve.samples(e.range) {
            let uv = foot(t, before.map(|b| b.1));
            if let Some((from, was)) = before {
                for &(i, line) in &lines {
                    if (was[i] - line) * (uv[i] - line) >= 0.0 {
                        continue;
                    }
                    let (mut a, mut b) = (from, t);
                    for _ in 0..50 {
                        let m = 0.5 * (a + b);
                        if (foot(m, Some(was))[i] - line) * (was[i] - line) > 0.0 {
                            a = m;
                        } else {
                            b = m;
                        }
                    }
                    out.push(0.5 * (a + b));
                }
            }
            before = Some((t, uv));
        }
    }
    out.sort_by(f64::total_cmp);
    let near = 1e-6 * (high - low);
    out.dedup_by(|b, a| *b - *a <= near);
    // The end itself, where a crossing beside it stood for it.
    *out.last_mut().expect("the ends of a range") = high;
    out
}

/// The curve of an edge with each point moved, at the edge's own parameters:
/// the same kind of curve where it is one.
fn shifted(e: &Edge, faces: &[&Face], by: &dyn Fn(f64) -> V) -> Result<Curve, Refusal> {
    let [low, high] = e.range;
    let some: Vec<f64> = (0..=8)
        .map(|k| low + (high - low) * f64::from(k) / 8.0)
        .collect();
    let first = by(some[0]);
    if some.iter().all(|t| dist(by(*t), first) <= 1e-9) {
        let map = Map {
            rows: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            shift: first,
        };
        return Ok(map.curve(&e.curve));
    }
    if let (Curve::Ellipse { f, .. }, Some(_)) = (&*e.curve, e.curve.radius()) {
        let of = |t: f64| {
            let l = f.local(add(e.curve.point(t), by(t)));
            let (s, c) = libm::sincos(t);
            // Along the radius, square to it, and up.
            [l[0] * c + l[1] * s, l[1] * c - l[0] * s, l[2]]
        };
        let own = of(some[0]);
        if own[0] > 1e-6
            && some
                .iter()
                .all(|t| dist(of(*t), [own[0], 0.0, own[2]]) <= 1e-9)
        {
            let g = Frame {
                o: along(f.o, f.z, own[2]),
                ..*f
            };
            return Ok(Curve::circle(g, own[0]));
        }
    }
    let of = |t: f64| add(e.curve.point(t), by(t));
    fitted(&of, &stops(e, faces), FIT)
}

/// What two faces do at an edge between them when they are moved.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Join {
    /// They stay together.
    Smooth,
    /// They run through each other.
    Cross,
    /// They part, by up to this angle.
    Part(f64),
    /// One of them is an opening. The other leans over it by up to this angle,
    /// and past the angle that a level wall is told by.
    Lean(f64),
    /// One of them is an opening, and the other is moved past it.
    Past,
    /// Nothing is moved past it, or neither is.
    Free,
}

/// What becomes of a face.
enum Fate {
    /// It is not one of the faces, or it has no sheet.
    None,
    /// Moved by itself, without some of its boundaries.
    Exact(Arc<Surface>, Vec<usize>),
    /// A spline, moved with its neighbours.
    Skin,
}

/// Which edge of the sheets an edge of the body becomes: one for both its
/// faces where they stay together, and one for each where not.
type Key = (usize, usize);
const BOTH: usize = usize::MAX;

/// The arc a pipe ends in, about a vertex of the body.
struct End {
    vertex: usize,
    edge: usize,
    /// How many pipes end in it.
    uses: usize,
    /// The corners its first pipe takes it from and to.
    way: [usize; 2],
}

/// An edge of the sheets that is moved on past an opening.
struct Past {
    edge: usize,
    /// The way out of the opening at the two ends, and the corners there.
    out: [V; 2],
    ends: [usize; 2],
}

/// The sheets, before they are cut.
struct Build<'a> {
    read: &'a Read<'a>,
    /// The signed distance along the outward normals.
    by: f64,
    out: Solid,
    joins: Vec<Join>,
    edges: BTreeMap<Key, usize>,
    /// The corner each corner of a face becomes, by the group of faces round
    /// the vertex that stay together there.
    group: BTreeMap<(usize, usize), (usize, usize)>,
    corners: BTreeMap<(usize, usize), usize>,
    kept: &'a [bool],
    /// Where pipes end.
    arcs: Vec<End>,
    /// The rings about the tips of cones that the moved cone parts at.
    tips: Vec<(usize, Vec<usize>)>,
    /// The edges of other sheets that lie on a ball.
    laid: Vec<(usize, usize)>,
    /// The vertices of the body that each sheet is about.
    about: Vec<BTreeSet<usize>>,
    /// How far what each pipe and ball is about lies off the faces beside it. A
    /// file may be loose there, and the sheet is nearer to them by as much.
    loose: Vec<f64>,
    /// The far corners of the pipes that end walls: the body's vertex and the
    /// sheets' own.
    outer: Vec<(usize, usize)>,
    /// Sheets that are known not to cross.
    apart: BTreeSet<(usize, usize)>,
    step: &'a StepId,
    /// Whether a moved face keeps the name of its face.
    keeps: bool,
}

/// The surface of a face moved along its own normal, and the least radius the
/// face has towards that side where it is not a spline. `None` for no sheet.
enum Moved {
    To(Surface),
    /// The same, without some of the face's boundaries: the moved cone comes to
    /// its tip before it reaches them.
    Tip(Surface, Vec<usize>),
    Gone,
    Folds(V, f64),
}

fn moved_surface(face: &Face, rows: &[Vec<V>], s: f64) -> Option<Moved> {
    let some = || rows.iter().flatten();
    // The way each point is from the axis, before and after.
    let told = |radii: Vec<(f64, f64, V)>, to: Surface| {
        let good = radii.iter().filter(|r| r.1 > FIT).count();
        if good == 0 {
            return Moved::Gone;
        }
        if good == radii.len() {
            return Moved::To(to);
        }
        let worst = radii.iter().min_by(|a, b| a.1.total_cmp(&b.1));
        let worst = worst.expect("a point of the face");
        // The radius goes down evenly with the distance.
        let most = s.abs() * worst.0 / (worst.0 - worst.1);
        Moved::Folds(worst.2, most)
    };
    Some(match &*face.surface {
        Surface::Plane(f) => Moved::To(Surface::Plane(Frame {
            o: along(f.o, f.z, s),
            ..*f
        })),
        Surface::Cylinder { f, r } => {
            if r + s <= FIT {
                Moved::Gone
            } else {
                Moved::To(Surface::Cylinder { f: *f, r: r + s })
            }
        }
        Surface::Sphere { f, r } => {
            if r + s <= FIT {
                Moved::Gone
            } else {
                Moved::To(Surface::Sphere { f: *f, r: r + s })
            }
        }
        Surface::Torus { f, major, minor } => {
            if minor + s <= FIT {
                return Some(Moved::Gone);
            }
            let radii = some().map(|p| {
                let l = f.local(*p);
                let q = l[0].hypot(l[1]);
                (q, q + s * (q - major) / minor, *p)
            });
            told(
                radii.collect(),
                Surface::Torus {
                    f: *f,
                    major: *major,
                    minor: minor + s,
                },
            )
        }
        Surface::Cone { f, r, slope } => {
            let long = (1.0 + slope * slope).sqrt();
            let reach = |p: &V| r + slope * f.local(*p)[2];
            // The face is on one side of the tip.
            let side = some().map(reach).sum::<f64>().signum();
            let to = Surface::Cone {
                f: *f,
                r: r + side * s * long,
                slope: *slope,
            };
            let mut gone = Vec::new();
            for (i, row) in rows.iter().enumerate() {
                let radii = row.iter().map(|p| {
                    let q = (side * reach(p)).max(0.0);
                    (q, q + s / long, *p)
                });
                let radii: Vec<_> = radii.collect();
                match told(radii, to.clone()) {
                    Moved::Gone => gone.push(i),
                    Moved::Folds(p, most) => return Some(Moved::Folds(p, most)),
                    _ => {}
                }
            }
            if gone.len() == rows.len() {
                Moved::Gone
            } else {
                Moved::Tip(to, gone)
            }
        }
        Surface::Patch(_) | Surface::Revolution { .. } => return None,
    })
}

/// A turned face moved: the same turning of its profile, moved in its own
/// plane. `beyond` is how far past the face it goes on. `None` where the
/// profile is in no plane with the axis.
fn moved_turned(
    face: &Face,
    rows: &[Vec<V>],
    s: f64,
    beyond: f64,
) -> Result<Option<Moved>, Refusal> {
    let Surface::Revolution { curve, f, range } = &*face.surface else {
        return Ok(None);
    };
    let local = |t: f64| f.local(curve.point(t));
    let steps =
        |[low, high]: [f64; 2]| (0..=64).map(move |k| low + (high - low) * f64::from(k) / 64.0);
    // The plane of the profile, by its point farthest from the axis.
    let wide = |l: V| l[0].hypot(l[1]);
    let far = steps(*range).map(local);
    let far = far.max_by(|a, b| wide(*a).total_cmp(&wide(*b)));
    let far = far.expect("a point of the profile");
    let Some(x) = unit([far[0], far[1], 0.0]) else {
        return Ok(None);
    };
    let flat =
        |l: V| (l[1] * x[0] - l[0] * x[1]).abs() <= 1e-7 && l[0] * x[0] + l[1] * x[1] >= -1e-7;
    if !steps(*range).all(|t| flat(local(t))) {
        return Ok(None);
    }
    // The part of the profile that the face is on.
    let mut own = [f64::INFINITY, f64::NEG_INFINITY];
    for p in rows.iter().flatten() {
        let v = face.surface.foot(*p, None).uv[1];
        own = [own[0].min(v), own[1].max(v)];
    }
    if own[0] > own[1] {
        return Ok(None);
    }
    let whole = curve
        .period()
        .is_some_and(|turn| range[1] - range[0] >= turn * (1.0 - 1e-9));
    // A boundary that goes round a face with a pole leaves the pole out.
    for (end, at) in range.iter().enumerate() {
        if wide(local(*at)) <= 1e-6 && !face.points.is_empty() {
            own[end] = *at;
        }
    }
    if whole {
        own = *range;
    }
    let normal = |t: f64| {
        // Square to the profile in its plane, on the side of the surface's own
        // normal: the way round crossed with the way along.
        let l = f.vector([x[0], x[1], 0.0]);
        unit(cross(cross(f.z, l), curve.at(t).1)).unwrap_or(l)
    };
    // How the profile and the ring round the axis go on when it is moved.
    let h = 1e-4 * (own[1] - own[0]).max(1e-9);
    let mut shares: Vec<(f64, V)> = Vec::new();
    for t in steps(own) {
        let t = t.min(own[1] - h).max(own[0]);
        let (p, d) = curve.at(t);
        let [a, b] = [t, t + h].map(|t| along(curve.point(t), normal(t), s));
        shares.push((dot(sub(b, a), d) / (h * dot(d, d)), p));
        let q = wide(f.local(p));
        if q > 1e-3 {
            shares.push((wide_moved(f, a, &x) / q, p));
        }
    }
    let good = shares.iter().filter(|share| share.0 > 1e-6).count();
    if good == 0 {
        return Ok(Some(Moved::Gone));
    }
    let worst = shares.iter().min_by(|a, b| a.0.total_cmp(&b.0));
    if let Some((share, p)) = worst.filter(|_| good < shares.len()) {
        // What is left of a length goes down evenly with the distance.
        return Ok(Some(Moved::Folds(*p, s.abs() / (1.0 - share))));
    }
    let moved = Edge {
        curve: Arc::new((**curve).clone()),
        range: own,
        ends: [0, 0],
        tol: 0.0,
    };
    let curve = shifted(&moved, &[], &|t| mul(normal(t), s))?;
    // On past the face, as far as it keeps off the axis.
    let mut long = own;
    if !whole {
        for (k, end) in long.iter_mut().enumerate() {
            let speed = norm(curve.at(own[k]).1).max(1e-12);
            let on = *end + if k == 0 { -beyond } else { beyond } / speed;
            let clear = (0..=8).all(|i| {
                let t = own[k] + (on - own[k]) * f64::from(i) / 8.0;
                wide_moved(f, curve.point(t), &x) > FIT
            });
            if clear {
                *end = on;
            }
        }
    }
    let curve = match curve {
        Curve::Spline(s) => Curve::Spline(s.carried_to(long)),
        other => other,
    };
    Ok(Some(Moved::To(Surface::Revolution {
        curve: Box::new(curve),
        f: *f,
        range: long,
    })))
}

/// How far a point of a profile is from the axis, below zero past it.
fn wide_moved(f: &Frame, p: V, x: &V) -> f64 {
    let l = f.local(p);
    l[0] * x[0] + l[1] * x[1]
}

fn skin_curve(e: &Edge) -> skin::SkinCurve {
    let [low, high] = e.range;
    match e.curve.as_spline(e.range) {
        Some(s) => skin::SkinCurve {
            degree: s.degree,
            knots: s.knots,
            controls: s.controls,
            weights: s.weights,
        },
        None => skin::SkinCurve {
            degree: 1,
            knots: vec![low, low, high, high],
            controls: vec![e.curve.point(low), e.curve.point(high)],
            weights: None,
        },
    }
}

/// A spline or turned surface as the skin takes it.
fn skin_surface(surface: &Surface) -> Option<skin::SkinSurface> {
    match surface {
        Surface::Patch(p) => Some(skin::SkinSurface {
            degrees: p.degree,
            knots: p.knots.clone(),
            controls: p.controls.clone(),
            weights: p.weights.clone(),
        }),
        Surface::Revolution { curve, f, range } => {
            let row = curve.as_spline(*range).unwrap_or_else(|| Spline {
                degree: 1,
                knots: vec![range[0], range[0], range[1], range[1]],
                controls: range.map(|t| curve.point(t)).to_vec(),
                weights: None,
            });
            let mut knots = vec![0.0; 3];
            for k in 1..=4 {
                let turn = 0.25 * TAU * f64::from(k);
                knots.extend(vec![turn; if k == 4 { 3 } else { 2 }]);
            }
            let (mut controls, mut weights) = (Vec::new(), Vec::new());
            for k in 0..9 {
                let (s, c) = libm::sincos(FRAC_PI_4 * f64::from(k % 8));
                let w = if k % 2 == 1 {
                    libm::cos(FRAC_PI_4)
                } else {
                    1.0
                };
                let turned = |p: &V| {
                    let l = f.local(*p);
                    f.point([(l[0] * c - l[1] * s) / w, (l[0] * s + l[1] * c) / w, l[2]])
                };
                controls.push(row.controls.iter().map(turned).collect());
                let own =
                    (0..row.controls.len()).map(|j| row.weights.as_ref().map_or(1.0, |x| x[j]));
                weights.push(own.map(|x| x * w).collect());
            }
            Some(skin::SkinSurface {
                degrees: [2, row.degree],
                knots: [knots, row.knots],
                controls,
                weights: Some(weights),
            })
        }
        _ => None,
    }
}

/// Brings the two borders of a moved surface together where the surface it was
/// moved from closes on itself. They were moved each from its own side.
fn close(patch: &mut Patch, closed: [bool; 2]) {
    let [m, n] = [patch.controls.len(), patch.controls[0].len()];
    if closed[0] {
        for j in 0..n {
            let mean = mul(add(patch.controls[0][j], patch.controls[m - 1][j]), 0.5);
            patch.controls[0][j] = mean;
            patch.controls[m - 1][j] = mean;
        }
    }
    if closed[1] {
        for row in &mut patch.controls {
            let mean = mul(add(row[0], row[n - 1]), 0.5);
            row[0] = mean;
            row[n - 1] = mean;
        }
    }
}

fn root(
    of: &mut BTreeMap<(usize, usize), (usize, usize)>,
    mut k: (usize, usize),
) -> (usize, usize) {
    while let Some(up) = of.get(&k).copied().filter(|up| *up != k) {
        k = up;
    }
    of.entry(k).or_insert(k);
    k
}

/// A body's faces, some of them kept, and the distance the level is at: out of
/// the material where it is positive.
pub(super) struct Level<'a> {
    pub read: &'a Read<'a>,
    /// The faces as they were given, for what is left round a hollow. The body
    /// that is read has the same in the same order, without their seams.
    pub given: &'a [Face],
    pub kept: Vec<bool>,
    pub by: f64,
    pub step: &'a StepId,
    /// Whether a moved face keeps the name of its face.
    pub keeps: bool,
}

impl Level<'_> {
    /// The body that the level bounds: what is left of the material where the
    /// distance goes into it, and the grown body where it goes out. With it
    /// comes the wall round it, where it is a hollow.
    pub fn solid(&self, dec: &mut Decider) -> Result<[Solid; 2], Refusal> {
        let solid = self.read.solid;
        let kept = Kept {
            read: self.read,
            faces: (0..solid.faces.len()).filter(|f| self.kept[*f]).collect(),
            seeds: vec![OnceCell::new(); solid.faces.len()],
        };
        let mut build = self.sheets(&kept, dec)?;
        let moved = build.out.faces.len();
        // The openings, as they are, and the other faces of the body, which are
        // the outer side of the wall.
        let shift = [build.out.vertices.len(), build.out.edges.len()];
        let open: Vec<usize> = (0..solid.faces.len()).filter(|f| !self.kept[*f]).collect();
        let mut outer = Vec::new();
        if !self.keeps {
            build.out.vertices.extend(solid.vertices.iter().copied());
            build.out.edges.extend(solid.edges.iter().map(|e| Edge {
                ends: e.ends.map(|v| v + shift[0]),
                ..e.clone()
            }));
            let shifted = |face: &Face| {
                let loops = face.loops.iter().map(|row| {
                    let of = |u: &Use| Use {
                        edge: u.edge + shift[1],
                        forward: u.forward,
                    };
                    row.iter().map(of).collect()
                });
                Face {
                    loops: loops.collect(),
                    points: face.points.iter().map(|v| v + shift[0]).collect(),
                    ..face.clone()
                }
            };
            build
                .out
                .faces
                .extend(open.iter().map(|f| shifted(&solid.faces[*f])));
            outer.extend(kept.faces.iter().map(|f| shifted(&self.given[*f])));
        }
        let wall = self.by.abs();
        let away = self.by.signum();
        // A step that says which way the distance goes, well over what the
        // sheets are off by.
        let step = (1e-3 * wall).clamp(1e-4, 1e-3);
        let sheets = build.out.clone();
        let far = |face: usize, p: V| along(p, outward(&sheets.faces[face], p), away * step);
        // What a sheet may be off by. Past the line where two of them cross at a
        // small angle one is nearer to the body than the distance by next to
        // nothing, and that has to show.
        let off: Vec<f64> = sheets
            .faces
            .iter()
            .enumerate()
            .map(|(i, f)| {
                let own = match &*f.surface {
                    Surface::Patch(_) => 2e-5,
                    Surface::Revolution { curve, .. } if matches!(**curve, Curve::Spline(_)) => {
                        2e-5
                    }
                    _ => 1e-9,
                };
                own + build.loose.get(i).copied().unwrap_or(0.0)
            })
            .collect();
        let mut keep = |face: usize, inside: &[V], dec: &mut Decider| -> Result<Stay, Refusal> {
            let mut last = None;
            for p in inside.iter().take(12) {
                if face >= moved {
                    let gap = kept.nearest(*p, dec)? - wall;
                    // An opening is the hollow's as far as it is clear of the
                    // wall, and the wall's rim beside it.
                    if gap.abs() > step {
                        return Ok(if gap > 0.0 { Stay::Mouth } else { Stay::Rim });
                    }
                    continue;
                }
                if kept.nearest(*p, dec)? - wall < -off[face] {
                    return Ok(Stay::Gone);
                }
                let q = far(face, *p);
                let gap = kept.nearest(q, dec)? - wall;
                if gap <= 0.0 {
                    return Ok(Stay::Gone);
                }
                if gap < 0.5 * step {
                    continue;
                }
                if open.is_empty() {
                    return Ok(Stay::Kept);
                }
                match self.read.contains(q, dec) {
                    Err(error) if error.code == "tolerant.side" => last = Some(error),
                    Ok(true) => return Ok(Stay::Kept),
                    Ok(false) => return Ok(Stay::Gone),
                    Err(error) => return Err(error),
                }
            }
            Err(last.unwrap_or_else(|| {
                refuse(
                    "tolerant.side",
                    format!(
                        "the wall is too near its limit to tell near {}",
                        at(inside[0])
                    ),
                )
            }))
        };
        let apart = |a: usize, b: usize| {
            let pair = (a.min(b), a.max(b));
            pair.0 >= moved || build.apart.contains(&pair)
        };
        let level = arrange(&sheets, &apart, &build.laid, &outer, &mut keep, dec)?;
        let Some(Arranged {
            solid,
            sources,
            round,
        }) = level
        else {
            return Err(self.none_left(&kept, dec)?);
        };
        self.agrees(&kept, &solid, &sources, moved, dec)?;
        Ok([solid, round])
    }

    /// The refusal of a wall that leaves nothing inside it: the widest place
    /// inside the body and how far its nearest kept face is.
    fn none_left(&self, kept: &Kept<'_>, dec: &mut Decider) -> Result<Refusal, Refusal> {
        let mut best: Option<(f64, V)> = None;
        for face in &kept.faces {
            for p in self.read.points_in(*face).into_iter().take(4) {
                let way = mul(outward(&self.read.solid.faces[*face], p), -1.0);
                let Some(passes) = self.read.passes(p, way, 1e-6, dec)? else {
                    continue;
                };
                let Some(first) = passes.first() else {
                    continue;
                };
                let q = along(p, way, 0.5 * first.t);
                let room = kept.nearest(q, dec)?;
                if best.is_none_or(|b| room > b.0) {
                    best = Some((room, q));
                }
            }
        }
        let Some((mut room, mut p)) = best else {
            return Ok(thick("nothing is left inside", None));
        };
        // Uphill to the widest place, by ever shorter steps.
        let mut step = 0.5 * room;
        while step > 1e-3 * room {
            let mut moved = false;
            for i in 0..6 {
                let mut q = p;
                q[i / 2] += if i % 2 == 0 { step } else { -step };
                let wide = kept.nearest(q, dec)?;
                if wide > room && self.read.contains(q, dec).unwrap_or(false) {
                    (room, p, moved) = (wide, q, true);
                }
            }
            if !moved {
                step *= 0.5;
            }
        }
        Ok(thick(
            &format!(
                "nothing is left inside, not even at the widest place, {}",
                at(p)
            ),
            Some(0.995 * room),
        ))
    }

    /// Reads the wall both ways: every point of the level is as far from the
    /// nearest kept face as asked, and every point of a kept face whose moved
    /// point is that far from all others has it on the level.
    fn agrees(
        &self,
        kept: &Kept<'_>,
        level: &Solid,
        sources: &[usize],
        moved: usize,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        const OFF: f64 = 1e-4;
        let read = Read::new(level, dec)?;
        let wall = self.by.abs();
        let wrong = |p: V, what: String| {
            refuse("tolerant.check", format!("the wall near {} {what}", at(p)))
        };
        for (i, source) in sources.iter().enumerate() {
            let face = &level.faces[i];
            let mut row: Vec<(V, f64)> = read
                .points_in(i)
                .into_iter()
                .take(4)
                .map(|p| (p, OFF))
                .collect();
            for u in face.loops.iter().flatten() {
                let e = &level.edges[u.edge];
                for s in [0.25, 0.5, 0.75] {
                    let p = e.curve.point(e.range[0] + s * (e.range[1] - e.range[0]));
                    row.push((p, OFF + 2.0 * e.tol));
                }
            }
            for (p, off) in row {
                let gap = kept.nearest(p, dec)? - wall;
                if gap < -off || (*source < moved && gap > off) {
                    return Err(wrong(p, format!("is off by {gap:.1e} mm")));
                }
            }
        }
        let step = (1e-2 * wall).clamp(1e-3, 1e-2);
        for (k, face) in kept.faces.iter().enumerate() {
            let own = &self.read.solid.faces[*face];
            let mut row = self.read.points_in(*face);
            row.truncate(8);
            row.extend(kept.seeds(k).iter().map(|(_, q)| *q));
            for p in row {
                let way = mul(outward(own, p), self.by.signum());
                let far = along(p, way, wall + step);
                if kept.nearest(far, dec)? < wall + 0.5 * step {
                    continue;
                }
                if self.kept.contains(&false) && !matches!(self.read.contains(far, dec), Ok(true)) {
                    continue;
                }
                let q = along(p, way, wall);
                let on = (0..level.faces.len()).any(|i| {
                    read.boxes[i].grown(OFF).holds(q)
                        && level.faces[i].surface.foot(q, None).signed.abs() <= OFF
                        && read.beside(i, q, OFF) != Place::Out
                });
                if !on {
                    return Err(wrong(q, "has no inner side".into()));
                }
            }
        }
        Ok(())
    }

    /// How each edge's faces part or meet.
    fn joins(&self) -> Result<Vec<Join>, Refusal> {
        let solid = self.read.solid;
        let (wall, away) = (self.by.abs(), self.by.signum());
        // A wall that leans by less than this is as good as moved past.
        let level = (4.0 * FIT / wall).sqrt();
        let mut out = Vec::with_capacity(solid.edges.len());
        for (edge, e) in solid.edges.iter().enumerate() {
            let &[(a, fa), (b, fb)] = self.read.users[edge].as_slice() else {
                out.push(Join::Free);
                continue;
            };
            if a == b || !(self.kept[a] || self.kept[b]) {
                out.push(Join::Free);
                continue;
            }
            // The first is kept.
            let ((a, fa), (b, fb)) = if self.kept[a] {
                ((a, fa), (b, fb))
            } else {
                ((b, fb), (a, fa))
            };
            let mut span = [f64::INFINITY, f64::NEG_INFINITY];
            for t in e.curve.samples(e.range) {
                let (p, Some(way)) = (e.curve.point(t), e.curve.tangent(t)) else {
                    continue;
                };
                let [n, m] = [a, b].map(|f| outward(&solid.faces[f], p));
                let into =
                    |n: V, forward: bool| cross(n, if forward { way } else { mul(way, -1.0) });
                let back = mul(into(n, fa), -1.0);
                let angle = if self.kept[b] {
                    // Above zero where the moved faces part.
                    let turn = libm::atan2(norm(cross(n, m)), dot(n, m));
                    turn.copysign(away * dot(back, m))
                } else {
                    // From a wall that stands square to the opening: below zero
                    // where it leans in, and half a turn where the opening is at
                    // the foot of the wall.
                    let other = into(m, fb);
                    let turn = libm::atan2(dot(other, back), away * dot(other, n));
                    if turn < -FRAC_PI_2 { turn + TAU } else { turn }
                };
                span = [span[0].min(angle), span[1].max(angle)];
            }
            let near = |x: f64| x.abs() * wall <= JOINED && x.abs() < 0.1;
            let [low, high] = span;
            out.push(if low > high {
                Join::Free
            } else if !self.kept[b] {
                if high > level {
                    Join::Lean(high)
                } else if high > -0.2 {
                    Join::Past
                } else {
                    Join::Free
                }
            } else if near(low) && near(high) {
                Join::Smooth
            } else if high * wall <= JOINED {
                Join::Cross
            } else if low * wall > JOINED {
                Join::Part(high)
            } else {
                return Err(refuse(
                    "tolerant.level-edge",
                    format!(
                        "the edge near {} runs out into a smooth face or turns from hollow to \
                         round, and such an edge cannot be moved yet",
                        at(e.curve.point(e.middle()))
                    ),
                ));
            });
        }
        // Edges of an opening that go on into each other end one way.
        loop {
            let mut changed = false;
            for a in 0..out.len() {
                let Join::Lean(angle) = out[a] else { continue };
                for b in 0..out.len() {
                    if out[b] != Join::Past {
                        continue;
                    }
                    let (e, g) = (&solid.edges[a], &solid.edges[b]);
                    let on = (0..2).any(|i| {
                        (0..2).any(|j| {
                            e.ends[i] == g.ends[j]
                                && match (e.curve.tangent(e.range[i]), g.curve.tangent(g.range[j]))
                                {
                                    (Some(s), Some(t)) => norm(cross(s, t)) < 1e-2,
                                    _ => false,
                                }
                        })
                    });
                    if on {
                        out[b] = Join::Lean(angle);
                        changed = true;
                    }
                }
            }
            if !changed {
                break;
            }
        }
        Ok(out)
    }

    /// Every sheet that the level can have a part of.
    fn sheets(&self, kept: &Kept<'_>, dec: &mut Decider) -> Result<Build<'_>, Refusal> {
        let solid = self.read.solid;
        let joins = self.joins()?;
        let count = solid.faces.len();
        dec.charge_work(16 * count as u64 + 32 * solid.edges.len() as u64)?;
        let mut fates = Vec::with_capacity(count);
        for (i, face) in solid.faces.iter().enumerate() {
            if !self.kept[i] {
                fates.push(Fate::None);
                continue;
            }
            let own = if face.same { self.by } else { -self.by };
            let points = |u: &Use| {
                let e = &solid.edges[u.edge];
                let at = e.curve.samples(e.range).into_iter();
                at.map(|t| e.curve.point(t)).collect::<Vec<V>>()
            };
            let rows = face.loops.iter();
            let mut rows: Vec<Vec<V>> = rows
                .map(|row| row.iter().flat_map(points).collect())
                .collect();
            if rows.is_empty() {
                rows.push(self.read.points_in(i));
            }
            let turned = moved_turned(face, &rows, own, 2.0 * self.by.abs())?;
            fates.push(match turned.or_else(|| moved_surface(face, &rows, own)) {
                None => Fate::Skin,
                Some(Moved::To(surface)) => Fate::Exact(Arc::new(surface), Vec::new()),
                Some(Moved::Tip(surface, gone)) => Fate::Exact(Arc::new(surface), gone),
                Some(Moved::Gone) => Fate::None,
                Some(Moved::Folds(p, most)) => return Err(tight(p, Some(0.995 * most))),
            });
        }
        let mut build = Build {
            read: self.read,
            by: self.by,
            out: Solid::default(),
            joins,
            edges: BTreeMap::new(),
            group: BTreeMap::new(),
            corners: BTreeMap::new(),
            kept: &self.kept,
            arcs: Vec::new(),
            tips: Vec::new(),
            laid: Vec::new(),
            about: Vec::new(),
            loose: Vec::new(),
            outer: Vec::new(),
            apart: BTreeSet::new(),
            step: self.step,
            keeps: self.keeps,
        };
        let lives = |f: usize| !matches!(fates[f], Fate::None);
        // Corners of faces that stay together round a vertex are one.
        for (edge, e) in solid.edges.iter().enumerate() {
            if build.joins[edge] != Join::Smooth {
                continue;
            }
            let (a, b) = (self.read.users[edge][0].0, self.read.users[edge][1].0);
            if lives(a) && lives(b) {
                for v in e.ends {
                    let (x, y) = (
                        root(&mut build.group, (a, v)),
                        root(&mut build.group, (b, v)),
                    );
                    build.group.insert(x.max(y), x.min(y));
                }
            }
        }
        build.skins(&fates, dec)?;
        for (i, fate) in fates.iter().enumerate() {
            if let Fate::Exact(surface, gone) = fate {
                build.exact(i, surface, gone, &lives)?;
            }
        }
        build.settle();
        build.pipes(&lives, dec)?;
        build.settle();
        build.balls(kept, dec)?;
        build.past()?;
        build.settle();
        build.neighbours();
        joined(&mut build.out);
        build.out.measure(&|_| true, dec)?;
        Ok(build)
    }
}

impl Build<'_> {
    fn wall(&self) -> f64 {
        self.by.abs()
    }

    /// The way the faces move, against or along their outward normals.
    fn way(&self) -> f64 {
        self.by.signum()
    }

    fn key(&self, edge: usize, face: usize, lives: &dyn Fn(usize) -> bool) -> Key {
        let smooth = self.joins[edge] == Join::Smooth
            && self.read.users[edge].iter().all(|(f, _)| lives(*f));
        (edge, if smooth { BOTH } else { face })
    }

    /// The corner a face's vertex is moved to.
    fn corner(&mut self, face: usize, v: usize) -> usize {
        let key = root(&mut self.group, (face, v));
        *self.corners.entry(key).or_insert_with(|| {
            let p = self.read.solid.vertices[v].p;
            let n = outward(&self.read.solid.faces[face], p);
            self.out.vertices.push(Vertex {
                p: along(p, n, self.by),
                tol: 0.0,
            });
            self.out.vertices.len() - 1
        })
    }

    /// How far a point is off the faces that should hold it.
    fn astray(&self, p: V, faces: &[usize]) -> f64 {
        let off = |face: &usize| {
            let surface = &self.read.solid.faces[*face].surface;
            surface.foot(p, None).signed.abs()
        };
        faces.iter().map(off).fold(0.0, f64::max)
    }

    fn push_edge(&mut self, curve: Curve, range: [f64; 2], ends: [usize; 2]) -> usize {
        self.out.edges.push(Edge {
            curve: Arc::new(curve),
            range,
            ends,
            tol: 0.0,
        });
        self.out.edges.len() - 1
    }

    fn names_of(&self, face: usize) -> Vec<Origin> {
        let own = &self.read.solid.faces[face].origins;
        if self.keeps {
            return own.clone();
        }
        let inner = own.iter().map(|of| Origin {
            step: self.step.clone(),
            role: Role::Inner {
                of: Box::new(of.clone()),
            },
        });
        inner.collect()
    }

    #[allow(clippy::too_many_arguments)]
    fn push_face(
        &mut self,
        surface: Arc<Surface>,
        same: bool,
        loops: Vec<Vec<Use>>,
        points: Vec<usize>,
        origins: Vec<Origin>,
        over: usize,
    ) -> usize {
        self.about.push(BTreeSet::new());
        self.loose.push(0.0);
        self.out.faces.push(Face {
            surface,
            same,
            loops,
            points,
            origins,
            tol: 0.0,
            body: self.read.solid.faces[over].body,
        });
        self.out.faces.len() - 1
    }

    /// Moves each corner to the middle of the edges that end at it.
    fn settle(&mut self) {
        let mut ends: Vec<Vec<V>> = vec![Vec::new(); self.out.vertices.len()];
        for e in &self.out.edges {
            for k in 0..2 {
                ends[e.ends[k]].push(e.curve.point(e.range[k]));
            }
        }
        for (v, ends) in self.out.vertices.iter_mut().zip(ends) {
            if ends.is_empty() {
                continue;
            }
            let sum = ends.iter().fold([0.0; 3], |sum, p| add(sum, *p));
            v.p = mul(sum, 1.0 / ends.len() as f64);
            let off = ends.iter().map(|p| dist(*p, v.p)).fold(0.0, f64::max);
            v.tol = 1.1 * off + 1e-9;
        }
    }

    /// Moves the spline faces, each skin of them that stay together at once.
    fn skins(&mut self, fates: &[Fate], dec: &mut Decider) -> Result<(), Refusal> {
        let spline = |f: usize| matches!(fates[f], Fate::Skin);
        let lives = |f: usize| !matches!(fates[f], Fate::None);
        let mut of: Vec<usize> = (0..fates.len()).collect();
        loop {
            let mut changed = false;
            for (edge, users) in self.read.users.iter().enumerate() {
                if self.joins[edge] != Join::Smooth {
                    continue;
                }
                let [a, b] = [users[0].0, users[1].0];
                if spline(a) && spline(b) && of[a] != of[b] {
                    let least = of[a].min(of[b]);
                    (of[a], of[b]) = (least, least);
                    changed = true;
                }
            }
            if !changed {
                break;
            }
        }
        let mut skins: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for f in (0..fates.len()).filter(|f| spline(*f)) {
            skins.entry(of[f]).or_default().push(f);
        }
        // Faces of one skin that also meet at a crease run through each other
        // beside it. The proof for a whole skin does not allow that, so they
        // are moved one by one, and what they do to each other is left to the
        // cuts.
        let mut groups: Vec<Vec<usize>> = Vec::new();
        for (_, faces) in skins {
            let creased = self.read.users.iter().enumerate().any(|(edge, users)| {
                matches!(self.joins[edge], Join::Cross | Join::Part(_))
                    && users.iter().all(|(f, _)| faces.contains(f))
            });
            if creased {
                groups.extend(faces.into_iter().map(|f| vec![f]));
            } else {
                groups.push(faces);
            }
        }
        for faces in groups {
            self.skin(&faces, &lives, dec)?;
        }
        Ok(())
    }

    fn skin(
        &mut self,
        faces: &[usize],
        lives: &dyn Fn(usize) -> bool,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let solid = self.read.solid;
        let mut skin = skin::Skin::default();
        let mut corners: BTreeMap<usize, usize> = BTreeMap::new();
        let mut edges: BTreeMap<Key, usize> = BTreeMap::new();
        for &f in faces {
            let face = &solid.faces[f];
            let mut loops = Vec::new();
            for row in &face.loops {
                let mut uses = Vec::new();
                for u in row {
                    let key = self.key(u.edge, f, lives);
                    let e = &solid.edges[u.edge];
                    let edge = match edges.get(&key) {
                        Some(edge) => *edge,
                        None => {
                            let ends = e.ends.map(|v| {
                                let own = self.corner(f, v);
                                *corners.entry(own).or_insert_with(|| {
                                    let v = &solid.vertices[v];
                                    skin.vertices.push(skin::SkinVertex {
                                        point: v.p,
                                        tolerance_mm: v.tol,
                                    });
                                    skin.vertices.len() - 1
                                })
                            });
                            skin.edges.push(skin::SkinEdge {
                                curve: skin_curve(e),
                                range: e.range,
                                ends,
                                tolerance_mm: e.tol,
                            });
                            edges.insert(key, skin.edges.len() - 1);
                            skin.edges.len() - 1
                        }
                    };
                    uses.push(skin::SkinUse {
                        edge,
                        forward: u.forward,
                    });
                }
                loops.push(uses);
            }
            let surface = skin_surface(&face.surface)
                .ok_or_else(|| refuse("tolerant.geometry", "a face is no spline"))?;
            skin.faces.push(skin::SkinFace {
                surface,
                same: face.same,
                loops,
            });
        }
        let options = skin::SkinOptions {
            join_mm: JOINED,
            ..skin::SkinOptions::default()
        };
        let moved =
            skin::move_skin(&skin, self.by, options, dec).map_err(|refusal| match refusal {
                skin::SkinRefusal::TooFar(limit) => {
                    let [p, q] = limit.points;
                    match limit.why {
                        skin::WallStop::Curve => tight(p, limit.largest_mm),
                        skin::WallStop::Meets => thick(
                            &format!("the two sides at {} and {} would meet", at(p), at(q)),
                            limit.largest_mm,
                        ),
                        skin::WallStop::Unsure => thick(
                            &format!("it could not be checked near {}", at(p)),
                            limit.largest_mm,
                        ),
                    }
                }
                other => other.into(),
            })?;
        let back: BTreeMap<usize, usize> = corners.iter().map(|(own, k)| (*k, *own)).collect();
        for (key, k) in &edges {
            if self.edges.contains_key(key) {
                continue;
            }
            let e = &moved.skin.edges[*k];
            let curve = Curve::Spline(Spline {
                degree: e.curve.degree,
                knots: e.curve.knots.clone(),
                controls: e.curve.controls.clone(),
                weights: e.curve.weights.clone(),
            });
            let edge = self.push_edge(curve, e.range, e.ends.map(|v| back[&v]));
            self.edges.insert(*key, edge);
        }
        let first = self.out.faces.len();
        for (&f, face) in faces.iter().zip(moved.skin.faces) {
            let mut patch = Patch {
                degree: face.surface.degrees,
                knots: face.surface.knots,
                controls: face.surface.controls,
                weights: face.surface.weights,
                samples: Default::default(),
            };
            if let Surface::Patch(own) = &*solid.faces[f].surface {
                close(&mut patch, own.closed());
            }
            let surface = Surface::Patch(patch);
            let rows = solid.faces[f].loops.iter();
            let loops = rows.map(|row| self.row(row, f, lives)).collect();
            let names = self.names_of(f);
            let own = self.push_face(
                Arc::new(surface),
                solid.faces[f].same,
                loops,
                Vec::new(),
                names,
                f,
            );
            self.about[own] = self.around(f);
        }
        for a in first..self.out.faces.len() {
            for b in a + 1..self.out.faces.len() {
                self.apart.insert((a, b));
            }
        }
        Ok(())
    }

    /// The vertices of a face of the body.
    fn around(&self, face: usize) -> BTreeSet<usize> {
        let solid = self.read.solid;
        let f = &solid.faces[face];
        let uses = f.loops.iter().flatten();
        uses.flat_map(|u| solid.edges[u.edge].ends)
            .chain(f.points.iter().copied())
            .collect()
    }

    fn row(&self, row: &[Use], face: usize, lives: &dyn Fn(usize) -> bool) -> Vec<Use> {
        let of = |u: &Use| Use {
            edge: self.edges[&self.key(u.edge, face, lives)],
            forward: u.forward,
        };
        row.iter().map(of).collect()
    }

    /// Moves a face that is no spline.
    fn exact(
        &mut self,
        i: usize,
        surface: &Arc<Surface>,
        gone: &[usize],
        lives: &dyn Fn(usize) -> bool,
    ) -> Result<(), Refusal> {
        let solid = self.read.solid;
        let face = &solid.faces[i];
        let stays = |k: &usize| !gone.contains(k);
        for u in (0..face.loops.len())
            .filter(stays)
            .flat_map(|k| &face.loops[k])
        {
            let key = self.key(u.edge, i, lives);
            if self.edges.contains_key(&key) {
                continue;
            }
            let curve = self.moved_edge(u.edge, i)?;
            let ends = solid.edges[u.edge].ends.map(|v| self.corner(i, v));
            let edge = self.push_edge(curve, solid.edges[u.edge].range, ends);
            self.edges.insert(key, edge);
        }
        let rows = (0..face.loops.len()).filter(stays);
        let mut loops: Vec<Vec<Use>> = rows.map(|k| self.row(&face.loops[k], i, lives)).collect();
        let mut points = Vec::new();
        // Whether the moved face ends in the moved cone's own tip.
        let mut pointed = !gone.is_empty();
        let mut rings = Vec::new();
        for v in &face.points {
            // The smooth end of a turned face on its axis is moved along it.
            if let Surface::Revolution { f, .. } = &**surface {
                let p = solid.vertices[*v].p;
                let n = outward(face, p);
                if norm(cross(n, f.z)) > 1e-4 {
                    return Err(refuse(
                        "tolerant.geometry",
                        format!("a turned face comes to a point at {}", at(p)),
                    ));
                }
                self.out.vertices.push(Vertex {
                    p: along(p, n, self.by),
                    tol: 1e-9,
                });
                points.push(self.out.vertices.len() - 1);
                continue;
            }
            let Surface::Cone { f, .. } = &**surface else {
                return Err(refuse(
                    "tolerant.geometry",
                    "a corner inside a face is no tip",
                ));
            };
            let tip = solid.vertices[*v].p;
            // A point of the face beside its tip.
            let q = self.read.points_in(i).first().copied();
            let q = q.ok_or_else(|| refuse("tolerant.geometry", "a cone has no point"))?;
            let line = sub(q, tip);
            let n = outward(face, q);
            // Away from the axis the moved cone parts at the tip, and a ball
            // about the tip closes it.
            let l = f.local(q);
            let radial = unit(f.vector([l[0], l[1], 0.0])).unwrap_or(f.x);
            if dot(n, radial) * self.by < 0.0 {
                pointed = true;
                continue;
            }
            let start = along(tip, n, self.by);
            let h = f.local(start);
            let ring = Frame::new(
                along(f.o, f.z, h[2]),
                f.z,
                Some(sub(start, along(f.o, f.z, h[2]))),
            )
            .ok_or_else(|| refuse("tolerant.geometry", "a cone's tip has no ring"))?;
            self.out.vertices.push(Vertex {
                p: start,
                tol: 1e-9,
            });
            let ends = [self.out.vertices.len() - 1; 2];
            let edge = self.push_edge(Curve::circle(ring, h[0].hypot(h[1])), [0.0, TAU], ends);
            // The face is on the left of its boundary.
            let forward = dot(cross(n, ring.y), line) > 0.0;
            loops.push(vec![Use { edge, forward }]);
            rings.push((*v, vec![edge]));
        }
        if let (true, Surface::Cone { f, r, slope }) = (pointed, &**surface) {
            self.out.vertices.push(Vertex {
                p: along(f.o, f.z, -r / slope),
                tol: 1e-9,
            });
            points.push(self.out.vertices.len() - 1);
        }
        let names = self.names_of(i);
        let own = self.push_face(Arc::clone(surface), face.same, loops, points, names, i);
        self.tips.extend(rings);
        self.about[own] = self.around(i);
        Ok(())
    }

    /// An edge of the body moved with one of its faces.
    fn moved_edge(&self, edge: usize, face: usize) -> Result<Curve, Refusal> {
        let e = &self.read.solid.edges[edge];
        let f = &self.read.solid.faces[face];
        shifted(e, &[f], &|t| mul(outward(f, e.curve.point(t)), self.by))
    }

    /// A ball about a vertex, with the edges that lie on it. Which part of it
    /// stays is told with the rest. None is put where no direction from the
    /// vertex has it for the nearest kept point.
    fn ball(
        &mut self,
        v: usize,
        laid: &[usize],
        kept: &Kept<'_>,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        const WAYS: i32 = 96;
        let centre = self.read.solid.vertices[v].p;
        let step = 1e-3 * self.wall();
        let points: Vec<V> = laid
            .iter()
            .flat_map(|edge| {
                let e = &self.out.edges[*edge];
                [0.0, 0.5, 1.0].map(|s| e.curve.point(e.range[0] + s * (e.range[1] - e.range[0])))
            })
            .collect();
        // The middle of what lies on it first, then all round.
        let sum = points
            .iter()
            .fold([0.0; 3], |sum, p| add(sum, sub(*p, centre)));
        let round = (0..WAYS).map(|k| {
            let z = 1.0 - (2.0 * f64::from(k) + 1.0) / f64::from(WAYS);
            let (s, c) = libm::sincos(2.399_963_229_728_653 * f64::from(k));
            let r = (1.0 - z * z).sqrt();
            [r * c, r * s, z]
        });
        // The ways out of the openings at the vertex.
        let faces = self.read.solid.faces.iter().enumerate();
        let out: Vec<V> = faces
            .filter(|(i, face)| {
                let mut uses = face.loops.iter().flatten();
                !self.kept[*i] && uses.any(|u| self.read.solid.edges[u.edge].ends.contains(&v))
            })
            .map(|(_, face)| outward(face, centre))
            .collect();
        let mut nearest = false;
        for way in unit(sum).into_iter().chain(round) {
            // One that runs in an opening is in the body by no more than a
            // last digit, and the pipes that end there go on past it.
            if out.iter().any(|n| dot(*n, way).abs() < 1e-2) {
                continue;
            }
            let far = along(centre, way, self.wall() + step);
            // An edge or a face that leaves the vertex a hair off square to the
            // way is nearer by next to nothing, so all but the last digits count.
            // A loose corner may be off its edges by what it states.
            let loose = 2.0 * self.read.solid.vertices[v].tol;
            if kept.nearest(far, dec)? < (1.0 - 1e-6) * (self.wall() + step) - loose {
                continue;
            }
            // Past an opening there is no body for the ball to end.
            if !self.kept.contains(&false) || matches!(self.read.contains(far, dec), Ok(true)) {
                nearest = true;
                break;
            }
        }
        if !nearest {
            return Ok(());
        }
        let mut names: Vec<Origin> = Vec::new();
        let mut beside = Vec::new();
        let mut over = 0;
        for (i, face) in self.read.solid.faces.iter().enumerate() {
            let mut on = face.loops.iter().flatten();
            if face.points.contains(&v)
                || on.any(|u| self.read.solid.edges[u.edge].ends.contains(&v))
            {
                names.extend(face.origins.first().cloned());
                beside.push(i);
                over = i;
            }
        }
        names.sort();
        names.dedup();
        let name = VertexName::new(names).ok();
        let role = name.map(|vertex| Role::RoundCorner { vertex });
        let origins = role.into_iter().map(|role| Origin {
            step: self.step.clone(),
            role,
        });
        let origins = origins.collect();
        let surface = Surface::Sphere {
            f: Frame::new(centre, [0.0, 0.0, 1.0], None).expect("a unit axis"),
            r: self.wall(),
        };
        let own = self.push_face(
            Arc::new(surface.away_from(&points)),
            self.way() > 0.0,
            Vec::new(),
            Vec::new(),
            origins,
            over,
        );
        // The edges end off the vertex by as much as the faces miss it, and
        // the arcs stand about their ends.
        let ends = self.read.solid.edges.iter().flat_map(|e| {
            let at = |k: usize| (e.ends[k] == v).then(|| dist(e.curve.point(e.range[k]), centre));
            [at(0), at(1)].into_iter().flatten()
        });
        let ends = ends.fold(0.0, f64::max);
        self.loose[own] = 2.0 * self.astray(centre, &beside).max(ends);
        self.laid.extend(laid.iter().map(|edge| (*edge, own)));
        // No sheet over a face or an edge at the vertex comes nearer to it than
        // the ball is wide.
        for (sheet, round) in self.about.iter().enumerate().take(own) {
            if round.contains(&v) {
                self.apart.insert((sheet, own));
            }
        }
        self.about[own].insert(v);
        Ok(())
    }

    /// Puts a pipe about every edge that the moved faces part at, and about
    /// the edge of every opening that a wall leans over.
    fn pipes(&mut self, lives: &dyn Fn(usize) -> bool, dec: &mut Decider) -> Result<(), Refusal> {
        let lean = self.joins.iter().filter_map(|join| match join {
            Join::Lean(angle) => Some(*angle),
            _ => None,
        });
        // Every wall's end goes round equally far, a little past the opening.
        let far = (lean.fold(0.0, f64::max) + 0.3).min(TAU - 0.3);
        for edge in 0..self.joins.len() {
            let round = match self.joins[edge] {
                Join::Part(_) => None,
                Join::Lean(_) => Some(far),
                _ => continue,
            };
            dec.charge_work(256)?;
            self.pipe(edge, round, lives)?;
        }
        Ok(())
    }

    /// The rail of a pipe on one of the faces beside it.
    fn rail(
        &mut self,
        edge: usize,
        face: usize,
        lives: &dyn Fn(usize) -> bool,
    ) -> Result<usize, Refusal> {
        let key = self.key(edge, face, lives);
        if let Some(own) = self.edges.get(&key) {
            return Ok(*own);
        }
        let e = &self.read.solid.edges[edge];
        let curve = self.moved_edge(edge, face)?;
        let ends = e.ends.map(|v| self.corner(face, v));
        let own = self.push_edge(curve, e.range, ends);
        self.edges.insert(key, own);
        Ok(own)
    }

    /// The far corner of a wall's end about a vertex.
    fn outer_corner(&mut self, v: usize, p: V) -> usize {
        let near = |own: &usize| dist(self.out.vertices[*own].p, p) <= JOINED;
        let found = self.outer.iter().find(|(w, own)| *w == v && near(own));
        if let Some((_, own)) = found {
            return *own;
        }
        self.out.vertices.push(Vertex { p, tol: 0.0 });
        self.outer.push((v, self.out.vertices.len() - 1));
        self.out.vertices.len() - 1
    }

    /// The pipe about an edge, from one face's rail to the other's, or to
    /// `far` round where the other face is an opening.
    fn pipe(
        &mut self,
        edge: usize,
        far: Option<f64>,
        lives: &dyn Fn(usize) -> bool,
    ) -> Result<(), Refusal> {
        let read = self.read;
        let solid = read.solid;
        let e = &solid.edges[edge];
        let users = &read.users[edge];
        let (first, second) = if self.kept[users[0].0] {
            (users[0], users[1])
        } else {
            (users[1], users[0])
        };
        let (a, fa) = first;
        let b = second.0;
        let (r, way) = (self.wall(), self.way());
        let [low, high] = e.range;
        // The edge's point, the way to the first rail, the way round from it
        // and how far round.
        let section = |t: f64| -> Option<(V, V, V, f64)> {
            let (p, d) = (e.curve.point(t), e.curve.tangent(t)?);
            let n = outward(&solid.faces[a], p);
            let from = mul(n, way);
            let back = cross(if fa { d } else { mul(d, -1.0) }, n);
            let back = unit(along(back, from, -dot(back, from)))?;
            let round = match far {
                Some(far) => far,
                None => {
                    let m = mul(outward(&solid.faces[b], p), way);
                    libm::atan2(dot(m, back), dot(m, from))
                }
            };
            Some((p, from, back, round))
        };
        let spoke = |t: f64, share: f64| -> Option<V> {
            let (_, from, back, round) = section(t)?;
            let (s, c) = libm::sincos(share * round);
            Some(add(mul(from, c), mul(back, s)))
        };
        let lost = || refuse("tolerant.geometry", "an edge has no direction");
        let point = |t: f64, share: f64| spoke(t, share).map(|u| along(e.curve.point(t), u, r));
        let middle = 0.5 * (low + high);
        let some: Vec<f64> = (0..=16)
            .map(|k| low + (high - low) * f64::from(k) / 16.0)
            .collect();
        // About a circle the ends of the arc stand still beside the axis.
        let round = match (&*e.curve, e.curve.radius()) {
            (Curve::Ellipse { f, .. }, Some(big)) => {
                let angle = |t: f64, share: f64| {
                    let u = spoke(t, share)?;
                    let (s, c) = libm::sincos(t);
                    let l = [dot(u, f.x), dot(u, f.y), dot(u, f.z)];
                    ((l[1] * c - l[0] * s).abs() <= 1e-9)
                        .then(|| libm::atan2(l[2], l[0] * c + l[1] * s))
                };
                let own = [0.0, 0.5, 1.0].map(|share| angle(low, share));
                let still = some.iter().all(|t| {
                    [0.0, 0.5, 1.0].iter().zip(own).all(|(share, own)| {
                        matches!((angle(*t, *share), own), (Some(x), Some(y)) if libm::remainder(x - y, TAU).abs() <= 1e-9)
                    })
                });
                still.then_some((*f, big, own))
            }
            _ => None,
        };
        // How the points go on along the edge: not at all where the edge bends
        // as tightly as the pipe is wide.
        let h = 1e-4 * (high - low);
        let mut worst: Option<(f64, V)> = None;
        for t in &some {
            let t = t.min(high - h);
            for share in [0.0, 0.5, 1.0] {
                let (p, d) = e.curve.at(t);
                let step = sub(
                    point(t + h, share).ok_or_else(lost)?,
                    point(t, share).ok_or_else(lost)?,
                );
                let runs = dot(step, d) / (h * dot(d, d));
                if worst.is_none_or(|w| runs < w.0) {
                    worst = Some((runs, p));
                }
            }
        }
        let (runs, tightest) = worst.ok_or_else(lost)?;
        let mut tip = None;
        let surface = if let Some((f, big, own)) = round {
            let [x, y, z] = own.map(|x| x.expect("an angle"));
            // From the first to the last, through the middle.
            let y = x + libm::remainder(y - x, TAU);
            let z = y + libm::remainder(z - y, TAU);
            let wide = |x: f64| big + r * libm::cos(x);
            let (mut from, mut to) = (x, z);
            match [wide(x) > FIT, wide(z) > FIT] {
                [false, false] => return Ok(()),
                [true, true] if wide(y) > FIT => {}
                [true, true] => {
                    return Err(tight(tightest, Some(0.995 * r / (1.0 - runs))));
                }
                // The pipe meets itself on the axis and ends there.
                [first, _] => {
                    let mut stop = libm::acos(-big / r);
                    let turned = [stop, -stop]
                        .into_iter()
                        .flat_map(|s| (-2..=2).map(move |k| s + TAU * f64::from(k)));
                    let mid = 0.5 * (x + z);
                    stop = turned
                        .min_by(|s, t| (s - mid).abs().total_cmp(&(t - mid).abs()))
                        .expect("a place on the axis");
                    if first {
                        to = stop;
                    } else {
                        from = stop;
                    }
                    tip = Some((first, along(f.o, f.z, r * libm::sin(stop))));
                }
            }
            if tip.is_none() && r < 0.999 * big {
                Surface::Torus {
                    f,
                    major: big,
                    minor: r,
                }
            } else {
                let g = Frame::new(along(f.o, f.x, big), cross(f.x, f.z), Some(f.x))
                    .ok_or_else(lost)?;
                // The curve's own angle runs the way of x to the axis.
                let up = dot(g.y, f.z).signum();
                let mut range = [up * from, up * to];
                range.sort_by(f64::total_cmp);
                // A little on past the rails, and never past the axis.
                for (k, end) in range.iter_mut().enumerate() {
                    let on = if k == 0 { *end - 0.05 } else { *end + 0.05 };
                    let steps =
                        (0..=8).all(|i| wide(*end + (on - *end) * f64::from(i) / 8.0) > FIT);
                    if steps {
                        *end = on;
                    }
                }
                Surface::Revolution {
                    curve: Box::new(Curve::circle(g, r)),
                    f,
                    range,
                }
            }
        } else {
            if runs <= 1e-3 {
                return Err(tight(tightest, Some(0.995 * r / (1.0 - runs))));
            }
            let (o, from, _, _) = section(low).ok_or_else(lost)?;
            let level = [0.0, 1.0].iter().all(|share| {
                let first = spoke(low, *share);
                some.iter().all(|t| match (first, spoke(*t, *share)) {
                    (Some(u), Some(v)) => dist(u, v) <= 1e-9,
                    _ => false,
                })
            });
            match &*e.curve {
                Curve::Line { d, .. } if level => Surface::Cylinder {
                    f: Frame::new(o, *d, Some(from)).ok_or_else(lost)?,
                    r,
                },
                _ => {
                    // Two arcs side by side, each a rational quadratic, with
                    // every control and the weight followed along the edge.
                    let row = |t: f64| -> Option<[f64; 16]> {
                        let (p, _, _, round) = section(t)?;
                        let w = libm::cos(0.25 * round);
                        let mut out = [0.0; 16];
                        for k in 0..5 {
                            let u = spoke(t, 0.25 * k as f64)?;
                            let c = if k % 2 == 1 {
                                mul(along(p, u, r / w), w)
                            } else {
                                along(p, u, r)
                            };
                            out[3 * k..3 * k + 3].copy_from_slice(&c);
                        }
                        out[15] = w;
                        Some(out)
                    };
                    let rows = fit::<16>(
                        &row,
                        &stops(e, &[&solid.faces[a], &solid.faces[b]]),
                        FIT,
                        16,
                    )
                    .ok_or_else(|| {
                        refuse(
                            "tolerant.geometry",
                            "a pipe about an edge could not be followed",
                        )
                    })?;
                    let of = |c: &[f64; 16]| -> Vec<V> {
                        (0..5)
                            .map(|k| {
                                let w = if k % 2 == 1 { c[15] } else { 1.0 };
                                std::array::from_fn(|i| c[3 * k + i] / w)
                            })
                            .collect()
                    };
                    Surface::Patch(Patch {
                        degree: [3, 2],
                        knots: [rows.knots, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]],
                        controls: rows.controls.iter().map(of).collect(),
                        weights: Some(
                            rows.controls
                                .iter()
                                .map(|c| vec![1.0, c[15], 1.0, c[15], 1.0])
                                .collect(),
                        ),
                        samples: Default::default(),
                    })
                }
            }
        };
        // A point of the pipe that is not past its tip.
        let share = match tip {
            None => 0.5,
            Some((true, _)) => 0.02,
            Some((false, _)) => 0.98,
        };
        let (u, p) = (
            spoke(middle, share).ok_or_else(lost)?,
            point(middle, share).ok_or_else(lost)?,
        );
        let same = dot(surface.foot(p, None).normal, u) * way > 0.0;
        let name = match (
            solid.faces[a].origins.first(),
            solid.faces[b].origins.first(),
        ) {
            (Some(x), Some(y)) => EdgeName::new(x.clone(), y.clone()).ok(),
            _ => None,
        };
        let names = match name {
            Some(edge) => vec![Origin {
                step: self.step.clone(),
                role: Role::Round { edge },
            }],
            None => self.names_of(a),
        };
        let near = match tip {
            Some((false, _)) => None,
            _ => Some(self.rail(edge, a, lives)?),
        };
        let other = match (tip, far) {
            (Some((true, _)), _) => None,
            (_, None) => Some(self.rail(edge, b, lives)?),
            (_, Some(_)) => {
                let curve = shifted(e, &[&solid.faces[a]], &|t| {
                    mul(spoke(t, 1.0).unwrap_or([0.0; 3]), r)
                })?;
                let ends = [0, 1].map(|k| {
                    let p = curve.point(e.range[k]);
                    self.outer_corner(e.ends[k], p)
                });
                Some(self.push_edge(curve, e.range, ends))
            }
        };
        let points = match tip {
            Some((_, p)) => {
                self.out.vertices.push(Vertex { p, tol: 1e-9 });
                vec![self.out.vertices.len() - 1]
            }
            None => Vec::new(),
        };
        // The pipe takes each rail the other way than the face beside it.
        let near = near.map(|edge| Use { edge, forward: !fa });
        let other = other.map(|edge| Use { edge, forward: fa });
        let loops = if e.ends[0] == e.ends[1] {
            near.into_iter().chain(other).map(|u| vec![u]).collect()
        } else {
            let (Some(near), Some(other)) = (near, other) else {
                return Err(tight(tightest, Some(0.995 * r / (1.0 - runs))));
            };
            let last = usize::from(near.forward);
            let on = self.arc(edge, last, &section, [near.edge, other.edge], false)?;
            let back = self.arc(edge, 1 - last, &section, [near.edge, other.edge], true)?;
            vec![vec![near, on, other, back]]
        };
        let own = self.push_face(Arc::new(surface), same, loops, points, names, a);
        self.about[own] = e.ends.into_iter().collect();
        self.loose[own] = some.iter().fold(0.0, |most: f64, t| {
            most.max(2.0 * self.astray(e.curve.point(*t), &[a, b]))
        });
        Ok(())
    }

    /// The arc a pipe ends in at one end of its edge, from its first rail to
    /// its second or `back`. Two pipes that go on into each other share it.
    #[allow(clippy::type_complexity)]
    fn arc(
        &mut self,
        edge: usize,
        end: usize,
        section: &dyn Fn(f64) -> Option<(V, V, V, f64)>,
        rails: [usize; 2],
        back: bool,
    ) -> Result<Use, Refusal> {
        let e = &self.read.solid.edges[edge];
        let (v, r) = (e.ends[end], self.wall());
        let ends = rails.map(|rail| self.out.edges[rail].ends[end]);
        let way = if back { [ends[1], ends[0]] } else { ends };
        let (p, from, to, round) = section(e.range[end])
            .ok_or_else(|| refuse("tolerant.geometry", "an edge has no direction"))?;
        let curve = Curve::circle(
            Frame {
                o: p,
                x: from,
                y: to,
                z: cross(from, to),
            },
            r,
        );
        let middle = curve.point(0.5 * round);
        let found = self.arcs.iter_mut().find(|arc| {
            let own = &self.out.edges[arc.edge];
            arc.vertex == v
                && (own.ends == ends || own.ends == [ends[1], ends[0]])
                && dist(own.curve.point(own.middle()), middle) <= 2.0 * JOINED
        });
        let edge = match found {
            Some(arc) => {
                arc.uses += 1;
                arc.edge
            }
            None => {
                let edge = self.push_edge(curve, [0.0, round], ends);
                self.arcs.push(End {
                    vertex: v,
                    edge,
                    uses: 1,
                    way,
                });
                edge
            }
        };
        Ok(Use {
            edge,
            forward: self.out.edges[edge].ends[0] == way[0],
        })
    }

    /// Puts a ball about every vertex that pipes end at with no other to go on.
    fn balls(&mut self, kept: &Kept<'_>, dec: &mut Decider) -> Result<(), Refusal> {
        let mut at: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for arc in self.arcs.iter().filter(|arc| arc.uses == 1) {
            at.entry(arc.vertex).or_default().push(arc.edge);
        }
        at.extend(std::mem::take(&mut self.tips));
        for (v, laid) in at {
            self.ball(v, &laid, kept, dec)?;
        }
        Ok(())
    }

    /// Moves the sheets on past every opening that they stand square to, so
    /// that they go through it and do not end in it.
    fn past(&mut self) -> Result<(), Refusal> {
        let solid = self.read.solid;
        let margin = 0.25 * self.wall();
        // The edges of the sheets in an opening, with that opening.
        let mut in_open: BTreeMap<usize, usize> = BTreeMap::new();
        let mut at_vertex: BTreeMap<usize, usize> = BTreeMap::new();
        for (edge, join) in self.joins.iter().enumerate() {
            if *join != Join::Past {
                continue;
            }
            let users = &self.read.users[edge];
            let (kept, open) = if self.kept[users[0].0] {
                (users[0].0, users[1].0)
            } else {
                (users[1].0, users[0].0)
            };
            if let Some(own) = self.edges.get(&(edge, kept)) {
                in_open.insert(*own, open);
            }
            for v in solid.edges[edge].ends {
                at_vertex.entry(v).or_insert(open);
            }
        }
        for arc in &self.arcs {
            if let (1, Some(open)) = (arc.uses, at_vertex.get(&arc.vertex)) {
                // Not where the pipe goes away from the opening, up from a step.
                let e = &self.out.edges[arc.edge];
                let p = e.curve.point(e.middle());
                let mut pipes = self.out.faces.iter().filter_map(|f| {
                    let mut uses = f.loops.iter().flatten();
                    let u = uses.find(|u| u.edge == arc.edge)?;
                    let way = e.curve.tangent(e.middle())?;
                    Some(cross(
                        outward(f, p),
                        if u.forward { way } else { mul(way, -1.0) },
                    ))
                });
                let out = outward(&solid.faces[*open], p);
                if pipes.next().is_some_and(|into| dot(into, out) < 0.0) {
                    in_open.insert(arc.edge, *open);
                }
            }
        }
        if in_open.is_empty() {
            return Ok(());
        }
        // Each corner that is moved on: where it was, the way, where it is and
        // the edge between.
        let mut moved: Vec<(usize, V, usize, usize)> = Vec::new();
        for face in 0..self.out.faces.len() {
            let rows = self.out.faces[face].loops.clone();
            if !rows.iter().flatten().any(|u| in_open.contains_key(&u.edge)) {
                continue;
            }
            if let Surface::Patch(p) = &*self.out.faces[face].surface {
                let longer = p.carried_on(4.0 * margin);
                self.out.faces[face].surface = Arc::new(Surface::Patch(longer));
            }
            let surface = Arc::clone(&self.out.faces[face].surface);
            let onto = |p: V| surface.point(surface.foot(p, None).uv);
            let mut loops = Vec::new();
            for row in rows {
                let mut on: Vec<Option<Past>> = Vec::new();
                for u in &row {
                    let Some(open) = in_open.get(&u.edge).copied() else {
                        on.push(None);
                        continue;
                    };
                    let e = self.out.edges[u.edge].clone();
                    let out = |p: V| outward(&solid.faces[open], p);
                    let by = |t: f64| {
                        let p = e.curve.point(t);
                        sub(onto(along(p, out(p), margin)), p)
                    };
                    let curve = shifted(&e, &[], &by)?;
                    let ways = e.range.map(|t| out(e.curve.point(t)));
                    let mut ends = [0; 2];
                    for k in 0..2 {
                        let w = e.ends[k];
                        let found = moved
                            .iter()
                            .find(|m| m.0 == w && dist(m.1, ways[k]) <= 1e-3)
                            .map(|m| m.2);
                        ends[k] = match found {
                            Some(own) => own,
                            None => {
                                let p = curve.point(e.range[k]);
                                self.out.vertices.push(Vertex { p, tol: 0.0 });
                                let own = self.out.vertices.len() - 1;
                                let edge = self.line_on(&onto, [w, own])?;
                                moved.push((w, ways[k], own, edge));
                                own
                            }
                        };
                    }
                    let edge = self.push_edge(curve, e.range, ends);
                    on.push(Some(Past {
                        edge,
                        out: ways,
                        ends,
                    }));
                }
                let short = self.shortened(&row, &on, &moved);
                let mut next = Vec::new();
                for (i, u) in row.iter().enumerate() {
                    let Some(own) = &on[i] else {
                        next.push(Use {
                            edge: short[i].map_or(u.edge, |(edge, _)| edge),
                            forward: u.forward,
                        });
                        continue;
                    };
                    let (prior, later) = ((i + row.len() - 1) % row.len(), (i + 1) % row.len());
                    // Whether the border beside it at an end already starts
                    // where this one is moved to.
                    let meets = |k: usize, end: usize| {
                        short[k].is_some_and(|(_, ends)| ends.contains(&own.ends[end]))
                    };
                    let (first, last) = if u.forward { (0, 1) } else { (1, 0) };
                    let between = |k: usize| {
                        let link = moved.iter().find(|m| m.2 == own.ends[k]);
                        link.expect("a moved corner").3
                    };
                    match &on[prior] {
                        None if meets(prior, first) => {}
                        None => next.push(Use {
                            edge: between(first),
                            forward: true,
                        }),
                        Some(before) => {
                            let turned = usize::from(row[prior].forward);
                            let from = before.ends[turned];
                            if from != own.ends[first] {
                                // Past two openings at once, round their corner.
                                let start = self.out.edges[u.edge].ends[first];
                                let p = self.out.vertices[start].p;
                                let p = along(p, before.out[turned], margin);
                                let p = onto(along(p, own.out[first], margin));
                                self.out.vertices.push(Vertex { p, tol: 0.0 });
                                let corner = self.out.vertices.len() - 1;
                                for ends in [[from, corner], [corner, own.ends[first]]] {
                                    let edge = self.line_on(&onto, ends)?;
                                    next.push(Use {
                                        edge,
                                        forward: true,
                                    });
                                }
                            }
                        }
                    }
                    next.push(Use {
                        edge: own.edge,
                        forward: u.forward,
                    });
                    if on[later].is_none() && !meets(later, last) {
                        next.push(Use {
                            edge: between(last),
                            forward: false,
                        });
                    }
                }
                loops.push(next);
            }
            self.out.faces[face].loops = loops;
        }
        Ok(())
    }

    /// The edges of a boundary that lie along the way a corner of theirs is
    /// moved on, as at the inner corner of a wall beside a step that is open.
    /// What is moved on covers the first part of such an edge, so it starts
    /// where that ends. With each comes its corners.
    fn shortened(
        &mut self,
        row: &[Use],
        on: &[Option<Past>],
        moved: &[(usize, V, usize, usize)],
    ) -> Vec<Option<(usize, [usize; 2])>> {
        let mut out = vec![None; row.len()];
        for (i, u) in row.iter().enumerate() {
            if on[i].is_some() {
                continue;
            }
            let beside = [(i + row.len() - 1) % row.len(), (i + 1) % row.len()];
            let mut e = self.out.edges[u.edge].clone();
            let mut cut = false;
            for own in beside.iter().filter_map(|k| on[*k].as_ref()) {
                for k in 0..2 {
                    let link = own
                        .ends
                        .iter()
                        .find_map(|end| moved.iter().find(|m| m.0 == e.ends[k] && m.2 == *end));
                    let Some(&(from, _, to, _)) = link else {
                        continue;
                    };
                    let [p, q] = [from, to].map(|v| self.out.vertices[v].p);
                    let t = e.curve.refine(q, e.range[k], Some(e.range));
                    let inside = t > e.range[0] && t < e.range[1];
                    if inside && dist(e.curve.point(t), q) <= 1e-3 * dist(p, q) {
                        e.range[k] = t;
                        e.ends[k] = to;
                        cut = true;
                    }
                }
            }
            if cut {
                let ends = e.ends;
                self.out.edges.push(e);
                out[i] = Some((self.out.edges.len() - 1, ends));
            }
        }
        out
    }

    /// The shortest edge on a surface between two corners.
    fn line_on(&mut self, onto: &dyn Fn(V) -> V, ends: [usize; 2]) -> Result<usize, Refusal> {
        let [p, q] = ends.map(|v| self.out.vertices[v].p);
        let d = sub(q, p);
        let of = |s: f64| onto(along(p, d, s));
        let straight = (0..=8).all(|k| {
            let s = f64::from(k) / 8.0;
            dist(of(s), along(p, d, s)) <= 1e-9
        });
        let curve = if straight {
            Curve::Line { o: p, d }
        } else {
            fitted(&of, &[0.0, 0.5, 1.0], FIT)?
        };
        Ok(self.push_edge(curve, [0.0, 1.0], ends))
    }

    /// Notes the sheets that are neighbours: those that share an edge, and
    /// those that together go once round a corner.
    fn neighbours(&mut self) {
        let mut users: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); self.out.edges.len()];
        for (i, face) in self.out.faces.iter().enumerate() {
            for u in face.loops.iter().flatten() {
                users[u.edge].insert(i);
            }
        }
        for (edge, ball) in &self.laid {
            users[*edge].insert(*ball);
        }
        let mut round: Vec<(BTreeSet<usize>, bool)> =
            vec![(BTreeSet::new(), true); self.out.vertices.len()];
        for (e, users) in self.out.edges.iter().zip(&users) {
            for a in users {
                self.apart.extend(users.range(a + 1..).map(|b| (*a, *b)));
            }
            if users.is_empty() {
                continue;
            }
            for v in e.ends {
                round[v].0.extend(users);
                round[v].1 &= users.len() == 2;
            }
        }
        for (faces, whole) in round {
            if whole {
                for a in &faces {
                    self.apart.extend(faces.range(a + 1..).map(|b| (*a, *b)));
                }
            }
        }
    }
}

/// Makes one corner of those that are no farther apart than what they state and
/// a touch, as a Boolean does with those of two bodies, and takes away an edge of no
/// length between two of them. A file may have either, and what goes round a
/// corner has to find all that is there. A turned face that is a cylinder, cone,
/// ball or ring is stated as one.
pub(super) fn joined(solid: &mut Solid) {
    const NEAR: f64 = 1e-6;
    let all = &solid.vertices;
    let mut stands: Vec<usize> = (0..all.len()).collect();
    for i in 0..all.len() {
        let v = all[i];
        let one = |k: &usize| dist(all[*k].p, v.p) <= NEAR + all[*k].tol + v.tol;
        let found = (0..i).find(|k| stands[*k] == *k && one(k));
        stands[i] = found.unwrap_or(i);
    }
    let mut none = vec![false; solid.edges.len()];
    for (e, none) in solid.edges.iter_mut().zip(&mut none) {
        let [a, b] = e.ends;
        e.ends = [stands[a], stands[b]];
        let loose = NEAR + all[a].tol + all[b].tol;
        *none = a != b && e.ends[0] == e.ends[1] && e.curve.length(e.range) <= 4.0 * loose;
    }
    // No corner stays that another stands for: a point found there later would
    // be put on it.
    let mut place = vec![0; stands.len()];
    let mut left = Vec::new();
    for (i, own) in stands.iter().enumerate() {
        if *own == i {
            place[i] = left.len();
            left.push(solid.vertices[i]);
        }
    }
    for e in &mut solid.edges {
        e.ends = e.ends.map(|v| place[v]);
    }
    for face in &mut solid.faces {
        for row in &mut face.loops {
            row.retain(|u| !none[u.edge]);
        }
        face.loops.retain(|row| !row.is_empty());
        for v in &mut face.points {
            *v = place[stands[*v]];
        }
    }
    solid.vertices = left;
    for face in &mut solid.faces {
        as_plain(face, &solid.edges, false);
    }
}

/// A surface turned from a line or a circle as the plane, cylinder, cone, ball
/// or ring it is, for which shared curves are exact. `None` for any other.
fn plain(surface: &Surface) -> Option<Surface> {
    const OFF: f64 = 1e-9;
    let Surface::Revolution { curve, f, range } = surface else {
        return None;
    };
    // Along the radius of the profile's own half plane, and up.
    let local = |p: V| f.local(p);
    let [a, b] = range.map(|t| local(curve.point(t)));
    let up = |z: f64| Frame {
        o: along(f.o, f.z, z),
        ..*f
    };
    match &**curve {
        Curve::Line { .. } => {
            let across = |l: V| l[0].hypot(l[1]);
            // In a plane with the axis, and on one side of it.
            if (a[0] * b[1] - a[1] * b[0]).abs() > OFF || a[0] * b[0] + a[1] * b[1] < -OFF {
                return None;
            }
            let (r, s) = (across(a), across(b));
            Some(if (a[2] - b[2]).abs() <= OFF {
                Surface::Plane(up(a[2]))
            } else if (r - s).abs() <= OFF {
                Surface::Cylinder { f: *f, r }
            } else {
                Surface::Cone {
                    f: up(a[2]),
                    r,
                    slope: (s - r) / (b[2] - a[2]),
                }
            })
        }
        Curve::Ellipse { f: g, .. } => {
            let r = curve.radius()?;
            let c = local(g.o);
            let major = c[0].hypot(c[1]);
            let out = if major > OFF {
                [c[0] / major, c[1] / major]
            } else {
                let l = [a[0], a[1], 0.0];
                let l = unit(l).or_else(|| unit([b[0], b[1], 0.0]))?;
                [l[0], l[1]]
            };
            // The circle's plane holds the axis.
            let n = [dot(g.z, f.x), dot(g.z, f.y), dot(g.z, f.z)];
            if n[2].abs() > OFF || (n[0] * out[0] + n[1] * out[1]).abs() > OFF {
                return None;
            }
            if major <= OFF {
                Some(Surface::Sphere { f: up(c[2]), r })
            } else if major > 1.001 * r {
                Some(Surface::Torus {
                    f: up(c[2]),
                    major,
                    minor: r,
                })
            } else {
                None
            }
        }
        _ => None,
    }
}

/// States a turned face as the plain surface it is, and says whether it did. A
/// plane has no seam, so one is left turned where its seam has to stay.
fn as_plain(face: &mut Face, edges: &[Edge], flat: bool) -> bool {
    let Some(surface) = plain(&face.surface) else {
        return false;
    };
    if !flat && matches!(surface, Surface::Plane(_)) {
        return false;
    }
    let p = match face.loops.iter().flatten().next() {
        Some(u) => {
            let e = &edges[u.edge];
            e.curve.point(e.middle())
        }
        None => face.surface.point([0.3, 0.3]),
    };
    let normals = [&*face.surface, &surface].map(|s| s.foot(p, None).normal);
    face.same = face.same == (dot(normals[0], normals[1]) > 0.0);
    face.surface = Arc::new(surface);
    true
}

/// The body with no seam on the faces that go round their surface. A seam bounds
/// nothing. Moved, it would lie on two borders of one surface that are the same
/// but for their last digits. One that ends at the tip of a cone leaves the tip.
pub(super) fn unseamed(solid: &Solid) -> Solid {
    let mut out = solid.clone();
    for face in &mut out.faces {
        let turned = as_plain(face, &solid.edges, true);
        let goes_round = match &*face.surface {
            Surface::Plane(_) => turned,
            Surface::Patch(p) => p.closed().contains(&true),
            _ => true,
        };
        if !goes_round {
            continue;
        }
        let mut loops = Vec::new();
        let mut points = std::mem::take(&mut face.points);
        for row in std::mem::take(&mut face.loops) {
            let seam = |u: &Use| row.iter().filter(|w| w.edge == u.edge).count() > 1;
            if !row.iter().any(seam) {
                loops.push(row);
                continue;
            }
            // What is left between the seam's uses, joined at its corners.
            let mut left: Vec<Use> = row.iter().copied().filter(|u| !seam(u)).collect();
            let mut used: BTreeSet<usize> = BTreeSet::new();
            while !left.is_empty() {
                let mut next = vec![left.remove(0)];
                let start = solid.run(next[0])[0];
                loop {
                    let end = solid.run(next[next.len() - 1])[1];
                    used.insert(end);
                    if end == start {
                        break;
                    }
                    let Some(k) = left.iter().position(|u| solid.run(*u)[0] == end) else {
                        break;
                    };
                    next.push(left.remove(k));
                }
                loops.push(next);
            }
            // Where the surface comes to its axis.
            let axis = |f: &Frame, p: V| {
                let l = f.local(p);
                l[0].hypot(l[1])
            };
            let tip = |p: V| match &*face.surface {
                Surface::Cone { f, r, slope } => dist(p, along(f.o, f.z, -r / slope)),
                Surface::Revolution { f, .. } => axis(f, p),
                _ => f64::INFINITY,
            };
            for v in row.iter().filter(|u| seam(u)).flat_map(|u| solid.run(*u)) {
                let own = &solid.vertices[v];
                if !used.contains(&v) && !points.contains(&v) && tip(own.p) <= 1e-6 + own.tol {
                    points.push(v);
                }
            }
        }
        face.loops = loops;
        face.points = points;
    }
    out
}

/// The faces that some references name.
pub(super) fn chosen(
    read: &Read<'_>,
    references: &[catallax_recipe::FaceRef],
) -> Result<BTreeSet<usize>, Refusal> {
    let solid = read.solid;
    let mut out = BTreeSet::new();
    for reference in references {
        let mut found: Vec<usize> = (0..solid.faces.len())
            .filter(|f| reference.matches_origins(&solid.faces[*f].origins))
            .filter(|f| {
                reference.touching.iter().all(|pattern| {
                    let mut uses = solid.faces[*f].loops.iter().flatten();
                    uses.any(|u| {
                        read.users[u.edge].iter().any(|(g, _)| {
                            g != f && solid.faces[*g].origins.iter().any(|o| pattern.matches(o))
                        })
                    })
                })
            })
            .collect();
        if let Some(near) = &reference.near
            && found.len() > 1
        {
            let p = near.0.each_ref().map(|x| x.value().to_f64_nearest());
            let all = Kept {
                read,
                faces: found.clone(),
                seeds: vec![OnceCell::new(); found.len()],
            };
            let mut gaps: Vec<(f64, usize)> = (0..found.len())
                .map(|k| (all.from_face(k, p), found[k]))
                .collect();
            gaps.sort_by(|a, b| a.0.total_cmp(&b.0));
            if gaps[1].0 - gaps[0].0 < 1e-9 {
                return Err(refuse(
                    "recipe.ambiguous-reference",
                    "the near point is as near to two faces",
                ));
            }
            found = vec![gaps[0].1];
        }
        if found.is_empty() {
            return Err(refuse(
                "tolerant.lost-face",
                format!("no face matches {reference:?}"),
            ));
        }
        out.extend(found);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::super::drill::{DrillBand, solid};
    use super::*;

    /// A file may give a circle two radii a last digit apart, and turn it about
    /// an axis where it could say ring.
    #[test]
    fn a_turned_circle_is_a_ring_to_rounding() {
        let f = Frame::new([0.0; 3], [0.0, 0.0, 1.0], None).unwrap();
        let across = Frame::new([22.5, 0.0, 7.0], [0.0, 1.0, 0.0], None).unwrap();
        let turned = |a: f64, b: f64| Surface::Revolution {
            curve: Box::new(Curve::Ellipse { f: across, a, b }),
            f,
            range: [0.0, TAU],
        };
        let ring = plain(&turned(1.5, 1.500_000_000_000_000_2));
        let Some(Surface::Torus { f, major, minor }) = ring else {
            panic!("no ring: {ring:?}");
        };
        assert!(dist(f.o, [0.0, 0.0, 7.0]) < 1e-12);
        assert!((major - 22.5).abs() < 1e-12 && (minor - 1.5).abs() < 1e-12);
        assert!(plain(&turned(1.5, 1.501)).is_none());
    }

    /// A hollow that is a hundredth too deep, and one that is missing a part,
    /// are both found.
    #[test]
    fn a_wrong_wall_is_found() {
        let dec = &mut Decider::default();
        let band = DrillBand {
            depth: [0.0, 20.0],
            radius: [10.0, 10.0],
            wall: Vec::new(),
            end: Vec::new(),
        };
        let rod = unseamed(&solid([0.0; 3], [0.0, 0.0, 1.0], &[band]).unwrap());
        let read = Read::new(&rod, dec).unwrap();
        let step = StepId::new("wall").unwrap();
        let level = |by: f64| Level {
            read: &read,
            given: &rod.faces,
            kept: vec![true; rod.faces.len()],
            by,
            step: &step,
            keeps: false,
        };
        let kept = Kept {
            read: &read,
            faces: (0..rod.faces.len()).collect(),
            seeds: vec![OnceCell::new(); rod.faces.len()],
        };
        let sheets = rod.faces.len();
        let [hollow, _] = level(-2.0).solid(dec).unwrap();
        let mut judge = |by: f64, hollow: &Solid| {
            let sources: Vec<usize> = (0..hollow.faces.len()).collect();
            level(by)
                .agrees(&kept, hollow, &sources, sheets, dec)
                .map_err(|refusal| refusal.detail)
        };
        judge(-2.0, &hollow).unwrap();
        let why = judge(-2.01, &hollow).unwrap_err();
        assert!(why.contains("is off by -1.0e-2 mm"), "{why}");
        let mut short = hollow;
        short.faces.pop();
        let why = judge(-2.0, &short).unwrap_err();
        assert!(why.contains("has no inner side"), "{why}");
    }
}
