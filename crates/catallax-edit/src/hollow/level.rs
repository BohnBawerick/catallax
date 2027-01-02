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
//! ([`crate::cut::boolean::arrange`]), and a part of one stays where a step away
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
//! all over has no sheet. A turned face that is so in a part, or that comes past
//! its axis, is moved in parts ([`crate::hollow::turned`]). A spline face that is so in
//! a part is refused: [`skin::move_skin`] names the place and the largest
//! distance that has none.
//!
//! No two sheets are taken not to cross without a proof. A moved skin is proved
//! clear of itself, or its faces are parted until none runs into itself and are
//! cut along each other ([`crate::hollow::parts`]). Sheets that go on into each other,
//! along an edge or at a corner, are proved to do nothing else, and are cut
//! where that proof leaves something open ([`crate::meet::apart::open`]).

use std::cell::OnceCell;
use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet, BinaryHeap};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, TAU};
use std::sync::Arc;

use catallax_numbers::{Decider, Refusal};
use catallax_recipe::{EdgeName, Origin, Role, StepId, VertexName};
use catallax_topology::numerical::surface::skin;

use crate::cut::boolean::{Arranged, Known, Line, Stay, Whole, arrange};
use crate::geom::{
    Bounds, Curve, Frame, Map, Node, Patch, Spline, Surface, V, add, along, cross, dist, dot, mul,
    norm, sub, turned_from, unit,
};
use crate::hollow::parts::{Division, apart_from_itself, between, divided};
use crate::hollow::turned::{self, Moved};
use crate::meet::apart::{itself, open};
use crate::meet::section::{Section, told};
use crate::solid::{Edge, Face, Place, Read, Solid, Use, Vertex, patch_range, refuse};

/// How far the moved faces of two neighbours may part at their edge, in mm.
/// Neighbours that part by less are one skin.
const JOINED: f64 = 5e-3;

/// How closely a new curve or pipe follows its definition, in mm.
pub(crate) const FIT: f64 = 1e-6;

/// Parts of a sheet side by side that are together no larger than this share of the
/// distance are one place. A sheet moved almost as far as its face is round is drawn
/// together there, and a fold in so small a place moves no point by more than a
/// millionth of the distance: by the square of its size over the distance.
const ONE_PLACE: f64 = 1e-3;

/// Refusal code of a wall or an offset that has no room.
pub const TOO_THICK: &str = "tolerant.too-thick";

fn at(p: V) -> String {
    format!("({:.2}, {:.2}, {:.2})", p[0], p[1], p[2])
}

/// Three digits, never more than the number.
fn cut(x: f64) -> f64 {
    let scale = 10f64.powi(2 - x.log10().floor() as i32);
    (x * scale).floor() / scale
}

/// A wall or an inward offset with no room left, in the sentence shared by
/// the exact and tolerant constructions.
pub fn too_thick(why: &str, largest: Option<f64>) -> Refusal {
    stated(why, largest, |most| {
        format!("the largest that works is {most} mm")
    })
}

fn thick(why: &str, largest: Option<f64>) -> Refusal {
    too_thick(why, largest)
}

fn stated(why: &str, largest: Option<f64>, what: impl FnOnce(f64) -> String) -> Refusal {
    let most = largest
        .filter(|most| *most > 1e-3)
        .map_or(String::new(), |most| format!("; {}", what(cut(most))));
    refuse(TOO_THICK, format!("too thick: {why}{most}"))
}

fn tight(p: V) -> String {
    format!("the shape is curved too tightly at {}", at(p))
}

/// A face's outward normal at a point of it.
fn outward(face: &Face, p: V) -> V {
    let n = face.surface.foot(p, None).normal;
    if face.same { n } else { mul(n, -1.0) }
}

/// The normal of a face at a point of one of its edges. At a pole every angle
/// about it is the same point, and the normals differ by the angle: there it is
/// the one that those along the edge go to.
fn outward_along(face: &Face, shape: &crate::outline::Shape, e: &Edge, t: f64) -> V {
    /// How far along the edge the angle is read, in shares of its length.
    const BESIDE: f64 = 1e-4;
    let p = e.curve.point(t);
    let Some((fixed, value)) = shape.pole_at(p) else {
        return outward(face, p);
    };
    let [low, high] = e.range;
    let way = if t - low <= high - t { 1.0 } else { -1.0 } * BESIDE * (high - low);
    let beside = |k: f64| face.surface.foot(e.curve.point(t + k * way), None);
    let (near, next) = (beside(1.0), beside(2.0));
    let free = 1 - fixed;
    let mut on = next.uv[free];
    if let Some(turn) = shape.periods[free] {
        on += ((near.uv[free] - on) / turn).round() * turn;
    }
    let mut uv = [value; 2];
    uv[free] = 2.0 * near.uv[free] - on;
    let n = face.surface.normal_at(uv).unwrap_or(near.normal);
    if face.same { n } else { mul(n, -1.0) }
}

/// A place in a surface's parameters, and the point there.
type Seed = ([f64; 2], V);

/// The faces that count, and how far a point is from them.
struct Kept<'a> {
    read: &'a Read<'a>,
    faces: Vec<usize>,
    /// Points of each spline face, from which its nearest one is searched too:
    /// the nearest of the whole surface may be past the face's border.
    seeds: Vec<OnceCell<Vec<Seed>>>,
}

impl Kept<'_> {
    fn seeds(&self, k: usize) -> &[Seed] {
        self.seeds[k].get_or_init(|| {
            let face = self.faces[k];
            let f = &self.read.solid.faces()[face];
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
    fn to_face(&self, k: usize, p: V) -> f64 {
        let face = self.faces[k];
        let read = self.read;
        let f = &read.solid.faces()[face];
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
        let nearest = |feet: &[[f64; 2]], mut best: f64| {
            for uv in feet {
                let q = f.surface.point(*uv);
                let gap = dist(q, p);
                if gap < best && read.place(face, q, 1e-7) != Place::Out {
                    best = gap;
                }
            }
            best
        };
        best = nearest(&feet, best);
        if best.is_infinite()
            && let Surface::Revolution { curve, f, range } = &*f.surface
        {
            // The nearest of the whole surface is past the face's border. The
            // face may have a foot of its own farther along the profile.
            let l = f.local(p);
            let found = curve.feet(f, *range, [l[0].hypot(l[1]), l[2]]);
            let turns = found.into_iter().map(|v| {
                let m = f.local(curve.point(v));
                [libm::atan2(l[1], l[0]) - libm::atan2(m[1], m[0]), v]
            });
            best = nearest(&turns.collect::<Vec<_>>(), best);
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
            best = best.min(dist(read.solid.vertices()[*v].p, p));
        }
        best
    }

    /// The distance of a point from the nearest of the faces.
    fn nearest(&self, p: V, dec: &mut Decider) -> Result<f64, Refusal> {
        // A heap, not a sort: only the first few faces are ever looked at, and
        // there may be thousands. A distance from a box is not below zero, so
        // its bits stand in its order.
        let mut order: BinaryHeap<Reverse<(u64, usize)>> = self
            .faces
            .iter()
            .enumerate()
            .map(|(k, face)| Reverse((from_box(&self.read.boxes[*face], p).to_bits(), k)))
            .collect();
        let mut best = f64::INFINITY;
        while let Some(Reverse((least, k))) = order.pop() {
            if f64::from_bits(least) >= best {
                break;
            }
            dec.charge_work(4)?;
            best = best.min(self.to_face(k, p));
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
pub(crate) fn fit<const D: usize>(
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
pub(crate) fn shifted(e: &Edge, faces: &[&Face], by: &dyn Fn(f64) -> V) -> Result<Curve, Refusal> {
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
    /// Moved by itself.
    Exact(Arc<Surface>),
    /// Moved by itself, in parts.
    Parts(Box<Division>),
    /// A spline, moved with its neighbours.
    Skin,
}

/// What the end of a turned face on its axis is moved to.
enum Tip {
    Point(usize),
    Ring(Use),
}

/// Which edge of the sheets an edge of the body becomes: one for both its
/// faces where they stay together, and one for each where not.
type Key = (usize, usize);
const BOTH: usize = usize::MAX;
/// The far side of a pipe that ends a wall.
const FAR: usize = usize::MAX - 1;

/// The arc a pipe ends in, about a vertex of the body.
struct End {
    vertex: usize,
    edge: usize,
    /// How many pipes end in it.
    uses: usize,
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
    /// The edges that together make up each, one after another.
    edges: BTreeMap<Key, Vec<usize>>,
    /// The corner each corner of a face becomes, by the group of faces round
    /// the vertex that stay together there.
    group: BTreeMap<(usize, usize), (usize, usize)>,
    corners: BTreeMap<(usize, usize), usize>,
    kept: &'a [bool],
    /// Where pipes end.
    arcs: Vec<End>,
    /// The rings about the tips of turned faces that the moved face parts at.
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
    /// Points of an axis that sheets end at.
    poles: Vec<usize>,
    /// Sheets that are proved not to cross, and what is known of others that
    /// go on into each other.
    apart: BTreeSet<(usize, usize)>,
    beside: BTreeMap<(usize, usize), Known>,
    /// Why the distance is too large, each with the largest that is not.
    limits: Vec<(String, Option<f64>)>,
    /// Whether a skin was refused at its first tight place, or left unasked because
    /// another was already. Measuring how thick a wall each would take costs far more
    /// than the rest of the step, so what is told is only a bound.
    skipped: bool,
    step: &'a StepId,
    /// Whether a moved face keeps the name of its face.
    keeps: bool,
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
                kept: Default::default(),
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

/// Edges one after another as a boundary takes them.
fn along_chain(chain: &[usize], forward: bool) -> Vec<Use> {
    let mut out: Vec<Use> = chain
        .iter()
        .map(|edge| Use {
            edge: *edge,
            forward,
        })
        .collect();
    if !forward {
        out.reverse();
    }
    out
}

/// Brings the two borders of a moved surface together where the surface it was
/// moved from closes on itself. They were moved each from its own side.
fn close(patch: &mut Patch, closed: [bool; 2]) {
    let controls = patch.change();
    let [m, n] = [controls.len(), controls[0].len()];
    if closed[0] {
        for j in 0..n {
            let mean = mul(add(controls[0][j], controls[m - 1][j]), 0.5);
            controls[0][j] = mean;
            controls[m - 1][j] = mean;
        }
    }
    if closed[1] {
        for row in controls {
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
pub struct Level<'a> {
    /// The body whose faces are moved or kept.
    pub read: &'a Read<'a>,
    /// The faces as they were given, for what is left round a hollow. The body
    /// that is read has the same in the same order, without their seams.
    pub given: &'a [Face],
    /// Whether each face is kept, by its place in the body.
    pub kept: Vec<bool>,
    /// How far the level is from the faces, positive out of the material.
    pub by: f64,
    /// The step that names the faces of the result.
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
            faces: (0..solid.faces().len()).filter(|f| self.kept[*f]).collect(),
            seeds: vec![OnceCell::new(); solid.faces().len()],
        };
        let mut build = self.sheets(&kept, dec)?;
        let moved = build.out.faces().len();
        // The openings, as they are, and the other faces of the body, which are
        // the outer side of the wall.
        let shift = [build.out.vertices().len(), build.out.edges().len()];
        let open: Vec<usize> = (0..solid.faces().len())
            .filter(|f| !self.kept[*f])
            .collect();
        let mut outer = Vec::new();
        if !self.keeps {
            build
                .out
                .vertices_mut()
                .extend(solid.vertices().iter().copied());
            build
                .out
                .edges_mut()
                .extend(solid.edges().iter().map(|e| Edge {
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
                .faces_mut()
                .extend(open.iter().map(|f| shifted(&solid.faces()[*f])));
            outer.extend(kept.faces.iter().map(|f| shifted(&self.given[*f])));
        }
        let wall = self.by.abs();
        let away = self.by.signum();
        // A step that says which way the distance goes, well over what the
        // sheets are off by.
        let step = (1e-3 * wall).clamp(1e-4, 1e-3);
        let sheets = build.out.clone();
        let far = |face: usize, p: V| along(p, outward(&sheets.faces()[face], p), away * step);
        // What a sheet may be off by. Past the line where two of them cross at a
        // small angle one is nearer to the body than the distance by next to
        // nothing, and that has to show.
        let off: Vec<f64> = sheets
            .faces()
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
                // Nearer than the wall it is inside it, and farther it is no
                // place of the level at all.
                let own = kept.nearest(*p, dec)? - wall;
                if own < -off[face] || own > off[face] + 1e-4 {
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
        let beside = &build.beside;
        let level = arrange(&sheets, &apart, beside, &build.laid, &outer, &mut keep, dec)?;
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
                let way = mul(outward(&self.read.solid.faces()[*face], p), -1.0);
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
            let face = &level.faces()[i];
            let mut row: Vec<(V, f64)> = read
                .points_in(i)
                .into_iter()
                .take(4)
                .map(|p| (p, OFF))
                .collect();
            for u in face.loops.iter().flatten() {
                let e = &level.edges()[u.edge];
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
            let own = &self.read.solid.faces()[*face];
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
                let on = (0..level.faces().len()).any(|i| {
                    read.boxes[i].grown(OFF).holds(q)
                        && level.faces()[i].surface.foot(q, None).signed.abs() <= OFF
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
        let mut out = Vec::with_capacity(solid.edges().len());
        for (edge, e) in solid.edges().iter().enumerate() {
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
            let shapes = [a, b].map(|f| crate::outline::Shape::of(&solid.faces()[f].surface));
            let mut span = [f64::INFINITY, f64::NEG_INFINITY];
            for t in e.curve.samples(e.range) {
                let Some(way) = e.curve.tangent(t) else {
                    continue;
                };
                let [n, m] = [(a, 0), (b, 1)]
                    .map(|(f, k)| outward_along(&solid.faces()[f], &shapes[k], e, t));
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
            } else if low * wall >= -JOINED {
                // A band between the two that may come to nothing at an end, as where
                // an edge runs out into a smooth face.
                Join::Part(high)
            } else {
                return Err(refuse(
                    "tolerant.level-edge",
                    format!(
                        "Coming soon: an edge that runs out into a smooth face or turns from \
                         hollow to round, as near {}",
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
                    let (e, g) = (&solid.edges()[a], &solid.edges()[b]);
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
        let count = solid.faces().len();
        dec.charge_work(16 * count as u64 + 32 * solid.edges().len() as u64)?;
        let mut fates = Vec::with_capacity(count);
        for (i, face) in solid.faces().iter().enumerate() {
            if !self.kept[i] {
                fates.push(Fate::None);
                continue;
            }
            let own = if face.same { self.by } else { -self.by };
            let points = |u: &Use| {
                let e = &solid.edges()[u.edge];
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
            let beyond = 2.0 * self.by.abs();
            fates.push(match turned::moved(face, &rows, own, beyond)? {
                None => Fate::Skin,
                Some(Moved::Gone) => Fate::None,
                Some(Moved::To(surface)) => Fate::Exact(Arc::new(surface)),
                Some(Moved::Parts(strips)) => {
                    let mut own = divided(self.read, i, strips, dec)?;
                    match own.stays.as_slice() {
                        [] => Fate::None,
                        // No ring goes through the face.
                        [(_, strip)] if own.parted.parts.len() == 1 && own.whole() => {
                            Fate::Exact(own.strips.strips.swap_remove(*strip).surface)
                        }
                        _ => Fate::Parts(Box::new(own)),
                    }
                }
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
            poles: Vec::new(),
            apart: BTreeSet::new(),
            beside: BTreeMap::new(),
            limits: Vec::new(),
            skipped: false,
            step: self.step,
            keeps: self.keeps,
        };
        let lives = |f: usize| !matches!(fates[f], Fate::None);
        // Corners of faces that stay together round a vertex are one.
        // Faces that part have one corner too where their normals are one there, as
        // where an edge runs out into a smooth face: the band between them ends in a
        // point.
        for (edge, e) in solid.edges().iter().enumerate() {
            let parts = matches!(build.joins[edge], Join::Part(_));
            if build.joins[edge] != Join::Smooth && !parts {
                continue;
            }
            let (a, b) = (self.read.users[edge][0].0, self.read.users[edge][1].0);
            if lives(a) && lives(b) {
                let level = |v: &usize| {
                    let p = solid.vertices()[*v].p;
                    let [n, m] = [a, b].map(|f| outward(&solid.faces()[f], p));
                    norm(cross(n, m)) * self.by.abs() <= JOINED && dot(n, m) > 0.0
                };
                for v in e.ends.into_iter().filter(|v| !parts || level(v)) {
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
            match fate {
                Fate::Exact(surface) => build.exact(i, surface, &lives)?,
                Fate::Parts(division) => build.parts(i, division, &lives)?,
                Fate::None | Fate::Skin => {}
            }
        }
        build.settle();
        let piped = build.pipes(&lives, dec);
        if let Some(refusal) = build.limit() {
            return Err(refusal);
        }
        piped?;
        build.settle();
        build.balls(kept, dec)?;
        build.past()?;
        build.settle();
        joined(&mut build.out);
        build.out.measure(&|_| true, dec)?;
        build.neighbours(dec)?;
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
            let p = self.read.solid.vertices()[v].p;
            let n = outward(&self.read.solid.faces()[face], p);
            self.out.vertices_mut().push(Vertex {
                p: along(p, n, self.by),
                tol: 0.0,
            });
            self.out.vertices().len() - 1
        })
    }

    /// How far a point is off the faces that should hold it.
    fn astray(&self, p: V, faces: &[usize]) -> f64 {
        let off = |face: &usize| {
            let surface = &self.read.solid.faces()[*face].surface;
            surface.foot(p, None).signed.abs()
        };
        faces.iter().map(off).fold(0.0, f64::max)
    }

    fn push_edge(&mut self, curve: Curve, range: [f64; 2], ends: [usize; 2]) -> usize {
        self.out.edges_mut().push(Edge {
            curve: Arc::new(curve),
            range,
            ends,
            tol: 0.0,
        });
        self.out.edges().len() - 1
    }

    /// The refusal of a distance that is too large somewhere: with the place
    /// that allows least, whatever the order of the faces.
    fn limit(&mut self) -> Option<Refusal> {
        // Where one place has no figure, no figure holds for the body.
        let least = |most: &Option<f64>| most.unwrap_or(0.0);
        let limits = std::mem::take(&mut self.limits).into_iter();
        let (why, most) = limits.min_by(|a, b| least(&a.1).total_cmp(&least(&b.1)))?;
        // Where not every place was measured, another may allow less still.
        Some(if self.skipped {
            stated(&why, most, |most| {
                format!("no wall thicker than {most} mm is proved to work")
            })
        } else {
            thick(&why, most)
        })
    }

    /// Cuts the edges of a key at a place, and gives the corner there. Every
    /// sheet that has the edge gets both parts.
    fn cut(&mut self, key: Key, t: f64) -> usize {
        let chain = &self.edges[&key];
        let ranges = chain.iter().map(|edge| self.out.edges()[*edge].range);
        let ranges: Vec<[f64; 2]> = ranges.collect();
        let near = 1e-7 * (ranges[ranges.len() - 1][1] - ranges[0][0]);
        let within = |[_, high]: &[f64; 2]| t <= high + near;
        let k = ranges.iter().position(within).unwrap_or(ranges.len() - 1);
        let edge = chain[k];
        for end in 0..2 {
            if (t - ranges[k][end]).abs() <= near {
                return self.out.edges()[edge].ends[end];
            }
        }
        let p = self.out.edges()[edge].curve.point(t);
        self.out.vertices_mut().push(Vertex { p, tol: 0.0 });
        let v = self.out.vertices().len() - 1;
        let mut second = self.out.edges()[edge].clone();
        (second.range[0], second.ends[0]) = (t, v);
        self.out.edges_mut().push(second);
        let next = self.out.edges().len() - 1;
        let first = &mut self.out.edges_mut()[edge];
        (first.range[1], first.ends[1]) = (t, v);
        // Each keeps its own piece of the curve and no more: the whole may run
        // into itself, and a reader of the file looks for the ends on it.
        for own in [edge, next] {
            let own = &mut self.out.edges_mut()[own];
            if let Curve::Spline(s) = &*own.curve {
                own.curve = Arc::new(Curve::Spline(s.stretch(own.range)));
            }
        }
        for row in self
            .out
            .faces_mut()
            .iter_mut()
            .flat_map(|face| &mut face.loops)
        {
            let of = |u: Use| {
                let other = Use { edge: next, ..u };
                match (u.edge == edge, u.forward) {
                    (false, _) => vec![u],
                    (true, true) => vec![u, other],
                    (true, false) => vec![other, u],
                }
            };
            *row = row.iter().copied().flat_map(of).collect();
        }
        for chain in self.edges.values_mut() {
            if let Some(k) = chain.iter().position(|own| *own == edge) {
                chain.insert(k + 1, next);
            }
        }
        v
    }

    /// The corner on an axis at a point.
    fn pole(&mut self, p: V) -> usize {
        let near = |own: &&usize| dist(self.out.vertices()[**own].p, p) <= 1e-6;
        if let Some(own) = self.poles.iter().find(near) {
            return *own;
        }
        self.out.vertices_mut().push(Vertex { p, tol: 1e-9 });
        self.poles.push(self.out.vertices().len() - 1);
        self.out.vertices().len() - 1
    }

    fn names_of(&self, face: usize) -> Vec<Origin> {
        let own = &self.read.solid.faces()[face].origins;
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
        self.out.faces_mut().push(Face {
            surface,
            same,
            loops,
            points,
            origins,
            tol: 0.0,
            moved: self.read.solid.faces()[over].moved,
            body: self.read.solid.faces()[over].body,
        });
        self.out.faces().len() - 1
    }

    /// Moves each corner to the middle of the edges that end at it.
    fn settle(&mut self) {
        let mut ends: Vec<Vec<V>> = vec![Vec::new(); self.out.vertices().len()];
        for e in self.out.edges() {
            for k in 0..2 {
                ends[e.ends[k]].push(e.curve.point(e.range[k]));
            }
        }
        for (v, ends) in self.out.vertices_mut().iter_mut().zip(ends) {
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
            let face = &solid.faces()[f];
            let mut loops = Vec::new();
            for row in &face.loops {
                let mut uses = Vec::new();
                for u in row {
                    let key = self.key(u.edge, f, lives);
                    let e = &solid.edges()[u.edge];
                    let edge = match edges.get(&key) {
                        Some(edge) => *edge,
                        None => {
                            let ends = e.ends.map(|v| {
                                let own = self.corner(f, v);
                                *corners.entry(own).or_insert_with(|| {
                                    let v = &solid.vertices()[v];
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
        // Once one skin has no room, the others are only searched, so that the
        // refusal names the least of them whatever their order.
        let search_only = !self.limits.is_empty();
        let mut options = skin::SkinOptions {
            join_mm: JOINED,
            first_stop: true,
            search_only,
            ..skin::SkinOptions::default()
        };
        let mut moved = skin::move_skin(&skin, self.by, options, dec);
        if let Err(skin::SkinRefusal::TooFar(limit)) = &moved
            && limit.why != skin::WallStop::Curve
        {
            // Two sides of it run into each other. They are cut there, as long
            // as neither is folded.
            options.may_meet = true;
            moved = skin::move_skin(&skin, self.by, options, dec);
        }
        let moved = match moved {
            Ok(moved) => moved,
            Err(skin::SkinRefusal::TooFar(limit)) => {
                let p = limit.points[0];
                let why = match limit.why {
                    skin::WallStop::Curve => tight(p),
                    _ => format!("it could not be checked near {}", at(p)),
                };
                self.limits.push((why, limit.largest_mm));
                self.skipped = true;
                return Ok(());
            }
            // The refusal of the skin before it stands.
            Err(_) if search_only => return Ok(()),
            Err(other) => return Err(other.into()),
        };
        if search_only {
            return Ok(());
        }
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
                kept: Default::default(),
            });
            let edge = self.push_edge(curve, e.range, e.ends.map(|v| back[&v]));
            self.edges.insert(*key, vec![edge]);
        }
        let first = self.out.faces().len();
        for (&f, face) in faces.iter().zip(moved.skin.faces) {
            let mut patch = Patch {
                degree: face.surface.degrees,
                knots: face.surface.knots,
                controls: face.surface.controls,
                weights: face.surface.weights,
                samples: Default::default(),
            };
            let closed = solid.faces()[f].surface.turns().map(|turn| turn.is_some());
            if let Surface::Patch(_) = &*solid.faces()[f].surface {
                close(&mut patch, closed);
            }
            if options.may_meet
                && let Some(strips) =
                    apart_from_itself(&patch, closed, ONE_PLACE * self.wall(), dec)?
            {
                let division = divided(self.read, f, strips, dec)?;
                self.parts(f, &division, lives)?;
                continue;
            }
            let rows = solid.faces()[f].loops.iter();
            let loops = rows.map(|row| self.row(row, f, lives)).collect();
            let names = self.names_of(f);
            let own = self.push_face(
                Arc::new(Surface::Patch(patch)),
                solid.faces()[f].same,
                loops,
                Vec::new(),
                names,
                f,
            );
            self.about[own] = self.around(f);
        }
        if !options.may_meet {
            for a in first..self.out.faces().len() {
                for b in a + 1..self.out.faces().len() {
                    self.apart.insert((a, b));
                }
            }
        }
        Ok(())
    }

    /// The vertices of a face of the body.
    fn around(&self, face: usize) -> BTreeSet<usize> {
        let solid = self.read.solid;
        let f = &solid.faces()[face];
        let uses = f.loops.iter().flatten();
        uses.flat_map(|u| solid.edges()[u.edge].ends)
            .chain(f.points.iter().copied())
            .collect()
    }

    fn row(&self, row: &[Use], face: usize, lives: &dyn Fn(usize) -> bool) -> Vec<Use> {
        row.iter()
            .flat_map(|u| {
                let chain = &self.edges[&self.key(u.edge, face, lives)];
                along_chain(chain, u.forward)
            })
            .collect()
    }

    /// Moves the edges of a face that is no spline, but for those it shares
    /// with a face that has moved them.
    fn moved_edges(&mut self, i: usize, lives: &dyn Fn(usize) -> bool) -> Result<(), Refusal> {
        for u in self.read.solid.faces()[i].loops.iter().flatten() {
            self.rail(u.edge, i, lives)?;
        }
        Ok(())
    }

    /// What the end of a turned face on its axis is moved to. A smooth end goes
    /// along the axis. A tip parts into a ring about it when the face is moved
    /// away from the axis, and a ball about the tip closes that.
    fn moved_tip(&mut self, i: usize, v: usize) -> Result<Tip, Refusal> {
        let solid = self.read.solid;
        let face = &solid.faces()[i];
        let tip = solid.vertices()[v].p;
        // The normal at the tip on one side of the axis, and a point of the face
        // on that side.
        let (f, n, q) = match &*face.surface {
            Surface::Cone { f, .. } => {
                let q = self.read.points_in(i).first().copied();
                let q = q.ok_or_else(|| refuse("tolerant.geometry", "a cone has no point"))?;
                (f, outward(face, q), q)
            }
            Surface::Revolution { curve, f, range } => {
                let k = usize::from(
                    dist(curve.point(range[1]), tip) < dist(curve.point(range[0]), tip),
                );
                let n = face.surface.normal_at([0.0, range[k]]).ok_or_else(|| {
                    let what = format!("a turned face has no direction at {}", at(tip));
                    refuse("tolerant.geometry", what)
                })?;
                let n = if face.same { n } else { mul(n, -1.0) };
                if norm(cross(n, f.z)) <= turned::SMOOTH {
                    return Ok(Tip::Point(self.pole(along(tip, n, self.by))));
                }
                let beside = range[k] + 1e-3 * (range[1 - k] - range[k]);
                (f, n, face.surface.point([0.0, beside]))
            }
            _ => {
                return Err(refuse(
                    "tolerant.geometry",
                    "a corner inside a face is no tip",
                ));
            }
        };
        let start = along(tip, n, self.by);
        let h = f.local(start);
        let ring = Frame::new(
            along(f.o, f.z, h[2]),
            f.z,
            Some(sub(start, along(f.o, f.z, h[2]))),
        )
        .ok_or_else(|| refuse("tolerant.geometry", "a tip has no ring"))?;
        self.out.vertices_mut().push(Vertex {
            p: start,
            tol: 1e-9,
        });
        let ends = [self.out.vertices().len() - 1; 2];
        let edge = self.push_edge(Curve::circle(ring, h[0].hypot(h[1])), [0.0, TAU], ends);
        // The face is on the left of its boundary.
        let forward = dot(cross(n, ring.y), sub(q, tip)) > 0.0;
        self.tips.push((v, vec![edge]));
        Ok(Tip::Ring(Use { edge, forward }))
    }

    /// Moves a face that is no spline and stays whole.
    fn exact(
        &mut self,
        i: usize,
        surface: &Arc<Surface>,
        lives: &dyn Fn(usize) -> bool,
    ) -> Result<(), Refusal> {
        let solid = self.read.solid;
        let face = &solid.faces()[i];
        self.moved_edges(i, lives)?;
        let rows = face.loops.iter();
        let mut loops: Vec<Vec<Use>> = rows.map(|row| self.row(row, i, lives)).collect();
        let mut points = Vec::new();
        for v in &face.points {
            match self.moved_tip(i, *v)? {
                Tip::Point(p) => points.push(p),
                Tip::Ring(ring) => loops.push(vec![ring]),
            }
        }
        let names = self.names_of(i);
        let own = self.push_face(Arc::clone(surface), face.same, loops, points, names, i);
        self.about[own] = self.around(i);
        Ok(())
    }

    /// The edges of a key over a stretch of the edge it stands for, cut at its
    /// ends, and the corners there.
    fn over(&mut self, key: Key, range: [f64; 2]) -> (Vec<usize>, [usize; 2]) {
        let ends = range.map(|t| self.cut(key, t));
        let inside = |edge: &usize| {
            let e = &self.out.edges()[*edge];
            (range[0]..=range[1]).contains(&e.middle())
        };
        (
            self.edges[&key].iter().copied().filter(inside).collect(),
            ends,
        )
    }

    /// Moves a face that is no spline in the parts it stays in.
    fn parts(
        &mut self,
        i: usize,
        division: &Division,
        lives: &dyn Fn(usize) -> bool,
    ) -> Result<(), Refusal> {
        let solid = self.read.solid;
        let face = &solid.faces()[i];
        self.moved_edges(i, lives)?;
        let Division {
            strips,
            parted,
            stays,
        } = division;
        // What stands for each corner and each stretch. The edges come first: a
        // ring ends at corners of theirs.
        let mut corners: BTreeMap<usize, usize> = BTreeMap::new();
        let mut stands: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for (k, _) in stays {
            for u in parted.parts[*k].loops.iter().flatten() {
                let stretch = &parted.stretches[u.edge];
                if let Whole::Edge(edge) = stretch.of {
                    let key = self.key(edge, i, lives);
                    let (chain, ends) = self.over(key, stretch.range);
                    corners.extend(stretch.ends.into_iter().zip(ends));
                    stands.insert(u.edge, chain);
                }
            }
        }
        // The edges found first may have been cut again since.
        for (stretch, chain) in &mut stands {
            let own = &parted.stretches[*stretch];
            if let Whole::Edge(edge) = own.of {
                *chain = self.over(self.key(edge, i, lives), own.range).0;
            }
        }
        for (k, strip) in stays {
            let part = &parted.parts[*k];
            let surface = &strips.strips[*strip].surface;
            let mut points = Vec::new();
            let mut loops = Vec::new();
            for row in &part.loops {
                let mut next = Vec::new();
                let mut tip = None;
                for u in row {
                    let stretch = &parted.stretches[u.edge];
                    if let Whole::Line(line) = stretch.of
                        && !stands.contains_key(&u.edge)
                    {
                        let (mut line, pole) = strips.lines[line];
                        if let Some(p) = pole {
                            tip = Some(p);
                            continue;
                        }
                        // Where the surface closes on itself its two ends are
                        // one line.
                        let own = strips.strips[*strip].range[1 - line.way];
                        if line.at < own[0] - 1e-9 * (own[1] - own[0]) {
                            line.at = own[1];
                        }
                        let edge = self.line(surface, line, stretch.range, |own, t| {
                            let v = stretch.ends[t];
                            *corners.entry(v).or_insert(own)
                        })?;
                        stands.insert(u.edge, vec![edge]);
                    }
                    next.extend(along_chain(&stands[&u.edge], u.forward));
                }
                match tip {
                    // The ring round the face has become a point.
                    Some(p) if next.is_empty() => points.push(self.pole(p)),
                    _ => loops.push(next),
                }
            }
            for v in &part.points {
                match self.moved_tip(i, *v)? {
                    Tip::Point(p) => points.push(p),
                    Tip::Ring(ring) => loops.push(vec![ring]),
                }
            }
            let names = self.names_of(i);
            let own = self.push_face(Arc::clone(surface), face.same, loops, points, names, i);
            self.about[own] = self.around(i);
        }
        Ok(())
    }

    /// A stretch of a line of a moved surface. `corner` is given a new corner for
    /// each end, and gives the one that is there already.
    fn line(
        &mut self,
        surface: &Surface,
        line: Line,
        range: [f64; 2],
        mut corner: impl FnMut(usize, usize) -> usize,
    ) -> Result<usize, Refusal> {
        let none = || refuse("tolerant.geometry", "a moved face has no line there");
        let curve = surface.iso(line.way, line.at).ok_or_else(none)?;
        let ends = [0, 1].map(|k| {
            self.out.vertices_mut().push(Vertex {
                p: curve.point(range[k]),
                tol: 0.0,
            });
            corner(self.out.vertices().len() - 1, k)
        });
        Ok(self.push_edge(curve, range, ends))
    }

    /// An edge of the body moved with one of its faces.
    fn moved_edge(&self, edge: usize, face: usize) -> Result<Curve, Refusal> {
        let e = &self.read.solid.edges()[edge];
        let f = &self.read.solid.faces()[face];
        let shape = crate::outline::Shape::of(&f.surface);
        shifted(e, &[f], &|t| mul(outward_along(f, &shape, e, t), self.by))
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
        let centre = self.read.solid.vertices()[v].p;
        let step = 1e-3 * self.wall();
        let points: Vec<V> = laid
            .iter()
            .flat_map(|edge| {
                let e = &self.out.edges()[*edge];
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
        let faces = self.read.solid.faces().iter().enumerate();
        let out: Vec<V> = faces
            .filter(|(i, face)| {
                let mut uses = face.loops.iter().flatten();
                !self.kept[*i] && uses.any(|u| self.read.solid.edges()[u.edge].ends.contains(&v))
            })
            .map(|(_, face)| outward(face, centre))
            .collect();
        let mut nearest = false;
        // Between the arcs it is bounded by, however small a part of it that is.
        let arcs: Vec<V> = points
            .iter()
            .filter_map(|p| unit(sub(*p, centre)))
            .collect();
        let count = arcs.len();
        let pairs = (0..count).flat_map(|i| (i + 1..count).map(move |j| [i, j, j]));
        let threes = (0..count)
            .flat_map(|i| (i + 1..count).flat_map(move |j| (j + 1..count).map(move |k| [i, j, k])));
        let between = pairs.chain(threes).take(600).filter_map(|three| {
            let sum = three.iter().fold([0.0; 3], |sum, i| add(sum, arcs[*i]));
            unit(sum)
        });
        for way in unit(sum).into_iter().chain(round).chain(between) {
            // One that runs in an opening is in the body by no more than a
            // last digit, and the pipes that end there go on past it.
            if out.iter().any(|n| dot(*n, way).abs() < 1e-2) {
                continue;
            }
            let far = along(centre, way, self.wall() + step);
            // An edge or a face that leaves the vertex a hair off square to the
            // way is nearer by next to nothing, so all but the last digits count.
            // A loose corner may be off its edges by what it states.
            let loose = 2.0 * self.read.solid.vertices()[v].tol;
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
        for (i, face) in self.read.solid.faces().iter().enumerate() {
            let mut on = face.loops.iter().flatten();
            if face.points.contains(&v)
                || on.any(|u| self.read.solid.edges()[u.edge].ends.contains(&v))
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
        let ends = self.read.solid.edges().iter().flat_map(|e| {
            let at = |k: usize| (e.ends[k] == v).then(|| dist(e.curve.point(e.range[k]), centre));
            [at(0), at(1)].into_iter().flatten()
        });
        let ends = ends.fold(0.0, f64::max);
        self.loose[own] = 2.0 * self.astray(centre, &beside).max(ends);
        self.laid.extend(laid.iter().map(|edge| (*edge, own)));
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
            self.pipe(edge, round, lives, dec)?;
        }
        Ok(())
    }

    /// An edge of the body moved with one of its faces, the rail of a pipe about
    /// it.
    fn rail(
        &mut self,
        edge: usize,
        face: usize,
        lives: &dyn Fn(usize) -> bool,
    ) -> Result<Key, Refusal> {
        let key = self.key(edge, face, lives);
        if !self.edges.contains_key(&key) {
            let e = &self.read.solid.edges()[edge];
            let curve = self.moved_edge(edge, face)?;
            let ends = e.ends.map(|v| self.corner(face, v));
            let own = self.push_edge(curve, e.range, ends);
            self.edges.insert(key, vec![own]);
        }
        Ok(key)
    }

    /// The far corner of a wall's end about a vertex.
    fn outer_corner(&mut self, v: usize, p: V) -> usize {
        let near = |own: &usize| dist(self.out.vertices()[*own].p, p) <= JOINED;
        let found = self.outer.iter().find(|(w, own)| *w == v && near(own));
        if let Some((_, own)) = found {
            return *own;
        }
        self.out.vertices_mut().push(Vertex { p, tol: 0.0 });
        self.outer.push((v, self.out.vertices().len() - 1));
        self.out.vertices().len() - 1
    }

    /// The pipe about an edge, from one face's rail to the other's, or to
    /// `far` round where the other face is an opening.
    fn pipe(
        &mut self,
        edge: usize,
        far: Option<f64>,
        lives: &dyn Fn(usize) -> bool,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let read = self.read;
        let solid = read.solid;
        let e = &solid.edges()[edge];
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
        let shapes = [a, b].map(|f| crate::outline::Shape::of(&solid.faces()[f].surface));
        let section = |t: f64| -> Option<(V, V, V, f64)> {
            let (p, d) = (e.curve.point(t), e.curve.tangent(t)?);
            let n = outward_along(&solid.faces()[a], &shapes[0], e, t);
            let from = mul(n, way);
            let back = cross(if fa { d } else { mul(d, -1.0) }, n);
            let back = unit(along(back, from, -dot(back, from)))?;
            let round = match far {
                Some(far) => far,
                None => {
                    let m = mul(outward_along(&solid.faces()[b], &shapes[1], e, t), way);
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
        // as tightly as the pipe is wide. Of an arc the point that is most on the
        // inner side of the bend goes on least, and that is one of its ends or
        // where it comes to the way of the bend.
        let runs = |t: f64| -> Option<f64> {
            let step = 1e-4 * (high - low);
            let ends = [(t - step).max(low), (t + step).min(high)];
            let [before, after] = ends.map(|t| e.curve.tangent(t));
            // Over the way between the two, and not the speed at one place: a curve
            // may slow to a stand at its end, as one does that runs into a pole.
            let [from, to] = ends.map(|t| e.curve.point(t));
            let gone = dist(from, to);
            if gone <= 0.0 {
                return Some(1.0);
            }
            let bend = mul(sub(after?, before?), 1.0 / gone);
            let (_, from, back, round) = section(t)?;
            let (x, y) = (dot(bend, from), dot(bend, back));
            let along = |angle: f64| x * libm::cos(angle) + y * libm::sin(angle);
            let peak = libm::atan2(y, x);
            let inside = [peak - TAU, peak, peak + TAU]
                .iter()
                .any(|angle| *angle > round.min(0.0) && *angle < round.max(0.0));
            let most = if inside {
                x.hypot(y)
            } else {
                along(0.0).max(along(round))
            };
            Some(1.0 - r * most)
        };
        // The parts of the pipe that are sheets, each with the share of the way
        // round that it has.
        let mut row: Vec<(Surface, [f64; 2], [f64; 2])> = Vec::new();
        if let Some((f, big, own)) = round {
            let [x, y, z] = own.map(|x| x.expect("an angle"));
            // From the first to the last, through the middle.
            let y = x + libm::remainder(y - x, TAU);
            let z = y + libm::remainder(z - y, TAU);
            // What is past the axis has a nearer point of the edge across it.
            for ([from, to], axis) in turned::sides(big, r, [x.min(z), x.max(z)]) {
                let share = [from, to].map(|angle| (angle - x) / (z - x));
                let whole = Surface::Torus {
                    f,
                    major: big,
                    minor: r,
                };
                let surface = if r < 0.999 * big {
                    whole
                } else {
                    // A little on past the rails, and never past the axis.
                    let wide = |angle: f64| big + r * libm::cos(angle);
                    let mut range = [from, to];
                    for (k, end) in range.iter_mut().enumerate() {
                        let on = if k == 0 { *end - 0.05 } else { *end + 0.05 };
                        let mut steps = (0..=8).map(|i| *end + (on - *end) * f64::from(i) / 8.0);
                        if !axis[k] && steps.all(|angle| wide(angle) > FIT) {
                            *end = on;
                        }
                    }
                    turned::arc(&f, big, r, range)
                };
                let (mut share, mut ends) = (share, axis);
                if share[0] > share[1] {
                    share.reverse();
                    ends.reverse();
                }
                // Exactly the rail's where it ends on one.
                let share = [0, 1].map(|k| if ends[k] { share[k] } else { k as f64 });
                row.push((surface, share, e.range));
            }
        } else {
            // The least over the edge, by some places in each of its spans and
            // from there on down.
            let spans = match &*e.curve {
                Curve::Spline(s) => s.breaks(e.range),
                _ => vec![low, high],
            };
            let each = (32 / (spans.len() - 1)).max(8);
            let mut places: Vec<f64> = spans
                .windows(2)
                .flat_map(|w| {
                    let step = (w[1] - w[0]) / each as f64;
                    (0..each).map(move |k| w[0] + step * k as f64)
                })
                .collect();
            places.push(high);
            dec.charge_work(places.len() as u64)?;
            let told = places.iter().map(|t| runs(*t));
            let told: Vec<f64> = told.collect::<Option<_>>().ok_or_else(lost)?;
            let mut worst = (f64::INFINITY, low);
            for i in 0..places.len() {
                let [before, after] = [i.saturating_sub(1), (i + 1).min(places.len() - 1)];
                if told[i] > told[before] || told[i] > told[after] {
                    continue;
                }
                let (mut a, mut b) = (places[before], places[after]);
                if told[i] < worst.0 {
                    worst = (told[i], places[i]);
                }
                // One that is nowhere near folded is not looked at closer.
                if told[i] > 0.7 {
                    continue;
                }
                for _ in 0..40 {
                    let (c, d) = (b - 0.618_034 * (b - a), a + 0.618_034 * (b - a));
                    let [x, y] = [c, d].map(|t| runs(t).unwrap_or(f64::INFINITY));
                    if x.min(y) < worst.0 {
                        worst = if x < y { (x, c) } else { (y, d) };
                    }
                    if x < y {
                        b = d;
                    } else {
                        a = c;
                    }
                }
            }
            let (runs, tightest) = (worst.0, e.curve.point(worst.1));
            if runs <= 1e-3 {
                self.limits
                    .push((tight(tightest), Some(0.995 * r / (1.0 - runs))));
                return Ok(());
            }
            let (o, from, _, _) = section(low).ok_or_else(lost)?;
            let level = [0.0, 1.0].iter().all(|share| {
                let first = spoke(low, *share);
                some.iter().all(|t| match (first, spoke(*t, *share)) {
                    (Some(u), Some(v)) => dist(u, v) <= 1e-9,
                    _ => false,
                })
            });
            let surface = match &*e.curve {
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
                        &stops(e, &[&solid.faces()[a], &solid.faces()[b]]),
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
            };
            // An edge that comes back near itself has a pipe that runs into
            // itself. It is parted between the two places.
            let closed = [dist(e.curve.point(low), e.curve.point(high)) <= 1e-6, false];
            let pairs = match &surface {
                Surface::Patch(patch) => itself(patch, closed, ONE_PLACE * r, dec)?,
                _ => Vec::new(),
            };
            let mut gaps: Vec<[f64; 2]> = pairs
                .iter()
                .map(|[p, q]| if p[0][0] <= q[0][0] { [p, q] } else { [q, p] })
                .map(|[p, q]| [p[0][1], q[0][0]])
                .filter(|[from, to]| from < to)
                .collect();
            let mut stops = vec![low];
            stops.extend(between(&mut gaps));
            stops.push(high);
            for pair in stops.windows(2) {
                let own = [pair[0], pair[1]];
                let surface = match &surface {
                    Surface::Patch(patch) if stops.len() > 2 => {
                        let more = 0.02 * (own[1] - own[0]);
                        let wide = [(own[0] - more).max(low), (own[1] + more).min(high)];
                        Surface::Patch(patch.stretch(0, wide))
                    }
                    other => other.clone(),
                };
                row.push((surface, [0.0, 1.0], own));
            }
        }
        let name = match (
            solid.faces()[a].origins.first(),
            solid.faces()[b].origins.first(),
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
        let whole = row.len() == 1 || round.is_some();
        for (surface, share, range) in row {
            let half = 0.5 * (share[0] + share[1]);
            let middle = 0.5 * (range[0] + range[1]);
            let (u, p) = (
                spoke(middle, half).ok_or_else(lost)?,
                point(middle, half).ok_or_else(lost)?,
            );
            let same = dot(surface.foot(p, None).normal, u) * way > 0.0;
            // Each side is a rail, or a point of the axis.
            let near = if share[0] > 0.0 {
                Err(point(low, share[0]).ok_or_else(lost)?)
            } else {
                Ok(self.rail(edge, a, lives)?)
            };
            let other = if share[1] < 1.0 {
                Err(point(low, share[1]).ok_or_else(lost)?)
            } else if far.is_none() {
                Ok(self.rail(edge, b, lives)?)
            } else {
                let key = (edge, FAR);
                if !self.edges.contains_key(&key) {
                    let curve = shifted(e, &[&solid.faces()[a]], &|t| {
                        mul(spoke(t, 1.0).unwrap_or([0.0; 3]), r)
                    })?;
                    let ends = [0, 1].map(|k| {
                        let p = curve.point(e.range[k]);
                        self.outer_corner(e.ends[k], p)
                    });
                    let own = self.push_edge(curve, e.range, ends);
                    self.edges.insert(key, vec![own]);
                }
                Ok(key)
            };
            let sides = [near, other].map(|side| side.map_err(|p| self.pole(p)));
            // The edges of each side and its two corners. The pipe takes each
            // rail the other way than the face beside it.
            let ways = [!fa, fa];
            let runs = [0, 1].map(|k| match sides[k] {
                Ok(key) => {
                    let (chain, ends) = self.over(key, range);
                    (along_chain(&chain, ways[k]), ends)
                }
                Err(pole) => (Vec::new(), [pole; 2]),
            });
            let (loops, points) = if whole && e.ends[0] == e.ends[1] {
                let loops = runs.into_iter().map(|run| run.0);
                (
                    loops.filter(|run| !run.is_empty()).collect(),
                    sides.iter().filter_map(|side| side.err()).collect(),
                )
            } else {
                let last = usize::from(ways[0]);
                let ends = runs.each_ref().map(|run| run.1);
                let mut arc = |k: usize, back: bool| {
                    // The band comes to a point there, and no arc is between its sides.
                    if ends[0][k] == ends[1][k] {
                        return Ok(None);
                    }
                    // A cut between two parts of one pipe has no corner.
                    let own = (0..2).find(|end| e.range[*end].total_cmp(&range[k]).is_eq());
                    let v = own.map_or(usize::MAX, |end| e.ends[end]);
                    self.arc((v, range[k]), &section, ends.map(|own| own[k]), share, back)
                        .map(Some)
                };
                let (on, back) = (arc(last, false)?, arc(1 - last, true)?);
                let [(near, _), (other, _)] = runs;
                let row = near.into_iter().chain(on).chain(other).chain(back);
                (vec![row.collect()], Vec::new())
            };
            let own = self.push_face(Arc::new(surface), same, loops, points, names.clone(), a);
            self.about[own] = e.ends.into_iter().collect();
            self.loose[own] = some.iter().fold(0.0, |most: f64, t| {
                most.max(2.0 * self.astray(e.curve.point(*t), &[a, b]))
            });
        }
        Ok(())
    }

    /// The arc a pipe ends in at a corner of its edge, from its first side to its
    /// second or `back`, over a share of the way round. Two pipes that go on into each other share it.
    #[allow(clippy::type_complexity, clippy::too_many_arguments)]
    fn arc(
        &mut self,
        (v, t): (usize, f64),
        section: &dyn Fn(f64) -> Option<(V, V, V, f64)>,
        ends: [usize; 2],
        share: [f64; 2],
        back: bool,
    ) -> Result<Use, Refusal> {
        let r = self.wall();
        let way = if back { [ends[1], ends[0]] } else { ends };
        let (p, from, to, round) =
            section(t).ok_or_else(|| refuse("tolerant.geometry", "an edge has no direction"))?;
        let curve = Curve::circle(
            Frame {
                o: p,
                x: from,
                y: to,
                z: cross(from, to),
            },
            r,
        );
        let range = share.map(|share| share * round);
        let middle = curve.point(0.5 * (range[0] + range[1]));
        let found = self.arcs.iter_mut().find(|arc| {
            let own = &self.out.edges()[arc.edge];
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
                let edge = self.push_edge(curve, range, ends);
                self.arcs.push(End {
                    vertex: v,
                    edge,
                    uses: 1,
                });
                edge
            }
        };
        Ok(Use {
            edge,
            forward: self.out.edges()[edge].ends[0] == way[0],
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
            for own in self.edges.get(&(edge, kept)).into_iter().flatten() {
                in_open.insert(*own, open);
            }
            for v in solid.edges()[edge].ends {
                at_vertex.entry(v).or_insert(open);
            }
        }
        for arc in &self.arcs {
            if let (1, Some(open)) = (arc.uses, at_vertex.get(&arc.vertex)) {
                // Not where the pipe goes away from the opening, up from a step.
                let e = &self.out.edges()[arc.edge];
                let p = e.curve.point(e.middle());
                let mut pipes = self.out.faces().iter().filter_map(|f| {
                    let mut uses = f.loops.iter().flatten();
                    let u = uses.find(|u| u.edge == arc.edge)?;
                    let way = e.curve.tangent(e.middle())?;
                    Some(cross(
                        outward(f, p),
                        if u.forward { way } else { mul(way, -1.0) },
                    ))
                });
                let out = outward(&solid.faces()[*open], p);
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
        for face in 0..self.out.faces().len() {
            let rows = self.out.faces()[face].loops.clone();
            if !rows.iter().flatten().any(|u| in_open.contains_key(&u.edge)) {
                continue;
            }
            if let Surface::Patch(p) = &*self.out.faces()[face].surface {
                let longer = p.carried_on(4.0 * margin);
                self.out.faces_mut()[face].surface = Arc::new(Surface::Patch(longer));
            }
            let surface = Arc::clone(&self.out.faces()[face].surface);
            let onto = |p: V| surface.point(surface.foot(p, None).uv);
            let mut loops = Vec::new();
            for row in rows {
                let mut on: Vec<Option<Past>> = Vec::new();
                for u in &row {
                    let Some(open) = in_open.get(&u.edge).copied() else {
                        on.push(None);
                        continue;
                    };
                    let e = self.out.edges()[u.edge].clone();
                    let out = |p: V| outward(&solid.faces()[open], p);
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
                                self.out.vertices_mut().push(Vertex { p, tol: 0.0 });
                                let own = self.out.vertices().len() - 1;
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
                                let start = self.out.edges()[u.edge].ends[first];
                                let p = self.out.vertices()[start].p;
                                let p = along(p, before.out[turned], margin);
                                let p = onto(along(p, own.out[first], margin));
                                self.out.vertices_mut().push(Vertex { p, tol: 0.0 });
                                let corner = self.out.vertices().len() - 1;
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
            self.out.faces_mut()[face].loops = loops;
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
            let mut e = self.out.edges()[u.edge].clone();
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
                    let [p, q] = [from, to].map(|v| self.out.vertices()[v].p);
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
                self.out.edges_mut().push(e);
                out[i] = Some((self.out.edges().len() - 1, ends));
            }
        }
        out
    }

    /// The shortest edge on a surface between two corners.
    fn line_on(&mut self, onto: &dyn Fn(V) -> V, ends: [usize; 2]) -> Result<usize, Refusal> {
        let [p, q] = ends.map(|v| self.out.vertices()[v].p);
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

    /// Tells of the sheets that go on into each other whether they also cross:
    /// of those that share an edge, of those that together go once round a
    /// corner, and of a ball and the sheets over what its corner is on. Each
    /// such pair is proved to keep apart but for what it shares, or is cut like
    /// any other away from there.
    fn neighbours(&mut self, dec: &mut Decider) -> Result<(), Refusal> {
        let mut users: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); self.out.edges().len()];
        for (i, face) in self.out.faces().iter().enumerate() {
            for u in face.loops.iter().flatten() {
                users[u.edge].insert(i);
            }
        }
        for (edge, ball) in &self.laid {
            users[*edge].insert(*ball);
        }
        // The edges and the corners of each pair.
        let mut pairs: BTreeMap<(usize, usize), (Vec<usize>, BTreeSet<usize>)> = BTreeMap::new();
        let mut round: Vec<(BTreeSet<usize>, bool)> =
            vec![(BTreeSet::new(), true); self.out.vertices().len()];
        for (edge, (e, users)) in self.out.edges().iter().zip(&users).enumerate() {
            for a in users {
                for b in users.range(a + 1..) {
                    let own = pairs.entry((*a, *b)).or_default();
                    own.0.push(edge);
                    own.1.extend(e.ends);
                }
            }
            if users.is_empty() {
                continue;
            }
            for v in e.ends {
                round[v].0.extend(users);
                round[v].1 &= users.len() == 2;
            }
        }
        for (v, (faces, whole)) in round.iter().enumerate() {
            for a in faces.iter().filter(|_| *whole) {
                for b in faces.range(a + 1..) {
                    pairs.entry((*a, *b)).or_default().1.insert(v);
                }
            }
        }
        for ball in 0..self.out.faces().len() {
            let corner = self.about[ball].iter().next().copied();
            let (Some(corner), true) = (corner, self.out.faces()[ball].loops.is_empty()) else {
                continue;
            };
            if self.about[ball].len() != 1 {
                continue;
            }
            for (sheet, about) in self.about.iter().enumerate() {
                if sheet == ball || !about.contains(&corner) {
                    continue;
                }
                // The corners of the sheet that are on the ball.
                let surface = &self.out.faces()[ball].surface;
                let uses = self.out.faces()[sheet].loops.iter().flatten();
                let on = uses
                    .flat_map(|u| self.out.edges()[u.edge].ends)
                    .filter(|v| {
                        let v = &self.out.vertices()[*v];
                        surface.foot(v.p, None).signed.abs() <= 2.0 * JOINED + v.tol
                    });
                let pair = (sheet.min(ball), sheet.max(ball));
                pairs.entry(pair).or_default().1.extend(on);
            }
        }
        let out = std::mem::take(&mut self.out);
        let read = Read::new(&out, dec)?;
        for ((a, b), (edges, corners)) in pairs {
            if self.apart.contains(&(a, b)) {
                continue;
            }
            let known = Known {
                edges,
                corners: corners.iter().map(|v| out.vertices()[*v].p).collect(),
                open: None,
            };
            match crossing(&read, [a, b], known, dec)? {
                Some(known) => {
                    self.beside.insert((a, b), known);
                }
                None => {
                    self.apart.insert((a, b));
                }
            }
        }
        drop(read);
        self.out = out;
        Ok(())
    }
}

/// What is known of two sheets that go on into each other and may cross
/// elsewhere. `None` where they are proved not to.
fn crossing(
    read: &Read<'_>,
    faces: [usize; 2],
    mut known: Known,
    dec: &mut Decider,
) -> Result<Option<Known>, Refusal> {
    dec.charge_work(4)?;
    let [a, b] = faces.map(|face| &*read.solid.faces()[face].surface);
    let common = read.boxes[faces[0]]
        .grown(FIT)
        .overlap(&read.boxes[faces[1]].grown(FIT));
    if (0..3).any(|i| common.low[i] > common.high[i]) {
        return Ok(None);
    }
    let bounds = common.grown(1e-3 + 1e-3 * common.size());
    let turned = |s: &Surface| matches!(s, Surface::Patch(_) | Surface::Revolution { .. });
    if !turned(a) && !turned(b) && a.same_over(b, &bounds, JOINED) == Some(true) {
        // Two faces in one surface do not cross.
        return Ok(None);
    }
    if let Some(curves) = told(a, b, &bounds, dec)? {
        let along = |own: &Section| known.runs(read, &own.curve, own.range, &bounds);
        return Ok((!curves.iter().all(along)).then_some(known));
    }
    let left = open(read, faces, &known.edges, &known.corners, dec)?;
    if left[0].is_empty() {
        return Ok(None);
    }
    known.open = Some(left);
    Ok(Some(known))
}

/// Makes one corner of those that are no farther apart than what they state and
/// a touch, as a Boolean does with those of two bodies, and takes away an edge
/// of no length between two of them. A file may have either, and what goes round a
/// corner has to find all that is there. A turned face that is a cylinder, cone,
/// ball or ring is stated as one.
pub fn joined(solid: &mut Solid) {
    const NEAR: f64 = 1e-6;
    let (vertices, edges, faces) = solid.lists_mut();
    let all = &*vertices;
    let mut stands: Vec<usize> = (0..all.len()).collect();
    for i in 0..all.len() {
        let v = all[i];
        let one = |k: &usize| dist(all[*k].p, v.p) <= NEAR + all[*k].tol + v.tol;
        let found = (0..i).find(|k| stands[*k] == *k && one(k));
        stands[i] = found.unwrap_or(i);
    }
    let mut none = vec![false; edges.len()];
    for (e, none) in edges.iter_mut().zip(&mut none) {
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
            left.push(all[i]);
        }
    }
    for e in &mut *edges {
        e.ends = e.ends.map(|v| place[v]);
    }
    for face in &mut *faces {
        for row in &mut face.loops {
            row.retain(|u| !none[u.edge]);
        }
        face.loops.retain(|row| !row.is_empty());
        for v in &mut face.points {
            *v = place[stands[*v]];
        }
    }
    *vertices = left;
    for face in faces {
        as_plain(face, edges, false);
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
    restate(face, edges, surface);
    true
}

/// Gives a face the same surface in another form.
fn restate(face: &mut Face, edges: &[Edge], surface: Surface) {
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
}

/// Takes the seams out of a face that goes round its surface: the edges that
/// one of its loops uses twice.
pub(crate) fn open_seams(solid: &Solid, face: &mut Face) {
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
            let own = &solid.vertices()[v];
            if !used.contains(&v) && !points.contains(&v) && tip(own.p) <= 1e-6 + own.tol {
                points.push(v);
            }
        }
    }
    face.loops = loops;
    face.points = points;
}

/// The body with every turned face stated as one, and with no seam on the faces
/// that go round their surface. A seam bounds
/// nothing. Moved, it would lie on two borders of one surface that are the same
/// but for their last digits. One that ends at the tip of a cone leaves the tip.
pub fn unseamed(solid: &Solid) -> Solid {
    let mut out = solid.clone();
    for face in out.faces_mut() {
        if let Surface::Patch(patch) = &*face.surface
            && let Some(surface) = turned_from(patch)
        {
            restate(face, solid.edges(), surface);
        }
        let turned = as_plain(face, solid.edges(), true);
        let goes_round = match &*face.surface {
            Surface::Plane(_) => turned,
            Surface::Patch(p) => p.closed().contains(&true),
            _ => true,
        };
        if !goes_round {
            continue;
        }
        open_seams(solid, face);
    }
    out
}

/// The faces that some references name.
pub fn chosen(
    read: &Read<'_>,
    references: &[catallax_recipe::FaceRef],
) -> Result<BTreeSet<usize>, Refusal> {
    let solid = read.solid;
    let mut out = BTreeSet::new();
    for reference in references {
        let mut found: Vec<usize> = (0..solid.faces().len())
            .filter(|f| reference.matches_origins(&solid.faces()[*f].origins))
            .filter(|f| {
                reference.touching.iter().all(|pattern| {
                    let mut uses = solid.faces()[*f].loops.iter().flatten();
                    uses.any(|u| {
                        read.users[u.edge].iter().any(|(g, _)| {
                            g != f && solid.faces()[*g].origins.iter().any(|o| pattern.matches(o))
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
                .map(|k| (all.to_face(k, p), found[k]))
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
    use super::*;
    use crate::hole::drill::{DrillBand, solid};
    use crate::profile::Profile;

    /// A file may give a circle two radii a last digit apart, and turn it about
    /// an axis where it could say ring.
    #[test]
    fn a_turned_circle_is_a_ring_to_rounding() {
        let f = Frame::new([0.0; 3], [0.0, 0.0, 1.0], None).unwrap();
        let across = Frame::new([22.5, 0.0, 7.0], [0.0, 1.0, 0.0], None).unwrap();
        let turned = |a: f64, b: f64| Surface::Revolution {
            curve: Profile::from(Curve::Ellipse { f: across, a, b }),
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
            given: rod.faces(),
            kept: vec![true; rod.faces().len()],
            by,
            step: &step,
            keeps: false,
        };
        let kept = Kept {
            read: &read,
            faces: (0..rod.faces().len()).collect(),
            seeds: vec![OnceCell::new(); rod.faces().len()],
        };
        let sheets = rod.faces().len();
        let [hollow, _] = level(-2.0).solid(dec).unwrap();
        let mut judge = |by: f64, hollow: &Solid| {
            let sources: Vec<usize> = (0..hollow.faces().len()).collect();
            level(by)
                .agrees(&kept, hollow, &sources, sheets, dec)
                .map_err(|refusal| refusal.detail)
        };
        judge(-2.0, &hollow).unwrap();
        let why = judge(-2.01, &hollow).unwrap_err();
        assert!(why.contains("is off by -1.0e-2 mm"), "{why}");
        let mut short = hollow;
        short.faces_mut().pop();
        let why = judge(-2.0, &short).unwrap_err();
        assert!(why.contains("has no inner side"), "{why}");
    }
}
