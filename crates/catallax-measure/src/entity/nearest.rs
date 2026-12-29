//! The nearest place of two sets of edges and faces, in any position.
//!
//! One rule serves every kind of face. An edge or a face is a set of pieces, and
//! a piece gives a hull that holds it, places surely on it, and its halves (see
//! [`cell`]). The search takes the pair of pieces with the least bound, halves one
//! of them and goes on until the least open bound meets the distance of two
//! places found on the parts. This is the best-first form of interval global
//! optimization (E. Hansen and G. Walster, "Global Optimization Using Interval
//! Analysis", 2004) over hulls that are as thin as the square of their size (T.
//! Sederberg and T. Nishita, "Curve intersection using Bezier clipping", 1990).
//!
//! The nearest place lies inside a face, inside an edge or at a corner, so edges
//! and faces are searched each on their own:
//!
//! - A piece of a face counts only inside the face, and only where the shortest
//!   way may be square to it. Beyond the face, and where the way leans, an edge
//!   is nearer. Two flat faces are therefore never compared.
//! - Against a flat or round face the other part's pieces are measured to the
//!   whole surface, which has the distance in closed form (see [`carrier`]).
//!   A piece counts there only where its nearest places lie in the face.
//!
//! What is equally near all along a line or an area ends at once: parallel
//! planes and lines by their hulls, round parts on one axis by their radii.
//!
//! Everything runs in machine intervals rounded outward, so both ends of the
//! answer hold for the exact parts. Where the parts cross, or where a face cannot
//! be told from the rest of its surface, the lower end is smaller, and never too
//! large.

use crate::Accuracy;
use catallax_intersect::{CurveForm, curve_form, trace};
use catallax_numbers::{Decider, Interval, Rational, Real, Refusal};
use catallax_shapes::{
    BSplineCurve, Circle, ConicArc, Curve, Ellipse, Line, Point3, SplineBoundary, SplineSupport,
    Surface, Vector3,
};
use catallax_topology::{
    BodyId, Edge, EdgeId, FaceId, Loop, Model, RationalPatchFace, Sense, VertexId,
};
use std::{
    cell::{OnceCell, RefCell},
    cmp::Ordering,
    collections::{BTreeMap, BTreeSet, BinaryHeap},
    rc::Rc,
};

mod carrier;
mod cell;
mod depth;
mod poly;
mod trim;
mod wall;

use carrier::{Carrier, Frame, Shape};
use cell::{
    Axis, Cell, Net, P3, Traced, Weighted, bounds, boxes_apart, cross, dot, fdot, fminus,
    hulls_apart, length, minus, place, plus, point, read, root, solve, span, spans, take_work,
    times, unit, vector, weighted, work,
};
use trim::{Edges, Known, Trim, Where};

pub(crate) use depth::Depth;

/// Pairs of pieces one search may look at.
const CELLS: usize = 20_000;
/// Halvings of a pair with a face whose edges cannot be placed.
const LEVELS: u32 = 40;
/// Pairs of edges and faces named as open at the end.
const OPEN: usize = 256;

pub(super) type Box3 = [[f64; 2]; 3];

/// An edge, a face or a corner that stands alone, such as the tip of a cone.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
pub(super) enum What {
    Vertex(VertexId),
    Edge(EdgeId),
    Face(FaceId),
}

/// Bounds of the least distance and where it is.
#[derive(Clone, Debug)]
pub(super) struct Nearest {
    pub(super) lo: f64,
    pub(super) hi: f64,
    /// Where the upper end was found, and whether as the distance from a place
    /// of one to the whole surface of the other.
    pub(super) at: Option<([What; 2], Option<usize>)>,
    /// Every pair that may come below the upper end, or nothing for too many.
    pub(super) open: Option<Vec<[What; 2]>>,
    /// A box round each side.
    pub(super) boxes: [Box3; 2],
}

const NOWHERE: Box3 = [[f64::INFINITY, f64::NEG_INFINITY]; 3];
const ANYWHERE: Box3 = [[f64::NEG_INFINITY, f64::INFINITY]; 3];

fn joined(a: &Box3, b: &Box3) -> Box3 {
    [0, 1, 2].map(|k| [a[k][0].min(b[k][0]), a[k][1].max(b[k][1])])
}
fn held(cells: &[Cell]) -> Box3 {
    cells
        .iter()
        .map(|cell| bounds(cell.hull()))
        .fold(NOWHERE, |a, b| joined(&a, &b))
}

struct Thing {
    what: What,
    bounds: Box3,
    flat: bool,
    cells: OnceCell<Option<Rc<Vec<Cell>>>>,
    surface: OnceCell<Option<Carrier>>,
    trim: OnceCell<Trim>,
}

struct Branch {
    bounds: Box3,
    below: Result<usize, [usize; 2]>,
}

/// One side of the question.
struct Side<'a> {
    model: &'a Model,
    scratch: &'a RefCell<Option<Model>>,
    things: Vec<Thing>,
    index: BTreeMap<What, usize>,
    tree: Vec<Branch>,
}

/// The unit circle's quarters from one place to another, counter-clockwise, as
/// rational quadratic controls (x, y, weight). Nothing where the ends are too
/// close to tell a short arc from a whole turn.
fn quarters(ends: Option<[[Interval; 2]; 2]>) -> Option<Vec<[[Interval; 3]; 3]>> {
    let one = point(1.0);
    let zero = point(0.0);
    let quarter = |[x, y]: [Interval; 2]| [-y, x];
    let (start, sweep, last) = match ends {
        None => ([one, zero], std::f64::consts::TAU, None),
        Some([a, b]) => {
            let angle = |p: [Interval; 2]| p[1].mid().atan2(p[0].mid());
            let sweep = (angle(b) - angle(a)).rem_euclid(std::f64::consts::TAU);
            if !(1e-9..=std::f64::consts::TAU - 1e-9).contains(&sweep) {
                return None;
            }
            (a, sweep, Some(b))
        }
    };
    let whole = ((sweep - 1e-6) / std::f64::consts::FRAC_PI_2)
        .floor()
        .max(0.0) as usize;
    let count = if last.is_none() { 4 } else { whole + 1 };
    let mut out = Vec::with_capacity(count);
    let mut from = start;
    for i in 0..count {
        let to = match last {
            Some(end) if i + 1 == count => end,
            _ => quarter(from),
        };
        let sum = one + from[0] * to[0] + from[1] * to[1];
        if sum.lo() <= 0.5 {
            return None;
        }
        out.push([
            [from[0], from[1], one],
            [
                (from[0] + to[0]) / sum,
                (from[1] + to[1]) / sum,
                root(sum * point(0.5)),
            ],
            [to[0], to[1], one],
        ]);
        from = to;
    }
    Some(out)
}

/// An ellipse or a circle with its plane frame.
struct Round {
    frame: Frame,
    axes: [Interval; 2],
}

impl Round {
    /// The arc between two places, or all of it.
    fn arc(&self, ends: Option<[P3; 2]>) -> Option<Vec<Net>> {
        let turned = ends.map(|ends| {
            ends.map(|p| {
                let p = self.frame.local(&p);
                [p[0] / self.axes[0], p[1] / self.axes[1]]
            })
        });
        let rows = quarters(turned)?;
        let last = rows.len() - 1;
        let mut nets = Vec::with_capacity(rows.len());
        for (i, row) in rows.into_iter().enumerate() {
            let controls = row
                .iter()
                .map(|[x, y, w]| {
                    let at = [*x * self.axes[0], *y * self.axes[1], point(0.0)];
                    weighted(&self.frame.world(at), *w)
                })
                .collect();
            let net = Net::new(controls, [3, 1])?;
            nets.push(match ends {
                Some([a, b]) => net.ending([(i == 0).then_some(a), (i == last).then_some(b)]),
                None => net,
            });
        }
        Some(nets)
    }
}

impl Round {
    /// How far any place of a curve is from the conic at most. In units of the
    /// axes the conic is where x^2 + y^2 = 1, and times the squared weight the
    /// difference is a polynomial whose coefficients bound it.
    fn off(&self, net: &Net) -> Option<f64> {
        let (places, weights) = (net.hull(), net.weights());
        let n = places.len() - 1;
        let choose = |n: usize, k: usize| {
            (0..k)
                .fold(1.0_f64, |c, i| c * (n - i) as f64 / (i + 1) as f64)
                .round()
        };
        let local: Vec<P3> = places
            .iter()
            .map(|p| {
                let [x, y, z] = self.frame.local(p);
                [x / self.axes[0], y / self.axes[1], z]
            })
            .collect();
        let mut wide = 0.0_f64;
        for k in 0..=2 * n {
            let mut sum = point(0.0);
            for i in k.saturating_sub(n)..=k.min(n) {
                let (a, b) = (&local[i], &local[k - i]);
                let share = point(choose(n, i) * choose(n, k - i)) / point(choose(2 * n, k));
                let gap = a[0] * b[0] + a[1] * b[1] - point(1.0);
                sum = sum + gap * weights[i] * weights[k - i] * share;
            }
            wide = wide.max(cell::size(sum).hi());
        }
        let least = weights.iter().fold(f64::INFINITY, |m, w| m.min(w.lo()));
        let long = self.axes[0].hi().max(self.axes[1].hi());
        let round = (point(wide) / point(least).square() * point(long)).hi();
        let up = local
            .iter()
            .fold(0.0_f64, |m, p| m.max(cell::size(p[2]).hi()));
        let off = (point(round) + point(up)).hi();
        off.is_finite().then_some(off)
    }
}

/// The surface made by turning a meridian, given as rows of (radius, height,
/// weight), about the third axis of a frame.
fn turned(frame: &Frame, rows: &[Vec<[Interval; 3]>]) -> Option<Vec<Net>> {
    let axis = Rc::new(Axis {
        at: frame.at,
        way: frame.axes[2],
    });
    let mut nets = Vec::new();
    for quarter in quarters(None)? {
        for row in rows {
            let mut controls: Vec<Weighted> = Vec::with_capacity(3 * row.len());
            for [x, y, w] in &quarter {
                for [out, up, weight] in row {
                    let at = frame.world([*x * *out, *y * *out, *up]);
                    controls.push(weighted(&at, *w * *weight));
                }
            }
            nets.push(Net::new(controls, [3, row.len()])?.about(&axis));
        }
    }
    Some(nets)
}

/// The quarters of a circle in the meridian plane.
fn meridian(
    out: Interval,
    radius: Interval,
    count: std::ops::Range<usize>,
) -> Vec<Vec<[Interval; 3]>> {
    let all = quarters(None).expect("a whole turn has quarters");
    all.into_iter()
        .enumerate()
        .filter(|(i, _)| count.contains(i))
        .map(|(_, row)| {
            row.iter()
                .map(|[x, y, w]| [out + radius * *x, radius * *y, *w])
                .collect()
        })
        .collect()
}

fn homogeneous(p: &Point3, weight: &Real, dec: &mut Decider) -> Weighted {
    weighted(&place(p, dec), read(weight, dec))
}

/// The Bezier pieces of a spline between two of its places in natural order, or
/// all of it. Nothing where the ends cannot be found for sure.
fn spline(curve: &BSplineCurve, ends: Option<[P3; 2]>, dec: &mut Decider) -> Option<Vec<Cell>> {
    let row: Vec<Weighted> = (0..curve.control_count())
        .map(|i| homogeneous(curve.control(i), curve.weight(i), dec))
        .collect();
    let nets: Vec<Net> = spans(curve.degree(), curve.knots(), &row)
        .into_iter()
        .map(|span| {
            let n = span.len();
            Net::new(span, [n, 1])
        })
        .collect::<Option<_>>()?;
    let Some(ends) = ends else {
        return Some(nets.into_iter().map(Cell::Net).collect());
    };
    let whole = [nets.first()?, nets.last()?].map(|net| Cell::Net(net.clone()).ends());
    let same = |a: &P3, b: &P3| (0..3).all(|k| a[k].lo() <= b[k].hi() && b[k].lo() <= a[k].hi());
    if same(&ends[0], &whole[0][0]) && same(&ends[1], &whole[1][1]) {
        return Some(nets.into_iter().map(Cell::Net).collect());
    }
    // A place along the chord names one place of the curve where every step of
    // the controls goes forward along it.
    let chord = minus(&whole[1][1], &whole[0][0]);
    let forward = nets.iter().all(|net| {
        Cell::Net(net.clone())
            .slopes()
            .iter()
            .all(|slope| dot(slope, &chord).lo() > 0.0)
    });
    if !forward {
        return None;
    }
    let along = |p: &P3| dot(&minus(p, &whole[0][0]), &chord);
    let found = ends.map(|end| {
        let target = along(&end);
        let (at, net) = nets.iter().enumerate().find(|(i, net)| {
            *i + 1 == nets.len()
                || along(&Cell::Net((*net).clone()).ends()[1]).mid() >= target.mid()
        })?;
        let cell = Cell::Net(net.clone());
        let value = |t: f64| cell.on([t, 0.0], dec).map(|p| along(&p));
        let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
        for _ in 0..60 {
            let half = (lo + hi) / 2.0;
            if value(half)?.mid() < target.mid() {
                lo = half;
            } else {
                hi = half;
            }
        }
        // A range that surely holds the end.
        let mut room = 1e-15;
        while room < 1e-9 {
            let range = [(lo - room).max(0.0), (hi + room).min(1.0)];
            let before = range[0] <= 0.0 || value(range[0])?.hi() < target.lo();
            let after = range[1] >= 1.0 || value(range[1])?.lo() > target.hi();
            if before && after {
                return Some((at, span(range[0], range[1])));
            }
            room *= 4.0;
        }
        None
    });
    let [Some((first, from)), Some((last, to))] = found else {
        return None;
    };
    if first > last || first == last && from.hi() >= to.lo() {
        return None;
    }
    let mut cells = Vec::with_capacity(last - first + 1);
    for (i, net) in nets.into_iter().enumerate().take(last + 1).skip(first) {
        let from = if i == first { from } else { point(0.0) };
        let to = if i == last { to } else { point(1.0) };
        if i != first && to.hi() <= 1e-12 || i != last && from.lo() >= 1.0 - 1e-12 {
            continue;
        }
        let part = if i == first || i == last {
            net.between(from, to)?
        } else {
            net
        };
        cells.push(Cell::Net(part.ending([
            (i == first).then_some(ends[0]),
            (i == last).then_some(ends[1]),
        ])));
    }
    Some(cells)
}

/// The pieces of a circle or an ellipse between two places, or of all of it.
fn conic(
    (centre, normal, way): (&Point3, &Vector3, &Vector3),
    squares: [&Real; 2],
    circle: bool,
    ends: Option<[P3; 2]>,
    dec: &mut Decider,
) -> Option<Vec<Cell>> {
    let round = Round {
        frame: Frame::new(centre, normal, way, dec)?,
        axes: squares.map(|x| root(read(x, dec))),
    };
    if round.axes.iter().any(|x| x.lo() <= 0.0) {
        return None;
    }
    let axis = Rc::new(Axis {
        at: round.frame.at,
        way: round.frame.axes[2],
    });
    let arc = round.arc(ends)?.into_iter();
    Some(
        arc.map(|net| Cell::Net(if circle { net.about(&axis) } else { net }))
            .collect(),
    )
}

/// The ends of an edge in its curve's natural order.
fn natural(model: &Model, edge: &Edge, dec: &mut Decider) -> Option<[P3; 2]> {
    let (a, b) = if edge.sense == Sense::Same {
        (edge.start?, edge.end?)
    } else {
        (edge.end?, edge.start?)
    };
    Some([a, b].map(|v| place(&model.geom().position(model.vertex(v).point), dec)))
}

/// How well the centre and axes of a conic have to say where an edge on it runs,
/// in millimetres.
const FOLLOWED: f64 = 1e-9;

/// The piece of a circle or an ellipse that an edge runs over, from the edge's
/// own ends, where the centre and axes are too large to find it from.
fn far_part(model: &Model, edge: &Edge, curve: &Curve, dec: &mut Decider) -> Option<Vec<Cell>> {
    let mut ends = [edge.start?, edge.end?];
    if ends[0] == ends[1] {
        return None;
    }
    if edge.sense != Sense::Same {
        ends.reverse();
    }
    let [a, b] = ends.map(|v| model.geom().position(model.vertex(v).point));
    let arc = ConicArc::beyond_binary64(curve, [&a, &b], FOLLOWED, dec).ok()??;
    let weight = read(&arc.weight(), dec);
    let one = point(1.0);
    let controls = vec![
        weighted(&place(&a, dec), one),
        weighted(&place(&arc.corner(), dec), weight),
        weighted(&place(&b, dec), one),
    ];
    Some(vec![Cell::Net(Net::new(controls, [3, 1])?)])
}

/// The pieces of an edge with a line, a conic or a spline for its curve.
/// Nothing for any other curve.
fn edge_cells(model: &Model, edge: &Edge, dec: &mut Decider) -> Option<Vec<Cell>> {
    let ends = natural(model, edge, dec);
    let part = ends.filter(|_| edge.start != edge.end);
    let formed;
    let curve = match model.geom().curve(edge.curve) {
        Curve::Intersection(_) => {
            formed = match curve_form(model.geom(), edge.curve, dec).ok()? {
                CurveForm::Line { origin, dir } => Curve::Line(Line { origin, dir }),
                CurveForm::Circle {
                    center,
                    normal,
                    radius_sq,
                    ref_dir,
                } => Curve::Circle(Circle {
                    center,
                    normal,
                    radius_sq,
                    ref_dir,
                }),
                CurveForm::Ellipse {
                    center,
                    normal,
                    major_dir,
                    major_sq,
                    minor_sq,
                } => Curve::Ellipse(Ellipse {
                    center,
                    normal,
                    major_dir,
                    major_sq,
                    minor_sq,
                }),
                _ => return None,
            };
            &formed
        }
        curve => curve,
    };
    if let Some(cells) = far_part(model, edge, curve, dec) {
        return Some(cells);
    }
    match curve {
        Curve::Line(_) => {
            let [a, b] = ends?;
            Some(vec![Cell::Net(Net::segment(a, b))])
        }
        Curve::Circle(c) => {
            let squares = [&c.radius_sq, &c.radius_sq];
            conic((&c.center, &c.normal, &c.ref_dir), squares, true, part, dec)
        }
        Curve::Ellipse(c) => {
            let squares = [&c.major_sq, &c.minor_sq];
            conic(
                (&c.center, &c.normal, &c.major_dir),
                squares,
                false,
                part,
                dec,
            )
        }
        Curve::BSpline(c) => spline(c, part, dec),
        _ => None,
    }
}

/// The spans of a spline surface's four sides, first and last along each
/// parameter.
fn sides(support: &SplineSupport, dec: &mut Decider) -> Option<[[Vec<Net>; 2]; 2]> {
    let surface = support.carrier();
    let [n, m] = surface.control_count();
    let mut side = |axis: usize, last: bool| -> Option<Vec<Net>> {
        let row: Vec<Weighted> = (0..[m, n][axis])
            .map(|i| {
                let k = match (axis, last) {
                    (0, false) => i,
                    (0, true) => (n - 1) * m + i,
                    (_, false) => i * m,
                    (_, true) => i * m + m - 1,
                };
                homogeneous(&surface.controls()[k], &surface.weights()[k], dec)
            })
            .collect();
        spans(surface.degrees()[1 - axis], surface.knots()[1 - axis], &row)
            .into_iter()
            .map(|span| {
                let count = span.len();
                Net::new(span, [count, 1])
            })
            .collect()
    };
    Some([
        [side(0, false)?, side(0, true)?],
        [side(1, false)?, side(1, true)?],
    ])
}

/// Whether each span of a knot row begins and ends where the row may turn a
/// corner: at a knot as often as the degree. The row's own ends are not told.
fn corners_of(degree: usize, knots: &[Rational]) -> Vec<[bool; 2]> {
    let turns = |k: &Rational| knots.iter().filter(|x| *x == k).count() >= degree;
    let n = knots.len() - degree - 1;
    let mut out: Vec<[bool; 2]> = (degree..n)
        .filter(|&k| knots[k] != knots[k + 1])
        .map(|k| [turns(&knots[k]), turns(&knots[k + 1])])
        .collect();
    if let Some(first) = out.first_mut() {
        first[0] = false;
    }
    if let Some(last) = out.last_mut() {
        last[1] = false;
    }
    out
}

/// The Bezier patches of a spline surface, of which the face has an edge at the
/// sides named.
fn patches(support: &SplineSupport, edges: [[bool; 2]; 2], dec: &mut Decider) -> Option<Vec<Cell>> {
    let surface = support.carrier();
    let [n, m] = surface.control_count();
    let [p, q] = surface.degrees();
    let [us, vs] = surface.knots();
    let row = |i: usize, dec: &mut Decider| -> Vec<Weighted> {
        (0..m)
            .map(|j| {
                let k = i * m + j;
                homogeneous(&surface.controls()[k], &surface.weights()[k], dec)
            })
            .collect()
    };
    // First every row of controls along the second parameter, then the columns.
    let rows: Vec<Vec<Vec<Weighted>>> = (0..n).map(|i| spans(q, vs, &row(i, dec))).collect();
    let turns = [corners_of(p, us), corners_of(q, vs)];
    let mut cells = Vec::new();
    for across in 0..rows.first()?.len() {
        let columns: Vec<Vec<Vec<Weighted>>> = (0..=q)
            .map(|j| {
                let column: Vec<Weighted> = rows.iter().map(|r| r[across][j]).collect();
                spans(p, us, &column)
            })
            .collect();
        for along in 0..columns[0].len() {
            let controls = (0..=p)
                .flat_map(|i| columns.iter().map(move |c| c[along][i]))
                .collect();
            let mut sharp = [turns[0][along], turns[1][across]];
            for (axis, (at, count)) in [(along, turns[0].len()), (across, turns[1].len())]
                .into_iter()
                .enumerate()
            {
                sharp[axis][0] |= at == 0 && !edges[axis][0];
                sharp[axis][1] |= at + 1 == count && !edges[axis][1];
            }
            let net = Net::new(controls, [p + 1, q + 1])?;
            cells.push(Cell::Net(net.with_sharp(sharp)));
        }
    }
    Some(cells)
}

/// The box of a face from its exact extrema, as wide as space where it has none.
fn exact_box(model: &Model, face: FaceId, dec: &mut Decider) -> Box3 {
    let accuracy = Accuracy {
        relative: Rational::zero(),
        absolute: Rational::from_ratio(1, 1_000_000).expect("nonzero"),
    };
    match crate::face_bounding_box(model, face, &accuracy, dec) {
        Ok(found) if found.marks.is_empty() => [0, 1, 2].map(|k| {
            [
                Interval::from_rational(&found.value.min[k]).lo(),
                Interval::from_rational(&found.value.max[k]).hi(),
            ]
        }),
        _ => ANYWHERE,
    }
}

impl<'a> Side<'a> {
    fn new(
        model: &'a Model,
        scratch: &'a RefCell<Option<Model>>,
        (edges, faces): (&[EdgeId], &[FaceId]),
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let mut side = Self {
            model,
            scratch,
            things: Vec::with_capacity(edges.len() + faces.len()),
            index: BTreeMap::new(),
            tree: Vec::new(),
        };
        let mut odd = Vec::new();
        for &edge in edges {
            let cells = edge_cells(model, model.edge(edge), dec);
            let at = side.add(
                What::Edge(edge),
                cells.as_deref().map_or(ANYWHERE, held),
                false,
            );
            match cells {
                Some(cells) => {
                    let _ = side.things[at].cells.set(Some(Rc::new(cells)));
                }
                None => odd.push(at),
            }
        }
        dec.check_deadline()?;
        for &face in faces {
            for lp in &model.face(face).loops {
                if let Loop::Vertex(v) = model.loop_(*lp)
                    && !side.index.contains_key(&What::Vertex(*v))
                {
                    let p = place(&model.geom().position(model.vertex(*v).point), dec);
                    let at = side.add(What::Vertex(*v), bounds(&[p]), false);
                    let cells = Rc::new(vec![Cell::Net(Net::single(p))]);
                    let _ = side.things[at].cells.set(Some(cells));
                }
            }
        }
        // An edge without a closed form lies in the boxes of its faces.
        for &face in faces {
            let around: Vec<usize> = side.around(face).map(|(at, _)| at).collect();
            let flat = matches!(
                model.geom().surface(model.face(face).surface),
                Surface::Plane(_)
            );
            let strange = around.iter().any(|at| odd.contains(at));
            let bounds = if strange {
                exact_box(model, face, dec)
            } else if flat {
                around
                    .iter()
                    .fold(NOWHERE, |b, &at| joined(&b, &side.things[at].bounds))
            } else {
                ANYWHERE
            };
            if strange {
                for at in around.into_iter().filter(|at| odd.contains(at)) {
                    let old = side.things[at].bounds;
                    side.things[at].bounds = [0, 1, 2]
                        .map(|k| [old[k][0].max(bounds[k][0]), old[k][1].min(bounds[k][1])]);
                }
            }
            let at = side.add(What::Face(face), bounds, flat);
            if !flat && !strange {
                let found = side
                    .cells(at, None, dec)
                    .map_or_else(|| exact_box(model, face, dec), |cells| held(&cells));
                side.things[at].bounds = found;
            }
        }
        dec.check_deadline()?;
        let mut all: Vec<usize> = (0..side.things.len()).collect();
        if !all.is_empty() {
            side.grow(&mut all);
        }
        Ok(side)
    }

    fn add(&mut self, what: What, bounds: Box3, flat: bool) -> usize {
        self.things.push(Thing {
            what,
            bounds,
            flat,
            cells: OnceCell::new(),
            surface: OnceCell::new(),
            trim: OnceCell::new(),
        });
        self.index.insert(what, self.things.len() - 1);
        self.things.len() - 1
    }

    /// A box tree over some things, split at the middle of the widest way.
    fn grow(&mut self, all: &mut [usize]) -> usize {
        let bounds = all
            .iter()
            .fold(NOWHERE, |b, &at| joined(&b, &self.things[at].bounds));
        let below = if let [one] = all {
            Ok(*one)
        } else {
            let middle = |at: usize, k: usize| {
                let [lo, hi] = self.things[at].bounds[k];
                let mid = lo / 2.0 + hi / 2.0;
                if mid.is_nan() { 0.0 } else { mid }
            };
            let wide = |k: usize| {
                let (lo, hi) = all
                    .iter()
                    .fold((f64::INFINITY, f64::NEG_INFINITY), |r, &at| {
                        let m = middle(at, k);
                        (r.0.min(m), r.1.max(m))
                    });
                hi - lo
            };
            let k = (0..3)
                .max_by(|&i, &j| wide(i).total_cmp(&wide(j)))
                .expect("three axes");
            all.sort_by(|&i, &j| middle(i, k).total_cmp(&middle(j, k)).then(i.cmp(&j)));
            let (low, high) = all.split_at_mut(all.len() / 2);
            Err([self.grow(low), self.grow(high)])
        };
        self.tree.push(Branch { bounds, below });
        self.tree.len() - 1
    }

    /// The edges of a face that part it from the rest of its surface, with
    /// their numbers. A seam has the face on both sides.
    fn around(&self, face: FaceId) -> impl Iterator<Item = (usize, EdgeId)> + '_ {
        let mut uses: BTreeMap<EdgeId, usize> = BTreeMap::new();
        for lp in &self.model.face(face).loops {
            if let Loop::Coedges(coedges) = self.model.loop_(*lp) {
                for coedge in coedges {
                    *uses.entry(self.model.coedge(*coedge).edge).or_default() += 1;
                }
            }
        }
        uses.into_iter()
            .filter(|(_, uses)| *uses == 1)
            .filter_map(|(edge, _)| Some((*self.index.get(&What::Edge(edge))?, edge)))
    }

    fn support(&self, face: FaceId) -> &'a Surface {
        self.model.geom().surface(self.model.face(face).surface)
    }

    /// The whole surface of a flat or round face.
    fn surface(&self, at: usize, dec: &mut Decider) -> Option<&Carrier> {
        let What::Face(face) = self.things[at].what else {
            return None;
        };
        self.things[at]
            .surface
            .get_or_init(|| Carrier::of(self.support(face), dec))
            .as_ref()
    }

    /// The face as part of its surface. Everything counts for an edge.
    fn trim(&self, at: usize, dec: &mut Decider) -> &Trim {
        self.things[at]
            .trim
            .get_or_init(|| match self.things[at].what {
                What::Face(face) => self.trim_of(face, dec),
                _ => Trim::Whole(0.0),
            })
    }

    fn trim_of(&self, face: FaceId, dec: &mut Decider) -> Trim {
        let surface = self.support(face);
        if let Surface::BSpline(support) = surface
            && !matches!(support, SplineSupport::BezierExtrusion(_))
        {
            return self
                .filled(face, support, dec)
                .map_or(Trim::Unknown, |(_, rim)| Trim::Whole(rim));
        }
        let mut edges = Vec::new();
        for (at, _) in self.around(face) {
            let Some(cells) = self.cells(at, None, dec) else {
                return Trim::Unknown;
            };
            edges.extend(cells.iter().cloned());
        }
        let Some(mut chart) = Carrier::chart(surface, dec) else {
            return Trim::Unknown;
        };
        if edges.is_empty() {
            return match chart.shape {
                Shape::Sphere(_) | Shape::Torus(..) => Trim::Whole(0.0),
                _ => Trim::Unknown,
            };
        }
        let known = match chart.shape {
            Shape::Sphere(_) | Shape::Torus(..) => {
                let Some(inner) = self.inner(face, dec) else {
                    return Trim::Unknown;
                };
                if matches!(chart.shape, Shape::Torus(..)) {
                    let held = chart.cover(&Cell::Net(Net::single(inner)));
                    Known::In(held.map(|[lo, hi]| (lo + hi) / 2.0))
                } else {
                    // The chart ends at the place in the face.
                    let up = unit(&minus(&inner, &chart.frame.at));
                    let Some(frame) = up.and_then(|up| Frame::about(chart.frame.at, up)) else {
                        return Trim::Unknown;
                    };
                    chart.frame = frame;
                    Known::EndIn
                }
            }
            _ => Known::FarOut,
        };
        Trim::Edges(Box::new(Edges::new(chart, &edges, known)))
    }

    /// An exact place in a face.
    fn inner(&self, face: FaceId, dec: &mut Decider) -> Option<P3> {
        let mut scratch = self.scratch.borrow_mut();
        let model = scratch.get_or_insert_with(|| self.model.clone());
        let found = catallax_boolean::face_point(model, face, dec).ok()?;
        Some(place(&found.value, dec))
    }

    /// Whether a spline face is the whole of its patch: every edge follows a side
    /// of the patch, so the face has no edge inside it. The answer is the sides
    /// that have an edge, first and last along each parameter, and how far an
    /// edge may be from its side. An edge may be stored as any curve: a full
    /// turn has plain circles at its ends, and no edge where it closes.
    fn filled(
        &self,
        face: FaceId,
        support: &SplineSupport,
        dec: &mut Decider,
    ) -> Option<([[bool; 2]; 2], f64)> {
        if matches!(support, SplineSupport::RationalPatch(_)) {
            let whole = RationalPatchFace::of_face(self.model, face, dec);
            return matches!(whole, Ok(Some(_))).then_some(([[true; 2]; 2], 0.0));
        }
        let names = [
            [SplineBoundary::UMin, SplineBoundary::UMax],
            [SplineBoundary::VMin, SplineBoundary::VMax],
        ];
        let mut rows: Option<[[Vec<Net>; 2]; 2]> = None;
        let mut used = [[false; 2]; 2];
        let mut rim = 0.0_f64;
        for (at, edge) in self.around(face) {
            let curve = self.model.geom().curve(self.model.edge(edge).curve);
            let mut found = None;
            for (axis, end) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
                if let Curve::BSpline(curve) = curve
                    && curve.is_boundary_of(support.carrier(), names[axis][end])
                {
                    found = Some((axis, end, 0.0));
                }
            }
            if found.is_none() {
                if rows.is_none() {
                    rows = Some(sides(support, dec)?);
                }
                let rows = rows.as_ref().expect("just read");
                for (axis, end) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
                    if let Some(off) = self.follows(at, edge, &rows[axis][end], dec) {
                        found = Some((axis, end, off));
                        break;
                    }
                }
            }
            let (axis, end, off) = found?;
            used[axis][end] = true;
            rim = rim.max(off);
        }
        Some((used, rim))
    }

    /// How far a row of spans and an edge may be from each other at most, where
    /// they are one curve but for rounding. The row's controls bound how far any
    /// place of it is from the edge's line or conic, and the two have the same
    /// ends and middle.
    fn follows(&self, at: usize, edge: EdgeId, row: &[Net], dec: &mut Decider) -> Option<f64> {
        let cells = self.cells(at, None, dec)?;
        let size = row
            .iter()
            .flat_map(Net::hull)
            .flatten()
            .fold(1.0_f64, |m, x| m.max(cell::size(*x).hi()));
        let limit = 1e-12 * size;
        let far = |p: &P3, q: &P3| length(&minus(p, q)).hi();
        let (first, last) = (row.first()?.hull()[0], *row.last()?.hull().last()?);
        let own = self.model.edge(edge);
        let mut off = 0.0_f64;
        if let (Some([a, b]), true) = (natural(self.model, own, dec), own.start != own.end) {
            let same = far(&a, &first).max(far(&b, &last));
            let back = far(&a, &last).max(far(&b, &first));
            off = off.max(same.min(back));
        } else {
            off = off.max(far(&first, &last));
        }
        // Two arcs of one circle can have the same ends.
        let middle = row[row.len() / 2].on([if row.len().is_multiple_of(2) {
            0.0
        } else {
            0.5
        }; 2]);
        let near = boxes_apart(&held(&cells), &bounds(&[middle]));
        if near.max(off) > limit {
            return None;
        }
        let conic = |centre: &Point3,
                     normal: &Vector3,
                     way: &Vector3,
                     squares: [&Real; 2],
                     dec: &mut Decider| {
            let round = Round {
                frame: Frame::new(centre, normal, way, dec)?,
                axes: squares.map(|x| root(read(x, dec))),
            };
            row.iter()
                .map(|net| round.off(net))
                .try_fold(0.0_f64, |m, x| Some(m.max(x?)))
        };
        let from = match curve_form(self.model.geom(), own.curve, dec).ok()? {
            CurveForm::Line { origin, dir } => {
                let (origin, way) = (place(&origin, dec), unit(&vector(&dir, dec))?);
                row.iter()
                    .flat_map(Net::hull)
                    .map(|p| length(&cross(&minus(p, &origin), &way)).hi())
                    .fold(0.0_f64, f64::max)
            }
            CurveForm::Circle {
                center,
                normal,
                radius_sq,
                ref_dir,
            } => conic(&center, &normal, &ref_dir, [&radius_sq; 2], dec)?,
            CurveForm::Ellipse {
                center,
                normal,
                major_dir,
                major_sq,
                minor_sq,
            } => conic(&center, &normal, &major_dir, [&major_sq, &minor_sq], dec)?,
            CurveForm::BSpline(_) => {
                // The same spans, forwards or backwards.
                let own: Vec<&Net> = cells.iter().map(Cell::net).collect::<Option<_>>()?;
                let back: Vec<Net> = row.iter().rev().map(Net::reversed).collect();
                let apart = |other: &[Net]| -> Option<f64> {
                    if own.len() != other.len() {
                        return None;
                    }
                    let mut all = own.iter().zip(other).map(|(a, b)| a.off(b));
                    all.try_fold(0.0_f64, |m, x| Some(m.max(x?)))
                };
                match (apart(row), apart(&back)) {
                    (Some(a), Some(b)) => a.min(b),
                    (a, b) => a.or(b)?,
                }
            }
            _ => return None,
        };
        (from <= limit).then_some(off.max(from))
    }

    /// The pieces of an edge or a face. A round face about its own centre takes
    /// the axis given.
    fn cells(&self, at: usize, axis: Option<&P3>, dec: &mut Decider) -> Option<Rc<Vec<Cell>>> {
        let thing = &self.things[at];
        if let (Some(axis), What::Face(face)) = (axis, thing.what)
            && let Surface::Sphere(_) = self.support(face)
        {
            let chart = self.surface(at, dec)?.clone();
            let frame = Frame::about(chart.frame.at, *axis)?;
            return ball(&frame, &chart).map(Rc::new);
        }
        thing
            .cells
            .get_or_init(|| {
                match thing.what {
                    What::Vertex(_) => None,
                    What::Edge(edge) => self.traced(edge, dec),
                    What::Face(face) => self.face_cells(at, face, dec),
                }
                .map(Rc::new)
            })
            .clone()
    }

    fn traced(&self, edge: EdgeId, dec: &mut Decider) -> Option<Vec<Cell>> {
        let edge = self.model.edge(edge);
        let (a, b) = if edge.sense == Sense::Same {
            (edge.start, edge.end)
        } else {
            (edge.end, edge.start)
        };
        let [a, b] = [a, b].map(|v| v.map(|v| self.model.vertex(v).point));
        let found = trace(self.model.geom(), edge.curve, a, b, dec).ok()?;
        found
            .marks
            .is_empty()
            .then(|| Traced::all(found.value, dec))
            .flatten()
    }

    /// The range of the second chart coordinate of a face. Its edges bound it,
    /// but for a cone that reaches its tip, which is a corner without an edge.
    /// The boundary says whether it does: a corner standing alone, or no edge
    /// between the tip and the face.
    fn rise(&self, at: usize, chart: &Carrier, dec: &mut Decider) -> Option<Interval> {
        if let Trim::Edges(edges) = self.trim(at, dec)
            && let Some([lo, hi]) = edges.rise()
        {
            if let (Shape::Cone(..), What::Face(face)) = (chart.shape, self.things[at].what)
                && lo > 0.0
            {
                let loops = &self.model.face(face).loops;
                let corner = loops
                    .iter()
                    .any(|lp| matches!(self.model.loop_(*lp), Loop::Vertex(_)));
                if corner {
                    return Some(span(0.0, hi));
                }
                // A tip that is no corner of the face would be missed on its own.
                if edges.holds_tip(dec) != Some(false) {
                    return None;
                }
            }
            return Some(span(lo, hi));
        }
        let held = self.things[at].bounds;
        if held.iter().flatten().any(|x| !x.is_finite()) {
            return None;
        }
        let corners: Vec<P3> = (0..8)
            .map(|i: usize| [0, 1, 2].map(|k| point(held[k][i >> k & 1])))
            .collect();
        let [lo, hi] = bounds(
            &corners
                .iter()
                .map(|p| chart.frame.local(p))
                .collect::<Vec<_>>(),
        )[if chart.is_plane() { 1 } else { 2 }];
        Some(span(lo, hi))
    }

    fn face_cells(&self, at: usize, face: FaceId, dec: &mut Decider) -> Option<Vec<Cell>> {
        let one = point(1.0);
        let surface = self.support(face);
        if let Surface::BSpline(support) = surface {
            if let SplineSupport::BezierExtrusion(wall) = support {
                let chart = Carrier::chart(surface, dec)?;
                let up = vector(wall.direction(), dec);
                let rise = self.rise(at, &chart, dec)?;
                let row: Vec<Weighted> = wall
                    .controls()
                    .iter()
                    .map(|p| weighted(&place(p, dec), one))
                    .collect();
                let n = row.len();
                let curve = Net::new(row, [n, 1])?;
                let ends = [point(rise.lo()), point(rise.hi())];
                return Some(vec![Cell::Net(curve.swept(&up, ends[0], ends[1])?)]);
            }
            let edges = self
                .filled(face, support, dec)
                .map_or([[false; 2]; 2], |(edges, _)| edges);
            return patches(support, edges, dec);
        }
        if let Surface::EllipticCylinder(s) = surface {
            let chart = Carrier::chart(surface, dec)?;
            let rise = self.rise(at, &chart, dec)?;
            let round = Round {
                frame: Frame::new(&s.origin, &s.axis, &s.major_dir, dec)?,
                axes: [&s.major_sq, &s.minor_sq].map(|x| root(read(x, dec))),
            };
            let up = round.frame.axes[2];
            return round
                .arc(None)?
                .into_iter()
                .map(|net| {
                    net.swept(&up, point(rise.lo()), point(rise.hi()))
                        .map(Cell::Net)
                })
                .collect();
        }
        let chart = self.surface(at, dec)?.clone();
        let rows = match chart.shape {
            Shape::Plane => return None,
            Shape::Sphere(_) => return ball(&chart.frame, &chart),
            Shape::Cylinder(radius) => {
                let rise = self.rise(at, &chart, dec)?;
                vec![vec![
                    [radius, point(rise.lo()), one],
                    [radius, point(rise.hi()), one],
                ]]
            }
            Shape::Cone(slope, _) => {
                let rise = self.rise(at, &chart, dec)?;
                let (lo, hi) = (point(rise.lo().max(0.0)), point(rise.hi().max(0.0)));
                vec![vec![[slope * lo, lo, one], [slope * hi, hi, one]]]
            }
            Shape::Torus(major, minor) => meridian(major, minor, 0..4),
        };
        let cells: Vec<Cell> = turned(&chart.frame, &rows)?
            .into_iter()
            .map(Cell::Net)
            .collect();
        if matches!(chart.shape, Shape::Torus(..)) {
            return Some(cells);
        }
        // The rest of a full turn may be far beyond the face.
        let trim = self.trim(at, dec);
        Some(
            cells
                .into_iter()
                .filter(|cell| trim.locate(cell, dec) != Where::Out)
                .collect(),
        )
    }
}

/// The pieces of a sphere about an axis of a frame at its centre.
fn ball(frame: &Frame, chart: &Carrier) -> Option<Vec<Cell>> {
    let Shape::Sphere(radius) = chart.shape else {
        return None;
    };
    let skin = Rc::new((chart.frame.at, radius));
    let mut rows = meridian(point(0.0), radius, 0..1);
    rows.extend(meridian(point(0.0), radius, 3..4));
    Some(
        turned(frame, &rows)?
            .into_iter()
            .map(|net| Cell::Net(net.of_ball(&skin)))
            .collect(),
    )
}

/// Two pieces, or a piece and a whole surface.
struct Pair {
    who: [usize; 2],
    /// Each side's piece, or nothing for the side whose whole surface counts.
    cells: [Option<Cell>; 2],
    /// Whether the piece, or its nearest places on the surface, lie in the edge
    /// or face.
    inside: [Where; 2],
    level: u32,
}

/// Runs of the pieces of two things, or of one and a whole surface.
struct Runs {
    who: [usize; 2],
    lists: [Option<Rc<Vec<Cell>>>; 2],
    /// The first piece of each run and the one after its last.
    runs: [[usize; 2]; 2],
}

enum Task {
    Branches([usize; 2]),
    Things([usize; 2]),
    Runs(Box<Runs>),
    Pair(Box<Pair>),
    /// Nothing narrows this pair of things further.
    Shut([usize; 2]),
}

struct Node {
    lower: f64,
    sequence: usize,
    task: Task,
}
impl PartialEq for Node {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other).is_eq()
    }
}
impl Eq for Node {}
impl PartialOrd for Node {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Node {
    /// The least bound comes out first, and the oldest of equal ones, so that
    /// every pair of things has its turn before one of them is narrowed far.
    fn cmp(&self, other: &Self) -> Ordering {
        other
            .lower
            .total_cmp(&self.lower)
            .then_with(|| other.sequence.cmp(&self.sequence))
    }
}

struct Search<'s, 'a> {
    sides: &'s [Side<'a>; 2],
    open: BinaryHeap<Node>,
    sequence: usize,
    upper: f64,
    /// Whether one side is known to go through the other.
    crossed: bool,
    /// What rounding leaves open at the size of the parts.
    rounding: f64,
    at: Option<([What; 2], Option<usize>)>,
    /// How near two edges or faces must come for the search to end, since the
    /// parts then touch whatever the rest of them does.
    near: Option<&'s dyn Fn([usize; 2]) -> f64>,
}

impl Search<'_, '_> {
    fn push(&mut self, lower: f64, task: Task) {
        if lower < self.upper {
            self.open.push(Node {
                lower,
                sequence: self.sequence,
                task,
            });
            self.sequence += 1;
        }
    }

    fn what(&self, who: [usize; 2]) -> [What; 2] {
        [0, 1].map(|side| self.sides[side].things[who[side]].what)
    }

    fn is_face(&self, side: usize, who: usize) -> bool {
        matches!(self.sides[side].things[who].what, What::Face(_))
    }

    fn branches(&mut self, pair: [usize; 2], lower: f64) {
        let [a, b] = [0, 1].map(|side| &self.sides[side].tree[pair[side]]);
        let wide = |b: &Branch| b.bounds.iter().fold(0.0_f64, |m, [lo, hi]| m.max(hi - lo));
        let next: Vec<[usize; 2]> = match (&a.below, &b.below) {
            (Ok(x), Ok(y)) => {
                self.push(lower, Task::Things([*x, *y]));
                return;
            }
            (Err(below), Ok(_)) => below.iter().map(|&i| [i, pair[1]]).collect(),
            (Ok(_), Err(below)) => below.iter().map(|&i| [pair[0], i]).collect(),
            (Err(low), Err(_)) if wide(a) >= wide(b) => low.iter().map(|&i| [i, pair[1]]).collect(),
            (Err(_), Err(low)) => low.iter().map(|&i| [pair[0], i]).collect(),
        };
        for next in next {
            let apart = boxes_apart(
                &self.sides[0].tree[next[0]].bounds,
                &self.sides[1].tree[next[1]].bounds,
            );
            self.push(apart.max(lower), Task::Branches(next));
        }
    }

    /// Starts the search of one pair of edges and faces.
    fn things(&mut self, who: [usize; 2], lower: f64, dec: &mut Decider) {
        let sides = self.sides;
        let flat = [0, 1].map(|side| sides[side].things[who[side]].flat);
        if flat == [true, true] {
            return;
        }
        // The side whose whole surface stands for it, where one has a distance
        // in closed form.
        let rank = |side: usize, dec: &mut Decider| {
            sides[side]
                .surface(who[side], dec)
                .map(|carrier| match carrier.shape {
                    Shape::Plane => 0,
                    Shape::Sphere(_) => 1,
                    Shape::Cylinder(_) => 2,
                    Shape::Cone(..) => 3,
                    Shape::Torus(..) => 4,
                })
        };
        let whole = match [rank(0, dec), rank(1, dec)] {
            [Some(a), Some(b)] => Some(usize::from(b < a)),
            [Some(_), None] => Some(0),
            [None, Some(_)] => Some(1),
            [None, None] => None,
        };
        let axis = whole.and_then(|side| {
            let carrier = sides[side].surface(who[side], dec)?;
            match carrier.shape {
                Shape::Sphere(_) => None,
                _ => Some(carrier.frame.axes[2]),
            }
        });
        let mut lists = [None, None];
        for side in 0..2 {
            if whole != Some(side) {
                let Some(cells) = sides[side].cells(who[side], axis.as_ref(), dec) else {
                    self.push(lower, Task::Shut(who));
                    return;
                };
                lists[side] = Some(cells);
            }
        }
        let runs = lists
            .each_ref()
            .map(|list| [0, list.as_ref().map_or(1, |list| list.len())]);
        self.runs(Runs { who, lists, runs }, lower, dec);
    }

    /// Takes up two runs of pieces: every pair of a few, and otherwise the halves
    /// of the longer run, each with the bound of its box. Surfaces of many spans
    /// would have millions of pairs, nearly all of them far apart.
    fn runs(&mut self, pair: Runs, lower: f64, dec: &mut Decider) {
        const FEW: usize = 64;
        let Runs { who, lists, runs } = pair;
        let count = runs.map(|[from, to]| to - from);
        if count[0] * count[1] > FEW {
            let side = usize::from(count[1] > count[0]);
            let [from, to] = runs[side];
            let middle = from + (to - from) / 2;
            let held_by = |side: usize, [from, to]: [usize; 2]| {
                lists[side].as_ref().map(|list| held(&list[from..to]))
            };
            let other = held_by(1 - side, runs[1 - side]);
            for run in [[from, middle], [middle, to]] {
                let apart = match (held_by(side, run), &other) {
                    (Some(own), Some(other)) => boxes_apart(&own, other),
                    _ => 0.0,
                };
                let mut runs = runs;
                runs[side] = run;
                let next = Runs {
                    who,
                    lists: lists.clone(),
                    runs,
                };
                self.push(lower.max(apart), Task::Runs(Box::new(next)));
            }
            return;
        }
        let pieces = [0, 1].map(|side| -> Vec<Option<Cell>> {
            match &lists[side] {
                Some(list) => {
                    let [from, to] = runs[side];
                    list[from..to].iter().cloned().map(Some).collect()
                }
                None => vec![None],
            }
        });
        let inside = [0, 1].map(|side| {
            if self.is_face(side, who[side]) {
                Where::Across
            } else {
                Where::In
            }
        });
        for a in &pieces[0] {
            for b in &pieces[1] {
                self.visit(
                    Pair {
                        who,
                        cells: [a.clone(), b.clone()],
                        inside,
                        level: 0,
                    },
                    lower,
                    dec,
                );
            }
        }
    }

    fn lower(&self, who: [usize; 2], cells: &[Option<Cell>; 2], dec: &mut Decider) -> f64 {
        match cells {
            [Some(a), Some(b)] => hulls_apart(a, b).max(rings_apart(a, b)),
            [Some(cell), None] | [None, Some(cell)] => {
                let side = usize::from(cells[0].is_some());
                self.sides[side]
                    .surface(who[side], dec)
                    .map_or(0.0, |carrier| carrier.apart(cell))
            }
            [None, None] => 0.0,
        }
    }

    /// Takes up a pair that was cut from one with a known bound. A part is never
    /// nearer than the whole, and with that bound kept through rounding, pairs
    /// at one distance stay equal and have their turns in order. Otherwise the
    /// smallest pieces of one spot would always come first.
    fn visit(&mut self, mut pair: Pair, above: f64, dec: &mut Decider) {
        let lower = self.lower(pair.who, &pair.cells, dec).max(above);
        if lower >= self.upper {
            return;
        }
        let sides = self.sides;
        for side in 0..2 {
            if pair.inside[side] != Where::Across {
                continue;
            }
            // A piece's own place in its face, or where its nearest places lie
            // in the other face.
            let cell = pair.cells[side].as_ref().or(pair.cells[1 - side].as_ref());
            let cell = cell.expect("one side has a piece");
            match sides[side].trim(pair.who[side], dec).locate(cell, dec) {
                Where::Out => return,
                found => pair.inside[side] = found,
            }
        }
        // A piece in its own face that goes through the other face where that face
        // is settles it: there is no gap to look for.
        if lower <= 0.0
            && pair.inside == [Where::In; 2]
            && let [Some(cell), None] | [None, Some(cell)] = &pair.cells
        {
            let side = usize::from(pair.cells[0].is_some());
            let carrier = sides[side].surface(pair.who[side], dec);
            if carrier.is_some_and(|carrier| carrier.is_crossed(cell)) {
                self.crossed = true;
                self.upper = 0.0;
                self.at = None;
                return;
            }
        }
        // Parts that may cross have no shortest way to compare.
        if lower > 0.0 && self.leans(&pair, dec) {
            return;
        }
        self.corners(&pair, dec);
        self.push(lower, Task::Pair(Box::new(pair)));
    }

    /// Whether no shortest way between the two is square to a face of the pair.
    /// Where a face has no normal the shortest way may come from any side, so a
    /// piece with such a place never leans.
    fn leans(&self, pair: &Pair, dec: &mut Decider) -> bool {
        let square = |way: &P3, cell: &Cell| {
            cell.slopes()
                .iter()
                .all(|slope| dot(way, slope).contains_zero())
                || cell.is_sharp()
        };
        match &pair.cells {
            [Some(a), Some(b)] => {
                let [x, y] = [a, b].map(|cell| bounds(cell.hull()).map(|[lo, hi]| span(lo, hi)));
                let way = minus(&x, &y);
                self.is_face(0, pair.who[0]) && !square(&way, a)
                    || self.is_face(1, pair.who[1]) && !square(&way, b)
            }
            [Some(cell), None] | [None, Some(cell)] => {
                let side = usize::from(pair.cells[0].is_some());
                if !self.is_face(1 - side, pair.who[1 - side]) {
                    return false;
                }
                self.sides[side]
                    .surface(pair.who[side], dec)
                    .is_some_and(|carrier| !square(&carrier.normals(&carrier.cover(cell)), cell))
            }
            [None, None] => false,
        }
    }

    /// How far two places may be from the edges or faces they stand for, or
    /// nothing where one may be off them.
    fn off(&self, pair: &Pair, places: &[Option<P3>; 2], dec: &mut Decider) -> Option<f64> {
        let mut off = 0.0;
        for side in 0..2 {
            if pair.inside[side] == Where::In {
                if let Trim::Whole(rim) = self.sides[side].trim(pair.who[side], dec) {
                    off += rim;
                }
                continue;
            }
            let p = places[side].or(places[1 - side]).expect("one place");
            let trim = self.sides[side].trim(pair.who[side], dec);
            if trim.locate(&Cell::Net(Net::single(p)), dec) == Where::In {
                continue;
            }
            match trim {
                Trim::Edges(edges) if pair.inside[side] == Where::Nearly => off += edges.width(),
                _ => return None,
            }
        }
        Some(off)
    }

    /// Takes the distance of two places as an upper end where it is less.
    fn offer(&mut self, pair: &Pair, places: &[Option<P3>; 2], dec: &mut Decider) {
        let (far, whole) = match places {
            [Some(p), Some(q)] => (length(&minus(p, q)), None),
            [Some(p), None] | [None, Some(p)] => {
                let side = usize::from(places[0].is_some());
                let Some(carrier) = self.sides[side].surface(pair.who[side], dec) else {
                    return;
                };
                (carrier.distance(p), Some(side))
            }
            [None, None] => return,
        };
        if far.hi() < self.upper
            && let Some(off) = self.off(pair, places, dec)
        {
            let far = (point(far.hi()) + point(off)).hi();
            if far < self.upper {
                self.upper = far;
                self.at = Some((self.what(pair.who), whole.filter(|_| off <= 0.0)));
            }
        }
    }

    /// Tries the corners of the pieces, which lie on them.
    fn corners(&mut self, pair: &Pair, dec: &mut Decider) {
        let lists = pair.cells.each_ref().map(|cell| match cell {
            Some(cell) => cell.corners().into_iter().map(Some).collect(),
            None => vec![None],
        });
        let mut best: (f64, [Option<P3>; 2]) = (f64::INFINITY, [None, None]);
        for p in &lists[0] {
            for q in &lists[1] {
                let far = match (p, q) {
                    (Some(p), Some(q)) => {
                        let way = fminus(&cell::middle(p), &cell::middle(q));
                        fdot(&way, &way).sqrt()
                    }
                    (Some(p), None) | (None, Some(p)) => {
                        let side = usize::from(q.is_none());
                        self.sides[side]
                            .surface(pair.who[side], dec)
                            .map_or(f64::INFINITY, |c| c.near(&cell::middle(p)).abs())
                    }
                    (None, None) => f64::INFINITY,
                };
                if far < best.0 {
                    best = (far, [*p, *q]);
                }
            }
        }
        if best.0 < self.upper {
            self.offer(pair, &best.1, dec);
        }
    }

    /// Looks for the nearest places of two pieces in plain numbers and takes
    /// what it finds as an upper end.
    fn settle(&mut self, pair: &Pair, dec: &mut Decider) {
        let counts = pair
            .cells
            .each_ref()
            .map(|cell| cell.as_ref().map_or(0, Cell::dims));
        let split = |t: &[f64; 4]| -> [[f64; 2]; 2] {
            let mut at = [[0.0; 2]; 2];
            let mut next = 0;
            for side in 0..2 {
                let first = pair.cells[side]
                    .as_ref()
                    .and_then(Cell::net)
                    .map_or(0, |net| usize::from(net.count[0] < 2));
                for k in 0..counts[side] {
                    at[side][first + k] = t[next];
                    next += 1;
                }
            }
            at
        };
        let whole = (0..2).find(|&side| pair.cells[side].is_none());
        let carrier = whole.and_then(|side| self.sides[side].surface(pair.who[side], dec).cloned());
        if whole.is_some() && carrier.is_none() {
            return;
        }
        let square = |t: &[f64; 4]| {
            let at = split(t);
            let near = [0, 1].map(|side| pair.cells[side].as_ref().map(|cell| cell.near(at[side])));
            match (near, &carrier) {
                ([Some(p), Some(q)], _) => {
                    let way = fminus(&p, &q);
                    fdot(&way, &way)
                }
                ([Some(p), None] | [None, Some(p)], Some(carrier)) => carrier.near(&p).powi(2),
                _ => f64::INFINITY,
            }
        };
        let best = least_of(counts[0] + counts[1], &square);
        if square(&best).sqrt() >= self.upper {
            return;
        }
        let at = split(&best);
        let mut places = [None, None];
        for side in 0..2 {
            if let Some(cell) = &pair.cells[side] {
                let Some(p) = cell.on(at[side], dec) else {
                    return;
                };
                places[side] = Some(p);
            }
        }
        self.offer(pair, &places, dec);
    }

    /// Whether one of the two is a face whose edges cannot be placed.
    fn is_lost(&self, who: [usize; 2], dec: &mut Decider) -> bool {
        (0..2).any(|side| {
            let side_of = &self.sides[side];
            !side_of.things[who[side]].flat && matches!(side_of.trim(who[side], dec), Trim::Unknown)
        })
    }

    /// Halves the piece whose halves say most.
    fn narrow(&mut self, mut pair: Pair, lower: f64, dec: &mut Decider) {
        if pair.level.is_multiple_of(5) {
            self.settle(&pair, dec);
            if lower >= self.upper {
                return;
            }
        }
        pair.level += 1;
        // A face that cannot be told from the rest of its surface stays open
        // however small its pieces are.
        let lost = (0..2).any(|side| {
            pair.inside[side] == Where::Across
                && matches!(self.sides[side].trim(pair.who[side], dec), Trim::Unknown)
        });
        if lost && pair.level > LEVELS {
            self.push(lower, Task::Shut(pair.who));
            return;
        }
        let ways: Vec<(usize, usize, [f64; 2])> = (0..2)
            .flat_map(|side| (0..2).map(move |axis| (side, axis)))
            .filter_map(|(side, axis)| {
                let measure = pair.cells[side].as_ref()?.measure(axis);
                (measure[0] > self.rounding).then_some((side, axis, measure))
            })
            .collect();
        // Two hulls are as far apart as straight pieces are, so only a bend
        // leaves a difference. Against a whole surface a straight piece still
        // turns away from it.
        let settled = pair.inside.iter().all(|at| *at != Where::Across)
            && pair.cells.iter().all(Option::is_some);
        let bent = ways
            .iter()
            .any(|(.., [reach, bend])| *bend > 1e-9 * reach && *bend > self.rounding / 16.0);
        let score = |[reach, bend]: &[f64; 2]| if settled && bent { *bend } else { *reach };
        let best = ways
            .iter()
            .max_by(|x, y| score(&x.2).total_cmp(&score(&y.2)));
        let choice = best.and_then(|&(side, axis, _)| {
            Some((side, pair.cells[side].as_ref()?.halves(axis, dec)?))
        });
        let Some((side, halves)) = choice else {
            self.push(lower, Task::Shut(pair.who));
            return;
        };
        for half in halves {
            let mut cells = pair.cells.clone();
            cells[side] = Some(half);
            self.visit(
                Pair {
                    who: pair.who,
                    cells,
                    inside: pair.inside,
                    level: pair.level,
                },
                lower,
                dec,
            );
        }
    }

    fn is_near(&self) -> bool {
        let (Some(near), Some((what, _))) = (self.near, self.at) else {
            return false;
        };
        let who = [0, 1].map(|side| self.sides[side].index[&what[side]]);
        self.upper <= near(who)
    }

    /// Checks the deadline before a pair of pieces is narrowed. Where the depth is
    /// measured as well, what was done so far is charged.
    fn charge(&self, dec: &mut Decider) -> Result<(), Refusal> {
        if self.near.is_some() {
            dec.charge_work(take_work())
        } else {
            dec.check_deadline()
        }
    }

    fn run(mut self, accuracy: &Accuracy, dec: &mut Decider) -> Result<Nearest, Refusal> {
        let roots = [0, 1].map(|side| self.sides[side].tree.len().checked_sub(1));
        let [Some(a), Some(b)] = roots else {
            return Ok(Nearest {
                lo: 0.0,
                hi: f64::INFINITY,
                at: None,
                open: None,
                boxes: [ANYWHERE; 2],
            });
        };
        let size = [(0, a), (1, b)]
            .iter()
            .flat_map(|&(side, at)| self.sides[side].tree[at].bounds)
            .flatten()
            .filter(|x| x.is_finite())
            .fold(0.0_f64, |m, x| m.max(x.abs()));
        // Numbers of a turned part come in wider intervals.
        let width = self
            .sides
            .iter()
            .flat_map(|side| &side.things)
            .filter_map(|thing| thing.cells.get()?.as_ref())
            .flat_map(|cells| cells.iter())
            .flat_map(|cell| cell.ends())
            .flatten()
            .map(|x| x.width())
            .filter(|x| x.is_finite())
            .fold(0.0_f64, f64::max);
        self.rounding = (16.0 * f64::EPSILON * size).max(8.0 * width.min(1e-9));
        let rounding = self.rounding;
        let relative = accuracy.relative.to_f64_nearest().max(1e-14);
        self.push(0.0, Task::Branches([a, b]));
        let mut cells = 0;
        let mut shut: Vec<Node> = Vec::new();
        // A face that cannot be told from the rest of its surface only ever holds
        // the lower end down. Its pairs wait until the others have found the
        // upper end, or have had half of the pieces.
        let mut later: Option<Vec<Node>> = Some(Vec::new());
        let lo = loop {
            if self.crossed || self.is_near() {
                break Some(0.0);
            }
            let node = self.open.pop();
            // Without an upper end every pair is worth a look.
            let enough = if self.upper.is_finite() {
                self.upper - (relative * self.upper).max(rounding)
            } else {
                f64::INFINITY
            };
            let limit = if later.is_some() { CELLS / 2 } else { CELLS };
            let node = match node {
                Some(node) if node.lower < enough && cells < limit => node,
                last => {
                    let bound = last.as_ref().map(|node| node.lower);
                    self.open.extend(last);
                    if let Some(later) = later.take().filter(|later| !later.is_empty()) {
                        self.open.extend(later);
                        continue;
                    }
                    break bound.filter(|bound| *bound < self.upper);
                }
            };
            if let (Task::Things(who), Some(later)) = (&node.task, &mut later)
                && self.is_lost(*who, dec)
            {
                later.push(node);
                continue;
            }
            match node.task {
                Task::Branches(pair) => self.branches(pair, node.lower),
                Task::Things(who) => {
                    dec.check_deadline()?;
                    self.things(who, node.lower, dec);
                }
                Task::Runs(pair) => {
                    self.charge(dec)?;
                    cells += 1;
                    self.runs(*pair, node.lower, dec);
                }
                Task::Pair(pair) => {
                    self.charge(dec)?;
                    cells += 1;
                    self.narrow(*pair, node.lower, dec);
                }
                // Other pairs may still bring the upper end down.
                Task::Shut(_) => shut.push(node),
            }
        };
        dec.check_deadline()?;
        let hi = self.upper;
        let least = shut.iter().map(|node| node.lower);
        let lo = least.chain(lo).fold(hi, f64::min);
        self.open.extend(shut);
        let open = self.remaining();
        // What was left out beside an edge may be this much nearer than it.
        let slack = self
            .sides
            .iter()
            .flat_map(|side| &side.things)
            .filter_map(|thing| match thing.trim.get() {
                Some(Trim::Edges(edges)) => Some(edges.slack()),
                _ => None,
            })
            .fold(0.0_f64, f64::max);
        let lo = (point(lo) - point(slack)).lo().max(0.0);
        Ok(Nearest {
            lo,
            hi,
            at: self.at,
            open,
            boxes: [self.sides[0].tree[a].bounds, self.sides[1].tree[b].bounds],
        })
    }

    /// The pairs of things that still hold a bound below the upper end.
    fn remaining(&mut self) -> Option<Vec<[What; 2]>> {
        let mut found: Vec<[What; 2]> = Vec::new();
        let mut seen = BTreeSet::new();
        while let Some(node) = self.open.pop() {
            if node.lower >= self.upper {
                break;
            }
            let who = match node.task {
                Task::Branches(pair) => {
                    self.branches(pair, node.lower);
                    continue;
                }
                Task::Things(who) | Task::Shut(who) => who,
                Task::Pair(pair) => pair.who,
                Task::Runs(pair) => pair.who,
            };
            let what = self.what(who);
            let flat = [0, 1].map(|side| self.sides[side].things[who[side]].flat);
            if flat != [true, true] && seen.insert(what) {
                if found.len() == OPEN {
                    return None;
                }
                found.push(what);
            }
        }
        Some(found)
    }
}

/// A number no greater than the distance between two pieces that turn about
/// parallel axes, from their radii and heights.
fn rings_apart(a: &Cell, b: &Cell) -> f64 {
    let (Some(x), Some(y)) = (a.net(), b.net()) else {
        return 0.0;
    };
    let (Some(p), Some(q)) = (&x.round, &y.round) else {
        return 0.0;
    };
    let part = length(&cross(&p.way, &q.way));
    if part.hi().is_nan() || part.hi() > 1e-9 {
        return 0.0;
    }
    let part = span(-part.hi(), part.hi());
    let way = length(&cross(&minus(&q.at, &p.at), &p.way));
    // (radius, height) of each control, the second's as seen from the first's axis.
    let rows = |net: &Net, axis: &Axis, turn: Interval| -> Vec<[Interval; 2]> {
        net.meridian()
            .iter()
            .map(|at| {
                let from = minus(at, &axis.at);
                let up = dot(&from, &axis.way);
                let out = length(&minus(&from, &times(&axis.way, up)));
                let foot = minus(&plus(&axis.at, &times(&axis.way, up)), &p.at);
                [
                    out + up * turn + out * turn,
                    dot(&foot, &p.way) + out * turn,
                ]
            })
            .collect()
    };
    let (first, second) = (rows(x, p, point(0.0)), rows(y, q, part));
    let mid = |rows: &[[Interval; 2]], k: usize| {
        rows.iter().map(|r| r[k].mid()).sum::<f64>() / rows.len() as f64
    };
    let range = |rows: &[[Interval; 2]], out: Interval, up: Interval| {
        rows.iter()
            .map(|r| r[0] * out + r[1] * up)
            .fold([f64::INFINITY, f64::NEG_INFINITY], |r, x| {
                [r[0].min(x.lo()), r[1].max(x.hi())]
            })
    };
    // Seen from the first axis a place of the second piece is at least its own
    // radius less the way between the axes away, and at most their sum. Three
    // cases: the second is outside, round, or the first is round it.
    let rise = mid(&second, 1) - mid(&first, 1);
    let mut best = 0.0_f64;
    for (out, sign, shift) in [
        (mid(&second, 0) - way.mid() - mid(&first, 0), 1.0, -way),
        (mid(&first, 0) - mid(&second, 0) - way.mid(), -1.0, way),
    ] {
        let out = out.max(0.0) * sign;
        let far = out.hypot(rise);
        if far <= 0.0 {
            continue;
        }
        let (c, s) = (point(out / far), point(rise / far));
        let (u, v) = (range(&first, c, s), range(&second, c, s));
        let gap = (point(v[0]) + shift * c - point(u[1])).lo();
        best = best.max((point(gap) / root(c.square() + s.square())).lo());
    }
    // Apart side by side.
    let out = (way.mid() - mid(&first, 0) - mid(&second, 0)).max(0.0);
    let far = out.hypot(rise);
    if out > 0.0 && far > 0.0 {
        let (c, s) = (point(out / far), point(rise / far));
        let (u, v) = (range(&first, c, s), range(&second, -c, s));
        let gap = (point(v[0]) + way * c - point(u[1])).lo();
        best = best.max((point(gap) / root(c.square() + s.square())).lo());
    }
    if best.is_finite() { best } else { 0.0 }
}

/// The parameters in the unit cube where a smooth function is least nearby:
/// Newton steps from the middle with differences for the derivatives, damped
/// until they go down. What it finds is only a proposal.
fn least_of(count: usize, value: &impl Fn(&[f64; 4]) -> f64) -> [f64; 4] {
    const STEP: f64 = 1e-3;
    work(100);
    let mut at = [0.5; 4];
    let mut now = value(&at);
    for _ in 0..12 {
        let base: [f64; 4] = at.map(|x| x.clamp(STEP, 1.0 - STEP));
        let moved = |i: usize, a: f64, j: usize, b: f64| {
            let mut t = base;
            t[i] += a * STEP;
            t[j] += b * STEP;
            value(&t)
        };
        let middle = value(&base);
        let mut slope = [0.0; 4];
        let mut curve = [[0.0; 4]; 4];
        for i in 0..count {
            let (low, high) = (moved(i, -1.0, i, 0.0), moved(i, 1.0, i, 0.0));
            slope[i] = (high - low) / (2.0 * STEP);
            curve[i][i] = (high - 2.0 * middle + low) / (STEP * STEP);
            for j in 0..i {
                let mixed = moved(i, 1.0, j, 1.0) - moved(i, 1.0, j, -1.0) - moved(i, -1.0, j, 1.0)
                    + moved(i, -1.0, j, -1.0);
                curve[i][j] = mixed / (4.0 * STEP * STEP);
                curve[j][i] = curve[i][j];
            }
        }
        for i in 0..count {
            slope[i] += (0..count)
                .map(|j| curve[i][j] * (at[j] - base[j]))
                .sum::<f64>();
        }
        let free: Vec<usize> = (0..count)
            .filter(|&i| !(at[i] <= 0.0 && slope[i] > 0.0 || at[i] >= 1.0 && slope[i] < 0.0))
            .collect();
        if free.is_empty() {
            break;
        }
        let trace = free
            .iter()
            .map(|&i| curve[i][i].abs())
            .sum::<f64>()
            .max(1e-300);
        let mut damp = 1e-9 * trace;
        let mut better = false;
        for _ in 0..8 {
            let mut rows: Vec<Vec<f64>> = free
                .iter()
                .map(|&i| {
                    let mut row: Vec<f64> = free
                        .iter()
                        .map(|&j| curve[i][j] + if i == j { damp } else { 0.0 })
                        .collect();
                    row.push(-slope[i]);
                    row
                })
                .collect();
            if let Some(step) = solve(&mut rows) {
                let mut next = at;
                for (&i, step) in free.iter().zip(step) {
                    next[i] = (at[i] + step).clamp(0.0, 1.0);
                }
                let then = value(&next);
                if then < now {
                    better = now - then > 1e-15 * now;
                    (at, now) = (next, then);
                    break;
                }
            }
            damp = (damp * 30.0).max(1e-3 * trace);
        }
        if !better {
            break;
        }
    }
    at
}

/// The nearest place of two sets of edges and faces.
pub(super) fn between(
    model: &Model,
    sets: [(&[EdgeId], &[FaceId]); 2],
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Result<Nearest, Refusal> {
    let scratch = RefCell::new(None);
    let sides = [
        Side::new(model, &scratch, sets[0], dec)?,
        Side::new(model, &scratch, sets[1], dec)?,
    ];
    Search {
        sides: &sides,
        open: BinaryHeap::new(),
        sequence: 0,
        upper: f64::INFINITY,
        crossed: false,
        rounding: 0.0,
        at: None,
        near: None,
    }
    .run(accuracy, dec)
}

/// The nearest place of two bodies.
pub(super) fn bodies(
    model: &Model,
    bodies: [BodyId; 2],
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Result<Nearest, Refusal> {
    let sets = bodies.map(|body| (model.edges_of_body(body), model.faces_of_body(body)));
    between(
        model,
        [(&sets[0].0, &sets[0].1), (&sets[1].0, &sets[1].1)],
        accuracy,
        dec,
    )
}

/// The nearest place of two bodies, and where they come within a length of each
/// other, how deep they go into each other. A face may be off by a length of its
/// own from the one it stands for, and then so may its edges.
pub(super) fn fit(
    model: &Model,
    bodies: [BodyId; 2],
    limit: f64,
    loose: &dyn Fn(FaceId) -> f64,
    meet: &mut dyn FnMut(&mut Decider) -> bool,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Result<(Nearest, Option<Fit>), Refusal> {
    let sets = bodies.map(|body| (model.edges_of_body(body), model.faces_of_body(body)));
    take_work();
    let scratch = RefCell::new(None);
    let [a, b] = &sets;
    let sides = [
        Side::new(model, &scratch, (&a.0, &a.1), dec)?,
        Side::new(model, &scratch, (&b.0, &b.1), dec)?,
    ];
    let loose = sides.each_ref().map(|side| {
        let mut off = vec![0.0_f64; side.things.len()];
        for (at, thing) in side.things.iter().enumerate() {
            if let What::Face(face) = thing.what {
                off[at] = loose(face);
                for (edge, _) in side.around(face) {
                    off[edge] = off[edge].max(off[at]);
                }
            }
        }
        off
    });
    let near = |who: [usize; 2]| limit + loose[0][who[0]] + loose[1][who[1]];
    let found = Search {
        sides: &sides,
        open: BinaryHeap::new(),
        sequence: 0,
        upper: f64::INFINITY,
        crossed: false,
        rounding: 0.0,
        at: None,
        near: Some(&near),
    }
    .run(accuracy, dec)?;
    let off = found.at.map_or(0.0, |(what, _)| {
        loose[0][sides[0].index[&what[0]]] + loose[1][sides[1].index[&what[1]]]
    });
    if found.hi > limit + off {
        return Ok((found, None));
    }
    let mut deep = depth::Deep::new(&sides, bodies, limit, loose);
    // A place that is deep in both costs little to find and settles the pair. The
    // depth is measured only where neither that nor an exact proof does.
    let (depth, loose) = if let Some(deeper) = deep.look(dec)? {
        (deeper, off)
    } else if meet(dec) {
        (Depth::Exact, 0.0)
    } else {
        let (depth, beside) = deep.run(dec)?;
        (depth, off.max(beside))
    };
    Ok((found, Some(Fit { depth, loose })))
}

/// How two bodies that come near each other fit.
pub(super) struct Fit {
    pub(super) depth: Depth,
    /// How far the faces that meet may be from the ones they stand for.
    pub(super) loose: f64,
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_shapes::{Isometry, Pose, RVector3, Rotation};
    use catallax_topology::{block, cone, cylinder, sphere, torus, transformed_body};

    /// The least distance of some places of two pieces, or of places of one to
    /// the other's whole surface, rounded up.
    fn measured(
        search: &Search,
        who: [usize; 2],
        cells: &[Option<Cell>; 2],
        dec: &mut Decider,
    ) -> f64 {
        let [first, second] = cells.each_ref().map(|cell| {
            let Some(cell) = cell else { return vec![None] };
            let steps = [0.0, 0.25, 0.5, 0.75, 1.0];
            let places: Vec<[f64; 2]> = match cell.dims() {
                0 => vec![[0.0; 2]],
                1 => steps.map(|t| [t; 2]).to_vec(),
                _ => steps.iter().flat_map(|&s| steps.map(|t| [s, t])).collect(),
            };
            places
                .into_iter()
                .filter_map(|t| cell.on(t, dec))
                .map(Some)
                .collect()
        });
        let mut best = f64::INFINITY;
        for p in &first {
            for q in &second {
                let far = match (p, q) {
                    (Some(p), Some(q)) => length(&minus(p, q)),
                    (Some(p), None) | (None, Some(p)) => {
                        let side = usize::from(q.is_none());
                        let carrier = search.sides[side].surface(who[side], dec);
                        carrier.expect("a whole surface").distance(p)
                    }
                    (None, None) => unreachable!("one side has a piece"),
                };
                best = best.min(far.hi());
            }
        }
        best
    }

    /// Whether two pieces have places nearest each other nearby that are inside
    /// every face of the pair. The way between them is square to those faces.
    fn square_inside(
        search: &Search,
        who: [usize; 2],
        cells: &[Option<Cell>; 2],
        dec: &mut Decider,
    ) -> bool {
        const MOVE: f64 = 1e-3;
        let dims = cells.each_ref().map(|c| c.as_ref().map_or(0, Cell::dims));
        let carrier = (0..2)
            .find(|&side| cells[side].is_none())
            .and_then(|side| search.sides[side].surface(who[side], dec).cloned());
        let far = |t: &[f64; 4]| {
            let place = |side: usize| {
                let from = side * dims[0];
                let at = match dims[side] {
                    0 => [0.0; 2],
                    1 => [t[from]; 2],
                    _ => [t[from], t[from + 1]],
                };
                cells[side].as_ref().map(|cell| cell.near(at))
            };
            match (place(0), place(1)) {
                (Some(p), Some(q)) => {
                    let way = fminus(&p, &q);
                    fdot(&way, &way)
                }
                (Some(p), None) | (None, Some(p)) => {
                    let carrier = carrier.as_ref().expect("a whole surface");
                    carrier.near(&p).powi(2)
                }
                (None, None) => unreachable!("one side has a piece"),
            }
        };
        let best = least_of(dims[0] + dims[1], &far);
        let faces = (0..2).filter(|&side| cells[side].is_some() && search.is_face(side, who[side]));
        let mut inside = false;
        for side in faces {
            for k in 0..dims[side] {
                let k = side * dims[0] + k;
                inside = true;
                if !(0.02..=0.98).contains(&best[k]) {
                    return false;
                }
                for by in [-MOVE, MOVE] {
                    let mut moved = best;
                    moved[k] += by;
                    if far(&moved) <= far(&best) {
                        return false;
                    }
                }
            }
        }
        inside
    }

    /// Every bound against distances measured on the very pieces it is for,
    /// while they are halved towards their nearest places. The answers alone
    /// would hide a bound that is a little too large, because the search has
    /// mostly found the nearest places before such a bound cuts it short. A pair
    /// put aside because every way leans must have no square way, for the same
    /// reason: an edge beside the face hides the loss.
    #[test]
    fn no_bound_exceeds_a_measured_distance() {
        let q = |n: i64, d: i64| Rational::from_ratio(n, d).unwrap();
        let at = |z: i64| {
            let shift = RVector3::new(Rational::zero(), Rational::zero(), q(z, 1));
            Pose::from_rational(Rotation::identity(), shift)
        };
        let make = |model: &mut Model, kind: usize| match kind {
            0 => block(model, [q(3, 1), q(3, 1), q(3, 1)], &at(0)).unwrap(),
            1 => cylinder(model, q(2, 1), q(4, 1), &at(-2)).unwrap(),
            2 => cone(model, q(2, 1), q(1, 1), q(4, 1), &at(-2)).unwrap(),
            3 => sphere(model, q(3, 2), &at(0)).unwrap(),
            4 => cone(model, q(2, 1), q(0, 1), q(4, 1), &at(-2)).unwrap(),
            _ => torus(model, q(3, 2), q(1, 2), &at(0)).unwrap(),
        };
        let mut state = 20_261_227_u64;
        let mut next = |count: usize| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (state >> 33) as usize % count
        };
        let dec = &mut Decider::default();
        let mut square = 0;
        for case in 0..60 {
            let kinds = [next(6), next(6)];
            // Every third pair stands on one axis.
            let (mut turn, mut to) = ([1, 0, 0, 0], [0, 0, next(900) as i64 - 450]);
            if case % 3 != 0 {
                turn = std::array::from_fn(|_| next(11) as i64 - 5);
                turn[0] = turn[0].max(1);
                to = std::array::from_fn(|_| next(900) as i64 - 450);
            }
            let [w, x, y, z] = turn.map(|x| q(x, 1));
            let [dx, dy, dz] = to.map(|x| q(x, 100));
            let map = Isometry::from(&Pose::from_rational(
                Rotation::from_quaternion(w, x, y, z).unwrap(),
                RVector3::new(dx, dy, dz),
            ));
            let mut model = Model::new();
            let a = make(&mut model, kinds[0]);
            let b = make(&mut model, kinds[1]);
            let b = transformed_body(&mut model, b, &map, Clone::clone);
            let scratch = RefCell::new(None);
            let sides = [a, b].map(|body| {
                let sets = (model.edges_of_body(body), model.faces_of_body(body));
                Side::new(&model, &scratch, (&sets.0, &sets.1), dec).unwrap()
            });
            let search = Search {
                sides: &sides,
                open: BinaryHeap::new(),
                sequence: 0,
                upper: f64::INFINITY,
                crossed: false,
                rounding: 0.0,
                at: None,
                near: None,
            };
            for _ in 0..12 {
                let who = [0, 1].map(|side| next(sides[side].things.len()));
                for whole in [None, Some(0), Some(1)] {
                    let mut cells = [None, None];
                    for side in 0..2 {
                        if whole != Some(side) {
                            cells[side] = sides[side]
                                .cells(who[side], None, dec)
                                .filter(|list| !list.is_empty())
                                .map(|list| list[next(list.len())].clone());
                        }
                    }
                    let ready = (0..2).all(|side| {
                        cells[side].is_some()
                            || whole == Some(side) && sides[side].surface(who[side], dec).is_some()
                    });
                    if !ready {
                        continue;
                    }
                    for level in 0..14 {
                        let far = measured(&search, who, &cells, dec);
                        let low = search.lower(who, &cells, dec);
                        assert!(
                            low <= far,
                            "{case}: {kinds:?} turned {turn:?} to {to:?}, {:?}, whole {whole:?}, level {level}: {low} over {far}",
                            search.what(who)
                        );
                        let pair = Pair {
                            who,
                            cells: cells.clone(),
                            inside: [Where::In; 2],
                            level: 0,
                        };
                        if low > 0.0 && square_inside(&search, who, &cells, dec) {
                            square += 1;
                            assert!(
                                !search.leans(&pair, dec),
                                "{case}: {kinds:?} turned {turn:?} to {to:?}, {:?}, whole {whole:?}, level {level}: a square way is put aside",
                                search.what(who)
                            );
                        }
                        let mut long = (1e-3, None);
                        for side in 0..2 {
                            for axis in 0..2 {
                                let reach =
                                    cells[side].as_ref().map_or(0.0, |c| c.measure(axis)[0]);
                                if reach > long.0 {
                                    long = (reach, Some((side, axis)));
                                }
                            }
                        }
                        let Some((side, axis)) = long.1 else { break };
                        let cell = cells[side].as_ref().expect("a piece with a length");
                        let Some(halves) = cell.halves(axis, dec) else {
                            break;
                        };
                        let [low, high] = halves.map(|half| {
                            let mut next = cells.clone();
                            next[side] = Some(half);
                            (measured(&search, who, &next, dec), next)
                        });
                        cells = if low.0 <= high.0 { low.1 } else { high.1 };
                    }
                }
            }
        }
        assert!(square > 100, "only {square} pairs had a square way");
    }

    /// A piece that touches the tip of a cone holds a place that is nearest from
    /// many sides, so no way counts as leaning there. Once the tip is cut off
    /// the piece, a way along the axis leans.
    #[test]
    fn a_piece_with_a_tip_never_leans() {
        let q = |n: i64| Rational::from_i64(n);
        let dec = &mut Decider::default();
        let mut model = Model::new();
        let whole = Pose::identity();
        let sharp = cone(&mut model, q(2), q(0), q(4), &whole).unwrap();
        let above = Pose::from_rational(Rotation::identity(), RVector3::new(q(0), q(0), q(9)));
        let ball = sphere(&mut model, q(1), &above).unwrap();
        let scratch = RefCell::new(None);
        let sides = [sharp, ball].map(|body| {
            let sets = (model.edges_of_body(body), model.faces_of_body(body));
            Side::new(&model, &scratch, (&sets.0, &sets.1), dec).unwrap()
        });
        let search = Search {
            sides: &sides,
            open: BinaryHeap::new(),
            sequence: 0,
            upper: f64::INFINITY,
            crossed: false,
            rounding: 0.0,
            at: None,
            near: None,
        };
        let face = |side: usize, flat: bool| {
            let found = |thing: &Thing| matches!(thing.what, What::Face(_)) && thing.flat == flat;
            sides[side].things.iter().position(found).unwrap()
        };
        let who = [face(0, false), face(1, false)];
        let slant = sides[0].cells(who[0], None, dec).unwrap();
        let mut told = [0, 0];
        for own in slant.iter() {
            let halves = own.halves(1, dec).unwrap();
            for (piece, tip) in halves.into_iter().map(|piece| {
                let tip = piece.corners().iter().any(|p| cell::middle(p)[2] > 3.999);
                (piece, tip)
            }) {
                let pair = Pair {
                    who,
                    cells: [Some(piece), None],
                    inside: [Where::In; 2],
                    level: 0,
                };
                assert_eq!(search.leans(&pair, dec), !tip);
                told[usize::from(tip)] += 1;
            }
        }
        assert_eq!(told, [4, 4]);
    }
}
