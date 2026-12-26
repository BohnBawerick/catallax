//! Minimum distance between two solids built along one direction and apart in
//! plan, such as two gears on parallel shafts.
//!
//! A side face holds the direction: a plane, a cylinder or a spline wall over
//! a line, an arc or a polynomial span. Seen along the direction it is that
//! curve, and it runs between two heights. A cap is square to the direction.
//! Where the outlines are apart in plan and neither lies inside the other's
//! cap, no two caps face each other, and the inside of a cap is nearest to
//! nothing: its normal is square to every side face's. So the gap is the least
//! of `sqrt(plan^2 + height^2)` over two side faces.
//!
//! The plan distance is a best-first search over halved curves. Two curves are
//! no nearer than the hulls of their controls. A hull is as thin as the square
//! of its length, so near the closest points a few halvings give each further
//! digit (Sederberg and Nishita, "Curve intersection using Bezier clipping",
//! 1990, for the same bound on crossings). Everything runs in hardware
//! intervals rounded outward and makes no decision.

use super::zero;
use crate::{Accuracy, Enclosure};
use catallax_numbers::{Answer, Decider, Interval, MarkLog, Rational, Refusal};
use catallax_shapes::{Curve, Point3, SplineSupport, Surface, Vector3};
use catallax_topology::{BezierExtrusionWall, BodyId, Coedge, EdgeId, FaceId, Loop, Model, Sense};
use std::{cmp::Ordering, collections::BTreeSet, collections::BinaryHeap};

/// Pairs of curve pieces one search may look at.
const CELLS: usize = 20_000;

type Plan = [Interval; 2];

fn point(value: f64) -> Interval {
    Interval::point(value).unwrap_or_else(Interval::entire)
}
fn between(a: Plan, b: Plan) -> Plan {
    [b[0] - a[0], b[1] - a[1]]
}
fn dot(a: Plan, b: Plan) -> Interval {
    a[0] * b[0] + a[1] * b[1]
}
fn along(from: Plan, way: Plan, by: Interval) -> Plan {
    [from[0] + way[0] * by, from[1] + way[1] * by]
}
/// The square root of what an interval holds at or above zero.
fn root(value: Interval) -> Interval {
    Interval::new(value.lo().max(0.0), value.hi().max(0.0))
        .and_then(|value| value.sqrt())
        .unwrap_or_else(Interval::entire)
}

/// A stretch of a plan curve inside the hull of `hull`, whose first and last
/// points are its ends.
#[derive(Clone)]
struct Piece {
    hull: Vec<Plan>,
    /// The centre and the squared radius of an arc of at most a quarter turn. A
    /// line and a polynomial span are their own controls.
    circle: Option<(Plan, Interval)>,
}

impl Piece {
    fn span(hull: Vec<Plan>) -> Self {
        Self { hull, circle: None }
    }

    /// An arc in the triangle of its ends and the meeting of its end tangents.
    fn arc(a: Plan, b: Plan, circle: (Plan, Interval)) -> Self {
        let (centre, square) = circle;
        let (u, v) = (between(centre, a), between(centre, b));
        let sum = [u[0] + v[0], u[1] + v[1]];
        let corner = along(centre, sum, square / (square + dot(u, v)));
        Self {
            hull: vec![a, corner, b],
            circle: Some(circle),
        }
    }

    fn ends(&self) -> [Plan; 2] {
        [self.hull[0], self.hull[self.hull.len() - 1]]
    }

    fn halves(&self) -> [Self; 2] {
        if let Some(circle) = self.circle {
            let [a, b] = self.ends();
            let (centre, square) = circle;
            let (u, v) = (between(centre, a), between(centre, b));
            let sum = [u[0] + v[0], u[1] + v[1]];
            let middle = along(centre, sum, root(square / dot(sum, sum)));
            return [Self::arc(a, middle, circle), Self::arc(middle, b, circle)];
        }
        let half = point(0.5);
        let mut row = self.hull.clone();
        let (mut low, mut high) = (vec![row[0]], vec![row[row.len() - 1]]);
        for count in (1..row.len()).rev() {
            for i in 0..count {
                row[i] = std::array::from_fn(|k| (row[i][k] + row[i + 1][k]) * half);
            }
            low.push(row[0]);
            high.push(row[count - 1]);
        }
        high.reverse();
        [Self::span(low), Self::span(high)]
    }

    fn bounds(&self) -> [[f64; 2]; 2] {
        [0, 1].map(|k| {
            self.hull
                .iter()
                .fold([f64::INFINITY, f64::NEG_INFINITY], |r, p| {
                    [r[0].min(p[k].lo()), r[1].max(p[k].hi())]
                })
        })
    }

    fn size(&self) -> f64 {
        let [x, y] = self.bounds();
        (x[1] - x[0]).max(y[1] - y[0])
    }

    /// A number no greater than the distance to another piece: the gap between
    /// the two hulls across a line, for the lines along either chord and the
    /// one square to the way between the middles.
    fn apart(&self, other: &Self) -> f64 {
        let middle = |p: &Self| {
            let [a, b] = p.ends();
            [0, 1].map(|k| (a[k].mid() + b[k].mid()) / 2.0)
        };
        let chord = |p: &Self| {
            let [a, b] = p.ends();
            [a[1].mid() - b[1].mid(), b[0].mid() - a[0].mid()]
        };
        let (from, to) = (middle(self), middle(other));
        let ways = [
            chord(self),
            chord(other),
            [to[0] - from[0], to[1] - from[1]],
        ];
        let mut best = 0.0_f64;
        for way in ways {
            let way = way.map(point);
            let length = root(dot(way, way));
            if length.lo().is_nan() || length.lo() <= 0.0 {
                continue;
            }
            let range = |p: &Self| {
                p.hull
                    .iter()
                    .map(|at| dot(*at, way))
                    .fold([f64::INFINITY, f64::NEG_INFINITY], |r, x| {
                        [r[0].min(x.lo()), r[1].max(x.hi())]
                    })
            };
            let (a, b) = (range(self), range(other));
            let gap = (point(b[0]) - point(a[1]))
                .lo()
                .max((point(a[0]) - point(b[1])).lo());
            if gap > 0.0 {
                best = best.max((point(gap) / length).lo());
            }
        }
        best
    }
}

/// A side face, or an edge of a cap, seen along the direction.
struct Band {
    pieces: Vec<Piece>,
    heights: [Interval; 2],
    /// Whether every place of the curve is on the face at every height.
    full: bool,
    /// The stretch of a spline wall between two of its generators: a way in
    /// plan and the range of places along it.
    stretch: Option<(Plan, [Interval; 2])>,
}

impl Band {
    /// Whether a piece may hold a place of the stretch, and whether its given
    /// end surely does.
    fn reaches(&self, piece: &Piece) -> bool {
        self.stretch.is_none_or(|(way, [low, high])| {
            let places = || piece.hull.iter().map(|p| dot(*p, way));
            places().any(|x| x.hi() >= low.lo()) && places().any(|x| x.lo() <= high.hi())
        })
    }
    fn holds(&self, at: Plan) -> bool {
        self.full
            && self.stretch.is_none_or(|(way, [low, high])| {
                let x = dot(at, way);
                x.lo() >= low.hi() && x.hi() <= high.lo()
            })
    }
}

/// The direction as a unit vector and two more square to it and each other.
struct Frame {
    up: [Interval; 3],
    across: [[Interval; 3]; 2],
}

fn box3(v: [&catallax_numbers::Real; 3]) -> [Interval; 3] {
    v.map(|x| x.approx())
}
fn dot3(a: &[Interval; 3], b: &[Interval; 3]) -> Interval {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross3(a: &[Interval; 3], b: &[Interval; 3]) -> [Interval; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn unit(v: &[Interval; 3]) -> Option<[Interval; 3]> {
    let length = root(dot3(v, v));
    (length.lo() > 0.0).then(|| v.map(|x| x / length))
}

impl Frame {
    fn new(direction: &Vector3) -> Option<Self> {
        let up = unit(&box3([&direction.x, &direction.y, &direction.z]))?;
        let least = (0..3)
            .min_by(|&i, &j| up[i].mid().abs().total_cmp(&up[j].mid().abs()))
            .expect("three axes");
        let axis = std::array::from_fn(|i| point(if i == least { 1.0 } else { 0.0 }));
        let first = unit(&cross3(&up, &axis))?;
        let second = unit(&cross3(&up, &first))?;
        Some(Self {
            up,
            across: [first, second],
        })
    }
    fn plan(&self, p: &Point3) -> Plan {
        let p = box3([&p.x, &p.y, &p.z]);
        self.across.each_ref().map(|way| dot3(way, &p))
    }
    fn height(&self, p: &Point3) -> Interval {
        dot3(&self.up, &box3([&p.x, &p.y, &p.z]))
    }
}

/// The pieces of a circular arc from `a` to `b` counter-clockwise in plan, or
/// of the whole circle.
fn turned(centre: Plan, square: Interval, ends: Option<[Plan; 2]>) -> Vec<Piece> {
    let angle = |p: Plan| {
        let way = between(centre, p);
        way[1].mid().atan2(way[0].mid())
    };
    let radius = root(square);
    // A direction chosen in machine numbers gives a true point of the circle.
    let at = |angle: f64| {
        let way = [point(angle.cos()), point(angle.sin())];
        along(centre, way, radius / root(dot(way, way)))
    };
    let full = std::f64::consts::TAU;
    let (from, sweep) = match ends {
        None => (0.0, full),
        Some([a, b]) => (angle(a), (angle(b) - angle(a)).rem_euclid(full)),
    };
    let count = (sweep / std::f64::consts::FRAC_PI_2).ceil().max(1.0) as usize;
    let mut points: Vec<Plan> = (0..=count)
        .map(|i| at(from + sweep * i as f64 / count as f64))
        .collect();
    match ends {
        None => points[count] = points[0],
        Some([a, b]) => {
            points[0] = a;
            points[count] = b;
        }
    }
    points
        .windows(2)
        .map(|p| Piece::arc(p[0], p[1], (centre, square)))
        .collect()
}

/// One body sorted along the direction.
#[derive(Default)]
struct Sorted {
    bands: Vec<Band>,
    caps: Vec<FaceId>,
    /// Faces that neither hold the direction nor are square to it.
    others: Vec<FaceId>,
}

struct Sorter<'a> {
    model: &'a Model,
    direction: &'a Vector3,
    frame: &'a Frame,
}

impl Sorter<'_> {
    fn position(&self, vertex: catallax_topology::VertexId) -> Point3 {
        self.model.geom().position(self.model.vertex(vertex).point)
    }

    /// An edge at one height as plan pieces, or `None` for an edge that runs
    /// along the direction or any other way.
    fn level(&self, edge: EdgeId, dec: &mut Decider) -> Result<Option<Vec<Piece>>, Refusal> {
        let edge = self.model.edge(edge);
        let ends = [edge.start, edge.end].map(|v| v.map(|v| self.frame.plan(&self.position(v))));
        Ok(match self.model.geom().curve(edge.curve) {
            Curve::Line(line) if zero(&line.dir.dot(self.direction), dec)? => match ends {
                [Some(a), Some(b)] => Some(vec![Piece::span(vec![a, b])]),
                _ => None,
            },
            Curve::Circle(circle)
                if zero(&circle.normal.cross(self.direction).norm_squared(), dec)? =>
            {
                let normal = box3([&circle.normal.x, &circle.normal.y, &circle.normal.z]);
                let about = dot3(&normal, &self.frame.up).lo() > 0.0;
                let ends = match ends {
                    [None, None] => None,
                    [Some(a), Some(b)] if edge.start != edge.end => {
                        Some(if (edge.sense == Sense::Same) == about {
                            [a, b]
                        } else {
                            [b, a]
                        })
                    }
                    [Some(_), Some(_)] => None,
                    _ => return Ok(None),
                };
                Some(turned(
                    self.frame.plan(&circle.center),
                    circle.radius_sq.approx(),
                    ends,
                ))
            }
            _ => None,
        })
    }

    /// A plane or cylinder that holds the direction, with straight steps all
    /// round: edges at one height and edges along the direction.
    fn side(&self, face: FaceId, dec: &mut Decider) -> Result<Option<Band>, Refusal> {
        let f = self.model.face(face);
        let mut levels: Vec<(EdgeId, Interval)> = Vec::new();
        let mut upright = 0;
        for lp in &f.loops {
            let Loop::Coedges(coedges) = self.model.loop_(*lp) else {
                return Ok(None);
            };
            for coedge in coedges {
                let &Coedge { edge, .. } = self.model.coedge(*coedge);
                let e = self.model.edge(edge);
                let height = match (e.start, self.model.geom().curve(e.curve)) {
                    (Some(vertex), _) => self.frame.height(&self.position(vertex)),
                    (None, Curve::Circle(circle)) => self.frame.height(&circle.center),
                    _ => return Ok(None),
                };
                match self.model.geom().curve(e.curve) {
                    Curve::Line(line)
                        if zero(&line.dir.cross(self.direction).norm_squared(), dec)? =>
                    {
                        upright += 1;
                    }
                    _ => levels.push((edge, height)),
                }
            }
        }
        let Some(&(_, height)) = levels.first() else {
            return Ok(None);
        };
        let heights = levels.iter().fold([height; 2], |[low, high], (_, h)| {
            [
                if h.mid() < low.mid() { *h } else { low },
                if h.mid() > high.mid() { *h } else { high },
            ]
        });
        let mut pieces = Vec::new();
        for (edge, _) in &levels {
            let Some(level) = self.level(*edge, dec)? else {
                return Ok(None);
            };
            pieces.push(level);
        }
        // One stretch at two heights, joined by two generators or none.
        let full = levels.len() == 2 && (upright == 2 || upright == 0);
        Ok(Some(Band {
            pieces: if full {
                pieces.swap_remove(0)
            } else {
                pieces.into_iter().flatten().collect()
            },
            heights,
            full,
            stretch: None,
        }))
    }

    fn wall(&self, face: FaceId, dec: &mut Decider) -> Result<Option<Band>, Refusal> {
        let Some(wall) = BezierExtrusionWall::of_face(self.model, face, dec)? else {
            return Ok(None);
        };
        let support = wall.support();
        let controls: Vec<Plan> = support
            .controls()
            .iter()
            .map(|p| self.frame.plan(p))
            .collect();
        let steps: Vec<_> = wall.loops().iter().flatten().collect();
        let mut heights: Option<[Interval; 2]> = None;
        let mut shares: Option<[Interval; 2]> = None;
        let widen = |range: &mut Option<[Interval; 2]>, x: Interval| {
            let [low, high] = range.unwrap_or([x; 2]);
            *range = Some([
                if x.mid() < low.mid() { x } else { low },
                if x.mid() > high.mid() { x } else { high },
            ]);
        };
        for step in &steps {
            for vertex in step.ends {
                widen(&mut heights, self.frame.height(&self.position(vertex)));
            }
            if step.along == 0 {
                for x in [&step.from, &step.to] {
                    widen(&mut shares, x.approx());
                }
            }
        }
        let (Some(heights), Some(shares)) = (heights, shares) else {
            return Ok(None);
        };
        // A share is a place along the chord from the profile's start.
        let chord = between(controls[0], controls[controls.len() - 1]);
        let (start, square) = (dot(controls[0], chord), dot(chord, chord));
        Ok(Some(Band {
            pieces: vec![Piece::span(controls)],
            heights,
            full: steps.len() == 4,
            stretch: Some((chord, shares.map(|share| start + share * square))),
        }))
    }

    fn sort(&self, body: BodyId, dec: &mut Decider) -> Result<Option<Sorted>, Refusal> {
        let mut sorted = Sorted::default();
        let mut covered = BTreeSet::new();
        for face in self.model.faces_of_body(body) {
            dec.check_deadline()?;
            let band = match self.model.geom().surface(self.model.face(face).surface) {
                Surface::Plane(plane) => {
                    if zero(&plane.normal.cross(self.direction).norm_squared(), dec)? {
                        sorted.caps.push(face);
                        continue;
                    }
                    if zero(&plane.normal.dot(self.direction), dec)? {
                        self.side(face, dec)?
                    } else {
                        None
                    }
                }
                Surface::Cylinder(cylinder)
                    if zero(&cylinder.axis.cross(self.direction).norm_squared(), dec)? =>
                {
                    self.side(face, dec)?
                }
                Surface::BSpline(SplineSupport::BezierExtrusion(wall))
                    if zero(&wall.direction().cross(self.direction).norm_squared(), dec)? =>
                {
                    self.wall(face, dec)?
                }
                _ => None,
            };
            match band {
                Some(band) => {
                    sorted.bands.push(band);
                    covered.extend(self.edges(face));
                }
                None => sorted.others.push(face),
            }
        }
        // A cap's edge on no side face, such as a chamfer's, stands by itself.
        for &cap in &sorted.caps {
            for edge in self.edges(cap) {
                if !covered.insert(edge) {
                    continue;
                }
                let Some(pieces) = self.level(edge, dec)? else {
                    return Ok(None);
                };
                let Surface::Plane(plane) = self.model.geom().surface(self.model.face(cap).surface)
                else {
                    unreachable!("a cap is planar")
                };
                let height = self.frame.height(&plane.origin);
                sorted.bands.push(Band {
                    pieces,
                    heights: [height; 2],
                    full: true,
                    stretch: None,
                });
            }
        }
        Ok(Some(sorted))
    }

    fn edges(&self, face: FaceId) -> Vec<EdgeId> {
        self.model
            .face(face)
            .loops
            .iter()
            .filter_map(|lp| match self.model.loop_(*lp) {
                Loop::Coedges(coedges) => Some(coedges),
                Loop::Vertex(_) => None,
            })
            .flatten()
            .map(|coedge| self.model.coedge(*coedge).edge)
            .collect()
    }

    /// Whether an outline of the first body's caps lies in a cap of the second,
    /// seen along the direction, for outlines that nowhere meet in plan.
    fn inside(
        &self,
        scratch: &mut Model,
        (from, into): (&Sorted, &Sorted),
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let reach = into.bands.iter().flat_map(|band| &band.pieces).fold(
            [[f64::INFINITY, f64::NEG_INFINITY]; 2],
            |r, piece| {
                let b = piece.bounds();
                [0, 1].map(|k| [r[k][0].min(b[k][0]), r[k][1].max(b[k][1])])
            },
        );
        for &cap in &from.caps {
            for lp in &self.model.face(cap).loops {
                let Loop::Coedges(coedges) = self.model.loop_(*lp) else {
                    return Ok(true);
                };
                let corners: Vec<Point3> = coedges
                    .iter()
                    .map(|coedge| self.model.edge(self.model.coedge(*coedge).edge))
                    .map(
                        |edge| match (edge.start, self.model.geom().curve(edge.curve)) {
                            (Some(vertex), _) => Some(self.position(vertex)),
                            // Any point of a ring is as good as a corner.
                            (None, Curve::Circle(circle)) => {
                                let way = &circle.ref_dir;
                                let share = (&circle.radius_sq / &way.norm_squared()).sqrt();
                                Some(circle.center.plus(&way.scaled(&share)))
                            }
                            _ => None,
                        },
                    )
                    .collect::<Option<_>>()
                    .unwrap_or_default();
                let Some(corner) = corners.first() else {
                    return Ok(true);
                };
                let outside = corners.iter().any(|corner| {
                    let at = self.frame.plan(corner);
                    (0..2).any(|k| at[k].hi() < reach[k][0] || reach[k][1] < at[k].lo())
                });
                if outside {
                    continue;
                }
                for &other in &into.caps {
                    let Surface::Plane(plane) =
                        self.model.geom().surface(self.model.face(other).surface)
                    else {
                        unreachable!("a cap is planar")
                    };
                    let rise = &plane.origin.minus(corner).dot(self.direction)
                        / &self.direction.norm_squared();
                    let over = corner.plus(&self.direction.scaled(&rise));
                    if catallax_boolean::face_contains(scratch, other, &over, dec)? {
                        return Ok(true);
                    }
                }
            }
        }
        Ok(false)
    }
}

struct Node {
    lower: f64,
    bands: [usize; 2],
    pieces: [Piece; 2],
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
    /// The least bound comes out first.
    fn cmp(&self, other: &Self) -> Ordering {
        other
            .lower
            .total_cmp(&self.lower)
            .then_with(|| other.bands.cmp(&self.bands))
    }
}

/// Bounds of the least distance between two sets of bands. In plan alone the
/// heights count for nothing and the search ends once the sets are apart.
fn least(
    a: &[Band],
    b: &[Band],
    plan: bool,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Result<[f64; 2], Refusal> {
    let rise = |x: &Band, y: &Band| -> Interval {
        if plan {
            return point(0.0);
        }
        let gap = |low: &Band, high: &Band| high.heights[0] - low.heights[1];
        let (up, down) = (gap(x, y), gap(y, x));
        Interval::new(
            up.lo().max(down.lo()).max(0.0),
            up.hi().max(down.hi()).max(0.0),
        )
        .unwrap_or_else(Interval::entire)
    };
    let boxes = |bands: &[Band]| -> Vec<[[f64; 2]; 2]> {
        bands
            .iter()
            .map(|band| {
                band.pieces
                    .iter()
                    .map(Piece::bounds)
                    .reduce(|r, b| [0, 1].map(|k| [r[k][0].min(b[k][0]), r[k][1].max(b[k][1])]))
                    .unwrap_or([[f64::NEG_INFINITY, f64::INFINITY]; 2])
            })
            .collect()
    };
    let (a_boxes, b_boxes) = (boxes(a), boxes(b));
    let whole = |flat: f64, rise: Interval| {
        let (flat, rise) = (point(flat), point(rise.lo()));
        root(flat * flat + rise * rise).lo().max(0.0)
    };
    let mut starts = Vec::with_capacity(a.len() * b.len());
    for (i, x) in a_boxes.iter().enumerate() {
        for (j, y) in b_boxes.iter().enumerate() {
            let side = |k: usize| {
                (point(y[k][0]) - point(x[k][1]))
                    .lo()
                    .max((point(x[k][0]) - point(y[k][1])).lo())
                    .max(0.0)
            };
            let (u, v) = (point(side(0)), point(side(1)));
            let flat = root(u * u + v * v).lo().max(0.0);
            starts.push((whole(flat, rise(&a[i], &b[j])), i, j));
        }
    }
    starts.sort_by(|x, y| x.0.total_cmp(&y.0).then((x.1, x.2).cmp(&(y.1, y.2))));
    let size = a_boxes
        .iter()
        .chain(&b_boxes)
        .flatten()
        .flatten()
        .fold(0.0_f64, |m, x| m.max(x.abs()));
    let relative = accuracy.relative.to_f64_nearest().max(1e-12);
    let mut upper = f64::INFINITY;
    let mut open: BinaryHeap<Node> = BinaryHeap::new();
    let mut starts = starts.into_iter().peekable();
    let mut cells = 0;
    let visit =
        |bands: [usize; 2], pieces: [Piece; 2], open: &mut BinaryHeap<Node>, upper: &mut f64| {
            let (x, y) = (&a[bands[0]], &b[bands[1]]);
            if !x.reaches(&pieces[0]) || !y.reaches(&pieces[1]) {
                return;
            }
            let rise = rise(x, y);
            for p in pieces[0].ends() {
                for q in pieces[1].ends() {
                    if x.holds(p) && y.holds(q) {
                        let way = between(p, q);
                        *upper = upper.min(root(dot(way, way) + rise * rise).hi());
                    }
                }
            }
            let lower = whole(pieces[0].apart(&pieces[1]), rise);
            if lower < *upper {
                open.push(Node {
                    lower,
                    bands,
                    pieces,
                });
            }
        };
    loop {
        let next = match (open.peek(), starts.peek()) {
            (Some(node), Some(start)) => node.lower.min(start.0),
            (Some(node), None) => node.lower,
            (None, Some(start)) => start.0,
            (None, None) => return Ok([upper, upper]),
        };
        if next >= upper - (relative * upper).max(size * 1e-14) || plan && next > 0.0 {
            return Ok([next.min(upper), upper]);
        }
        dec.check_deadline()?;
        cells += 1;
        if cells > CELLS {
            return Ok([next, upper]);
        }
        if starts.peek().is_some_and(|start| start.0 <= next) {
            let (_, i, j) = starts.next().expect("peeked");
            for p in &a[i].pieces {
                for q in &b[j].pieces {
                    visit([i, j], [p.clone(), q.clone()], &mut open, &mut upper);
                }
            }
            continue;
        }
        let Node { bands, pieces, .. } = open.pop().expect("peeked");
        let [p, q] = pieces;
        if p.size() >= q.size() {
            for p in p.halves() {
                visit(bands, [p, q.clone()], &mut open, &mut upper);
            }
        } else {
            for q in q.halves() {
                visit(bands, [p.clone(), q], &mut open, &mut upper);
            }
        }
    }
}

/// The gap between two solids of which at least one has a spline wall, where
/// both are built along the wall's direction and are apart in plan. `None`
/// leaves the question to the search by strata.
pub(super) fn gap(
    model: &Model,
    bodies: [BodyId; 2],
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Result<Option<Answer<Enclosure>>, Refusal> {
    let direction = bodies.iter().find_map(|body| {
        model.faces_of_body(*body).into_iter().find_map(|face| {
            match model.geom().surface(model.face(face).surface) {
                Surface::BSpline(SplineSupport::BezierExtrusion(wall)) => {
                    Some(wall.direction().clone())
                }
                _ => None,
            }
        })
    });
    let Some(direction) = direction else {
        return Ok(None);
    };
    let Some(frame) = Frame::new(&direction) else {
        return Ok(None);
    };
    let sorter = Sorter {
        model,
        direction: &direction,
        frame: &frame,
    };
    let (Some(a), Some(b)) = (sorter.sort(bodies[0], dec)?, sorter.sort(bodies[1], dec)?) else {
        return Ok(None);
    };
    if least(&a.bands, &b.bands, true, accuracy, dec)?[0] <= 0.0 {
        return Ok(None);
    }
    let mut scratch = model.clone();
    if sorter.inside(&mut scratch, (&a, &b), dec)? || sorter.inside(&mut scratch, (&b, &a), dec)? {
        return Ok(None);
    }
    let [mut low, high] = least(&a.bands, &b.bands, false, accuracy, dec)?;
    // A face of any other kind is no nearer than its box.
    for (own, other) in [(&a, bodies[1]), (&b, bodies[0])] {
        for &face in &own.others {
            let near = crate::face_bounding_box(model, face, &coarse(), dec)?;
            for other in model.faces_of_body(other) {
                let far = crate::face_bounding_box(model, other, &coarse(), dec)?;
                if !near.marks.is_empty() || !far.marks.is_empty() {
                    return Ok(None);
                }
                let gap = (0..3)
                    .map(|k| {
                        (&far.value.min[k] - &near.value.max[k])
                            .max(&near.value.min[k] - &far.value.max[k])
                    })
                    .fold(Rational::zero(), Rational::max);
                low = low.min(Interval::from_rational(&gap).lo());
            }
        }
    }
    let (Some(lo), Some(hi)) = (
        Rational::from_f64_exact(low),
        Rational::from_f64_exact(high),
    ) else {
        return Ok(None);
    };
    if lo <= Rational::zero() {
        return Ok(None);
    }
    let enclosure = Enclosure { lo, hi };
    let mut marks = MarkLog::new();
    accuracy.mark(&mut marks, &[&enclosure], "minimum distance");
    Ok(Some(Answer::with_marks(enclosure, marks)))
}

fn coarse() -> Accuracy {
    Accuracy {
        relative: Rational::zero(),
        absolute: Rational::from_ratio(1, 1_000_000).expect("nonzero"),
    }
}
