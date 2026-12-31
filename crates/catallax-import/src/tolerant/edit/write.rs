//! Writes a binary64 solid as STEP, with a u/v curve for every edge on a
//! curved face and the solid's tolerance in the header.

use std::collections::{BTreeSet, HashMap};
use std::fmt::Write as _;

use catallax_numbers::{Decider, Refusal};
use catallax_shapes::binary64::Jet;

use super::boolean::JOIN;
use super::geom::{
    Bounds, Curve, Frame, Node, Patch, Profile, Spline, Surface, Uv, V, add, along, cross, dist,
    dot, mul, norm, sub, unit,
};
use super::solid::{Edge, Read, Solid, Use, refuse};
use crate::tolerant::reading::Written as Known;

/// How the path of a use goes on from a pole, where the parameter that goes
/// round has no value: along the shrunk side with the face on its left
/// ([`super::outline::flat`]).
struct Round {
    /// Where the use before ended.
    from: Uv,
    /// The parameter that goes round, and the way it goes: up or down.
    free: usize,
    way: f64,
    /// Whether the use before was of the same edge, so that the path goes
    /// all the way round.
    whole: bool,
}

/// The bytes, and the ADVANCED_FACE written for each face. A face that lies
/// in separate parts is written as a face for each.
pub(crate) struct Written {
    pub bytes: Vec<u8>,
    pub faces: Vec<u64>,
    /// Whether a patch in it is longer than the body has it.
    pub longer: bool,
    /// The face of the solid that each face written is, or is a part of.
    pub sources: Vec<usize>,
    /// The edges and u/v curves as they were written.
    pub known: Known,
}

impl Written {
    /// Each face written, with the face of the solid that it is or is a part of.
    pub fn whose(&self) -> impl Iterator<Item = (u64, usize)> {
        self.faces.iter().copied().zip(self.sources.iter().copied())
    }
}

struct Text {
    text: String,
    next: u64,
    /// The points of splines written so far, by the bits of their numbers.
    controls: HashMap<Vec<u64>, u64>,
}

fn number(x: f64) -> String {
    let s = format!("{:?}", x + 0.0);
    match s.split_once('e') {
        Some((mantissa, power)) => {
            let dot = if mantissa.contains('.') { "" } else { "." };
            format!("{mantissa}{dot}E{power}")
        }
        None => s,
    }
}

fn numbers(v: &[f64]) -> String {
    let all: Vec<String> = v.iter().map(|x| number(*x)).collect();
    format!("({})", all.join(","))
}

fn ids(v: &[u64]) -> String {
    let all: Vec<String> = v.iter().map(|x| format!("#{x}")).collect();
    format!("({})", all.join(","))
}

impl Text {
    fn add(&mut self, body: &str) -> u64 {
        let id = self.next;
        self.next += 1;
        writeln!(self.text, "#{id}={body};").expect("writing to a string");
        id
    }
    fn point(&mut self, p: &[f64]) -> u64 {
        self.add(&format!("CARTESIAN_POINT('',{})", numbers(p)))
    }
    /// A point of a spline, written once: neighbours have the points of the side
    /// between them in common, and a file is read back by its length.
    fn control(&mut self, p: &[f64]) -> u64 {
        let bits: Vec<u64> = p.iter().map(|x| (x + 0.0).to_bits()).collect();
        if let Some(id) = self.controls.get(&bits) {
            return *id;
        }
        let id = self.point(p);
        self.controls.insert(bits, id);
        id
    }
    fn direction(&mut self, d: &[f64]) -> u64 {
        self.add(&format!("DIRECTION('',{})", numbers(d)))
    }
    fn placement(&mut self, f: &Frame) -> u64 {
        let (o, z, x) = (self.point(&f.o), self.direction(&f.z), self.direction(&f.x));
        self.add(&format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"))
    }
    fn line(&mut self, o: &[f64], d: &[f64]) -> u64 {
        let size = d.iter().map(|x| x * x).sum::<f64>().sqrt();
        let way: Vec<f64> = d.iter().map(|x| x / size).collect();
        let (p, w) = (self.point(o), self.direction(&way));
        let v = self.add(&format!("VECTOR('',#{w},{})", number(size)));
        self.add(&format!("LINE('',#{p},#{v})"))
    }
    fn spline<const D: usize>(&mut self, s: &Spline<D>) -> u64 {
        let controls: Vec<u64> = s.controls.iter().map(|p| self.control(p)).collect();
        let (times, knots) = knots(&s.knots);
        let head = format!("{},{}", s.degree, ids(&controls));
        let tail = "UNSPECIFIED";
        match s.weights.as_ref().filter(|w| uneven(w)) {
            None => self.add(&format!(
                "B_SPLINE_CURVE_WITH_KNOTS('',{head},.{tail}.,.F.,.F.,{times},{knots},.{tail}.)"
            )),
            Some(w) => self.add(&format!(
                "(BOUNDED_CURVE()B_SPLINE_CURVE({head},.{tail}.,.F.,.F.)B_SPLINE_CURVE_WITH_KNOTS({times},{knots},.{tail}.)CURVE()GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE({})REPRESENTATION_ITEM(''))",
                numbers(w)
            )),
        }
    }
    fn curve(&mut self, c: &Curve) -> u64 {
        match c {
            Curve::Line { o, d } => self.line(o, d),
            Curve::Ellipse { f, a, b } => {
                let p = self.placement(f);
                match c.radius() {
                    Some(r) => self.add(&format!("CIRCLE('',#{p},{})", number(r))),
                    None => self.add(&format!("ELLIPSE('',#{p},{},{})", number(*a), number(*b))),
                }
            }
            Curve::Hyperbola { f, a, b } => {
                let p = self.placement(f);
                self.add(&format!("HYPERBOLA('',#{p},{},{})", number(*a), number(*b)))
            }
            Curve::Parabola { f, focal } => {
                let p = self.placement(f);
                self.add(&format!("PARABOLA('',#{p},{})", number(*focal)))
            }
            Curve::Spline(s) => self.spline(s),
        }
    }
    /// The curve of an edge. A spline is written over the edge and no farther: one
    /// that comes by an end of the edge again lets a reader take that place for the
    /// end, and nothing else in the file says which is meant.
    fn edge_curve(&mut self, e: &Edge) -> u64 {
        if let Curve::Spline(s) = &*e.curve {
            let ([low, high], [from, to]) = (s.domain(), e.range);
            let near = 1e-9 * (high - low);
            if from > low + near || to < high - near {
                return self.spline(&s.stretch([from.max(low), to.min(high)]));
            }
        }
        self.curve(&e.curve)
    }
    fn patch(&mut self, p: &Patch) -> u64 {
        let rows: Vec<String> = p
            .controls
            .iter()
            .map(|row| {
                let row: Vec<u64> = row.iter().map(|q| self.control(q)).collect();
                ids(&row)
            })
            .collect();
        let (mu, ku) = knots(&p.knots[0]);
        let (mv, kv) = knots(&p.knots[1]);
        let head = format!(
            "{},{},({}),.UNSPECIFIED.,.F.,.F.,.F.",
            p.degree[0],
            p.degree[1],
            rows.join(",")
        );
        let tail = format!("{mu},{mv},{ku},{kv},.UNSPECIFIED.");
        match p
            .weights
            .as_ref()
            .filter(|w| uneven(&w.iter().flatten().copied().collect::<Vec<_>>()))
        {
            None => self.add(&format!("B_SPLINE_SURFACE_WITH_KNOTS('',{head},{tail})")),
            Some(w) => {
                let w: Vec<String> = w.iter().map(|row| numbers(row)).collect();
                self.add(&format!(
                    "(BOUNDED_SURFACE()B_SPLINE_SURFACE({head})B_SPLINE_SURFACE_WITH_KNOTS({tail})GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE(({}))REPRESENTATION_ITEM('')SURFACE())",
                    w.join(",")
                ))
            }
        }
    }
    fn surface(&mut self, s: &Surface) -> u64 {
        match s {
            Surface::Plane(f) => {
                let p = self.placement(f);
                self.add(&format!("PLANE('',#{p})"))
            }
            Surface::Cylinder { f, r } => {
                let p = self.placement(f);
                self.add(&format!("CYLINDRICAL_SURFACE('',#{p},{})", number(*r)))
            }
            Surface::Cone { f, r, slope } => {
                // STEP wants a radius that is not negative and an angle that
                // opens along the axis.
                let (f, r, slope) = cone_frame(f, *r, *slope);
                let p = self.placement(&f);
                self.add(&format!(
                    "CONICAL_SURFACE('',#{p},{},{})",
                    number(r),
                    number(libm::atan(slope))
                ))
            }
            Surface::Sphere { f, r } => {
                let p = self.placement(f);
                self.add(&format!("SPHERICAL_SURFACE('',#{p},{})", number(*r)))
            }
            Surface::Torus { f, major, minor } => {
                let p = self.placement(f);
                self.add(&format!(
                    "TOROIDAL_SURFACE('',#{p},{},{})",
                    number(*major),
                    number(*minor)
                ))
            }
            Surface::Patch(p) => self.patch(p),
            Surface::Revolution { curve, f, range } => {
                let c = self.curve(curve);
                let range = arc_turn(curve, *range);
                let c = if curve.period().is_some() || matches!(**curve, Curve::Line { .. }) {
                    self.add(&format!(
                        "TRIMMED_CURVE('',#{c},(PARAMETER_VALUE({})),(PARAMETER_VALUE({})),.T.,.PARAMETER.)",
                        number(range[0]),
                        number(range[1])
                    ))
                } else {
                    c
                };
                let (o, z) = (self.point(&f.o), self.direction(&f.z));
                let a = self.add(&format!("AXIS1_PLACEMENT('',#{o},#{z})"));
                self.add(&format!("SURFACE_OF_REVOLUTION('',#{c},#{a})"))
            }
        }
    }
}

/// The arc of a turned face's profile as it is written: on the turn of its
/// curve that starts from zero, where the curve closes and the arc is less
/// than the whole of it. A reader that takes an arc to have two ends takes no
/// other turn of the curve for it, and the ends it reads start from zero.
fn arc_turn(curve: &Curve, range: [f64; 2]) -> [f64; 2] {
    match curve.period() {
        Some(turn) if range[1] - range[0] < turn * (1.0 - 1e-9) => {
            let start = range[0].rem_euclid(turn);
            [start, start + (range[1] - range[0])]
        }
        _ => range,
    }
}

/// A cone's frame with the half angle positive, and with a radius at its
/// origin that is not negative.
fn cone_frame(f: &Frame, r: f64, slope: f64) -> (Frame, f64, f64) {
    if slope >= 0.0 && r >= 0.0 {
        return (*f, r, slope);
    }
    if r >= 0.0 {
        // Turned over about its x direction: the angle and height reverse.
        let turned = Frame {
            y: mul(f.y, -1.0),
            z: mul(f.z, -1.0),
            ..*f
        };
        return (turned, r, -slope);
    }
    let moved = Frame {
        o: along(f.o, f.z, -r / slope),
        ..*f
    };
    cone_frame(&moved, 0.0, slope)
}

fn uneven(w: &[f64]) -> bool {
    w.iter().any(|x| (x - w[0]).abs() > 1e-15 * w[0].abs())
}

fn knots(all: &[f64]) -> (String, String) {
    let mut values: Vec<f64> = Vec::new();
    let mut times: Vec<usize> = Vec::new();
    for &k in all {
        if values.last().is_some_and(|last| k <= *last) {
            *times.last_mut().expect("a knot") += 1;
        } else {
            values.push(k);
            times.push(1);
        }
    }
    let times: Vec<String> = times.iter().map(usize::to_string).collect();
    (format!("({})", times.join(",")), numbers(&values))
}

/// A curve in a surface's parameters, at the parameters of the edge's curve.
#[derive(Clone)]
pub(crate) enum Trace {
    Line { o: Uv, d: Uv },
    Fit(Spline<2>),
}
impl Trace {
    /// Moves one end of the path over a range, and what is near it less and less. On a
    /// patch the path stays in it.
    fn move_end(&mut self, [a, b]: [f64; 2], low: bool, by: Uv, surface: &Surface) {
        if let Self::Line { .. } = self {
            *self = Self::Fit(Spline {
                degree: 1,
                knots: vec![a, a, b, b],
                controls: vec![self.at(a), self.at(b)],
                weights: None,
                kept: Default::default(),
            });
        }
        if let Self::Fit(s) = self {
            let count = s.controls.len();
            let from = s.controls[if low { 0 } else { count - 1 }];
            let away = |p: Uv| (p[0] - from[0]).hypot(p[1] - from[1]);
            // Eight times as far as it moves: its way there hardly turns, and what lies
            // farther stays on the edge.
            let far = s.controls.iter().map(|p| away(*p)).fold(0.0, f64::max);
            let long = far.min(8.0 * by[0].hypot(by[1])).max(f64::MIN_POSITIVE);
            let mut near = true;
            for k in 0..count {
                let p = &mut s.controls[if low { k } else { count - 1 - k }];
                let share = 1.0 - away(*p) / long;
                near &= share > 0.0;
                if near {
                    *p = std::array::from_fn(|i| p[i] + share * by[i]);
                    if let Surface::Patch(patch) = surface {
                        let d = patch.domain();
                        *p = std::array::from_fn(|i| p[i].clamp(d[i][0], d[i][1]));
                    }
                }
            }
        }
    }
    pub(super) fn at(&self, t: f64) -> Uv {
        match self {
            Self::Line { o, d } => [o[0] + d[0] * t, o[1] + d[1] * t],
            Self::Fit(s) => s.at(t).0,
        }
    }
    /// The straight path over the range of its edge, with an end at each end of it.
    /// OpenCASCADE takes some arcs a turn before their range, and has an endless line
    /// a turn away there; beside a spline it drops one.
    fn over(&self, [low, high]: [f64; 2]) -> Spline<2> {
        Spline {
            degree: 1,
            knots: vec![low, low, high, high],
            controls: vec![self.at(low), self.at(high)],
            weights: None,
            kept: Default::default(),
        }
    }
}

/// A face's surface as it is written. A ball's poles stand away from the
/// face's edges, where their u/v curves would turn too fast to follow, and
/// off the face where it leaves two opposite points free, unless the face is
/// cut along a seam.
pub(crate) fn surface_of(solid: &Solid, face: usize) -> Surface {
    framed_at(solid, face, CLEAR)
}

/// The surface of a face that is cut no more, as it is written: as
/// [`surface_of`], and where a part of a ball has no two opposite points
/// that far from its edges, with its poles as far off as they can be.
pub(crate) fn surface_written(solid: &Solid, face: usize) -> Surface {
    super::outline::off_first_line(solid, face, framed_at(solid, face, 0.05))
}

/// The least sine of the angle between a ball's pole and the edges of a face
/// written on it: 17 degrees.
pub(super) const CLEAR: f64 = 0.3;

fn framed_at(solid: &Solid, face: usize, least: f64) -> Surface {
    let f = &solid.faces[face];
    let uses: Vec<Use> = f.loops.iter().flatten().copied().collect();
    let seam = uses
        .iter()
        .enumerate()
        .any(|(i, u)| uses[..i].iter().any(|v| v.edge == u.edge));
    if seam {
        return as_written(&f.surface);
    }
    let points: Vec<V> = uses
        .iter()
        .flat_map(|u| {
            let e = &solid.edges[u.edge];
            (0..=48).map(|k| {
                e.curve
                    .point(e.range[0] + (e.range[1] - e.range[0]) * f64::from(k) / 48.0)
            })
        })
        .collect();
    let away = f.surface.away_from(&points);
    // Poles that are clear of the edges may still be on the face, with a
    // boundary that winds round one. Where there are two opposite points
    // the face is not on, the poles go there.
    if matches!(away, Surface::Sphere { .. })
        && !uses.is_empty()
        && !super::outline::clear_of_poles(solid, face, &away)
    {
        let framed = super::outline::framed(solid, face, &points, CLEAR).or_else(|| {
            (least < CLEAR)
                .then(|| super::outline::framed(solid, face, &points, least))
                .flatten()
        });
        if let Some(framed) = framed {
            return framed;
        }
    }
    as_written(&away)
}

/// Carries a patch on to where its loose edges are, for a body that is to be written, as
/// far as its own shape goes on: a straight sheet at its side may fold back over the face.
/// Such an edge is then nearer to its face, so it is measured again, and the file states
/// no more than what it holds. Gives whether there was such a patch.
fn lengthen(solid: &mut Solid, dec: &mut Decider) -> Result<bool, Refusal> {
    let mut again: BTreeSet<usize> = BTreeSet::new();
    let mut longer = false;
    for i in 0..solid.faces.len() {
        let face = &solid.faces[i];
        let Surface::Patch(patch) = &*face.surface else {
            continue;
        };
        let uses: Vec<Use> = face.loops.iter().flatten().copied().collect();
        let past = past_side(solid, &uses, &face.surface);
        if past > SHORT {
            let grown = patch.grown(1.5 * past);
            if grown.knots == patch.knots {
                continue;
            }
            solid.faces[i].surface = std::sync::Arc::new(Surface::Patch(grown));
            longer = true;
            let loose = uses.iter().map(|u| u.edge);
            again.extend(loose.filter(|edge| solid.edges[*edge].tol > SHORT));
        }
    }
    for edge in &again {
        solid.edges[*edge].tol = 0.0;
    }
    let ends: BTreeSet<usize> = again.iter().flat_map(|e| solid.edges[*e].ends).collect();
    for v in ends {
        let at = solid.edges.iter().filter(|e| e.ends.contains(&v));
        let off = at.flat_map(|e| {
            let from = |k: usize| dist(e.curve.point(e.range[k]), solid.vertices[v].p);
            let own = [0, 1].into_iter().filter(|k| e.ends[*k] == v);
            own.map(|k| e.tol.max(1.1 * from(k))).collect::<Vec<_>>()
        });
        solid.vertices[v].tol = off.fold(0.0, f64::max);
    }
    if !again.is_empty() {
        solid.measure(&|edge| again.contains(&edge), dec)?;
    }
    Ok(longer)
}

/// How long the patches of a body are written.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Patches {
    /// As far as their loose edges need ([`lengthen`]).
    Longer,
    /// As they are. A loose edge is only farther off then.
    Own,
}

/// Writes a body with longer patches, and where that is refused with the ones it
/// has.
pub(super) fn longer_or_own<T>(
    solid: &Solid,
    dec: &mut Decider,
    write: impl Fn(&Solid, &mut Decider) -> Result<T, Refusal>,
) -> Result<T, Refusal> {
    let mut longer = solid.clone();
    let done =
        lengthen(&mut longer, dec).and_then(|any| any.then(|| write(&longer, dec)).transpose());
    match done {
        Ok(Some(done)) => Ok(done),
        Err(why) if why.code.starts_with("numbers.") => Err(why),
        _ => write(solid, dec),
    }
}

/// How far the loose edges of a face lie past the sides of its patch. The path of such
/// an edge is pressed onto the side, and that of the next one runs along the side too
/// before it gets to their corner: the boundary then crosses itself there.
fn past_side(solid: &Solid, uses: &[Use], surface: &Surface) -> f64 {
    let loose = uses.iter().map(|u| &solid.edges[u.edge]);
    let points = loose.filter(|e| e.tol > SHORT).flat_map(|e| {
        let at = |k: u32| e.range[0] + (e.range[1] - e.range[0]) * f64::from(k) / 16.0;
        (0..=16).map(move |k| e.curve.point(at(k)))
    });
    let past = points.filter_map(|p| {
        let foot = surface.foot(p, None);
        let off = sub(p, surface.point(foot.uv));
        foot.border
            .then(|| norm(along(off, foot.normal, -dot(off, foot.normal))))
    });
    past.fold(0.0, f64::max)
}

/// The surface as it is written: a cone may have been turned over, and a
/// torus that reaches its own axis is its outer sheet, an arc turned round it.
fn as_written(s: &Surface) -> Surface {
    match s {
        Surface::Cone { f, r, slope } => {
            let (f, r, slope) = cone_frame(f, *r, *slope);
            Surface::Cone { f, r, slope }
        }
        Surface::Torus { f, major, minor } if minor >= major => {
            let half = libm::acos(-major / minor);
            let (s, c) = libm::sincos(half);
            let x = add(mul(f.x, c), mul(f.z, -s));
            let y = add(mul(f.x, s), mul(f.z, c));
            Surface::Revolution {
                curve: Profile::from(Curve::circle(
                    Frame {
                        o: along(f.o, f.x, *major),
                        x,
                        y,
                        z: cross(x, y),
                    },
                    *minor,
                )),
                f: *f,
                range: [0.0, 2.0 * half],
            }
        }
        _ => s.clone(),
    }
}

/// How close the path of an edge in a face's parameters is held to the face,
/// and so how close two places of the face are that the path takes for one.
pub(super) const CLOSE: f64 = 1e-6;

/// How near a path of a STEP file is brought to its edge where halving does it: a reader
/// that mends nothing, as OpenCASCADE's plain one, drops a path 1e-7 mm from its edge.
const FINER: f64 = 5e-8;

/// How far in space a seam's path may stay from the one beside it at a loose corner.
/// OpenCASCADE reads a plate right with 2.7e-6 mm there, and not a rod with 0.0024 mm.
const SEAM_LOOSE: f64 = 1e-5;

/// How many rounds of halving try for [`FINER`]. A stretch still off by then ends
/// beside a pole or over a crease, and is held to [`CLOSE`].
const FINE: usize = 16;

/// The parameters of an edge's points on a face, as one unbroken path that
/// goes on from `last`. `seam` says that the face uses the edge twice, and
/// `beside` how far the face's seams are from the borders of its patch. The path is
/// brought `fine` near the edge where halving does it.
#[allow(clippy::too_many_arguments)]
fn trace(
    surface: &Surface,
    solid: &Solid,
    (u, seam, beside_border): (Use, bool, f64),
    last: Option<Uv>,
    round: Option<Round>,
    left: V,
    fine: f64,
    dec: &mut Decider,
) -> Result<Trace, Refusal> {
    let e = &solid.edges[u.edge];
    let [a, b] = e.range;
    let span = b - a;
    let periods = surface.periods();
    let patch = match surface {
        Surface::Patch(p) => Some(p),
        _ => None,
    };
    // Whether a patch meets itself along each pair of borders.
    let closed = patch.map_or([false; 2], Patch::closed);
    let wrap: [Option<f64>; 2] = std::array::from_fn(|i| {
        periods[i].or_else(|| {
            closed[i].then(|| {
                let d = patch.expect("a patch").domain()[i];
                d[1] - d[0]
            })
        })
    });
    // How far apart two values of a parameter may be and name one place of
    // the face: as far as moves the point by less than the path is held to
    // it. A foot is found to no more than that. On a seam it falls on either
    // side, and beside a pole, where a whole range of the angle is one place
    // to the last digit, at any angle: a quarter turn stands for that.
    let give = |uv: Uv, i: usize, w: f64| -> f64 {
        let (_, du, dv) = surface.at(uv);
        let rate = norm(if i == 0 { du } else { dv });
        if rate * 0.25 * w > CLOSE {
            CLOSE / rate
        } else {
            0.25 * w
        }
    };
    // How far past a border of a patch an edge may be and still be at it: as far as
    // its corners are loose. A file of few digits ends an edge that far past the
    // seam, and a path that went on there would be a whole turn away.
    let loose = 2.0
        * (e.range.into_iter().zip(e.ends))
            .map(|(t, v)| dist(e.curve.point(t), solid.vertices[v].p))
            .fold(e.tol, f64::max)
        + beside_border;
    let past = |uv: Uv, i: usize, w: f64| -> f64 {
        let (_, du, dv) = surface.at(uv);
        let rate = norm(if i == 0 { du } else { dv }).max(f64::MIN_POSITIVE);
        give(uv, i, w).max((loose / rate).clamp(1e-6 * w, 1e-3 * w))
    };
    // What a point's own digits leave of a parameter there. The search for a
    // foot stops where the distance no longer falls in its last digits, and
    // sixteen times that is this much of the parameter: little where the
    // surface moves with it, and much of a turn beside a pole. Where a path
    // is counted in turns, as round a pole, it may be finer than the path is
    // held to the face, and only this is taken for nothing.
    let known = |uv: Uv, i: usize, w: f64| -> f64 {
        let (p, du, dv) = surface.at(uv);
        let rate = norm(if i == 0 { du } else { dv });
        let digits = 64.0 * f64::EPSILON * p.iter().fold(1.0f64, |most, x| most.max(x.abs()));
        if rate * 0.25 * w > digits {
            (digits / rate).max(1e-9 * w)
        } else {
            0.25 * w
        }
    };
    let near = |uv: Uv, to: Uv| -> Uv {
        std::array::from_fn(|i| match wrap[i] {
            Some(w) => {
                let moved = uv[i] + ((to[i] - uv[i]) / w).round() * w;
                match patch {
                    // A patch has no parameters past its borders. A foot
                    // that a whole turn brings past one by no more than it
                    // is known to is at the border.
                    Some(p) => {
                        let (d, past) = (p.domain()[i], past(uv, i, w));
                        if moved >= d[0] - past && moved <= d[1] + past {
                            moved.clamp(d[0], d[1])
                        } else {
                            uv[i]
                        }
                    }
                    None => moved,
                }
            }
            None => uv[i],
        })
    };
    // Read a little inside an end at a pole, where there is no angle.
    let short = [a, b].map(|t| {
        if pole_at(surface, e.curve.point(t)) {
            1e-7 * span
        } else {
            0.0
        }
    });
    let inside = |t: f64| t.clamp(a + short[0], b - short[1]);
    let shape = super::outline::Shape::of(surface);
    // How fast the place on the face moves along the edge, before and after a
    // parameter. The edge's own curve may turn a corner at a knot. An edge beside
    // its face, as in a file of few digits, is farther from the centre the face
    // bends round, or nearer to it, and its place moves slower or faster by that. A
    // path with the wrong pace at its nodes is close only in thousands of pieces.
    let pace = |t: f64, uv: Uv| -> [Uv; 2] {
        let Jet { p, d: [du, dv], dd } = surface.jet(uv);
        let off = sub(e.curve.point(t.clamp(a, b)), p);
        let flat = [dot(du, du), dot(du, dv), dot(dv, dv)];
        let bent: [f64; 3] = std::array::from_fn(|k| flat[k] - dot(off, dd[k]));
        let area = |[x, y, z]: [f64; 3]| x * z - y * y;
        // Past the centre no place is nearest, and beside a pole the angle has none.
        let nearest =
            bent[0] > 0.25 * flat[0] && bent[2] > 0.25 * flat[2] && area(bent) > 0.25 * area(flat);
        let all = if nearest { bent } else { flat };
        // Along a border that the edge is past, the place stays on the border.
        let past: [bool; 2] = std::array::from_fn(|i| {
            patch.is_some_and(|p| {
                let [low, high] = p.domain()[i];
                let d = if i == 0 { du } else { dv };
                let out = dot(off, d) / norm(d).max(f64::MIN_POSITIVE);
                uv[i] <= low && out < -1e-9 || uv[i] >= high && out > 1e-9
            })
        });
        let [x, y, z] = all;
        let det = area(all);
        [-1e-9, 1e-9].map(|side| {
            let c = e.curve.at((t + side * span).clamp(a, b)).1;
            let (g, h) = (dot(c, du), dot(c, dv));
            if past[0] || past[1] {
                let one = |stays: bool, g: f64, x: f64| {
                    if stays || x <= 0.0 { 0.0 } else { g / x }
                };
                [one(past[0], g, x), one(past[1], h, z)]
            } else if det > 1e-18 * x * z && det > 0.0 {
                [(g * z - h * y) / det, (h * x - g * y) / det]
            } else {
                [0.0, if z > 0.0 { h / z } else { 0.0 }]
            }
        })
    };
    // From the place read a little inside on to the edge's own: the angle stays,
    // and the path goes on up to the pole. Were it to wait there, it would have a
    // corner, as large as the edge is long, that no smooth path follows.
    let go_on = |t: f64, mut uv: Uv| -> Uv {
        let on = t - inside(t);
        if on.abs() <= 0.0 {
            return uv;
        }
        let (_, du, dv) = surface.at(uv);
        let width = |i: usize| match patch {
            Some(p) => p.domain()[i][1] - p.domain()[i][0],
            None => wrap[i].unwrap_or(1.0),
        };
        let j = usize::from(norm(du) * width(0) < norm(dv) * width(1));
        uv[j] += on * pace(inside(t), uv)[usize::from(on > 0.0)][j];
        if let Some(p) = patch {
            let [low, high] = p.domain()[j];
            uv[j] = uv[j].clamp(low, high);
        }
        uv
    };
    let ends = if u.forward { [a, b] } else { [b, a] };
    // The first point's sheet: the last use's end, or the material's side.
    let first = {
        let p = e.curve.point(inside(ends[0]));
        let raw = surface.foot(p, None).uv;
        let middle = e.curve.point(0.5 * (a + b));
        let reach = 0.02 * dist(p, middle).max(1e-4);
        let start = match last {
            Some(last) => last,
            None => surface.foot(along(p, left, reach), None).uv,
        };
        let mut first = near(raw, start);
        if let Some(r) = &round
            && let Some(w) = wrap[r.free]
        {
            // On from the pole: the next value this way of where the last use
            // ended, and a whole turn on where the same edge comes back.
            let (i, slack) = (r.free, known(raw, r.free, w));
            let mut x = raw[i] + ((r.from[i] - raw[i]) / w).round() * w;
            if r.whole {
                // The same edge back: one turn on from where it came in,
                // however the angle read this near the pole is rounded.
                x = raw[i] + ((r.from[i] + r.way * w - raw[i]) / w).round() * w;
            } else {
                while r.way * (x - r.from[i]) < -slack {
                    x += r.way * w;
                }
                while r.way * (x - r.from[i]) >= w - slack {
                    x -= r.way * w;
                }
            }
            match patch {
                // A patch has no parameters past its borders.
                Some(p) => {
                    let (d, past) = (p.domain()[i], past(raw, i, w));
                    if x >= d[0] - past && x <= d[1] + past {
                        first[i] = x.clamp(d[0], d[1]);
                    }
                }
                None => first[i] = x,
            }
        }
        if let Some(patch) = patch {
            // On a border where the patch meets itself, the edge starts on the
            // side it goes on into, wherever the last one ended.
            let t = ends[0] + (ends[1] - ends[0]) / 256.0;
            let next = surface
                .foot_on(e.curve.point(inside(t)), Some(raw), e.tol)
                .uv;
            for i in 0..2 {
                let [low, high] = patch.domain()[i];
                let turn = high - low;
                let on = |x: f64| (x - low).min(high - x);
                if closed[i]
                    && on(first[i]) < past(first, i, turn)
                    && on(next[i]) > past(next, i, turn)
                {
                    let side = if next[i] - low < high - next[i] {
                        low
                    } else {
                        high
                    };
                    // A place that is on that side already, and a little inside, stays:
                    // the path goes on from there, and would jump from the border.
                    if on(first[i]) < give(first, i, turn) || (first[i] - side).abs() > 0.5 * turn {
                        first[i] = side;
                    }
                }
            }
        }
        go_on(ends[0], first)
    };
    let beside = |t: f64, seed: Uv| -> Uv {
        let p = e.curve.point(inside(t));
        near(surface.foot_on(p, Some(seed), e.tol).uv, seed)
    };
    let read = |t: f64, seed: Uv| go_on(t, beside(t, seed));
    // Follow the path in steps small enough to keep to one sheet. An edge may go
    // round its face many times, as the edge of a thread does, and a step over
    // whole turns looks like none. So a step counts only where two places inside
    // it are where the step says, and is halved where they are not. Beside a
    // pole the angle turns at once, and the halving ends at a small stretch.
    let steps = 32;
    let mut times: Vec<f64> = (0..=steps)
        .map(|k| {
            if k == steps {
                ends[1]
            } else {
                ends[0] + (ends[1] - ends[0]) * f64::from(k) / f64::from(steps)
            }
        })
        .collect();
    if let Curve::Spline(s) = &*e.curve {
        times.extend(s.breaks([a, b]).into_iter().filter(|t| *t > a && *t < b));
        times.sort_by(f64::total_cmp);
        if ends[1] < ends[0] {
            times.reverse();
        }
        times.dedup();
    }
    let mut path = vec![(ends[0], first)];
    let mut ahead: Vec<f64> = times.into_iter().skip(1).rev().collect();
    while let Some(t) = ahead.pop() {
        let (from, seed) = path[path.len() - 1];
        let uv = read(t, seed);
        let even = [0.27, 0.382].into_iter().all(|s| {
            let own = read(from + s * (t - from), seed);
            (0..2).all(|i| {
                wrap[i].is_none_or(|w| {
                    let off = (own[i] - seed[i] - s * (uv[i] - seed[i])) / w;
                    (off - off.round()).abs() < 0.125 && off.abs() < 0.5
                })
            })
        });
        if !even && (t - from).abs() > 1e-5 * span {
            ahead.extend([t, 0.5 * (from + t)]);
            continue;
        }
        path.push((t, uv));
    }
    // A reading right beside a pole of a patch may be any place of the row that is
    // drawn together there. One a little farther on tells which it is.
    if let Some(patch) = patch {
        for (k, beside) in [(0, 1), (path.len() - 1, path.len() - 2)] {
            let (t, uv) = path[k];
            if !pole_at(surface, e.curve.point(t)) {
                continue;
            }
            let on = t + (1e-5 * span).copysign(path[beside].0 - t);
            let next = read(on, path[beside].1);
            let (_, du, dv) = surface.at(uv);
            for (i, d) in [du, dv].into_iter().enumerate() {
                let [low, high] = patch.domain()[i];
                let one = norm(d) * (high - low) < 1e-3;
                if one && (next[i] - uv[i]).abs() > 0.01 * (high - low) {
                    path[k].1[i] = next[i];
                }
            }
        }
    }
    if !u.forward {
        path.reverse();
    }
    // A path that keeps to a border where its patch meets itself is that
    // border: a seam. A foot is found there to no more than its point's
    // digits tell, which beside a pole is any angle, and a reader that works
    // in the parameters knows a seam by its curve lying on the border itself.
    let held: [Option<f64>; 2] = std::array::from_fn(|i| {
        let p = patch.filter(|_| closed[i])?;
        let [low, high] = p.domain()[i];
        [low, high].into_iter().find(|border| {
            path.iter().all(|(_, uv)| {
                let wide = high - low;
                let near = if seam {
                    past(*uv, i, wide)
                } else {
                    give(*uv, i, wide)
                };
                (uv[i] - border).abs() <= near
            })
        })
    });
    let on_border = |mut uv: Uv| -> Uv {
        for i in 0..2 {
            if let Some(border) = held[i] {
                uv[i] = border;
            }
        }
        uv
    };
    for (_, uv) in &mut path {
        *uv = on_border(*uv);
    }
    let read = |t: f64, seed: Uv| -> Uv { on_border(read(t, seed)) };
    // A straight path at an even pace is a line.
    let (from, to) = (path[2], path[path.len() - 3]);
    let d: Uv = std::array::from_fn(|i| (to.1[i] - from.1[i]) / (to.0 - from.0));
    let line = Trace::Line {
        o: std::array::from_fn(|i| from.1[i] - d[i] * from.0),
        d,
    };
    // A line that leaves a patch, by however little, has no surface there.
    let stays = patch.is_none_or(|p| {
        let domain = p.domain();
        ends.iter().all(|t| {
            let uv = line.at(*t);
            (0..2).all(|i| (domain[i][0]..=domain[i][1]).contains(&uv[i]))
        })
    });
    if stays
        && d[0].hypot(d[1]) > 0.0
        && path
            .iter()
            .all(|(t, uv)| dist(surface.point(line.at(*t)), surface.point(*uv)) < 1e-9)
    {
        return Ok(line);
    }
    let node = |t: f64, uv: Uv| {
        // At a pole itself nothing says how fast the angle turns.
        let at = if (t - inside(t)).abs() > 0.0 {
            beside(t, uv)
        } else {
            uv
        };
        // Along a border the path does not leave it, whatever the edge's own
        // curve leans by in its last digits.
        let d = pace(inside(t), at)
            .map(|way| std::array::from_fn(|i| if held[i].is_some() { 0.0 } else { way[i] }));
        Node { t, p: uv, d }
    };
    let mut nodes: Vec<Node<2>> = match &*e.curve {
        // The breaks of the edge's own curve are breaks of the path.
        Curve::Spline(s) => {
            let mut nodes = Vec::new();
            let mut seed = path[0].1;
            for t in s.breaks(e.range) {
                let known = nearest(&path, t).unwrap_or(seed);
                let end = t <= a || t >= b;
                seed = if end && pole_at(surface, e.curve.point(t)) {
                    known
                } else {
                    read(t, known)
                };
                nodes.push(node(t, seed));
            }
            nodes
        }
        _ => {
            let last = path.len() - 1;
            path.iter()
                .enumerate()
                .filter(|(k, _)| k % 4 == 0 || *k == last)
                .map(|(_, (t, uv))| node(*t, *uv))
                .collect()
        }
    };
    // An end at a pole is on the side of the parameters that is the pole, to the
    // last digit. A path that stopped short of it would leave a small circle round
    // the pole open.
    let last = nodes.len() - 1;
    for (k, t) in [(0, a), (last, b)] {
        let p = e.curve.point(t);
        if !pole_at(surface, p) {
            continue;
        }
        if let Some((fixed, value)) = shape.pole_from(p, nodes[k].p) {
            nodes[k].p[fixed] = value;
        }
    }
    // Each round halves what is not close enough, down to any corner: as many
    // as part a metre into stretches of [`JOIN`], and some over. A crease or a pole takes
    // one more place each round. Where all of a stretch is off its face the places double,
    // and no halving ends that.
    const ROUNDS_BEFORE_FAST_STOP: usize = 24;
    for round in 0..36 {
        if nodes.len() > PLACES {
            break;
        }
        let mut lost = false;
        let fit = Spline::hermite(&moving(settled(&nodes, |t| e.curve.point(t))));
        let mut more = Vec::with_capacity(nodes.len());
        let mut grown = false;
        for pair in nodes.windows(2) {
            more.push(pair[0]);
            // The sheet is that of the places on either side. The fit cannot
            // tell it: beside a pole its slope is so steep that it swings over
            // many turns before the stretches are short.
            let between = |s: f64| -> (f64, Uv) {
                let [from, to] = [pair[0], pair[1]];
                let seed = std::array::from_fn(|i| from.p[i] + s * (to.p[i] - from.p[i]));
                (from.t + s * (to.t - from.t), seed)
            };
            // Over a crease of the surface the nearest place jumps from one
            // side to the other, and no path follows it. Over a stretch with no
            // length to speak of, the path may cross as it likes, as near to
            // the edge as the edge is to its faces. Where the stretch is one
            // place, no halving brings it nearer, and it has to be as near as
            // the written file is held to ([`super::gate`]). A pole is no crease: beside
            // one, a path that crosses as it likes may go round it the wrong way.
            let [from, to] = [pair[0].t, pair[1].t].map(|t| e.curve.point(t));
            let long = dist(from, to);
            let mut poles = shape.poles.iter();
            let beside_pole = poles.any(|(pole, ..)| dist(*pole, from) < SHORT);
            let reach = match long {
                long if long > SHORT => 0.0,
                long if long > JOIN || beside_pole => 1.5 * e.tol,
                _ => 1.5 * solid.tolerance(),
            };
            let off = [0.25, 0.5, 0.75].into_iter().any(|s| {
                let (t, seed) = between(s);
                let uv = fit.at(t).0;
                let foot = read(t, seed);
                let turned =
                    (0..2).any(|i| wrap[i].is_some_and(|w| (uv[i] - foot[i]).abs() > 0.5 * w));
                let at = surface.point(uv);
                turned
                    || dist(at, surface.point(foot)) > if round < FINE { fine } else { CLOSE }
                        && dist(at, e.curve.point(t)) > reach
            });
            if off {
                let (t, seed) = between(0.5);
                more.push(node(t, read(t, seed)));
                grown = true;
                // A turn about a pole within less than this is one that another reader
                // of the file does not follow.
                lost |= beside_pole && round >= 23;
            }
        }
        more.push(nodes[nodes.len() - 1]);
        dec.charge_work(4 * (more.len() - nodes.len()) as u64)?;
        if lost {
            break;
        }
        if !grown {
            let mut fit = fit;
            if let Some(p) = patch {
                // The whole path stays in the patch when its controls do.
                let d = p.domain();
                for c in &mut fit.controls {
                    *c = std::array::from_fn(|i| c[i].clamp(d[i][0], d[i][1]));
                }
            }
            return Ok(Trace::Fit(fit));
        }
        // Past the old fixed count only a crease or a pole, which adds a few
        // places, is worth going on for. A path whose every stretch is off its
        // face doubles its places each round and no halving will end it.
        if round + 1 >= ROUNDS_BEFORE_FAST_STOP && more.len() > nodes.len() + nodes.len() / 2 {
            break;
        }
        nodes = more;
    }
    Err(refuse(
        "tolerant.trace",
        format!(
            "an edge does not follow its face closely enough near {:?}",
            {
                // Where the path is still broken.
                let worst = nodes
                    .windows(2)
                    .min_by(|x, y| (x[1].t - x[0].t).total_cmp(&(y[1].t - y[0].t)));
                let at = worst.map_or(a, |w| 0.5 * (w[0].t + w[1].t));
                e.curve.point(at).map(|x| (x * 1e4).round() / 1e4)
            }
        ),
    ))
}

/// Moves whole loops by turns: the first to start in the first turn from
/// zero, and each other one to lie in the first one's window. On the arc of a
/// turned face's profile, to the turn the arc is written on.
fn window(surface: &Surface, solid: &Solid, traces: &mut [Vec<(usize, Trace)>]) {
    for (axis, period) in surface.periods().into_iter().enumerate() {
        let Some(period) = period else { continue };
        let slack = 1e-6 * period;
        let ranges: Vec<[f64; 2]> = traces
            .iter()
            .map(|row| {
                let mut range = [f64::INFINITY, f64::NEG_INFINITY];
                for (edge, path) in row {
                    let [a, b] = solid.edges[*edge].range;
                    for k in 0..=8 {
                        let x = path.at(a + (b - a) * f64::from(k) / 8.0)[axis];
                        range = [range[0].min(x), range[1].max(x)];
                    }
                }
                range
            })
            .collect();
        // The window is that of a loop that goes all the way round, where
        // there is one, and of the first loop where there is none: whichever
        // loop is listed first, the others lie inside the one that bounds
        // them all.
        let whole = |range: &[f64; 2]| range[1] - range[0] > period - slack;
        let Some(first) = ranges
            .iter()
            .position(whole)
            .or((!ranges.is_empty()).then_some(0))
        else {
            continue;
        };
        let start = (ranges[first][0] + slack).rem_euclid(period) - slack;
        for (k, row) in traces.iter_mut().enumerate() {
            let range = ranges[k];
            // A loop that goes all the way round keeps to the window whole;
            // any other goes where its middle falls.
            let at = if whole(&range) || k == first {
                range[0] + slack
            } else {
                0.5 * (range[0] + range[1])
            };
            let floor = start;
            let turns = ((at - floor) / period).floor();
            if turns != 0.0 {
                for (_, path) in row.iter_mut() {
                    match path {
                        Trace::Line { o, .. } => o[axis] -= turns * period,
                        Trace::Fit(s) => {
                            for p in &mut s.controls {
                                p[axis] -= turns * period;
                            }
                        }
                    }
                }
            }
        }
    }
    // The profile of a turned face may be an arc of a curve that closes. Its
    // parameter then has two ends, and a reader takes no other turn of the
    // curve for it. So each loop is put on the turn the arc is written on.
    if let Surface::Revolution { curve, range, .. } = surface
        && surface.periods()[1].is_none()
        && let Some(turn) = curve.period()
    {
        let range = arc_turn(curve, *range);
        let middle = 0.5 * (range[0] + range[1]);
        for row in traces.iter_mut() {
            let mut own = [f64::INFINITY, f64::NEG_INFINITY];
            for (edge, path) in row.iter() {
                let [a, b] = solid.edges[*edge].range;
                for k in 0..=8 {
                    let x = path.at(a + (b - a) * f64::from(k) / 8.0)[1];
                    own = [own[0].min(x), own[1].max(x)];
                }
            }
            let turns = ((0.5 * (own[0] + own[1]) - middle) / turn).round();
            if turns != 0.0 {
                for (_, path) in row.iter_mut() {
                    match path {
                        Trace::Line { o, .. } => o[1] -= turns * turn,
                        Trace::Fit(s) => {
                            for p in &mut s.controls {
                                p[1] -= turns * turn;
                            }
                        }
                    }
                }
            }
        }
    }
}

/// The nodes of a path with slopes that its places bear out. At a pole the slope
/// of the angle is noise of any size. So in a stretch without a length to speak of
/// a slope is no more than keeps the path between its ends (Fritsch and Carlson,
/// "Monotone piecewise cubic interpolation", SIAM Journal on Numerical Analysis 17,
/// 1980).
fn settled(nodes: &[Node<2>], at: impl Fn(f64) -> V) -> Vec<Node<2>> {
    let mut out = nodes.to_vec();
    for k in 1..nodes.len() {
        let (from, to) = (nodes[k - 1], nodes[k]);
        if dist(at(from.t), at(to.t)) > SHORT {
            continue;
        }
        for i in 0..2 {
            let even = (to.p[i] - from.p[i]) / (to.t - from.t);
            let held = |d: f64| {
                if d * even > 0.0 {
                    d.abs().min(3.0 * even.abs()).copysign(even)
                } else {
                    0.0
                }
            };
            out[k - 1].d[1][i] = held(from.d[1][i]);
            out[k].d[0][i] = held(to.d[0][i]);
        }
    }
    out
}

/// A stretch of an edge this short, in millimetres, has no length to speak of.
const SHORT: f64 = 1e-4;

/// The nodes of a path without a stretch over which it does not move. A piece
/// of a curve that is one point has no direction, and where it follows a
/// corner of the curve OpenCASCADE finds the boundary open and calls the face
/// invalid ([`super::gate`] has the measurement). The edge's own curve may
/// have a break a hair before its end, and a slope held to nothing over that
/// hair made the node before it a corner. So two neighbouring nodes at one
/// place, a hair of the path's own parameter apart, are one node. The path's
/// end stays, and the node that stays is left the way the one that goes was.
///
/// A path that stands still over a real stretch of its parameter, as where
/// its edge's own curve does, keeps its nodes: one cubic over the whole
/// stretch and what follows would not stand still, and the fit would never
/// close.
fn moving(mut nodes: Vec<Node<2>>) -> Vec<Node<2>> {
    let hair = HAIR * (nodes[nodes.len() - 1].t - nodes[0].t).abs();
    let same = |a: Node<2>, b: Node<2>| {
        (a.t - b.t).abs() <= hair
            && (0..2).all(|i| (a.p[i] - b.p[i]).abs() <= STILL * a.p[i].abs().max(1.0))
    };
    let mut k = 1;
    while nodes.len() > 2 && k < nodes.len() {
        if !same(nodes[k - 1], nodes[k]) {
            k += 1;
        } else if k + 1 == nodes.len() {
            nodes[k].d[0] = nodes[k - 1].d[0];
            nodes.remove(k - 1);
            k = (k - 1).max(1);
        } else {
            nodes[k - 1].d[1] = nodes[k].d[1];
            nodes.remove(k);
        }
    }
    nodes
}

/// A path that moves no more than this between two nodes, as a share of its
/// parameter's size or of 1, stands still there. It is far above the last
/// digits, which a turn of the path to another round of its surface shifts,
/// and far below what any reader tells apart.
const STILL: f64 = 1e-12;

/// A stretch of a path's parameter this short, as a share of the path's whole
/// range, is a hair: no reader tells its two ends apart.
const HAIR: f64 = 1e-9;

fn nearest(path: &[(f64, Uv)], t: f64) -> Option<Uv> {
    path.iter()
        .min_by(|a, b| (a.0 - t).abs().total_cmp(&(b.0 - t).abs()))
        .map(|p| p.1)
}

/// Puts the start of every arc in the first turn and away from its ends, where
/// a reader finds the same parameter from the vertex.
///
/// A whole circle starts at its corner. OpenCASCADE takes one from its curve's own start,
/// wherever the corner is, and its path on a wall then starts away from the seam. Its
/// repair moves the path. Read without that, eight of ten such files were not valid.
fn in_first_turn(solid: &Solid) -> Solid {
    let mut out = solid.clone();
    for e in &mut out.edges {
        let Curve::Ellipse { f, a, b } = &*e.curve else {
            continue;
        };
        let turn = std::f64::consts::TAU;
        let start = e.range[0].rem_euclid(turn);
        let span = e.range[1] - e.range[0];
        // An edge back to its own corner goes all the way round, however loose the corner
        // makes its two ends.
        if e.ends[0] == e.ends[1] && span > 0.5 * turn && e.curve.radius().is_some() {
            // A start that is there but for its last digits stays, so that a file written
            // again has the same circle.
            let away = |t: f64| unit(sub(e.curve.point(t), f.o));
            if start.min(turn - start) > 1e-12
                && let [Some(x), Some(y)] = [away(start), away(start + 0.25 * turn)]
            {
                let f = Frame { x, y, ..*f };
                e.curve = std::sync::Arc::new(Curve::Ellipse { f, a: *a, b: *b });
            }
            e.range = [0.0, turn];
            continue;
        }
        if start > 1e-6 && start < turn - 1e-6 || start.abs() <= 0.0 {
            e.range = [start, start + span];
            continue;
        }
        // The same curve from the other end of its x axis.
        let start = (start + std::f64::consts::PI).rem_euclid(turn);
        e.curve = std::sync::Arc::new(Curve::Ellipse {
            f: Frame {
                x: mul(f.x, -1.0),
                y: mul(f.y, -1.0),
                ..*f
            },
            a: *a,
            b: *b,
        });
        e.range = [start, start + span];
    }
    out
}

/// Each lump of a solid by itself, with its voids.
pub(crate) fn parts(solid: &Solid, dec: &mut Decider) -> Result<Vec<Solid>, Refusal> {
    let shells = solid.shells();
    if shells.len() == 1 {
        return Ok(vec![solid.clone()]);
    }
    let lumps = lumps(solid, &shells, dec)?;
    Ok(lumps
        .into_iter()
        .map(|(outer, voids)| {
            let mut part = Solid {
                vertices: solid.vertices.clone(),
                edges: solid.edges.clone(),
                faces: std::iter::once(outer)
                    .chain(voids)
                    .flat_map(|shell| &shells[shell])
                    .map(|face| solid.faces[*face].clone())
                    .collect(),
                ..Solid::default()
            };
            part.compact();
            part
        })
        .collect())
}

/// The first line through a point of one shell that crosses another, or `own`, itself,
/// cleanly.
fn through(
    read: &Read<'_>,
    faces: &[usize],
    shell: &[usize],
    own: bool,
    dec: &mut Decider,
) -> Result<Vec<super::solid::Pass>, Refusal> {
    // One point is mostly enough, and finding those of a face is work.
    for p in faces.iter().flat_map(|face| read.points_in(*face)) {
        for dir in super::solid::rays() {
            let of = shell.iter().copied();
            let passes = read.passes_of(of, p, dir, f64::NEG_INFINITY, dec)?;
            // A shell that touches this one here says nothing of it, nor
            // does a line that slips through a joint of a loose one.
            if let Some(passes) = passes
                && super::solid::depth(&passes, f64::NEG_INFINITY) == 0
                && (own && !passes.is_empty()
                    || !own && passes.iter().all(|pass| pass.t.abs() > 1e-5))
            {
                return Ok(passes);
            }
        }
    }
    Err(refuse(
        "tolerant.void",
        "no line crosses a shell of the body cleanly, so its inside is not known",
    ))
}

/// The shells as separate solids: each outer shell with the voids in it.
///
/// A line through a shell tells all there is to know of it: the shell is a void
/// where the line leaves it into material, and lies in every other shell the
/// line is inside of. A void belongs to the innermost outer shell round it, the
/// one that itself lies in all the others. Only shells of one body are asked,
/// because bodies may run into each other.
pub(crate) fn lumps(
    solid: &Solid,
    shells: &[Vec<usize>],
    dec: &mut Decider,
) -> Result<Vec<(usize, Vec<usize>)>, Refusal> {
    let read = Read::new(solid, dec)?;
    let body = |shell: usize| solid.faces[shells[shell][0]].body;
    let boxes: Vec<Bounds> = shells
        .iter()
        .map(|faces| {
            let mut own = Bounds::EMPTY;
            for face in faces {
                own.join(&read.boxes[*face]);
            }
            own
        })
        .collect();
    let mut voids = vec![false; shells.len()];
    let mut within: Vec<Vec<usize>> = vec![Vec::new(); shells.len()];
    for (i, faces) in shells.iter().enumerate() {
        let mut cross = |shell: usize| through(&read, faces, &shells[shell], shell == i, dec);
        voids[i] = cross(i)?.last().is_some_and(|last| last.lean < 0.0);
        for j in 0..shells.len() {
            if j != i
                && body(j) == body(i)
                && boxes[j].meets(&boxes[i])
                && super::solid::depth(&cross(j)?, 0.0) != 0
            {
                within[i].push(j);
            }
        }
    }
    // One line says where one point of a shell is. The whole shell is there
    // when it does not run through the other one: a closed boundary parts
    // space in two (the Jordan-Brouwer theorem), and a connected shell that
    // does not cross it is on one side.
    for i in 0..shells.len() {
        for j in i + 1..shells.len() {
            if body(i) != body(j) || !boxes[i].meets(&boxes[j]) {
                continue;
            }
            for &a in &shells[i] {
                for &b in &shells[j] {
                    if !read.boxes[a].meets(&read.boxes[b]) {
                        continue;
                    }
                    // The surfaces may touch far from both faces, and what they
                    // share there need not be found.
                    if super::apart::clear(&read, [a, b], dec)? {
                        continue;
                    }
                    if let Some(p) = super::boolean::through(&read, [a, b], &read.bounds, dec)? {
                        return Err(refuse(
                            "tolerant.void",
                            format!(
                                "two shells of the body run through each other near ({:.4}, {:.4}, {:.4})",
                                p[0], p[1], p[2]
                            ),
                        ));
                    }
                }
            }
        }
    }
    let mut out: Vec<(usize, Vec<usize>)> = (0..shells.len())
        .filter(|i| !voids[*i])
        .map(|i| (i, Vec::new()))
        .collect();
    for i in (0..shells.len()).filter(|i| voids[*i]) {
        let round: Vec<usize> = within[i].iter().copied().filter(|j| !voids[*j]).collect();
        if round.is_empty() {
            return Err(refuse("tolerant.void", "a hollow lies outside the body"));
        }
        let inmost = round.iter().find(|j| {
            round
                .iter()
                .all(|other| other == *j || within[**j].contains(other))
        });
        let home = inmost.ok_or_else(|| {
            refuse(
                "tolerant.void",
                "a hollow lies in two bodies that run into each other",
            )
        })?;
        out.iter_mut()
            .find(|(outer, _)| outer == home)
            .expect("an outer shell")
            .1
            .push(i);
    }
    Ok(out)
}

/// The solid with its edges and boundaries as a file has them, and the face that
/// each of its faces is, or is a part of. A cone's face that goes up to the tip gets a
/// seam only where `tips` says so.
pub(crate) fn ready(
    solid: &Solid,
    tips: bool,
    dec: &mut Decider,
) -> Result<(Solid, Vec<usize>), Refusal> {
    // A part that was opened and not cut may have such an edge too.
    let mut solid = solid.clone();
    solid.part_closed();
    // A lone corner inside a face marks the tip of a cone or the pole of a turned or a
    // spline surface. On a smooth surface it says nothing, and a reader that works in
    // the parameters takes it for a second boundary.
    for face in &mut solid.faces {
        let smooth = matches!(
            &*face.surface,
            Surface::Plane(_)
                | Surface::Cylinder { .. }
                | Surface::Sphere { .. }
                | Surface::Torus { .. }
        );
        if smooth && !face.loops.is_empty() {
            face.points.clear();
        }
    }
    // A reader that works in the parameters of a surface is given every
    // boundary closed there.
    let faces = solid.faces.len();
    let sources = super::outline::close(&mut solid, tips, dec)?;
    if sources.len() > faces {
        // Parts of a face that touch at a corner are faces of their own now,
        // and where nothing else joins them round the corner they are two
        // sheets that touch there.
        solid.part_vertices();
    }
    if tips {
        super::outline::unseam_whole(&mut solid);
        from_poles(&mut solid);
    }
    // A seam that was taken away or cut anew leaves its edge and its corners behind.
    solid.compact();
    Ok((in_first_turn(&solid), sources))
}

/// Turns each seam that ends at a pole of its face so that the use listed last
/// ([`listed`]) leaves the pole.
///
/// OpenCASCADE's reader adds the edge of no length that a face has at a pole only between
/// two uses that follow each other in the list, not from the last to the first. A pointed
/// cone, a dome, a spline ball and the pointed end of a drilled hole were each valid with
/// nothing repaired so, and in no other listing.
fn from_poles(solid: &mut Solid) {
    for i in 0..solid.faces.len() {
        let mut uses: Vec<usize> = (solid.faces[i].loops.iter().flatten())
            .map(|u| u.edge)
            .collect();
        uses.sort_unstable();
        let seams: Vec<usize> = (uses.windows(2))
            .filter(|two| two[0] == two[1])
            .map(|two| two[0])
            .collect();
        if seams.is_empty() {
            continue;
        }
        let written = surface_written(solid, i);
        let to_pole = [!solid.faces[i].same, solid.faces[i].same];
        for edge in seams {
            let e = &mut solid.edges[edge];
            let [low, high] = e.range;
            if [low, high].map(|t| pole_at(&written, e.curve.point(t))) != to_pole {
                continue;
            }
            e.curve = std::sync::Arc::new(e.curve.reversed());
            e.range = [-high, -low];
            e.ends.reverse();
            for u in &mut solid.faces[i].loops.iter_mut().flatten() {
                if u.edge == edge {
                    u.forward = !u.forward;
                }
            }
        }
    }
}

fn sub2(a: Uv, b: Uv) -> Uv {
    [a[0] - b[0], a[1] - b[1]]
}

/// How far from the borders where its patch meets itself the seams of a face are, and
/// how loose their corners are, in millimetres. A file of few digits puts a seam
/// beside its border, and the edges that end there beside the seam.
fn beside_border(solid: &Solid, i: usize, written: &Surface) -> f64 {
    let Surface::Patch(patch) = written else {
        return 0.0;
    };
    let uses: Vec<usize> = (solid.faces[i].loops.iter().flatten())
        .map(|u| u.edge)
        .collect();
    let mut far = 0.0f64;
    for (axis, _) in patch.closed().into_iter().enumerate().filter(|(_, on)| *on) {
        let [low, high] = patch.domain()[axis];
        for edge in &uses {
            if uses.iter().filter(|other| *other == edge).count() < 2 {
                continue;
            }
            let e = &solid.edges[*edge];
            let places = [e.range[0], e.middle(), e.range[1]].map(|t| {
                let uv = written.foot(e.curve.point(t), None).uv;
                let (_, du, dv) = written.at(uv);
                let off = (uv[axis] - low).min(high - uv[axis]).max(0.0);
                (off, off * norm(if axis == 0 { du } else { dv }))
            });
            // Another edge used twice may cross the patch from border to border.
            if places.iter().all(|(off, _)| *off <= 1e-3 * (high - low)) {
                let ends = e.range.into_iter().zip(e.ends);
                let loose = ends
                    .map(|(t, v)| dist(e.curve.point(t), solid.vertices[v].p))
                    .fold(e.tol, f64::max);
                let off = places.iter().fold(0.0f64, |far, (_, mm)| far.max(*mm));
                far = far.max(off + 2.0 * loose);
            }
        }
    }
    far
}

/// The greatest stretch of a face's surface along each parameter, over the window that the
/// check of the written file has it over ([`super::gate::greatest_stretch`]).
fn stretch_of(written: &Surface, solid: &Solid, traces: &[Vec<(usize, Trace)>]) -> Uv {
    let limits = match written {
        Surface::Patch(patch) => patch.domain().map(Some),
        Surface::Revolution { range, .. } => [None, Some(*range)],
        _ => [None; 2],
    };
    let places = || {
        (traces.iter().flatten()).flat_map(|(edge, path)| {
            let [low, high] = solid.edges[*edge].range;
            (0..=8).map(move |k| path.at(low + (high - low) * f64::from(k) / 8.0))
        })
    };
    let end = |i: usize, high: bool| match limits[i] {
        Some(range) => range[usize::from(high)],
        None if high => places().map(|uv| uv[i]).fold(f64::NEG_INFINITY, f64::max),
        None => places().map(|uv| uv[i]).fold(f64::INFINITY, f64::min),
    };
    let [low, high] = [false, true].map(|high| [end(0, high), end(1, high)]);
    super::gate::greatest_stretch(low, high, |uv| written.point(uv))
}

/// The path of every use of a face in the parameters of its surface as it is
/// written, for each of its boundaries, brought `fine` near the edges.
pub(crate) fn paths(
    solid: &Solid,
    read: &Read<'_>,
    i: usize,
    written: &Surface,
    fine: f64,
    dec: &mut Decider,
) -> Result<Vec<Vec<(usize, Trace)>>, Refusal> {
    let face = &solid.faces[i];
    // The parameters of every loop's edges, then the turns that bring
    // the face's loops into one window from zero up.
    let mut traces: Vec<Vec<(usize, Trace)>> = Vec::new();
    let shape = super::outline::Shape::of(written);
    let beside = beside_border(solid, i, written);
    for row in &face.loops {
        let mut last: Option<Uv> = None;
        // The edge of the use before, and its parameters at its middle.
        let mut before: Option<(usize, Uv)> = None;
        // The boundary is followed from a corner that is at one place of
        // the parameters. At a pole it is at none, and a use that leaves
        // one has its side of the surface from the use before it.
        let first = (0..row.len())
            .find(|k| {
                let e = &solid.edges[row[*k].edge];
                let start = if row[*k].forward {
                    e.range[0]
                } else {
                    e.range[1]
                };
                !pole_at(written, e.curve.point(start))
            })
            .unwrap_or(0);
        let mut own: Vec<Option<(usize, Trace)>> = row.iter().map(|_| None).collect();
        for n in 0..row.len() {
            let at = (first + n) % row.len();
            let u = &row[at];
            dec.charge_work(40)?;
            let e = &solid.edges[u.edge];
            let start = if u.forward { e.range[0] } else { e.range[1] };
            let p = e.curve.point(start);
            let n = read.normal(i, p);
            let t = e.curve.tangent(e.middle()).unwrap_or([1.0, 0.0, 0.0]);
            let t = e.curve.tangent(start).unwrap_or(t);
            let left = cross(n, if u.forward { t } else { mul(t, -1.0) });
            let left = if norm(left) > 0.0 {
                unit(left).unwrap_or(n)
            } else {
                n
            };
            // At a pole the angle has no value. The path goes on along
            // the shrunk side with the face on its left.
            let pole = before
                .and_then(|(_, middle)| shape.pole_from(p, middle))
                .filter(|_| pole_at(written, p));
            let round = match (pole, last, before) {
                (Some((j, value)), Some(from), Some((edge, middle))) => {
                    let top = middle[j] < value;
                    let sign = if face.same { 1.0 } else { -1.0 };
                    Some(Round {
                        from,
                        free: 1 - j,
                        way: sign * if (j == 1) == top { -1.0 } else { 1.0 },
                        whole: edge == u.edge,
                    })
                }
                _ => None,
            };
            let at_pole = pole_at(written, p);
            // A boundary that starts at a pole has no use before it to
            // say which side of the surface it is on. Its middle says:
            // the face is on its left there.
            let told = if at_pole && round.is_none() {
                let middle = e.curve.point(e.middle());
                let way = e.curve.tangent(e.middle()).unwrap_or(t);
                let way = if u.forward { way } else { mul(way, -1.0) };
                let reach = 1e-3 * dist(p, middle).max(1e-4);
                unit(cross(read.normal(i, middle), way))
                    .map(|left| written.foot(along(middle, left, reach), None).uv)
            } else {
                last.filter(|_| !at_pole)
            };
            let uses = face.loops.iter().flatten().filter(|v| v.edge == u.edge);
            let seam = uses.count() > 1;
            let path = trace(
                written,
                solid,
                (*u, seam, beside),
                told,
                round,
                left,
                fine,
                dec,
            )?;
            let end = if u.forward { e.range[1] } else { e.range[0] };
            last = Some(path.at(end));
            before = Some((u.edge, path.at(e.middle())));
            own[at] = Some((u.edge, path));
        }
        traces.push(own.into_iter().flatten().collect());
    }
    window(written, solid, &mut traces);
    // A line along one parameter is written exactly along it. What a
    // trace leaves in the other part of its direction is rounding, and a
    // reader takes it for the way the line goes: OpenCASCADE's
    // "ShapeAnalysis_Curve::SelectForwardSeam" asks whether the first
    // part is above or below nothing before it looks at the second, and
    // then takes the wrong one of a seam's two sides.
    let turns = written.periods();
    for (edge, path) in traces.iter_mut().flatten() {
        let e = &solid.edges[*edge];
        let middle = path.at(e.middle());
        if let Trace::Line { o, d } = path {
            let size = d[0].abs().max(d[1].abs());
            for axis in 0..2 {
                // It stays where the edge is, however far along its line that is.
                if d[axis].abs() <= 1e-9 * size {
                    d[axis] = 0.0;
                    o[axis] = middle[axis];
                }
            }
            // A line along the surface's own first line, or a whole turn
            // on from it, is written exactly there: a reader keeps what
            // lies inside the surface's own turn where it is, and a last
            // digit below nothing is outside.
            for axis in 0..2 {
                let Some(turn) = turns[axis] else { continue };
                let still = d[axis].abs() <= 0.0;
                let least = if still { 1e-9 } else { 1e-14 };
                for t in e.range {
                    let at = o[axis] + d[axis] * t;
                    let whole = (at / turn).round() * turn;
                    if (at - whole).abs() <= least * turn {
                        o[axis] = if still { whole } else { o[axis] + whole - at };
                        break;
                    }
                }
            }
        }
    }
    // The two copies of a seam are one curve a whole turn apart: the
    // second is written as the first, moved by the turn and by nothing
    // else. A reader tells the two apart by comparing their numbers
    // ("listed"), and two tracings of one curve differ in their last
    // digits.
    {
        let mut all: Vec<&mut (usize, Trace)> = traces.iter_mut().flatten().collect();
        for a in 0..all.len() {
            for b in a + 1..all.len() {
                if all[a].0 != all[b].0 {
                    continue;
                }
                let middle = solid.edges[all[a].0].middle();
                let (one, other) = (all[a].1.at(middle), all[b].1.at(middle));
                let mut copy = all[a].1.clone();
                let mut moved = false;
                for axis in 0..2 {
                    let Some(turn) = shape.periods[axis] else {
                        continue;
                    };
                    let turns = ((other[axis] - one[axis]) / turn).round();
                    if turns != 0.0 {
                        moved = true;
                        match &mut copy {
                            Trace::Line { o, .. } => o[axis] += turns * turn,
                            Trace::Fit(s) => {
                                for p in &mut s.controls {
                                    p[axis] += turns * turn;
                                }
                            }
                        }
                    }
                }
                if moved {
                    all[b].1 = copy;
                }
            }
        }
    }
    // One corner is one place of the parameters. Each path ends where its
    // own edge's points have their feet, and two edges that meet at a
    // corner end as far apart as their curves miss it: a millionth of a
    // millimetre between fitted ones. A reader that works in the
    // parameters wants the outline closed there to a hundredth of that,
    // and puts an edge of no length into the gap. So where the next path
    // of a boundary starts beside where the last ended, at one place of
    // the face, a fitted one of the two is moved to end where the other
    // does: a line, a seam and a path along a border are exact and stay.
    // Across a pole the two ends are apart by the angle between them, and
    // stay: an edge that ends beside a pole has its path end there, and
    // not on the pole.
    // A seam goes first, to the straight path that it meets at a loose corner, and its
    // second copy with it. Then it stays, and any other path ends where it does.
    // OpenCASCADE takes a boundary that is open there for no boundary, or draws the face
    // wrong.
    let seam = |u: Use| {
        let uses = face.loops.iter().flatten();
        uses.filter(|v| v.edge == u.edge).count() > 1
    };
    let mut settled_ends: Vec<(usize, bool)> = Vec::new();
    let mut stretch: Option<Uv> = None;
    let corners = |r: usize| (0..face.loops[r].len()).map(move |k| (r, k));
    let all: Vec<(usize, usize)> = (0..face.loops.len()).flat_map(corners).collect();
    for seams_first in [true, false] {
        for &(r, k) in &all {
            let row = &face.loops[r];
            let count = row.len();
            let next = (k + 1) % count;
            let (last, first) = (row[k], row[next]);
            // Where the last path ends and the next starts, each on its
            // own edge.
            let end = solid.edges[last.edge].range[usize::from(last.forward)];
            let start = solid.edges[first.edge].range[usize::from(!first.forward)];
            let (a, far) = (traces[r][k].1.at(end), traces[r][next].1.at(start));
            // How wide each parameter is where it comes back to its
            // start. A patch has no parameters past its borders, so a
            // boundary that crosses one goes on a whole turn away, and
            // the next path's start is held against the last one's end
            // on the last one's turn.
            let wide = |i: usize| match written {
                Surface::Patch(p) if p.closed()[i] => Some(p.domain()[i][1] - p.domain()[i][0]),
                Surface::Patch(_) => None,
                _ => shape.periods[i],
            };
            let by: Uv = std::array::from_fn(|i| {
                wide(i).map_or(0.0, |wide| ((a[i] - far[i]) / wide).round() * wide)
            });
            let b = [far[0] + by[0], far[1] + by[1]];
            let across = (0..2).any(|i| {
                let size = wide(i).or_else(|| match written {
                    Surface::Patch(p) => Some(p.domain()[i][1] - p.domain()[i][0]),
                    _ => None,
                });
                size.is_some_and(|size| (a[i] - b[i]).abs() > size / 64.0)
            });
            if across {
                continue;
            }
            if (a[0] - b[0]).abs().max((a[1] - b[1]).abs()) <= 0.0 {
                continue;
            }
            // An end is moved within one place of the face, twice what a
            // path is held to its edge, or no farther than a quarter of
            // the way to the control next to it. At a corner that stands
            // off its edges the two end as far apart as the corner is
            // loose, and a short edge's path, moved that far at its end,
            // folded back on itself.
            let apart = dist(written.point(a), written.point(far));
            let one_place = apart <= 2.0 * CLOSE;
            // Where a reader takes the two ends for one place as they are, both paths
            // stay with their edges: OpenCASCADE drops a path that leaves its edge. A
            // seam still meets the path beside it, unless the two are as good as met.
            let seamed = seam(first) || seam(last);
            if !one_place && (!seamed || apart <= SEAM_LOOSE) {
                let corner = solid.vertices[solid.run(first)[0]].p;
                let off = |u: Use, t: f64| dist(solid.edges[u.edge].curve.point(t), corner);
                let [u, v] = *stretch.get_or_insert_with(|| stretch_of(written, solid, &traces));
                let long = (a[0] - b[0]).hypot(a[1] - b[1]) * u.min(v);
                let width = off(last, end).max(off(first, start));
                let closes = (0..2).any(|i| wide(i).is_some());
                if !closes || long * super::gate::corner_share(is_round(written)) <= width {
                    continue;
                }
            }
            let room = |s: &Spline<2>, end: usize, to: Uv| {
                let n = s.controls.len();
                if one_place {
                    return true;
                }
                if n < 2 {
                    return false;
                }
                let (own, next) = if end == 0 {
                    (s.controls[0], s.controls[1])
                } else {
                    (s.controls[n - 1], s.controls[n - 2])
                };
                (to[0] - own[0]).hypot(to[1] - own[1])
                    <= 0.25 * (next[0] - own[0]).hypot(next[1] - own[1])
            };
            // What stays: a line, and a seam, which has a second copy.
            let fixed = |u: Use, path: &Trace| {
                matches!(path, Trace::Line { .. })
                    || face
                        .loops
                        .iter()
                        .flatten()
                        .filter(|v| v.edge == u.edge)
                        .count()
                        > 1
            };
            let (keep_last, keep_first) = (
                fixed(last, &traces[r][k].1),
                fixed(first, &traces[r][next].1),
            );
            if seams_first {
                if one_place || seam(first) == seam(last) {
                    continue;
                }
                let line = |k: usize| matches!(traces[r][k].1, Trace::Line { .. });
                let (u, low, own, by, straight) = if seam(first) {
                    (first, first.forward, far, sub2(a, b), line(k))
                } else {
                    (last, !last.forward, a, sub2(b, a), line(next))
                };
                if !straight || settled_ends.contains(&(u.edge, low)) {
                    continue;
                }
                settled_ends.push((u.edge, low));
                // A seam on a border stays on it.
                let by = std::array::from_fn(|i| match written {
                    Surface::Patch(p) if p.closed()[i] && p.domain()[i].contains(&own[i]) => 0.0,
                    _ => by[i],
                });
                let range = solid.edges[u.edge].range;
                for (edge, path) in traces.iter_mut().flatten() {
                    if *edge == u.edge {
                        path.move_end(range, low, by, written);
                    }
                }
                continue;
            }
            // The next path's start, or else the last one's end.
            let mut joined = false;
            if !keep_first && let Trace::Fit(s) = &mut traces[r][next].1 {
                let end = if first.forward {
                    0
                } else {
                    s.controls.len() - 1
                };
                let to = [a[0] - by[0], a[1] - by[1]];
                if room(s, end, to) {
                    s.controls[end] = to;
                    joined = true;
                }
            }
            if !joined
                && !keep_last
                && let Trace::Fit(s) = &mut traces[r][k].1
            {
                let end = if last.forward {
                    s.controls.len() - 1
                } else {
                    0
                };
                if room(s, end, b) {
                    s.controls[end] = b;
                    joined = true;
                }
            }
            // The one beside a seam that has no room for it: all of its way near the corner
            // goes there.
            if joined || one_place || seam(first) == seam(last) {
                continue;
            }
            let (at, u, low, by) = if seam(first) {
                (k, last, !last.forward, sub2(b, a))
            } else {
                (next, first, first.forward, sub2(a, b))
            };
            let range = solid.edges[u.edge].range;
            traces[r][at].1.move_end(range, low, by, written);
        }
    }
    Ok(traces)
}

/// Writes the solid's shells as solids of one part, each void in the solid
/// round it, or a sheet's as one surface model.
pub(crate) fn step(solid: &Solid, patches: Patches, dec: &mut Decider) -> Result<Written, Refusal> {
    let (mut solid, sources) = ready(solid, true, dec)?;
    let longer = patches == Patches::Longer && lengthen(&mut solid, dec)?;
    let mut written = spelled(&solid, dec)?;
    (written.sources, written.longer) = (sources, longer);
    Ok(written)
}

/// How far a corner can lie from where the body has it once its numbers are those of
/// the file, which are the nearest of binary64.
pub(super) fn rounding(solid: &Solid) -> f64 {
    let far = solid.vertices.iter().flat_map(|v| v.p);
    (far.fold(0.0, |far: f64, x| far.max(x.abs())) * f64::EPSILON).max(1e-12)
}

/// The text of a solid that is ready to be written. Which faces its own are parts of is not said.
fn spelled(solid: &Solid, dec: &mut Decider) -> Result<Written, Refusal> {
    let shells = solid.shells();
    let outers = if solid.sheet {
        Vec::new()
    } else {
        lumps(solid, &shells, dec)?
    };
    let rounding = rounding(solid);
    let tolerance = solid.tolerance() + rounding;
    let moved = solid.moved();
    let note = if moved > 0.0 {
        format!(",'{}'", crate::recorded::moved_note(moved))
    } else {
        String::new()
    };
    let mut out = Text {
        text: format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('catallax numerical approximate;source=part;source_tolerance_mm={0};complete_body_bound=unestablished','catallax recorded tolerance;rounding_error_mm={rounding:?};recorded_tolerance_mm={0}'{note}),'2;1');\nFILE_NAME('part.step','',(''),(''),'','','');\nFILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF {{ 1 0 10303 442 1 1 4 }}'));\nENDSEC;\nDATA;\n",
            format!("{tolerance:?}")
        ),
        next: 1,
        controls: HashMap::new(),
    };
    let length = out.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
    let angle = out.add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))");
    let steradian = out.add("(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())");
    let uncertainty = out.add(&format!(
        "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({}),#{length},'distance_accuracy_value','')",
        number(tolerance.max(moved).max(1e-7))
    ));
    let context = out.add(&format!(
        "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{uncertainty}))GLOBAL_UNIT_ASSIGNED_CONTEXT((#{length},#{angle},#{steradian}))REPRESENTATION_CONTEXT('',''))"
    ));
    let flat = out.add(
        "(GEOMETRIC_REPRESENTATION_CONTEXT(2)PARAMETRIC_REPRESENTATION_CONTEXT()REPRESENTATION_CONTEXT('2D SPACE',''))",
    );
    let read = Read::new(solid, dec)?;
    let vertices: Vec<u64> = solid
        .vertices
        .iter()
        .map(|v| {
            let p = out.point(&v.p);
            out.add(&format!("VERTEX_POINT('',#{p})"))
        })
        .collect();
    let mut known = Known::default();
    // The copies of each edge in the parameters of its faces, each with the
    // way its use goes along the edge.
    // With each, where it starts and the way from there to its end.
    let mut curves: Vec<Vec<(bool, u64, [Uv; 2])>> = vec![Vec::new(); solid.edges.len()];
    let mut surfaces = Vec::with_capacity(solid.faces.len());
    let shapes: Vec<Surface> = (0..solid.faces.len())
        .map(|face| surface_written(solid, face))
        .collect();
    for (i, face) in solid.faces.iter().enumerate() {
        let written = &shapes[i];
        let surface = out.surface(written);
        surfaces.push(surface);
        if matches!(written, Surface::Plane(_)) {
            continue;
        }
        let traces = paths(solid, &read, i, written, FINER, dec)?;
        let uses = face.loops.iter().flatten();
        for (u, (edge, path)) in uses.zip(traces.iter().flatten()) {
            let curve = match path {
                Trace::Line { .. } => out.spline(&path.over(solid.edges[*edge].range)),
                Trace::Fit(s) => out.spline(s),
            };
            let shape = out.add(&format!(
                "DEFINITIONAL_REPRESENTATION('',(#{curve}),#{flat})"
            ));
            let own = out.add(&format!("PCURVE('',#{surface},#{shape})"));
            let chord = match path {
                Trace::Line { o, d } => [*o, *d],
                Trace::Fit(s) => match (s.controls.first(), s.controls.last()) {
                    (Some(a), Some(b)) => [*a, [b[0] - a[0], b[1] - a[1]]],
                    _ => [[0.0; 2]; 2],
                },
            };
            curves[*edge].push((u.forward, own, chord));
            let stations = Known::stations(solid.edges[*edge].range);
            known
                .pcurves
                .insert(own, stations.map(|t| path.at(t)).collect());
        }
    }
    let edges: Vec<u64> = solid
        .edges
        .iter()
        .enumerate()
        .map(|(i, e)| {
            let own = out.edge_curve(e);
            let curve = match curves[i].len() {
                0 => own,
                _ => {
                    let seam = read.users[i].len() == 2 && read.users[i][0].0 == read.users[i][1].0;
                    // A seam has two copies in one face, and nothing in the
                    // file says which use each is for. The copy of the use
                    // that goes the edge's own way is written first, as
                    // OpenCASCADE writes them, unless its reader then has
                    // them the wrong way round: where a seam leans, as one
                    // of an opened part may, that reader goes by the order
                    // ("gate::takes_first").
                    let mut copies = curves[i].clone();
                    if seam && let [a, b] = copies[..] {
                        // The use the reader's choice is for: the one that
                        // goes the seam's way, or against it in a face that
                        // looks against its surface. Whether the reader has
                        // that use's copy for it with the two in this order.
                        let chosen = solid.faces[read.users[i][0].0].same;
                        let right = |x: &(bool, u64, [Uv; 2]), y: &(bool, u64, [Uv; 2])| {
                            super::gate::takes_first(x.2[0], x.2[1], y.2[0]) == Some(x.0 == chosen)
                        };
                        let ahead_first = if a.0 { [a, b] } else { [b, a] };
                        let [x, y] = ahead_first;
                        copies = if right(&x, &y) || !right(&y, &x) {
                            vec![x, y]
                        } else {
                            vec![y, x]
                        };
                    }
                    let copies: Vec<u64> = copies.into_iter().map(|(_, id, _)| id).collect();
                    out.add(&format!(
                        "{}('',#{own},{},.CURVE_3D.)",
                        if seam { "SEAM_CURVE" } else { "SURFACE_CURVE" },
                        ids(&copies)
                    ))
                }
            };
            let edge = out.add(&format!(
                "EDGE_CURVE('',#{},#{},#{curve},.T.)",
                vertices[e.ends[0]], vertices[e.ends[1]]
            ));
            let points = Known::stations(e.range).map(|t| e.curve.point(t));
            let range = e.range.map(|t| t * e.curve.read_unit());
            known.edges.insert(edge, (range, points.collect()));
            edge
        })
        .collect();
    let mut faces = Vec::with_capacity(solid.faces.len());
    for (i, face) in solid.faces.iter().enumerate() {
        let mut bounds = Vec::new();
        let outer = outer_loop(solid, i);
        for (k, row) in listed(solid, i, &shapes[i]) {
            let uses: Vec<u64> = row
                .iter()
                .map(|u| {
                    out.add(&format!(
                        "ORIENTED_EDGE('',*,*,#{},.{}.)",
                        edges[u.edge],
                        if u.forward { 'T' } else { 'F' }
                    ))
                })
                .collect();
            let row = out.add(&format!("EDGE_LOOP('',{})", ids(&uses)));
            let kind = if outer == Some(k) {
                "FACE_OUTER_BOUND"
            } else {
                "FACE_BOUND"
            };
            bounds.push(out.add(&format!("{kind}('',#{row},.T.)")));
        }
        for p in &face.points {
            let row = out.add(&format!("VERTEX_LOOP('',#{})", vertices[*p]));
            bounds.push(out.add(&format!("FACE_BOUND('',#{row},.T.)")));
        }
        faces.push(out.add(&format!(
            "ADVANCED_FACE('',{},#{},.{}.)",
            ids(&bounds),
            surfaces[i],
            if face.same { 'T' } else { 'F' }
        )));
    }
    let shell = |out: &mut Text, i: usize| {
        let own: Vec<u64> = shells[i].iter().map(|f| faces[*f]).collect();
        let kind = if solid.sheet && !solid.closes(&shells[i]) {
            "OPEN_SHELL"
        } else {
            "CLOSED_SHELL"
        };
        out.add(&format!("{kind}('',{})", ids(&own)))
    };
    let [name, product] = names(&solid.name);
    let mut solids = Vec::new();
    if solid.sheet {
        let shells: Vec<u64> = (0..shells.len()).map(|i| shell(&mut out, i)).collect();
        solids.push(out.add(&format!(
            "SHELL_BASED_SURFACE_MODEL({name},{})",
            ids(&shells)
        )));
    }
    for (outer, inner) in &outers {
        let whole = shell(&mut out, *outer);
        if inner.is_empty() {
            solids.push(out.add(&format!("MANIFOLD_SOLID_BREP({name},#{whole})")));
        } else {
            let inner: Vec<u64> = inner
                .iter()
                .map(|i| {
                    let s = shell(&mut out, *i);
                    out.add(&format!("ORIENTED_CLOSED_SHELL('',*,#{s},.T.)"))
                })
                .collect();
            solids.push(out.add(&format!("BREP_WITH_VOIDS({name},#{whole},{})", ids(&inner))));
        }
    }
    let kind = if solid.sheet {
        "MANIFOLD_SURFACE_SHAPE_REPRESENTATION"
    } else {
        "ADVANCED_BREP_SHAPE_REPRESENTATION"
    };
    let shape = out.add(&format!("{kind}('',{},#{context})", ids(&solids)));
    let app = out.add("APPLICATION_CONTEXT('managed model based 3d engineering')");
    out.add(&format!(
        "APPLICATION_PROTOCOL_DEFINITION('international standard','ap242_managed_model_based_3d_engineering_mim_lf',2020,#{app})"
    ));
    let mechanical = out.add(&format!("PRODUCT_CONTEXT('',#{app},'mechanical')"));
    let product = out.add(&format!("PRODUCT({product},{product},'',(#{mechanical}))"));
    let formation = out.add(&format!("PRODUCT_DEFINITION_FORMATION('','',#{product})"));
    let design = out.add(&format!(
        "PRODUCT_DEFINITION_CONTEXT('part definition',#{app},'design')"
    ));
    let part = out.add(&format!(
        "PRODUCT_DEFINITION('design','',#{formation},#{design})"
    ));
    let defined = out.add(&format!("PRODUCT_DEFINITION_SHAPE('','',#{part})"));
    out.add(&format!(
        "SHAPE_DEFINITION_REPRESENTATION(#{defined},#{shape})"
    ));
    out.text.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
    Ok(Written {
        bytes: out.text.into_bytes(),
        faces,
        longer: false,
        sources: Vec::new(),
        known,
    })
}

/// The names of a body's solid and of its product as strings of the file. The one stands
/// in for the other, and a product has to have a name.
fn names(name: &super::solid::Name) -> [String; 2] {
    let first = |own: &str, other: &str, last: &str| {
        let found = [own, other, last].into_iter().find(|text| !text.is_empty());
        let text = crate::assembly::encode(found.unwrap_or_default());
        format!("'{}'", text.replace('\'', "''"))
    };
    [
        first(&name.solid, &name.product, ""),
        first(&name.product, &name.solid, "part"),
    ]
}

/// The boundaries of a face in the order they are listed in the file, each
/// with its place among the face's boundaries.
///
/// A seam is used twice by its face, and the file has two curves for it in
/// the surface's parameters. OpenCASCADE's reader
/// ("StepToTopoDS_TranslateEdgeLoop") tells from the two curves which is on
/// the left of a boundary that goes the seam's own way, and sets the two
/// again at each use of the seam as it comes to it: rightly at the use that
/// goes the seam's way, counting a face that looks against its surface, and
/// the other way round at the use that goes against it. What the later use
/// sets is what stands, so the use that goes the seam's way is listed last.
/// Read with nothing repaired, a face on a cylinder, a cone or a ring is
/// valid so and never the other way (seven boundaries of the review's rod,
/// cone and ring cases, each listed from every one of its uses, faces of
/// both senses). That reader's repair ("ShapeFix_Wire::FixSeam") asks the same
/// question again and puts the other listing right, so with the repair both
/// listings of those faces read valid.
///
/// Faces on turned and on spline surfaces are listed as one on a cylinder is. Where a seam
/// ends at a pole the listing alone does not do it, and [`from_poles`] turns the seam.
///
/// So each boundary is listed from a use that leaves every seam of it in
/// its order, and of two boundaries that share a seam the one with the later
/// use comes later. Where no start does it for all seams the boundary is
/// listed as it is, and the judgement of the written file refuses it. `written` is the
/// surface of the face as the file has it.
fn listed(solid: &Solid, at: usize, written: &Surface) -> Vec<(usize, Vec<Use>)> {
    let face = &solid.faces[at];
    let mut rows: Vec<(usize, Vec<Use>)> = face.loops.iter().cloned().enumerate().collect();
    // Each edge used twice: where its use that must come later is, and where
    // the other is.
    let places = |rows: &[(usize, Vec<Use>)]| -> Vec<[(usize, usize); 2]> {
        let mut seen: std::collections::BTreeMap<usize, Vec<(usize, usize, bool)>> =
            std::collections::BTreeMap::new();
        for (r, (_, row)) in rows.iter().enumerate() {
            for (k, u) in row.iter().enumerate() {
                seen.entry(u.edge).or_default().push((r, k, u.forward));
            }
        }
        seen.into_values()
            .filter_map(|uses| match uses[..] {
                [a, b] if a.2 != b.2 => {
                    let (late, early) = if a.2 == face.same { (a, b) } else { (b, a) };
                    Some([(early.0, early.1), (late.0, late.1)])
                }
                _ => None,
            })
            .collect()
    };
    // Of two boundaries that share a seam, the one with the later use last.
    for [early, late] in places(&rows) {
        if early.0 > late.0 {
            let row = rows.remove(late.0);
            rows.insert(early.0, row);
        }
    }
    let seams = places(&rows);
    for (r, (_, row)) in rows.iter_mut().enumerate() {
        let own: Vec<[usize; 2]> = seams
            .iter()
            .filter(|[early, late]| early.0 == r && late.0 == r)
            .map(|[early, late]| [early.1, late.1])
            .collect();
        let count = row.len();
        let mut starts = (0..count).filter(|start| {
            own.iter().all(|[early, late]| {
                (early + count - start) % count < (late + count - start) % count
            })
        });
        // Where a seam ends at a pole its later use is the last of the list, if that can
        // be: the pointed end of a drilled hole was valid with nothing repaired so, and
        // not with its rim at the end.
        let ends_so = |start: &usize| {
            let last = (start + count - 1) % count;
            (own.iter()).any(|[_, late]| *late == last) && {
                let e = &solid.edges[row[last].edge];
                (e.range.iter()).any(|t| pole_at(written, e.curve.point(*t)))
            }
        };
        let start = starts.clone().find(ends_so).or_else(|| starts.next());
        if let Some(start) = start {
            row.rotate_left(start);
        }
    }
    rows
}

/// How near a pole a point is taken for it, in millimetres.
pub(super) const POLE: f64 = 1e-6;
/// The places that the path of an edge on its face goes through at most.
const PLACES: usize = 1 << 16;

fn pole_at(s: &Surface, p: V) -> bool {
    match s {
        Surface::Sphere { f, .. }
        | Surface::Cone { f, .. }
        | Surface::Torus { f, .. }
        | Surface::Revolution { f, .. } => {
            let l = f.local(p);
            l[0].hypot(l[1]) < POLE
        }
        Surface::Patch(patch) => patch.poles().iter().any(|pole| dist(*pole, p) < POLE),
        _ => false,
    }
}

/// The loop round the outside of a face, where one is. Bands and closed
/// faces have none.
pub(crate) fn outer_loop(solid: &Solid, face: usize) -> Option<usize> {
    let f = &solid.faces[face];
    if f.loops.len() + f.points.len() == 1 && !f.loops.is_empty() {
        return Some(0);
    }
    let frame = f.surface.plane_frame()?;
    let mut best: Option<(f64, usize)> = None;
    for (k, row) in f.loops.iter().enumerate() {
        // The area each loop holds, as its curves give it: a hole nearly as
        // large as its face, and cut into more edges, must not come out the
        // larger.
        let area = solid.held(row, frame).abs();
        if best.is_none_or(|b| area > b.0) {
            best = Some((area, k));
        }
    }
    best.map(|b| b.1)
}

/// Whether a surface is a cylinder, a cone, a ball or a ring.
pub(super) fn is_round(surface: &Surface) -> bool {
    matches!(
        surface,
        Surface::Cylinder { .. }
            | Surface::Cone { .. }
            | Surface::Sphere { .. }
            | Surface::Torus { .. }
    )
}

#[cfg(test)]
mod tests {
    use super::super::solid::{Edge, Face, Vertex};
    use super::*;

    /// A whole circle has its corner at its own start in the file, and keeps the way it
    /// goes. An arc, and an ellipse that is no circle, keep their curves.
    #[test]
    fn a_whole_circle_starts_at_its_corner() {
        let turn = std::f64::consts::TAU;
        let f = Frame::new([1.0, 2.0, 3.0], [0.0, 0.6, 0.8], None).unwrap();
        let solid = |b: f64, start: f64, span: f64| {
            let curve = Curve::Ellipse { f, a: 5.0, b };
            let corner = |t: f64| Vertex {
                p: curve.point(t),
                tol: 1e-7,
            };
            Solid {
                vertices: vec![corner(start), corner(start + span)],
                edges: vec![Edge {
                    ends: if span < turn { [0, 1] } else { [0, 0] },
                    range: [start, start + span],
                    tol: 1e-7,
                    curve: std::sync::Arc::new(curve),
                }],
                ..Solid::default()
            }
        };
        for start in [
            0.0,
            1e-9,
            1.0,
            0.75 * turn,
            0.75 * turn - 3.0 * turn,
            turn - 1e-9,
        ] {
            let (own, put) = (
                solid(5.0, start, turn),
                in_first_turn(&solid(5.0, start, turn)),
            );
            assert_eq!(put.edges[0].range, [0.0, turn], "{start}");
            for part in [0.0, 0.1, 0.5, 0.9] {
                let [a, b] = [(&own, start), (&put, 0.0)]
                    .map(|(s, from)| s.edges[0].curve.point(from + part * turn));
                assert!(dist(a, b) < 1e-13 * 100.0, "{start} {part}: {a:?} {b:?}");
            }
            let again = in_first_turn(&put);
            assert_eq!(*again.edges[0].curve, *put.edges[0].curve, "{start}");
        }
        for (b, span) in [(5.0, 1.0), (4.0, turn)] {
            let (own, put) = (solid(b, 1.0, span), in_first_turn(&solid(b, 1.0, span)));
            assert_eq!(put.edges[0].range, own.edges[0].range);
            assert_eq!(*put.edges[0].curve, *own.edges[0].curve);
        }
    }

    /// A square face whose one edge is loose and lies past the side of its patch, as in
    /// public part 00000866. The patch is written long enough to hold it.
    #[test]
    fn a_loose_edge_past_the_side_of_its_patch_lies_on_the_one_that_is_written() {
        let past = 0.05;
        let square = |far: f64| [[0.0, 0.0], [far, 0.0], [far, 10.0], [0.0, 10.0]];
        let corners = square(10.0 + past).map(|[x, y]| [x, y, 0.1 * x]);
        let [a, b, c, d] = square(10.0).map(|[x, y]| [x, y, 0.1 * x]);
        let patch = Patch {
            degree: [1, 1],
            knots: [vec![0.0, 0.0, 1.0, 1.0], vec![0.0, 0.0, 1.0, 1.0]],
            controls: vec![vec![a, d], vec![b, c]],
            weights: None,
            samples: Default::default(),
        };
        let edge = |i: usize| {
            let ends = [i, (i + 1) % 4];
            let [from, to] = ends.map(|v| corners[v]);
            Edge {
                curve: std::sync::Arc::new(Curve::Line {
                    o: from,
                    d: unit(sub(to, from)).unwrap(),
                }),
                range: [0.0, dist(from, to)],
                ends,
                tol: if i == 1 { 0.06 } else { 1e-6 },
            }
        };
        let row = (0..4).map(|edge| Use {
            edge,
            forward: true,
        });
        let mut solid = Solid {
            vertices: (0..4)
                .map(|i| Vertex {
                    p: corners[i],
                    tol: if i == 1 || i == 2 { 0.06 } else { 1e-6 },
                })
                .collect(),
            edges: (0..4).map(edge).collect(),
            faces: vec![Face {
                surface: std::sync::Arc::new(Surface::Patch(patch)),
                same: true,
                loops: vec![row.collect()],
                points: Vec::new(),
                origins: Vec::new(),
                tol: 0.0,
                moved: 0.0,
                body: 0,
            }],
            ..Solid::default()
        };
        let middle = [10.0 + past, 5.0, 0.1 * (10.0 + past)];
        assert!(solid.faces[0].surface.foot(middle, None).border);
        let short = solid.clone();
        assert!(lengthen(&mut solid, &mut Decider::default()).unwrap());
        let foot = surface_of(&solid, 0).foot(middle, None);
        assert!(!foot.border && foot.signed.abs() < 1e-9, "{foot:?}");
        // The patch is as plain as it was: a knot where it ended would be a line that the
        // other edges run along, as in public part 00000421.
        let Surface::Patch(longer) = &*solid.faces[0].surface else {
            panic!("a patch");
        };
        assert_eq!(longer.controls.len(), 2);
        assert_eq!(longer.controls[0].len(), 2);
        // The loose edge is on its face now, and the body states no more.
        assert!(solid.tolerance() < 2e-6, "{}", solid.tolerance());
        // It is the same face for whoever compares the two bodies.
        let dec = &mut Decider::default();
        let differs = super::super::wedge::differs(&short, &solid, &|_| false, dec).unwrap();
        assert!(differs.is_none(), "{differs:?}");
    }

    /// The seam of a pointed cone is listed last where it leaves the tip, for a face that
    /// looks out and for one that looks in, whichever way the seam was drawn.
    #[test]
    fn the_use_of_a_seam_that_leaves_a_pole_is_listed_last() {
        let f = Frame::new([0.0; 3], [0.0, 0.0, 1.0], Some([1.0, 0.0, 0.0])).unwrap();
        let (rim, tip) = ([5.0, 0.0, 0.0], [0.0, 0.0, 10.0]);
        let long = dist(rim, tip);
        for (same, up) in [(true, true), (true, false), (false, true), (false, false)] {
            let line = Curve::Line {
                o: rim,
                d: unit(sub(tip, rim)).unwrap(),
            };
            let (line, range, ends) = if up {
                (line, [0.0, long], [0, 1])
            } else {
                (line.reversed(), [-long, 0.0], [1, 0])
            };
            let edge = |curve, range, ends| Edge {
                curve: std::sync::Arc::new(curve),
                range,
                ends,
                tol: 1e-7,
            };
            // Once round the rim, up the seam and down it, and the other way round for
            // the face that looks in.
            let turn = [0.0, std::f64::consts::TAU];
            let used = |edge, forward| Use { edge, forward };
            let mut row = vec![used(0, true), used(1, up), used(1, !up)];
            if !same {
                row.reverse();
                row.iter_mut().for_each(|u| u.forward = !u.forward);
            }
            let mut solid = Solid {
                vertices: [rim, tip].map(|p| Vertex { p, tol: 1e-7 }).to_vec(),
                edges: vec![
                    edge(Curve::circle(f, 5.0), turn, [0, 0]),
                    edge(line, range, ends),
                ],
                faces: vec![Face {
                    surface: std::sync::Arc::new(Surface::Cone {
                        f,
                        r: 5.0,
                        slope: -0.5,
                    }),
                    same,
                    loops: vec![row],
                    points: Vec::new(),
                    origins: Vec::new(),
                    tol: 0.0,
                    moved: 0.0,
                    body: 0,
                }],
                ..Solid::default()
            };
            from_poles(&mut solid);
            let e = &solid.edges[1];
            for (t, end) in e.range.into_iter().zip(e.ends) {
                assert!(dist(e.curve.point(t), solid.vertices[end].p) < 1e-13);
            }
            let rows = listed(&solid, 0, &surface_written(&solid, 0));
            let row = &rows[0].1;
            let last = row[2];
            assert_eq!((last.edge, last.forward), (1, same), "{same} {up}");
            assert_eq!(solid.run(last), [1, 0], "{same} {up}");
            for k in 0..3 {
                assert_eq!(solid.run(row[k])[1], solid.run(row[(k + 1) % 3])[0]);
            }
        }
    }

    /// A ball of 10 mm is cut by a plane that goes by its pole. The path of the circle
    /// goes round the pole where the circle does, or there is none: one side bounds the
    /// cap, the other all the rest.
    #[test]
    fn an_edge_that_goes_by_a_pole_goes_round_it_on_its_own_side() {
        let axis = Frame::new([0.0; 3], [0.0, 0.0, 1.0], None).unwrap();
        let ball = Surface::Sphere { f: axis, r: 10.0 };
        let path = |beside: f64| {
            let (s, c) = libm::sincos(0.5);
            let away = 10.0 * c + beside;
            let f = Frame::new(
                [s * away, 0.0, c * away],
                [s, 0.0, c],
                Some([0.0, 1.0, 0.0]),
            );
            let r = (100.0 - away * away).sqrt();
            let circle = Curve::circle(f.unwrap(), r);
            let solid = Solid {
                vertices: vec![Vertex {
                    p: circle.point(0.0),
                    tol: 1e-7,
                }],
                edges: vec![Edge {
                    curve: std::sync::Arc::new(circle),
                    range: [0.0, std::f64::consts::TAU],
                    ends: [0, 0],
                    tol: 1e-7,
                }],
                ..Solid::default()
            };
            let used = Use {
                edge: 0,
                forward: true,
            };
            let left = [0.0, 0.0, 1.0];
            trace(
                &ball,
                &solid,
                (used, false, 0.0),
                None,
                None,
                left,
                FINER,
                &mut Decider::default(),
            )
        };
        for far in [1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9] {
            for (beside, turns) in [(far, 0.0), (-far, 1.0)] {
                let path = match path(beside) {
                    Ok(path) => path,
                    Err(refusal) => {
                        assert!(far < 1e-5, "{beside:e}: {refusal:?}");
                        continue;
                    }
                };
                let [from, to] = [0.0, std::f64::consts::TAU].map(|t| path.at(t)[0]);
                let went = (to - from).abs() / std::f64::consts::TAU;
                assert!((went - turns).abs() < 1e-3, "{beside:e}: {went} turns");
            }
        }
    }
}
