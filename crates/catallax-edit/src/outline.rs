//! Gives every face a boundary that closes in the parameters of its surface.
//!
//! A face on a closed surface is the part on the left of its boundaries. On
//! the surface that is enough: one circle on a ball bounds the cap or the rest
//! of the ball, by the way it is travelled. A reader that works in the
//! surface's parameters, as OpenCASCADE does, needs more. There the ball is a
//! rectangle whose left and right sides are one line and whose top and bottom
//! are one point each, and a face is the inside of one closed outline less the
//! insides of others ("BRepCheck_Wire::Closed2d", "BRepCheck_Face::ClassifyWires"
//! and "OrientationOfWires"). A circle of latitude is not closed in that
//! rectangle, and the rest of a ball outside a small circle has no outline at
//! all. Such a reader then adds the missing sides itself where it knows the
//! kind of surface, and guesses where it does not or where boundaries touch.
//!
//! So a face is written cut open along a line of its surface where it goes
//! round: the line is an edge the face uses both ways (a seam), from boundary
//! to boundary or to a pole. This is the form OpenCASCADE's own Booleans
//! write, and it needs nothing added by the reader.

use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;

use catallax_numbers::{Decider, Refusal};

use crate::close::STATED_CORNER;
use crate::close::{
    JOIN, LINE_ACROSS, LINE_APART, LOOSE_EDGE, OUTLINE_FAR, POLE, POLE_END, POLE_SHARE,
    TOUCHING_HOLE_ON, TUCKED, TURN_BESIDE,
};
use crate::geom::{
    Curve, Patch, Profile, Spline, Surface, Uv, V, add, along, cross, dist, dot, mul, norm,
    on_axis, sub, unit,
};
use crate::solid::{Edge, Place, Read, Solid, Use, Vertex, refuse, tangential, turn};

/// How a surface's parameters close: the period of each that comes back to
/// its start, and the points that whole sides shrink to, each with the
/// parameter that is fixed there and its value.
#[derive(Clone, Debug)]
pub struct Shape {
    /// The period of each parameter that comes back to its start.
    pub periods: [Option<f64>; 2],
    /// The points that whole sides shrink to, each with the fixed parameter and its value.
    pub poles: Vec<(V, usize, f64)>,
}

/// The values of each parameter at which a patch's side is one point.
pub(crate) fn collapsed(patch: &Patch) -> Vec<(V, usize, f64)> {
    let d = patch.domain();
    let mut out = Vec::new();
    for j in 0..2 {
        for value in d[j] {
            let at = |s: f64| {
                let other = d[1 - j][0] + s * (d[1 - j][1] - d[1 - j][0]);
                patch
                    .at(if j == 0 {
                        [value, other]
                    } else {
                        [other, value]
                    })
                    .0
            };
            let first = at(0.0);
            if [0.21, 0.5, 0.77, 1.0]
                .into_iter()
                .all(|s| dist(at(s), first) < 1e-7)
            {
                out.push((first, j, value));
            }
        }
    }
    out
}

impl Shape {
    /// How the parameters of a surface close.
    pub fn of(surface: &Surface) -> Self {
        let turn = std::f64::consts::TAU;
        let quarter = std::f64::consts::FRAC_PI_2;
        match surface {
            Surface::Plane(_) => Self {
                periods: [None; 2],
                poles: Vec::new(),
            },
            Surface::Cylinder { .. } => Self {
                periods: [Some(turn), None],
                poles: Vec::new(),
            },
            Surface::Cone { r, slope, .. } => {
                let apex = -r / slope;
                Self {
                    periods: [Some(turn), None],
                    poles: if apex.is_finite() {
                        vec![(surface.point([0.0, apex]), 1, apex)]
                    } else {
                        Vec::new()
                    },
                }
            }
            Surface::Sphere { .. } => Self {
                periods: [Some(turn), None],
                poles: [-quarter, quarter]
                    .into_iter()
                    .map(|v| (surface.point([0.0, v]), 1, v))
                    .collect(),
            },
            Surface::Torus { .. } => Self {
                periods: [Some(turn); 2],
                poles: Vec::new(),
            },
            Surface::Revolution { curve, f, range } => Self {
                periods: surface.turns(),
                poles: range
                    .iter()
                    .filter(|v| on_axis(curve, f, **v))
                    .map(|v| (surface.point([0.0, *v]), 1, *v))
                    .collect(),
            },
            Surface::Patch(patch) => Self {
                periods: surface.turns(),
                poles: collapsed(patch),
            },
        }
    }

    /// Whether the surface has no side that closes on itself or on a point.
    pub fn open(&self) -> bool {
        self.periods.iter().all(Option::is_none) && self.poles.is_empty()
    }

    /// Whether the surface ends nowhere, as a ball and a ring do, so that a face
    /// without a boundary is all of it: each way closes on itself or has a pole at
    /// either end.
    pub fn whole(&self) -> bool {
        let tips = |way: usize| self.poles.iter().filter(|(_, j, _)| *j == way).count();
        (0..2).all(|way| self.periods[way].is_some() || tips(way) == 2)
    }

    /// The fixed parameter and its value for the pole at a point, where there is one.
    pub fn pole_at(&self, p: V) -> Option<(usize, f64)> {
        self.poles
            .iter()
            .find(|(q, ..)| dist(*q, p) < 1e-6)
            .map(|(_, j, value)| (*j, *value))
    }

    /// The pole that a path comes to from a place. A profile that touches the axis
    /// it is turned about ends in one point on both sides, and the path is on the
    /// side it comes from.
    pub fn pole_from(&self, p: V, from: Uv) -> Option<(usize, f64)> {
        self.poles
            .iter()
            .filter(|(q, ..)| dist(*q, p) < 1e-6)
            .map(|(_, j, value)| (*j, *value))
            .min_by(|a, b| {
                let off = |(j, value): &(usize, f64)| (from[*j] - value).abs();
                off(a).total_cmp(&off(b))
            })
    }
}

/// One point of a boundary in the parameters of its surface.
#[derive(Clone, Copy, Debug)]
pub struct Sample {
    /// The parameters of the point.
    pub uv: Uv,
    /// The place of its use in the boundary, and the parameter on the edge.
    pub at: usize,
    /// The parameter on the edge.
    pub t: f64,
}

/// A boundary in the parameters of its surface, as one unbroken path: a
/// parameter that closes goes on past its period.
#[derive(Clone, Debug)]
pub struct Flat {
    /// The points of the path.
    pub samples: Vec<Sample>,
    /// How far the end of the path is from its start, in each parameter.
    pub gap: Uv,
    /// The area the path goes round, positive anticlockwise: on a plane what
    /// the edges' own curves hold ([`Solid::held`]), and on another surface
    /// what the readings give by Romberg's rule.
    pub area: f64,
}

/// The parameters of a point, before they are put on the turn of the path.
fn raw(surface: &Surface, shape: &Shape, p: V, last: Option<Uv>, tol: f64) -> Uv {
    match surface {
        Surface::Patch(patch) => {
            let d = patch.domain();
            let seed = last.map(|uv| {
                std::array::from_fn(|i| match shape.periods[i] {
                    Some(turn) => d[i][0] + (uv[i] - d[i][0]).rem_euclid(turn),
                    None => uv[i].clamp(d[i][0], d[i][1]),
                })
            });
            surface.foot_on(p, seed, tol).uv
        }
        _ => surface.foot(p, None).uv,
    }
}

/// More places to read a curve at, beside each pole that it passes closer than two of
/// the places given are apart: the angle about the pole turns by up to half a turn
/// there, and two places on either side do not tell which way.
fn beside_poles(curve: &Curve, ts: &[f64], shape: &Shape) -> Vec<f64> {
    let mut out = Vec::new();
    for (pole, ..) in &shape.poles {
        let off = |t: f64| dist(curve.point(t), *pole);
        let Some(k) = (0..ts.len()).min_by(|a, b| off(ts[*a]).total_cmp(&off(ts[*b]))) else {
            continue;
        };
        let (low, high) = (ts[k.saturating_sub(1)], ts[(k + 1).min(ts.len() - 1)]);
        let long = dist(curve.point(low), curve.point(high));
        if off(ts[k]) >= long {
            continue;
        }
        let near = curve.refine(*pole, ts[k], Some([low, high]));
        let least = off(near);
        if least < 1e-6 {
            continue;
        }
        // Each step away is to a place where the angle has turned by an eighth of
        // a turn at most.
        let pace = (high - low) / long;
        let mut away = 0.5 * least;
        out.push(near);
        while away < long {
            out.extend([near - away * pace, near + away * pace]);
            away *= 2.0;
        }
    }
    let [low, high] = [ts[0], ts[ts.len() - 1]];
    out.retain(|t| *t > low && *t < high);
    out
}

/// The parameters of a boundary of a face, in the order it is travelled.
///
/// At a pole the parameter that goes round has no value. The path goes along
/// the shrunk side there with the face on its left: a side at the top of the
/// parameters is travelled towards lower values and one at the bottom towards
/// higher ones, where the face looks the way its surface does, and the other
/// way where it does not. An edge that reaches a pole and is travelled back
/// from it goes all the way round. The pole is read on both sides: where the path
/// comes to it and where it leaves it.
pub fn flat(solid: &Solid, surface: &Surface, same: bool, row: &[Use], shape: &Shape) -> Flat {
    // Every reading of the boundary: the use, the parameter and the point,
    // and whether four even steps along the edge's curve start there.
    let mut places: Vec<(usize, usize, f64, V, bool)> = Vec::new();
    for (at, u) in row.iter().enumerate() {
        let e = &solid.edges()[u.edge];
        let long = e.curve.length(e.range);
        let mut ts: Vec<f64> = Vec::new();
        for pair in e.curve.stations(e.range, 1e-3 * long).windows(2) {
            ts.extend((0..4).map(|k| pair[0] + (pair[1] - pair[0]) * f64::from(k) / 4.0));
        }
        ts.push(e.range[1]);
        let more = beside_poles(&e.curve, &ts, shape);
        if !u.forward {
            ts.reverse();
        }
        for (k, t) in ts.iter().enumerate() {
            let even = k % 4 == 0 && k + 4 < ts.len();
            let within = |x: &f64, to: f64| (x - t) * (x - to) < 0.0;
            let leads = even && !more.iter().any(|x| within(x, ts[k + 4]));
            places.push((at, u.edge, *t, e.curve.point(*t), leads));
            let Some(to) = ts.get(k + 1) else { continue };
            let mut own: Vec<f64> = more.iter().copied().filter(|x| within(x, *to)).collect();
            own.sort_by(|a, b| (a - t).abs().total_cmp(&(b - t).abs()));
            places.extend(
                own.into_iter()
                    .map(|t| (at, u.edge, t, e.curve.point(t), false)),
            );
        }
    }
    let empty = Flat {
        samples: Vec::new(),
        gap: [0.0; 2],
        area: 0.0,
    };
    let Some(start) = places
        .iter()
        .position(|place| shape.pole_at(place.3).is_none())
    else {
        return empty;
    };
    places.rotate_left(start);
    let sign = if same { 1.0 } else { -1.0 };
    let mut samples: Vec<Sample> = Vec::with_capacity(places.len() + 1);
    // For each reading, whether four even steps start there, and whether it
    // is at a pole, where the path is put on a side of the parameters.
    let mut steps: Vec<[bool; 2]> = Vec::with_capacity(places.len() + 1);
    // The pole the path is at, with the side it is on, and the edge it came by.
    let mut held: Option<(usize, f64, bool, usize)> = None;
    let mut last: Option<(Uv, usize)> = None;
    let first = places[0];
    for &(at, edge, t, p, leads) in places.iter().chain(std::iter::once(&first)) {
        let tol = solid.edges()[edge].tol;
        steps.push([leads, shape.pole_at(p).is_some()]);
        if shape.pole_at(p).is_some() {
            let Some((before, came)) = last else {
                return empty;
            };
            let (j, value) = match held {
                // The path is still at the pole that it came to.
                Some((j, value, ..)) => (j, value),
                None => shape.pole_from(p, before).expect("a pole is near"),
            };
            let mut uv = before;
            uv[j] = value;
            if held.is_none() {
                held = Some((j, value, before[j] < value, came));
            }
            samples.push(Sample { uv, at, t });
            last = Some((uv, came));
            continue;
        }
        let mut uv = raw(surface, shape, p, last.map(|l| l.0), tol);
        if let Some((before, _)) = last {
            for i in 0..2 {
                if let Some(turn) = shape.periods[i] {
                    uv[i] += ((before[i] - uv[i]) / turn).round() * turn;
                }
            }
            if let Some((j, _, top, came)) = held.take() {
                // Along the shrunk side with the face on the left.
                let i = 1 - j;
                let way = sign * if (j == 1) == top { -1.0 } else { 1.0 };
                if let Some(turn) = shape.periods[i] {
                    let slack = 1e-9 * turn;
                    let mut x = uv[i];
                    while way * (x - before[i]) < -slack {
                        x += way * turn;
                    }
                    while way * (x - before[i]) >= turn - slack {
                        x -= way * turn;
                    }
                    if (x - before[i]).abs() <= slack && came == edge {
                        x += way * turn;
                    }
                    uv[i] = x;
                    // The path goes along the shrunk side as far as the place it
                    // leaves it at. Without that place its next chord would cut
                    // the corner of the parameters off.
                    if (x - before[i]).abs() > slack {
                        let mut left = *samples.last().expect("the pole was read");
                        left.uv[i] = x;
                        samples.push(left);
                        steps.insert(steps.len() - 1, [false, true]);
                    }
                }
            }
        }
        samples.push(Sample { uv, at, t });
        last = Some((uv, edge));
    }
    let end = samples.pop().expect("the start, read again");
    steps.pop();
    let gap = [end.uv[0] - samples[0].uv[0], end.uv[1] - samples[0].uv[1]];
    // A plane's parameters are its own lengths, and there each edge's curve
    // gives its share of the area as it is.
    if let Some(frame) = surface.plane_frame() {
        let area = solid.held(row, frame);
        return Flat { samples, gap, area };
    }
    let count = samples.len();
    let cut = |a: Uv, b: Uv| 0.5 * (a[0] * b[1] - a[1] * b[0]);
    let mut area = 0.0;
    for k in 0..count {
        area += cut(samples[k].uv, samples[(k + 1) % count].uv);
    }
    // On any other surface the path of an edge in the parameters has no form
    // to sum. The chords between the readings leave what the path bulges
    // out of them, which goes with the square of the step, and differs
    // between an edge cut in two and the same edge whole. Four even steps
    // read as four chords, as two and as one give the first three rows of
    // Romberg's table, and what is left goes with the sixth power of the
    // step. Round a whole circle as it is read here the chords leave a
    // two-thousandth of the area, and this less than a thousand-millionth.
    // At a pole the path is not the edge's, and the chords stand.
    for k in (0..count).filter(|k| steps[*k][0]) {
        if (0..=4).any(|i| steps[(k + i) % count][1]) {
            continue;
        }
        // From the first reading, so that the size of the parameters does
        // not enter; past the end of the path, a turn on.
        let from = samples[k].uv;
        let q: [Uv; 5] = std::array::from_fn(|i| {
            let uv = samples[(k + i) % count].uv;
            let on = if k + i >= count { gap } else { [0.0; 2] };
            [uv[0] + on[0] - from[0], uv[1] + on[1] - from[1]]
        });
        let four = cut(q[1], q[2]) + cut(q[2], q[3]) + cut(q[3], q[4]);
        let two = cut(q[2], q[4]);
        area += (19.0 * four - 20.0 * two) / 45.0;
    }
    // A boundary that only goes along edges and back holds nothing. What is left of its
    // sum is what the readings were rounded by, of either sign.
    let most = |i: usize| samples.iter().fold(0.0f64, |m, s| m.max(s.uv[i].abs()));
    if area.abs() <= f64::EPSILON * count as f64 * most(0) * most(1) {
        area = 0.0;
    }
    Flat { samples, gap, area }
}

/// Whether the boundaries of a face bound it in the parameters of its
/// surface: each closes there, one goes round the face with the face on its
/// left, and the others go round holes. Returns what is wrong.
pub fn outlined(solid: &Solid, face: usize) -> Result<(), &'static str> {
    let f = &solid.faces()[face];
    let shape = Shape::of(&f.surface);
    if f.loops.is_empty() {
        return if shape.open() || shape.whole() || !f.points.is_empty() {
            Ok(())
        } else {
            Err("a face on a closed surface has no boundary")
        };
    }
    let sign = if f.same { 1.0 } else { -1.0 };
    let mut paths: Vec<Flat> = Vec::with_capacity(f.loops.len());
    for row in &f.loops {
        let path = flat(solid, &f.surface, f.same, row, &shape);
        if path.samples.is_empty() {
            return Err("a boundary of a face is one point");
        }
        for i in 0..2 {
            let size = shape.periods[i].unwrap_or(1.0);
            if path.gap[i].abs() > 1e-6 * size + 1e-9 && shape.periods[i].is_some() {
                return Err("a boundary of a face does not close in the parameters of its surface");
            }
        }
        paths.push(path);
    }
    let outer: Vec<usize> = (0..paths.len())
        .filter(|k| sign * paths[*k].area > 0.0)
        .collect();
    let around = match outer[..] {
        [one] => one,
        [] => return Err("no boundary of a face goes round it"),
        _ => return Err("two boundaries of a face go round it"),
    };
    // A hole lies inside the boundary that goes round the face. The chords of
    // a curved edge leave it by what they sag, so a hole is out only where it
    // is farther out than that.
    let sag = f.loops[around]
        .iter()
        .map(|u| {
            let e = &solid.edges()[u.edge];
            match &*e.curve {
                Curve::Line { .. } => 0.0,
                curve => 1e-3 * curve.length(e.range) / 8.0,
            }
        })
        .fold(1e-7, f64::max);
    let ring: Vec<Uv> = paths[around].samples.iter().map(|s| s.uv).collect();
    let reach = spans(&ring);
    for (k, path) in paths.iter().enumerate() {
        if k == around {
            continue;
        }
        for s in path.samples.iter().step_by(3) {
            let (_, du, dv) = f.surface.at(s.uv);
            let scale = [norm(du), norm(dv)];
            let turns = |i: usize| onto(s.uv[i], reach[i], shape.periods[i]);
            let inside = turns(0).any(|a| {
                turns(1).any(|b| {
                    let p = [s.uv[0] + a, s.uv[1] + b];
                    let mut odd = false;
                    let mut near = f64::INFINITY;
                    for m in 0..ring.len() {
                        let (x, y) = (ring[m], ring[(m + 1) % ring.len()]);
                        if (x[1] > p[1]) != (y[1] > p[1])
                            && p[0] < x[0] + (p[1] - x[1]) / (y[1] - x[1]) * (y[0] - x[0])
                        {
                            odd = !odd;
                        }
                        // How far the point is from this chord, in millimetres.
                        let (way, off) = ([y[0] - x[0], y[1] - x[1]], [p[0] - x[0], p[1] - x[1]]);
                        let long = way[0] * way[0] + way[1] * way[1];
                        let t = if long > 0.0 {
                            ((off[0] * way[0] + off[1] * way[1]) / long).clamp(0.0, 1.0)
                        } else {
                            0.0
                        };
                        let gap = ((off[0] - t * way[0]) * scale[0])
                            .hypot((off[1] - t * way[1]) * scale[1]);
                        near = near.min(gap);
                    }
                    odd || near <= sag
                })
            });
            if !inside {
                return Err(OUTSIDE);
            }
        }
    }
    if !poking(solid, f, around).is_empty() {
        return Err(OUTSIDE);
    }
    Ok(())
}

const OUTSIDE: &str = "a hole of a face lies outside the boundary that goes round the face";

/// Moves each straight edge of a plane face that a hole passes by a hair out to where
/// the hole reaches, with the corners at its ends. A body turned into rounded numbers
/// has such a hole where one touches an edge.
pub fn tucked(solid: &mut Solid) {
    let mut moves: Vec<(usize, V)> = Vec::new();
    for f in solid.faces() {
        if f.loops.len() < 2 || f.surface.plane_frame().is_none() {
            continue;
        }
        let shape = Shape::of(&f.surface);
        let sign = if f.same { 1.0 } else { -1.0 };
        let mut outer = f
            .loops
            .iter()
            .enumerate()
            .filter(|(_, row)| sign * flat(solid, &f.surface, f.same, row, &shape).area > 0.0);
        let (Some((around, _)), None) = (outer.next(), outer.next()) else {
            continue;
        };
        for (edge, by) in poking(solid, f, around) {
            if norm(by) <= TUCKED && !moves.iter().any(|(e, _)| *e == edge) {
                moves.push((edge, by));
            }
        }
    }
    let mut moved: Vec<usize> = Vec::new();
    for (edge, by) in moves {
        let e = &mut solid.edges_mut()[edge];
        let Curve::Line { o, d } = *e.curve else {
            continue;
        };
        e.curve = Arc::new(Curve::Line { o: add(o, by), d });
        for v in e.ends {
            if !moved.contains(&v) {
                solid.vertices_mut()[v].p = add(solid.vertices()[v].p, by);
                moved.push(v);
            }
        }
    }
}

/// The straight edges of the boundary round a plane face that a hole passes, as a hole
/// does that is taken to touch the edge, and the move that takes each out to the hole.
/// The edge ends where the hole touches it, so its ends count.
///
/// Where a hole of a plane is past such an edge by more than 1e-9 mm,
/// OpenCASCADE takes it for material: it reads a plate with a bore of 283 mm3
/// as 565 mm3 too heavy. From 1e-10 mm it calls the face invalid. At a round
/// edge, and on a round surface, it reads the hole as it is.
fn poking(solid: &Solid, face: &crate::solid::Face, around: usize) -> Vec<(usize, V)> {
    let Some(frame) = face.surface.plane_frame() else {
        return Vec::new();
    };
    let normal = mul(frame.z, if face.same { 1.0 } else { -1.0 });
    let edge = |u: &Use| &solid.edges()[u.edge];
    let straight = face.loops[around].iter().filter_map(|u| {
        let e = edge(u);
        let Curve::Line { .. } = &*e.curve else {
            return None;
        };
        let [a, b] = e.range.map(|t| e.curve.point(t));
        let (from, to) = if u.forward { (a, b) } else { (b, a) };
        // The face is on the left.
        let way = unit(sub(to, from))?;
        Some((u.edge, from, way, dist(from, to), cross(way, normal)))
    });
    let holes = || {
        let rows = face.loops.iter().enumerate();
        rows.filter(|(k, _)| *k != around).flat_map(|(_, row)| row)
    };
    let mut found = Vec::new();
    for (edge_of, from, way, long, out) in straight {
        let mut most = 0.0f64;
        for u in holes() {
            let e = edge(u);
            let past = |t: f64| dot(sub(e.curve.point(t), from), out);
            let ts = e.curve.stations(e.range, 1e-3 * e.curve.length(e.range));
            let last = ts.len() - 1;
            for k in 0..ts.len() {
                let (before, after) = (ts[k.saturating_sub(1)], ts[(k + 1).min(last)]);
                // The deepest place between two readings is beside the deepest
                // reading.
                let here = past(ts[k]);
                if here < past(before) || here < past(after) {
                    continue;
                }
                let t = deepest(&past, [before, after]);
                let p = sub(e.curve.point(t), from);
                let deep = dot(p, out);
                let along = dot(p, way);
                let size = norm(e.curve.point(t));
                if deep > TOUCHING_HOLE_ON + 8.0 * f64::EPSILON * size
                    && deep <= OUTLINE_FAR
                    && along > -JOIN
                    && along < long + JOIN
                {
                    most = most.max(deep);
                }
            }
        }
        if most > 0.0 {
            found.push((edge_of, mul(out, most)));
        }
    }
    found
}

/// Where a function of one parameter is greatest between two values, where it
/// rises to one place and falls from it.
fn deepest(at: &dyn Fn(f64) -> f64, [mut low, mut high]: [f64; 2]) -> f64 {
    for _ in 0..60 {
        let third = (high - low) / 3.0;
        let (a, b) = (low + third, high - third);
        if at(a) < at(b) {
            low = a;
        } else {
            high = b;
        }
    }
    0.5 * (low + high)
}

fn untraced(detail: &str, p: V) -> Refusal {
    refuse(
        "tolerant.trace",
        format!("{detail} near ({:.4}, {:.4}, {:.4})", p[0], p[1], p[2]),
    )
}

/// Where a boundary crosses a line of the surface along which one parameter
/// keeps its value.
#[derive(Clone, Copy, Debug)]
struct Crossing {
    /// The edge and the parameter on it, or the corner the crossing is at.
    edge: usize,
    t: f64,
    corner: Option<usize>,
    /// The other parameter there.
    along: f64,
}

/// A line to cut a face open along: its place across the face, and where it crosses.
type Line = (f64, Vec<Crossing>);

/// One part of the line that lies in the face: the other parameter at its two
/// ends, and the crossing at each end, or none at a pole.
struct Stretch {
    range: [f64; 2],
    ends: [Option<usize>; 2],
}

struct Plan {
    face: usize,
    surface: Arc<Surface>,
    way: usize,
    value: f64,
    crossings: Vec<Crossing>,
    stretches: Vec<Stretch>,
    /// A line that closes on itself and meets no boundary.
    ring: bool,
}

impl Plan {
    /// Where a boundary of a turned line's face passes the end of the line, if that is
    /// nearer than the file will say it is known to. A reader takes the two ends of the
    /// seam between them for one place then, and does not draw the face.
    fn unsure_of_a_tip(&self, solid: &Solid) -> Option<V> {
        if !matches!(&*self.surface, Surface::Revolution { .. }) {
            return None;
        }
        self.stretches.iter().find_map(|stretch| {
            let (tip, crossing) = match stretch.ends {
                [None, Some(crossing)] => (stretch.range[0], crossing),
                [Some(crossing), None] => (stretch.range[1], crossing),
                _ => return None,
            };
            let mut uv = [tip; 2];
            uv[self.way] = self.value;
            let c = &self.crossings[crossing];
            let e = &solid.edges()[c.edge];
            let p = c
                .corner
                .map_or_else(|| e.curve.point(c.t), |v| solid.vertices()[v].p);
            (dist(self.surface.point(uv), p) <= solid.tolerance()).then_some(p)
        })
    }

    /// Where an edge of a face of a patch or of a turned curve comes to a pole that the
    /// line ends at and is not on it at a corner: the edge, the parameter on it and the
    /// pole. Its curve in the parameters jumps there along the side that is the pole.
    fn crossed_tips(&self, solid: &Solid, read: &Read<'_>) -> Vec<(usize, f64, V)> {
        if !matches!(
            &*self.surface,
            Surface::Patch(_) | Surface::Revolution { .. }
        ) {
            return Vec::new();
        }
        let mut out: Vec<(usize, f64, V)> = Vec::new();
        for stretch in &self.stretches {
            for (_, along) in (stretch.ends.iter().zip(stretch.range)).filter(|e| e.0.is_none()) {
                let mut uv = [along; 2];
                uv[self.way] = self.value;
                let tip = self.surface.point(uv);
                for side in solid.faces()[self.face].loops.iter().flatten() {
                    let e = &solid.edges()[side.edge];
                    let mut cornered = false;
                    for (v, t) in e.ends.iter().zip(e.range) {
                        let v = &solid.vertices()[*v];
                        if dist(v.p, tip) < POLE {
                            cornered = true;
                            let off = dist(e.curve.point(t), tip);
                            if off > POLE_END && off <= POLE + 2.0 * (v.tol + e.tol) {
                                out.push((side.edge, t, tip));
                            }
                        }
                    }
                    let near = read.nearest_on(side.edge, tip);
                    if near.gap < POLE && !cornered {
                        out.push((side.edge, near.t, tip));
                    }
                }
            }
        }
        out
    }
}

/// Whether a line goes through a place that two boundaries touch at. Cut open there,
/// they may come out as one that passes the corner twice.
fn through_touch(solid: &Solid, paths: &[(usize, Flat)], found: &[Crossing]) -> bool {
    found.iter().any(|c| {
        let on = || solid.edges()[c.edge].curve.point(c.t);
        let p = c.corner.map_or_else(on, |v| solid.vertices()[v].p);
        let rows = paths.iter().filter(|(row, path)| {
            path.samples.iter().any(|s| {
                let edge = &solid.edges()[solid.faces_use(*row, s.at).edge];
                edge.ends
                    .iter()
                    .any(|v| dist(solid.vertices()[*v].p, p) <= 1e-6)
            })
        });
        rows.count() > 1
    })
}

/// The crossings of the boundaries of a face with the line where parameter
/// "way" is "value". "None" where a boundary runs along the line or only
/// touches it, which another line avoids.
fn crossings(
    solid: &Solid,
    surface: &Surface,
    paths: &[(usize, Flat)],
    shape: &Shape,
    way: usize,
    value: f64,
) -> Option<Vec<Crossing>> {
    let turn = shape.periods[way]?;
    let f_tol = 1e-9 * turn;
    let mut out: Vec<Crossing> = Vec::new();
    for (row, path) in paths {
        let n = path.samples.len();
        if n < 2 {
            continue;
        }
        let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
        for s in &path.samples {
            (low, high) = (low.min(s.uv[way]), high.max(s.uv[way]));
        }
        let (first, last) = (
            ((low - value) / turn).floor() as i64,
            ((high - value) / turn).ceil() as i64,
        );
        for k in first..=last {
            let level = value + k as f64 * turn;
            // The path once round and on: after its last reading comes its
            // first again, moved by what the path gains in a round.
            let reading = |i: usize| -> Sample {
                if i < n {
                    path.samples[i]
                } else {
                    let mut s = path.samples[i - n];
                    s.uv = [s.uv[0] + path.gap[0], s.uv[1] + path.gap[1]];
                    s
                }
            };
            let side = |i: usize| -> i8 {
                let x = reading(i).uv[way] - level;
                if x.abs() <= f_tol {
                    0
                } else if x > 0.0 {
                    1
                } else {
                    -1
                }
            };
            // Start where the path is clear of the line.
            let begin = (0..n).find(|i| side(*i) != 0)?;
            let mut i = begin;
            while i < begin + n {
                let a = side(i);
                // The next reading clear of the line.
                let mut j = i + 1;
                while side(j) == 0 {
                    j += 1;
                }
                let b = side(j);
                if j > i + 1 {
                    // On the line at readings: the path goes through it or
                    // touches it at one place, or an edge runs along it.
                    let on: Vec<usize> = (i + 1..j).collect();
                    let end = |e: &Edge, t: f64| {
                        let span = 1e-9 * (e.range[1] - e.range[0]);
                        (0..2)
                            .find(|k| (t - e.range[*k]).abs() <= span)
                            .map(|k| e.ends[k])
                    };
                    // Two loose edges meet at their corner, and not where each ends.
                    let p = |m: usize| {
                        let s = reading(m);
                        let e = &solid.edges()[solid.faces_use(*row, s.at).edge];
                        end(e, s.t).map_or_else(|| e.curve.point(s.t), |v| solid.vertices()[v].p)
                    };
                    if a == b || on.iter().any(|m| dist(p(*m), p(on[0])) > 1e-6) {
                        return None;
                    }
                    let s = reading(on[0]);
                    let u = solid.faces_use(*row, s.at);
                    out.push(Crossing {
                        edge: u.edge,
                        t: s.t,
                        corner: end(&solid.edges()[u.edge], s.t),
                        along: s.uv[1 - way],
                    });
                } else if a != b {
                    let (x, y) = (reading(i), reading(j));
                    if x.at != y.at {
                        // Two readings of one corner never differ.
                        return None;
                    }
                    let u = solid.faces_use(*row, x.at);
                    let e = &solid.edges()[u.edge];
                    // A step from a pole or to one is along the side of the
                    // parameters that is the pole. The line ends at the pole
                    // there, and crosses no boundary.
                    if matches!(surface, Surface::Sphere { .. })
                        && [x.t, y.t]
                            .iter()
                            .any(|t| shape.pole_at(e.curve.point(*t)).is_some())
                    {
                        i = j;
                        continue;
                    }
                    let read = |t: f64| {
                        let mut uv = raw(surface, shape, e.curve.point(t), Some(x.uv), e.tol);
                        for c in 0..2 {
                            if let Some(turn) = shape.periods[c] {
                                uv[c] += ((x.uv[c] - uv[c]) / turn).round() * turn;
                            }
                        }
                        uv
                    };
                    let (mut s, mut t) = (x.t, y.t);
                    for _ in 0..60 {
                        let m = 0.5 * (s + t);
                        if (read(m)[way] - level > 0.0) == (a > 0) {
                            s = m;
                        } else {
                            t = m;
                        }
                    }
                    let t = 0.5 * (s + t);
                    let p = e.curve.point(t);
                    let reach = JOIN + e.tol;
                    let corner = e.ends.into_iter().find(|v| {
                        dist(solid.vertices()[*v].p, p) <= reach + solid.vertices()[*v].tol
                    });
                    out.push(Crossing {
                        edge: u.edge,
                        t,
                        corner,
                        along: read(t)[1 - way],
                    });
                }
                i = j;
            }
        }
    }
    // One corner is one place on the line, however many boundaries pass it.
    let mut one: Vec<Crossing> = Vec::new();
    for c in out {
        let same = |d: &Crossing| match (c.corner, d.corner) {
            (Some(v), Some(w)) => v == w,
            (None, None) => c.edge == d.edge && (c.t - d.t).abs() < 1e-9,
            _ => false,
        };
        if !one.iter().any(same) {
            one.push(c);
        }
    }
    Some(one)
}

impl Solid {
    /// The use at a place of a boundary, by the boundary's place among all of
    /// the solid's: the face and the row.
    fn faces_use(&self, row: usize, at: usize) -> Use {
        let mut left = row;
        for face in self.faces() {
            if left < face.loops.len() {
                return face.loops[left][at];
            }
            left -= face.loops.len();
        }
        unreachable!("a boundary of the solid")
    }
}

/// Whether a face lies on its surface clear of the surface's poles and of
/// any seam: every boundary closes in the parameters, and one goes round the
/// face. Returns the middle of what that boundary spans of the parameter
/// that goes round.
fn frames(solid: &Solid, face: usize, surface: &Surface) -> Option<f64> {
    let f = &solid.faces()[face];
    let shape = Shape::of(surface);
    let turn = shape.periods[0]?;
    let sign = if f.same { 1.0 } else { -1.0 };
    let mut round: Option<f64> = None;
    for row in &f.loops {
        let path = flat(solid, surface, f.same, row, &shape);
        if path.samples.is_empty() || path.gap[0].abs() > 1e-6 * turn {
            return None;
        }
        if sign * path.area > 0.0 {
            if round.is_some() {
                return None;
            }
            let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
            for s in &path.samples {
                (low, high) = (low.min(s.uv[0]), high.max(s.uv[0]));
            }
            round = Some(0.5 * (low + high));
        }
    }
    round
}

/// A ball's face on the ball with its poles where the face is not, and its
/// first line opposite the middle of the face: no boundary of the face then
/// passes a pole or winds round one, and the face lies inside the surface's
/// own turn, clear of its first line. "None" where the surface is no ball,
/// or the face has one of any two opposite points on it, as a face over more
/// than half the ball does. "points" are points of the face's edges, and no
/// pole comes nearer to one of them than the angle whose sine is "least":
/// a curve that passes close by a pole turns fast in the parameters, and a
/// reader follows it less well than it is written.
pub(crate) fn framed(solid: &Solid, face: usize, points: &[V], least: f64) -> Option<Surface> {
    let Surface::Sphere { f, r } = &*solid.faces()[face].surface else {
        return None;
    };
    // The least sine of the angle between an axis and the way to a point of
    // an edge.
    let clear = |z: V| {
        let near = |p: &V| unit(sub(*p, f.o)).map_or(1.0, |d| norm(crate::geom::cross(d, z)));
        points.iter().map(near).fold(1.0, f64::min)
    };
    let mut axes: Vec<(f64, V)> = Vec::new();
    for i in -3..=3 {
        for j in -3..=3 {
            for k in 0..=3 {
                if let Some(z) = unit([f64::from(i), f64::from(j), f64::from(k)]) {
                    let gap = clear(z);
                    if gap > least && !axes.iter().any(|(_, other)| dist(*other, z) < 1e-9) {
                        axes.push((gap, z));
                    }
                }
            }
        }
    }
    // The clearest axis is often one through the face itself, so every one
    // is tried, the clearest first.
    axes.sort_by(|a, b| b.0.total_cmp(&a.0));
    axes.into_iter().find_map(|(_, z)| {
        let surface = Surface::Sphere {
            f: crate::geom::Frame::new(f.o, z, None)?,
            r: *r,
        };
        let middle = frames(solid, face, &surface)?;
        Some(turned_by(&surface, middle - std::f64::consts::PI))
    })
}

/// Whether a ball's face lies clear of its poles and of any seam on the
/// surface it is given.
pub(crate) fn clear_of_poles(solid: &Solid, face: usize, surface: &Surface) -> bool {
    frames(solid, face, surface).is_some()
}

/// Puts a corner of each edge on the pole it comes to at a place ("Plan::crossed_tips"): the
/// edge is cut there, unless it ends there, and its ends are drawn to the pole. A lone
/// corner that marks the pole on a face the edge bounds is then on that boundary, and goes.
fn corners_at(solid: &mut Solid, passed: &[(usize, f64, V)]) {
    let mut edges: Vec<usize> = passed.iter().map(|c| c.0).collect();
    edges.sort_unstable();
    edges.dedup();
    for edge in edges {
        let mut poles: Vec<V> = Vec::new();
        let mut own: Vec<(f64, V)> = Vec::new();
        for (_, t, pole) in passed.iter().filter(|c| c.0 == edge) {
            if !poles.iter().any(|p| dist(*p, *pole) < POLE) {
                poles.push(*pole);
                if !solid.edges()[edge].range.contains(t) {
                    own.push((*t, *pole));
                }
            }
        }
        own.sort_by(|a, b| a.0.total_cmp(&b.0));
        let first = solid.vertices().len();
        let parts = solid.edges().len();
        crate::seam::split(solid, edge, own.iter().map(|(t, _)| *t).collect());
        for (vertex, (_, pole)) in solid.vertices_mut()[first..].iter_mut().zip(own) {
            vertex.tol = vertex.tol.max(dist(vertex.p, pole));
            vertex.p = pole;
        }
        for part in std::iter::once(edge).chain(parts..solid.edges().len()) {
            for pole in &poles {
                draw_to(solid, part, *pole);
            }
        }
        let (vertices, _, faces) = solid.lists_mut();
        for face in faces {
            if face.loops.iter().flatten().any(|u| u.edge == edge) {
                let marks = |v: &usize| poles.iter().any(|p| dist(vertices[*v].p, *p) < POLE);
                face.points.retain(|v| !marks(v));
            }
        }
    }
}

/// Draws the ends of an edge whose corner is at a point up to that point.
fn draw_to(solid: &mut Solid, edge: usize, point: V) {
    for end in 0..2 {
        let e = &solid.edges()[edge];
        let off = dist(e.curve.point(e.range[end]), point);
        if dist(solid.vertices()[e.ends[end]].p, point) >= POLE || off <= 0.0 {
            continue;
        }
        let e = &mut solid.edges_mut()[edge];
        let mut drawn = match &*e.curve {
            Curve::Spline(s) => s.stretch(e.range),
            curve => curve.as_spline(e.range).unwrap_or_else(|| Spline {
                degree: 1,
                knots: vec![e.range[0], e.range[0], e.range[1], e.range[1]],
                controls: e.range.map(|t| curve.point(t)).to_vec(),
                weights: None,
                kept: Default::default(),
            }),
        };
        let last = drawn.controls.len() - 1;
        drawn.controls[last * end] = point;
        e.range = drawn.domain();
        e.curve = Arc::new(Curve::Spline(drawn));
        e.tol = e.tol.max(off);
    }
}

/// A closed spline patch of a face that is cut no more, taken from another of its lines
/// on where the face lies across its border and leaves a gap elsewhere. A spline has no
/// parameters past its limits, so a boundary over the border would jump to the other side
/// of the patch.
fn off_border(solid: &Solid, face: usize, mut surface: Surface) -> Surface {
    for way in 0..2 {
        let (Surface::Patch(patch), Some(turn)) = (&surface, surface.turns()[way]) else {
            continue;
        };
        // A patch with a pole is read round it, and taken from another line it is not.
        if !collapsed(patch).is_empty() {
            continue;
        }
        let (start, near) = (patch.domain()[way][0], 1e-6 * turn);
        // What each edge covers of a turn: where it starts after the border, and how far
        // it goes on.
        let mut covered: Vec<[f64; 2]> = Vec::new();
        for u in solid.faces()[face].loops.iter().flatten() {
            let e = &solid.edges()[u.edge];
            let at = |k: u32| e.range[0] + (e.range[1] - e.range[0]) * f64::from(k) / 48.0;
            let mut places = (0..=48).map(|k| surface.foot(e.curve.point(at(k)), None).uv[way]);
            let Some(first) = places.next() else { continue };
            let (mut last, mut low, mut high) = (first, first, first);
            for next in places {
                last += (next - last + 0.5 * turn).rem_euclid(turn) - 0.5 * turn;
                (low, high) = (low.min(last), high.max(last));
            }
            let from = (low - start).rem_euclid(turn);
            let from = if from > turn - near { 0.0 } else { from };
            covered.push([from, from + high - low]);
        }
        if covered.iter().all(|[_, to]| *to <= turn + near) {
            continue;
        }
        // The widest gap that the edges leave. The first of them is there again a turn on.
        covered.sort_by(|a, b| a[0].total_cmp(&b[0]));
        let mut gap = [0.0; 2];
        let mut to = covered.iter().fold(0.0f64, |far, x| far.max(x[1])) - turn;
        for [from, end] in &covered {
            if from - to > gap[1] - gap[0] {
                gap = [to, *from];
            }
            to = to.max(*end);
        }
        if gap[1] - gap[0] > 4.0 * near {
            let cut = start + (0.5 * (gap[0] + gap[1])).rem_euclid(turn);
            surface = Surface::Patch(patch.rolled(way, cut));
        }
    }
    surface
}

/// The surface of a face that is cut no more, turned about its axis where the face lies
/// across its first line and leaves another free. Read plainly, OpenCASCADE puts some
/// paths of such a face a turn away from the others, and its boundary is open there.
pub fn off_first_line(solid: &Solid, face: usize, surface: Surface) -> Surface {
    if matches!(surface, Surface::Patch(_)) {
        return off_border(solid, face, surface);
    }
    let frame = match &surface {
        Surface::Cylinder { f, .. }
        | Surface::Cone { f, .. }
        | Surface::Sphere { f, .. }
        | Surface::Torus { f, .. } => Some(*f),
        Surface::Revolution { .. } => None,
        _ => return surface,
    };
    // The angle a point is at, where it is far enough from the axis to have one.
    let angle = |p: V| match &frame {
        Some(f) => {
            let away = sub(p, f.o);
            let [x, y] = [dot(away, f.x), dot(away, f.y)];
            (x.hypot(y) > 1e-6).then(|| libm::atan2(y, x))
        }
        None => Some(surface.foot(p, None).uv[0]),
    };
    // The angles that each edge covers: where they start, in the first turn, and how far
    // they go on.
    let nothing = 1e-9;
    let mut covered: Vec<[f64; 2]> = Vec::new();
    for u in solid.faces()[face].loops.iter().flatten() {
        let e = &solid.edges()[u.edge];
        let at = |k: u32| e.range[0] + (e.range[1] - e.range[0]) * f64::from(k) / 48.0;
        let mut angles = (0..=48).filter_map(|k| angle(e.curve.point(at(k))));
        let Some(first) = angles.next() else { continue };
        let (mut last, mut low, mut high) = (first, first, first);
        for next in angles {
            last += (next - last + PI).rem_euclid(TAU) - PI;
            (low, high) = (low.min(last), high.max(last));
        }
        let start = low.rem_euclid(TAU);
        let start = if start > TAU - nothing { 0.0 } else { start };
        covered.push([start, start + high - low]);
    }
    if covered.iter().all(|[_, to]| *to <= TAU + nothing) {
        return surface;
    }
    // The widest gap that the edges leave. The first of them is there again a turn on.
    covered.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let mut gap = [0.0; 2];
    let mut to = covered.iter().fold(0.0f64, |far, x| far.max(x[1])) - TAU;
    for [from, end] in &covered {
        if from - to > gap[1] - gap[0] {
            gap = [to, *from];
        }
        to = to.max(*end);
    }
    let [low, high] = gap;
    if high - low < 1e-6 {
        return surface;
    }
    let quarter = (1..4).map(|k| f64::from(k) * FRAC_PI_2);
    let clear = |by: &f64| (by - low).min(high - by) > 1e-6;
    turned_by(
        &surface,
        quarter
            .into_iter()
            .find(clear)
            .unwrap_or(0.5 * (low + high)),
    )
}

/// Whether the whole boundary of a face is its own seams, so that it is all of its surface.
pub fn only_seams(solid: &Solid, face: usize) -> bool {
    let [row] = &solid.faces()[face].loops[..] else {
        return false;
    };
    let twice = |u: &Use| row.iter().filter(|v| v.edge == u.edge).count() == 2;
    !row.is_empty() && row.iter().all(twice)
}

/// A face whose whole boundary is its own seams is all of its surface, and one of its
/// corners says so as well. OpenCASCADE then makes the seams itself, and its poles with
/// them, which it does not add to a seam that a file has.
pub fn unseam_whole(solid: &mut Solid) {
    for i in 0..solid.faces().len() {
        if !only_seams(solid, i) || !solid.faces()[i].points.is_empty() {
            continue;
        }
        let corner = solid.run(solid.faces()[i].loops[0][0])[0];
        let face = &mut solid.faces_mut()[i];
        face.loops.clear();
        face.points.push(corner);
    }
}

/// The same surface turned about its axis, so that its first line, where
/// the parameter that goes round is nothing, is where that parameter was
/// "by". A patch has its first line where it is.
fn turned_by(surface: &Surface, by: f64) -> Surface {
    // A quarter turn has no rounding.
    let quarters = [(0.0, 1.0), (1.0, 0.0), (0.0, -1.0), (-1.0, 0.0)];
    let (s, c) = (0..4)
        .find(|k| (by - f64::from(*k) * FRAC_PI_2).abs() <= 0.0)
        .map_or_else(|| libm::sincos(by), |k| quarters[k as usize]);
    let turn = |f: &crate::geom::Frame| crate::geom::Frame {
        o: f.o,
        x: crate::geom::add(mul(f.x, c), mul(f.y, s)),
        y: crate::geom::add(mul(f.y, c), mul(f.x, -s)),
        z: f.z,
    };
    match surface {
        Surface::Sphere { f, r } => Surface::Sphere { f: turn(f), r: *r },
        Surface::Cylinder { f, r } => Surface::Cylinder { f: turn(f), r: *r },
        Surface::Torus { f, major, minor } => Surface::Torus {
            f: turn(f),
            major: *major,
            minor: *minor,
        },
        Surface::Cone { f, r, slope } => Surface::Cone {
            f: turn(f),
            r: *r,
            slope: *slope,
        },
        // The angle of a turned curve is counted from the curve, so the
        // curve is turned.
        Surface::Revolution { curve, f, range } => {
            let about = |v: V| {
                let along = crate::geom::dot(f.z, v);
                crate::geom::add(
                    crate::geom::add(mul(v, c), mul(crate::geom::cross(f.z, v), s)),
                    mul(f.z, along * (1.0 - c)),
                )
            };
            let columns = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]].map(about);
            let rows: [V; 3] = std::array::from_fn(|i| std::array::from_fn(|j| columns[j][i]));
            let map = crate::geom::Map {
                rows,
                shift: sub(f.o, about(f.o)),
            };
            Surface::Revolution {
                curve: Profile::from(map.curve(curve)),
                f: turn(f),
                range: *range,
            }
        }
        _ => surface.clone(),
    }
}

/// The line where parameter "way" of a face's surface is "value", as a plan:
/// where it lies in the face, between which crossings and poles. "None" for
/// a line that closes and lies outside the face.
fn planned(
    solid: &Solid,
    read: &Read<'_>,
    face: usize,
    surface: &Arc<Surface>,
    way: usize,
    value: f64,
    mut found: Vec<Crossing>,
) -> Result<Option<Plan>, Refusal> {
    let f = &solid.faces()[face];
    let shape = Shape::of(surface);
    let other_turn = shape.periods[1 - way];
    let anywhere = || {
        let e = f
            .loops
            .iter()
            .flatten()
            .next()
            .map(|u| &solid.edges()[u.edge]);
        e.map_or_else(|| surface.point([0.0, 0.0]), |e| e.curve.point(e.middle()))
    };
    // Along the line: from a pole or from nowhere, over the crossings, to
    // a pole or to nowhere. Where the line closes, round to its start.
    let at = |along: f64| {
        let uv = if way == 0 {
            [value, along]
        } else {
            [along, value]
        };
        surface.point(uv)
    };
    let base = found.iter().map(|c| c.along).fold(f64::INFINITY, f64::min);
    if let Some(turn) = other_turn {
        for c in &mut found {
            c.along = base + (c.along - base).rem_euclid(turn);
        }
    }
    let mut order: Vec<usize> = (0..found.len()).collect();
    order.sort_by(|a, b| found[*a].along.total_cmp(&found[*b].along));
    let poles: Vec<f64> = shape
        .poles
        .iter()
        .filter(|(_, j, _)| *j == 1 - way)
        .map(|(.., value)| *value)
        .collect();
    let mut stops: Vec<(f64, Option<usize>)> = Vec::new();
    let least = order.first().map(|i| found[*i].along);
    let most = order.last().map(|i| found[*i].along);
    // The pole next below the lowest crossing and the one next above the
    // highest. A line that meets no boundary runs from pole to pole.
    let (below, above) = match (least, most) {
        (Some(least), Some(most)) => (
            poles
                .iter()
                .copied()
                .filter(|p| *p < least)
                .fold(f64::NEG_INFINITY, f64::max),
            poles
                .iter()
                .copied()
                .filter(|p| *p > most)
                .fold(f64::INFINITY, f64::min),
        ),
        _ if poles.len() > 1 => (
            poles.iter().copied().fold(f64::INFINITY, f64::min),
            poles.iter().copied().fold(f64::NEG_INFINITY, f64::max),
        ),
        _ => (f64::NEG_INFINITY, f64::INFINITY),
    };
    if below.is_finite() {
        stops.push((below, None));
    }
    stops.extend(order.iter().map(|i| (found[*i].along, Some(*i))));
    if above.is_finite() {
        stops.push((above, None));
    }
    let mut ring = false;
    if let Some(turn) = other_turn {
        match stops.first().copied() {
            Some(first) => stops.push((first.0 + turn, first.1)),
            None => ring = true,
        }
    }
    let inside = |along: f64| -> Result<bool, Refusal> {
        let p = at(along);
        match read.place(face, p, JOIN) {
            Place::In => Ok(true),
            Place::Out => Ok(false),
            Place::On(_) => Err(untraced(
                "a line across a closed face runs along a boundary of it",
                p,
            )),
        }
    };
    let mut stretches = Vec::new();
    if ring {
        if !inside(0.0)? {
            return Ok(None);
        }
    } else if stops.len() < 2 {
        // The line meets no boundary and ends nowhere: it is in the face
        // or out of it for all its length, and a face it is out of is
        // cut by another.
        return Err(untraced(
            "a line across a closed face meets none of its boundaries",
            anywhere(),
        ));
    }
    for pair in stops.windows(2) {
        let (a, b) = (pair[0], pair[1]);
        if b.0 - a.0 <= 1e-12 * (1.0 + a.0.abs()) {
            continue;
        }
        if inside(0.5 * (a.0 + b.0))? {
            stretches.push(Stretch {
                range: [a.0, b.0],
                ends: [a.1, b.1],
            });
        }
    }
    if stretches.is_empty() && !ring {
        return Err(untraced(
            "a line across a closed face lies outside it",
            anywhere(),
        ));
    }
    Ok(Some(Plan {
        face,
        surface: Arc::clone(surface),
        way,
        value,
        crossings: found,
        stretches,
        ring,
    }))
}

/// A face's surface with its shape and the face's boundaries in its parameters.
type Laid = (Arc<Surface>, Shape, Vec<(usize, Flat)>);

/// The same for a closed patch that starts at a line clear of the boundaries,
/// where one runs along the line it starts at, turns back beside it or meets it at a
/// pole that the line ends at, or close to it. Any other surface is as it was, and so is a
/// patch that has no such line.
fn clear_border(solid: &Solid, face: usize, way: usize, laid: Laid) -> Laid {
    let clear = |(surface, shape, paths): &Laid| {
        let Surface::Patch(patch) = &**surface else {
            return true;
        };
        let [start, end] = patch.domain()[way];
        let turn = end - start;
        let turns_beside = |(_, path): &(usize, Flat)| {
            // Once round and on, with each corner read once.
            let mut off: Vec<f64> = (path.samples.iter().map(|s| s.uv[way]))
                .chain(
                    path.samples
                        .iter()
                        .take(3)
                        .map(|s| s.uv[way] + path.gap[way]),
                )
                .map(|x| (x - start) / turn)
                .collect();
            off.dedup_by(|a, b| (*a - *b).abs() <= 1e-12);
            off.windows(3).any(|x| {
                (x[1] - x[0]) * (x[2] - x[1]) < 0.0 && (x[1] - x[1].round()).abs() <= TURN_BESIDE
            })
        };
        let at = |along: f64| {
            let mut uv = [along; 2];
            uv[way] = start;
            surface.point(uv)
        };
        let [low, high] = patch.domain()[1 - way];
        let places = [0.0, 0.25, 0.5, 0.75, 1.0].map(|s| at(low + s * (high - low)));
        let long: f64 = places.windows(2).map(|p| dist(p[0], p[1])).sum();
        let beside_pole = |c: &Crossing| {
            let p = at(c.along);
            let mut poles = shape.poles.iter().filter(|(_, fixed, _)| *fixed == 1 - way);
            poles.any(|(pole, ..)| dist(*pole, p) < POLE_SHARE * long)
        };
        !paths.iter().any(turns_beside)
            && crossings(solid, surface, paths, shape, way, start)
                .is_some_and(|found| !found.iter().any(beside_pole))
    };
    let Surface::Patch(patch) = &*laid.0 else {
        return laid;
    };
    if clear(&laid) {
        return laid;
    }
    let f = &solid.faces()[face];
    let [low, high] = patch.domain()[way];
    // No two of these are a simple part of a turn apart, as a part's own lines
    // may be.
    let other = (1..=8).map(|k| (0.381_966 * f64::from(k)).fract());
    let mut other = other.map(|share| {
        let surface = Arc::new(Surface::Patch(
            patch.rolled(way, low + share * (high - low)),
        ));
        let shape = Shape::of(&surface);
        let paths = laid.2.iter().zip(&f.loops);
        let paths = paths
            .map(|((row, _), uses)| (*row, flat(solid, &surface, f.same, uses, &shape)))
            .collect();
        (surface, shape, paths)
    });
    other.find(clear).unwrap_or(laid)
}

/// Whether a face lies on a cone and has the cone's tip on it: as a lone corner, or as
/// the end of an edge, as near as those are known.
pub fn reaches_tip(solid: &Solid, face: usize) -> bool {
    let face = &solid.faces()[face];
    let Surface::Cone { f, r, slope } = &*face.surface else {
        return false;
    };
    let tip = along(f.o, f.z, -r / slope);
    let near = |v: usize, tol: f64| {
        let v = &solid.vertices()[v];
        dist(v.p, tip) <= 1e-6 + 2.0 * (v.tol + tol + face.tol)
    };
    face.points.iter().any(|v| near(*v, 0.0))
        || face.loops.iter().flatten().any(|u| {
            let e = &solid.edges()[u.edge];
            e.ends.iter().any(|v| near(*v, e.tol))
        })
}

/// The one line that opens a ball's face with a pole on it: from a corner that the face
/// has to a pole, or over the face to another boundary. The ball is taken with its poles
/// on the axis of a circle that bounds the face, where one is, so the usual cap has the
/// one seam at the corner of its rim, and no edge of the body is cut for it: a body that
/// is saved, read and saved again is then the same body. Next come its own poles, and
/// those in the middle of a boundary, so that one of the two is off the face: with nothing
/// repaired OpenCASCADE takes no face whose one boundary comes to both. "None" where every
/// such line cuts more than one edge, or where a boundary that is no circle about the axis
/// comes near a pole.
fn ball_seam(
    solid: &Solid,
    read: &Read<'_>,
    face: usize,
    rows: std::ops::Range<usize>,
    surface: &Surface,
    dec: &mut Decider,
) -> Result<Option<Plan>, Refusal> {
    /// The axes and the corners that are tried at most.
    const AXES: usize = 6;
    const CORNERS: usize = 12;
    let Surface::Sphere { f: ball, r } = surface else {
        return Ok(None);
    };
    let f = &solid.faces()[face];
    let edges: Vec<&Edge> = f
        .loops
        .iter()
        .flatten()
        .map(|u| &solid.edges()[u.edge])
        .collect();
    // Whether an edge is on a circle about an axis through the ball's middle.
    let round = |e: &Edge, z: V| match &*e.curve {
        Curve::Ellipse { f: c, .. } if e.curve.radius().is_some() => {
            let off = crate::geom::cross(sub(c.o, ball.o), z);
            norm(crate::geom::cross(c.z, z)) <= 1e-9 && norm(off) <= 1e-9 * (1.0 + r)
        }
        _ => false,
    };
    let mut axes: Vec<V> = Vec::new();
    for e in &edges {
        if let Curve::Ellipse { f: c, .. } = &*e.curve
            && axes.len() < AXES
            && round(e, c.z)
            && !axes
                .iter()
                .any(|z| norm(crate::geom::cross(*z, c.z)) <= 1e-9)
        {
            // Either way along the axis is as good. The ball's own way is kept.
            let back = crate::geom::dot(c.z, ball.z) < 0.0;
            axes.push(mul(c.z, if back { -1.0 } else { 1.0 }));
        }
    }
    let middles = f.loops.iter().filter_map(|uses| {
        let ways = uses.iter().flat_map(|u| {
            let e = &solid.edges()[u.edge];
            let at = |k: u32| e.range[0] + (e.range[1] - e.range[0]) * f64::from(k) / 8.0;
            (0..=8).map(move |k| sub(e.curve.point(at(k)), ball.o))
        });
        unit(ways.fold([0.0; 3], crate::geom::add))
    });
    for z in std::iter::once(ball.z).chain(middles.take(AXES)) {
        if !axes.iter().any(|a| norm(cross(*a, z)) <= 1e-9) {
            axes.push(z);
        }
    }
    let mut corners: Vec<V> = Vec::new();
    for u in f.loops.iter().flatten() {
        let e = &solid.edges()[u.edge];
        corners.push(e.curve.point(e.range[usize::from(!u.forward)]));
    }
    corners.truncate(CORNERS);
    let mut best: Option<([usize; 3], Plan)> = None;
    for z in axes {
        let near = |e: &&Edge| {
            !round(e, z)
                && (0..=48).any(|k| {
                    let t = e.range[0] + (e.range[1] - e.range[0]) * f64::from(k) / 48.0;
                    unit(sub(e.curve.point(t), ball.o))
                        .is_some_and(|d| norm(crate::geom::cross(d, z)) <= crate::close::CLEAR)
                })
        };
        if edges.iter().any(near) {
            continue;
        }
        let ways: Vec<Option<V>> = if corners.is_empty() {
            vec![Some(ball.x)]
        } else {
            corners.iter().map(|p| Some(sub(*p, ball.o))).collect()
        };
        for x in ways {
            dec.charge_work(8 + 4 * edges.len() as u64)?;
            let Some(own) = crate::geom::Frame::new(ball.o, z, x) else {
                continue;
            };
            let turned = Arc::new(Surface::Sphere { f: own, r: *r });
            let shape = Shape::of(&turned);
            let paths: Vec<(usize, Flat)> = rows
                .clone()
                .zip(&f.loops)
                .map(|(row, uses)| (row, flat(solid, &turned, f.same, uses, &shape)))
                .collect();
            let Some(found) = crossings(solid, &turned, &paths, &shape, 0, 0.0) else {
                continue;
            };
            let new = found.iter().filter(|c| c.corner.is_none()).count();
            let count = found.len();
            let better = |cost: [usize; 3]| best.as_ref().is_none_or(|(least, _)| cost < *least);
            if new > 1 || !better([0, new, count]) {
                continue;
            }
            if let Ok(Some(plan)) = planned(solid, read, face, &turned, 0, 0.0, found) {
                let ends = plan.stretches.iter().flat_map(|stretch| &stretch.ends);
                let both = ends.filter(|end| end.is_none()).count() > 1;
                let cost = [usize::from(both), new, count];
                if better(cost) {
                    best = Some((cost, plan));
                }
            }
        }
    }
    Ok(best.map(|(_, plan)| plan))
}

/// The line that opens a closed face from a corner it has: the face gets the fewest new
/// corners so, and a body that is saved, read and saved again is the same body. "None"
/// where each such line needs more than one new corner, or runs beside a boundary.
fn corner_line(
    solid: &Solid,
    read: &Read<'_>,
    way: usize,
    (surface, shape, paths): &Laid,
    face: usize,
    dec: &mut Decider,
) -> Result<Option<Line>, Refusal> {
    /// The corners that are tried at most.
    const CORNERS: usize = 12;
    if matches!(&**surface, Surface::Patch(_)) {
        return Ok(None);
    }
    let Some(turn) = shape.periods[way] else {
        return Ok(None);
    };
    // How near a corner, in mm, the line and the two edges end. The gate holds the paths of a
    // boundary to this where they meet.
    let meet = STATED_CORNER / crate::close::corner_share(crate::lumps::is_round(surface));
    let mut values: Vec<f64> = Vec::new();
    let next = |row: &'_ [Use], k: usize| row[(k + 1) % row.len()];
    let rows = solid.faces()[face].loops.iter();
    let pairs = rows.flat_map(|row| (0..row.len()).map(|k| (row[k], next(row, k))));
    let pairs: Vec<(Use, Use)> = pairs.collect();
    for (before, after) in &pairs {
        // The end of the one and the start of the other, with the ways they run there.
        let [came, left] = [(before, before.forward), (after, !after.forward)].map(|(u, end)| {
            let e = &solid.edges()[u.edge];
            let t = e.range[usize::from(end)];
            (e.curve.point(t), e.curve.tangent(t))
        });
        let p = left.0;
        if shape.pole_at(p).is_some() || dist(came.0, p) > meet {
            continue;
        }
        let uv = surface.foot(p, None).uv;
        let mut on = uv;
        on[1 - way] += 1e-6;
        let along = unit(sub(surface.point(on), surface.point(uv)));
        let across = |d: Option<V>| {
            (d.zip(along)).is_some_and(|(d, along)| norm(cross(d, along)) >= LINE_ACROSS)
        };
        if !across(came.1) || !across(left.1) {
            continue;
        }
        let value = uv[way].rem_euclid(turn);
        let known = |v: &f64| {
            let off = (v - value).abs();
            off.min(turn - off) <= 1e-9 * turn
        };
        if values.len() < CORNERS && !values.iter().any(known) {
            values.push(value);
        }
    }
    let mut best: Option<([usize; 2], Line)> = None;
    for value in values {
        dec.charge_work(8 + 4 * pairs.len() as u64)?;
        let Some(found) = crossings(solid, surface, paths, shape, way, value) else {
            continue;
        };
        let beside = |c: &Crossing| {
            let mut uv = [c.along; 2];
            uv[way] = value;
            let p = surface.point(uv);
            (c.corner).is_some_and(|v| dist(solid.vertices()[v].p, p) > meet)
        };
        let new = found.iter().filter(|c| c.corner.is_none()).count();
        let cost = [new, found.len()];
        if new > 1
            || new == found.len()
            || found.iter().any(beside)
            || best.as_ref().is_some_and(|(least, _)| *least <= cost)
        {
            continue;
        }
        let Ok(Some(plan)) = planned(solid, read, face, surface, way, value, found.clone()) else {
            continue;
        };
        let clear = plan.stretches.iter().all(|stretch| {
            let [a, b] = stretch.range;
            let at = |share: f64| {
                let mut uv = [a + share * (b - a); 2];
                uv[way] = value;
                surface.point(uv)
            };
            let places = [0.0, 0.1, 0.5, 0.9, 1.0].map(at);
            let long: f64 = places.windows(2).map(|p| dist(p[0], p[1])).sum();
            (places[1..4].iter())
                .all(|p| matches!(read.place(face, *p, LINE_APART * long), Place::In))
        });
        if clear {
            best = Some((cost, (value, found)));
        }
    }
    Ok(best.map(|(_, line)| line))
}

/// The lines to cut the faces of a solid open along, one way of the
/// parameters.
///
/// An edge that comes to a pole one of the lines ends at, and is not on it at a corner, is
/// put in "passed" instead, with the place: it needs one before the face is cut.
fn plans(
    solid: &Solid,
    way: usize,
    tips: bool,
    apart: bool,
    passed: &mut Vec<(usize, f64, V)>,
    dec: &mut Decider,
) -> Result<Vec<Plan>, Refusal> {
    let read = Read::new(solid, dec)?;
    let mut out = Vec::new();
    let mut before = 0;
    for (face, f) in solid.faces().iter().enumerate() {
        let rows = before..before + f.loops.len();
        before = rows.end;
        if !tips && reaches_tip(solid, face) {
            continue;
        }
        let surface = Arc::new(crate::lumps::surface_of(solid, face));
        let shape = Shape::of(&surface);
        let Some(turn) = shape.periods[way] else {
            continue;
        };
        dec.charge_work(8 + 4 * f.loops.iter().map(Vec::len).sum::<usize>() as u64)?;
        let paths: Vec<(usize, Flat)> = rows
            .clone()
            .zip(&f.loops)
            .map(|(row, uses)| (row, flat(solid, &surface, f.same, uses, &shape)))
            .collect();
        let anywhere = || {
            let e = f
                .loops
                .iter()
                .flatten()
                .next()
                .map(|u| &solid.edges()[u.edge]);
            e.map_or_else(|| surface.point([0.0, 0.0]), |e| e.curve.point(e.middle()))
        };
        if paths.iter().any(|(_, path)| path.samples.is_empty()) {
            return Err(untraced("a boundary of a face is one point", anywhere()));
        }
        let sign = if f.same { 1.0 } else { -1.0 };
        let open = |path: &Flat, i: usize| {
            shape.periods[i].is_some_and(|turn| path.gap[i].abs() > 1e-6 * turn)
        };
        let round = paths.iter().any(|(_, path)| open(path, way));
        let other = paths.iter().any(|(_, path)| open(path, 1 - way));
        let outer = paths
            .iter()
            .filter(|(_, path)| sign * path.area > 0.0)
            .count();
        // A face that every boundary closes round, one of them round the
        // face, is whole as it is. One that a boundary goes round the other
        // way only is cut that way.
        if !round && (other || outer == 1) {
            continue;
        }
        if !round && f.loops.is_empty() && !f.points.is_empty() && shape.poles.is_empty() {
            continue;
        }
        if let Some(plan) = ball_seam(solid, &read, face, rows.clone(), &surface, dec)? {
            out.push(plan);
            continue;
        }
        // A patch is cut along its own border, which no edge crosses. Where a
        // boundary of the face runs along the border or touches it, the patch is
        // taken from another of its lines on. Any other surface is cut along a
        // line that is clear of its corners.
        let laid = (Arc::clone(&surface), shape.clone(), paths.clone());
        let laid = clear_border(solid, face, way, laid);
        let own = corner_line(solid, &read, way, &laid, face, dec)?;
        let (surface, shape, paths) = laid;
        let values: Vec<f64> = match &*surface {
            Surface::Patch(patch) => vec![patch.domain()[way][0]],
            _ => (0..8)
                .map(|k| (0.731 + 2.399_963 * f64::from(k)) % turn)
                .collect(),
        };
        // Where the line may end at a pole it is the one that crosses the
        // fewest boundaries: a boundary between the line's start and the
        // pole leaves a piece of seam from there to the pole, as short as
        // the boundary comes near the pole, and OpenCASCADE read a dome with
        // such a piece as another shape.
        let polar = shape.poles.iter().any(|(_, fixed, _)| *fixed == 1 - way);
        let mut chosen = own.filter(|(_, found)| !apart || !through_touch(solid, &paths, found));
        let drawn = chosen.is_some();
        for value in values.iter().copied().filter(|_| !drawn) {
            let found = crossings(solid, &surface, &paths, &shape, way, value);
            let Some(found) = found.filter(|f| !apart || !through_touch(solid, &paths, f)) else {
                continue;
            };
            let clean = found.iter().all(|c| c.corner.is_none());
            if polar {
                let better = chosen.as_ref().is_none_or(|(_, least)| {
                    let was = least.iter().all(|c| c.corner.is_none());
                    (clean && !was) || (clean == was && found.len() < least.len())
                });
                if better {
                    chosen = Some((value, found));
                }
                continue;
            }
            if chosen.is_none() || clean {
                chosen = Some((value, found));
            }
            if clean {
                break;
            }
        }
        let Some((value, found)) = chosen else {
            return Err(untraced(
                "no line across a closed face is clear of its boundaries",
                anywhere(),
            ));
        };
        let Some(first) = planned(solid, &read, face, &surface, way, value, found)? else {
            continue;
        };
        // A line that ends at a pole would be a seam there: one edge used
        // twice, with two curves in the parameters that a file does not tell
        // apart. Where a boundary leaves a pole a reader has nothing to put
        // its curve by but the numbers of the file: OpenCASCADE moves a curve
        // that lies outside the surface's own turn into it, and puts the
        // next after it only where the two meet at a corner that is one
        // place of the parameters.
        let polar = !first.ring
            && first
                .stretches
                .iter()
                .any(|stretch| stretch.ends.iter().any(Option::is_none));
        if !polar {
            out.push(first);
            continue;
        }
        let crossed = first.crossed_tips(solid, &read);
        if !crossed.is_empty() {
            passed.extend(crossed);
            continue;
        }
        if let Some(p) = first.unsure_of_a_tip(solid) {
            return Err(untraced(
                "a boundary passes the tip of a face more closely than the file gives the tip, so whether the face still has it is not sure",
                p,
            ));
        }
        // A ball has no axis of its own. One that no single line opens
        // ("ball_seam") is cut in three, along lines a
        // third of a turn apart: each part then lies inside half the ball,
        // so there are two opposite points outside it, and it is written on
        // the ball with its poles there ("framed"), with no pole on it at
        // all. Two parts would not do: one of them holds half the ball or
        // more, and of any two opposite points one is on it.
        if matches!(*surface, Surface::Sphere { .. }) {
            let mut lines = vec![first];
            for third in [1.0 / 3.0, 2.0 / 3.0] {
                let next = [0.0, 0.02, -0.02, 0.04, -0.04].into_iter().find_map(|off| {
                    let value = (value + (third + off) * turn).rem_euclid(turn);
                    let found = crossings(solid, &surface, &paths, &shape, way, value)?;
                    if found.iter().any(|c| c.corner.is_some()) {
                        return None;
                    }
                    planned(solid, &read, face, &surface, way, value, found)
                        .ok()
                        .flatten()
                });
                let Some(next) = next else {
                    return Err(untraced(
                        "no three lines across a ball's face are clear of its boundaries",
                        anywhere(),
                    ));
                };
                lines.push(next);
            }
            out.extend(lines);
            continue;
        }
        // Any other pole is where its surface has it: the tip of a cone, a
        // turned curve's end on its axis, a side of a patch that is one
        // point. Such a face keeps the one line, a seam that ends at the
        // pole: this kernel's own reader and OpenCASCADE's read it so, and a
        // face in two parts with a corner at the pole was measured wrongly
        // by the first (a drilled hole of 6.91 mm3 read as 18.65). The
        // surface is written turned about its axis so that the line is its
        // own first line: the face then lies inside the surface's own turn,
        // where a reader moves nothing of it.
        let turned = Arc::new(turned_by(&surface, value));
        let shape = Shape::of(&turned);
        let paths: Vec<(usize, Flat)> = rows
            .clone()
            .zip(&f.loops)
            .map(|(row, uses)| (row, flat(solid, &turned, f.same, uses, &shape)))
            .collect();
        let start = match &*turned {
            Surface::Patch(patch) => patch.domain()[way][0],
            _ => 0.0,
        };
        let own = crossings(solid, &turned, &paths, &shape, way, start).and_then(|found| {
            planned(solid, &read, face, &turned, way, start, found)
                .ok()
                .flatten()
        });
        out.push(own.unwrap_or(first));
    }
    Ok(out)
}

/// The way a use sets off from a corner, or the way back along one that
/// arrives there: from the edge's end to the first point of the edge that is
/// "reach" from it, in the plane the face touches at the corner. Edges that
/// leave a corner along one direction, as two circles that touch do, are told
/// apart at that distance, where they have parted.
fn heading(solid: &Solid, n: V, u: Use, arrives: bool, reach: f64) -> Option<V> {
    let (from, to) = beside(solid, u, arrives, reach);
    let d = tangential(sub(to, from), n);
    (norm(d) > 0.0).then_some(d)
}

/// The corner a use leaves, or the one it arrives at, and the first point of
/// its edge that is "reach" from there.
fn beside(solid: &Solid, u: Use, arrives: bool, reach: f64) -> (V, V) {
    let e = &solid.edges()[u.edge];
    // The end of the edge that is at the corner on this use.
    let end = usize::from(u.forward == arrives);
    let (at, far) = (e.range[end], e.range[1 - end]);
    let from = e.curve.point(at);
    let (mut low, mut high) = (at, at + 0.25 * (far - at));
    if dist(e.curve.point(high), from) > reach {
        for _ in 0..48 {
            let middle = 0.5 * (low + high);
            if dist(e.curve.point(middle), from) > reach {
                high = middle;
            } else {
                low = middle;
            }
        }
    }
    (from, e.curve.point(high))
}

/// The uses that leave a pole, each with the use that arrives before it.
///
/// A pole is a whole side of the parameters, and a boundary that comes to it
/// goes on along that side to where the next use leaves. So the uses follow
/// one another by the parameter that turns round the pole, each read a little
/// way from the pole where it has a value, in the direction that keeps the
/// face on the left: with the face's normal up, the way along the side is the
/// way off the pole turned a quarter clockwise. A seam arrives at one end of
/// the side and leaves at the other, which are one line of the surface: the
/// use that leaves along the line another arrives on comes last of all.
///
/// `ways` are the face's uses, those that arrive and those that leave; `round`
/// is the parameter that turns and its period.
fn round_pole(
    solid: &Solid,
    surface: &Surface,
    normal: &dyn Fn(V) -> V,
    (uses, arrive, leave): (&[Use], &[usize], &[usize]),
    at: V,
    (way, turn): (usize, f64),
    reach: f64,
) -> Result<Vec<(usize, usize)>, Refusal> {
    let along = || untraced("two boundaries of a face come to a pole along one line", at);
    let lost = || untraced("an edge of a face has no direction at a pole", at);
    let on: Vec<f64> = leave
        .iter()
        .map(|l| {
            surface
                .foot(beside(solid, uses[*l], false, reach).1, None)
                .uv[way]
        })
        .collect();
    let mut taken = vec![false; leave.len()];
    let mut pairs = Vec::with_capacity(arrive.len());
    for &a in arrive {
        let p = beside(solid, uses[a], true, reach).1;
        let uv = surface.foot(p, None).uv;
        // Which way the parameter goes along the side with the face on the left.
        let mut on_round = uv;
        on_round[way] += 0.25;
        let n = normal(p);
        let rise = dot(
            cross(tangential(sub(p, at), n), n),
            sub(surface.point(on_round), p),
        );
        if rise.is_nan() || rise == 0.0 {
            return Err(lost());
        }
        let mut best: Option<(f64, usize)> = None;
        for (k, l) in leave.iter().enumerate() {
            let ahead = if rise > 0.0 {
                on[k] - uv[way]
            } else {
                uv[way] - on[k]
            };
            let mut wide = ahead.rem_euclid(turn);
            if wide <= 1e-6 || wide >= turn - 1e-6 {
                if !both_ways(solid, uses[a], uses[*l]) {
                    return Err(along());
                }
                wide = turn;
            }
            if best.is_none_or(|(least, _)| wide < least) {
                best = Some((wide, k));
            }
        }
        let (_, k) = best.ok_or_else(lost)?;
        if taken[k] {
            return Err(along());
        }
        taken[k] = true;
        pairs.push((a, leave[k]));
    }
    Ok(pairs)
}

/// Whether two uses are of one line travelled both ways: one edge, or two
/// edges on one stretch of a curve between the same two corners, as a face has
/// where another touches it along a line.
fn both_ways(solid: &Solid, a: Use, b: Use) -> bool {
    if a.edge == b.edge {
        return a.forward != b.forward;
    }
    let (e, o) = (&solid.edges()[a.edge], &solid.edges()[b.edge]);
    let same = |v: usize, w: usize| {
        let (v, w) = (&solid.vertices()[v], &solid.vertices()[w]);
        dist(v.p, w.p) <= v.tol + w.tol + JOIN
    };
    let (from, to) = (solid.run(a), solid.run(b));
    e.one_stretch(o) && same(from[0], to[1]) && same(from[1], to[0])
}

/// The boundaries of a face from its uses alone.
///
/// After a use that arrives at a corner comes the use that leaves the corner
/// next clockwise from the way back, seen with the face's normal up. Nothing
/// of the boundary then lies between the two, and the face is on the left of
/// both. This is the order of the edges round a vertex that Hoffmann gives
/// ("Geometric and Solid Modeling", 1989, chapter 4) and the rule of
/// OpenCASCADE's "BOPAlgo_WireSplitter". Each corner pairs its arrivals with
/// its departures by itself, so a boundary is what the corners make it and not
/// what a step before happened to trace.
///
/// At a pole the angle round the corner has no value on the surface, and a
/// use is followed by the one "given" for it: a seam turns back there. At the
/// pole of a turned curve the uses follow one another round the pole
/// ([`round_pole`]). A ball's pole is a point of the ball like any other, with
/// a plane that touches it, and is taken like any other corner: the lines a
/// ball's face is cut along meet there and part the face.
fn walks(
    solid: &Solid,
    face: usize,
    uses: &[Use],
    given: &[usize],
    surface: &Surface,
    shape: &Shape,
) -> Result<Vec<Vec<Use>>, Refusal> {
    let f = &solid.faces()[face];
    let full = std::f64::consts::TAU;
    let mut next: Vec<Option<usize>> = vec![None; uses.len()];
    let mut corners: Vec<usize> = uses.iter().map(|u| solid.run(*u)[1]).collect();
    corners.sort_unstable();
    corners.dedup();
    for corner in corners {
        let at = solid.vertices()[corner].p;
        let arrive: Vec<usize> = (0..uses.len())
            .filter(|i| solid.run(uses[*i])[1] == corner)
            .collect();
        let leave: Vec<usize> = (0..uses.len())
            .filter(|i| solid.run(uses[*i])[0] == corner)
            .collect();
        if arrive.len() != leave.len() {
            return Err(untraced("the boundaries of a face do not close", at));
        }
        if let [a] = arrive[..] {
            next[a] = Some(leave[0]);
            continue;
        }
        let reach = arrive
            .iter()
            .chain(&leave)
            .map(|i| {
                let e = &solid.edges()[uses[*i].edge];
                e.curve.length(e.range) / 8.0
            })
            .fold(f64::INFINITY, f64::min);
        if matches!(surface, Surface::Revolution { .. })
            && let Some((fixed, _)) = shape.pole_at(at)
            && let Some(turn) = shape.periods[1 - fixed]
        {
            let n = |p: V| {
                let n = f.surface.foot(p, None).normal;
                if f.same { n } else { mul(n, -1.0) }
            };
            let ways = (uses, &arrive[..], &leave[..]);
            for (a, l) in round_pole(solid, surface, &n, ways, at, (1 - fixed, turn), reach)? {
                next[a] = Some(l);
            }
            continue;
        }
        if shape.pole_at(at).is_some() && !matches!(surface, Surface::Sphere { .. }) {
            for a in arrive {
                next[a] = Some(given[a]);
            }
            continue;
        }
        let n = {
            let n = f.surface.foot(at, None).normal;
            if f.same { n } else { mul(n, -1.0) }
        };
        let paired = |reach: f64| -> Result<Vec<(usize, usize)>, Refusal> {
            let lost = || untraced("an edge of a face has no direction at its corner", at);
            let along = || {
                untraced(
                    "two boundaries of a face leave a corner along each other",
                    at,
                )
            };
            let mut on: Vec<V> = Vec::with_capacity(leave.len());
            for l in &leave {
                on.push(heading(solid, n, uses[*l], false, reach).ok_or_else(lost)?);
            }
            let mut taken = vec![false; leave.len()];
            let mut pairs = Vec::with_capacity(arrive.len());
            for &a in &arrive {
                let back = heading(solid, n, uses[a], true, reach).ok_or_else(lost)?;
                // The face lies from the way on, anticlockwise, to the way back.
                let mut best: Option<(f64, usize)> = None;
                let mut second = f64::INFINITY;
                for (k, l) in leave.iter().enumerate() {
                    let mut wide = turn(n, on[k], back).rem_euclid(full);
                    if wide <= 1e-9 || wide >= full - 1e-9 {
                        if !both_ways(solid, uses[a], uses[*l]) {
                            return Err(along());
                        }
                        // A line travelled both ways is turned back along last.
                        wide = full;
                    }
                    match best {
                        Some((least, _)) if wide >= least => second = second.min(wide),
                        _ => {
                            second = best.map_or(second, |b| b.0);
                            best = Some((wide, k));
                        }
                    }
                }
                let (least, k) = best.expect("a corner with departures");
                if second - least <= 1e-9 || taken[k] {
                    return Err(along());
                }
                taken[k] = true;
                pairs.push((a, leave[k]));
            }
            Ok(pairs)
        };
        // An edge that bends may cross another before the reach, and the two then stand the
        // other way round there than at the corner. Where the reach tells no order, less
        // of each edge is looked at.
        let pairs = paired(reach).or_else(|first| {
            [8.0, 64.0, 512.0]
                .into_iter()
                .find_map(|part| paired(reach / part).ok())
                .ok_or(first)
        })?;
        for (a, l) in pairs {
            next[a] = Some(l);
        }
    }
    let mut done = vec![false; uses.len()];
    let mut loops: Vec<Vec<Use>> = Vec::new();
    for first in 0..uses.len() {
        if done[first] {
            continue;
        }
        let mut row = Vec::new();
        let mut at = first;
        while !done[at] {
            done[at] = true;
            row.push(uses[at]);
            at = next[at].expect("every use arrives at a corner");
        }
        if at != first {
            return Err(untraced(
                "the boundaries of a face do not close",
                solid.vertices()[solid.run(uses[first])[0]].p,
            ));
        }
        loops.push(row);
    }
    Ok(loops)
}

/// A stretch of a closed spline in the curve's own parameters: the places of a line round a
/// face are counted from wherever the first crossing is, and a curve read past its
/// parameters goes on straight. A stretch over the curve's start is taken from the curve
/// started where the stretch does.
fn within_the_curve(line: &Arc<Curve>, range: [f64; 2]) -> (Arc<Curve>, [f64; 2]) {
    let Curve::Spline(s) = &**line else {
        return (Arc::clone(line), range);
    };
    let [low, high] = s.domain();
    let (turn, near, [from, to]) = (high - low, 1e-9 * (high - low), range);
    let inside = from >= low - near && to <= high + near;
    if inside || to - from > turn + near || dist(s.at(low).0, s.at(high).0) > 1e-6 {
        return (Arc::clone(line), range);
    }
    let start = low + (from - low).rem_euclid(turn);
    if start + (to - from) <= high + near {
        return (Arc::clone(line), [start, start + (to - from)]);
    }
    let own = s.rolled(start);
    let [begin, _] = own.domain();
    (Arc::new(Curve::Spline(own)), [begin, begin + (to - from)])
}

/// Cuts the faces open as planned.
fn cut(solid: &mut Solid, plans: Vec<Plan>) -> Result<(), Refusal> {
    // Every edge is cut at its crossings first, so that no cut moves a place
    // another plan found.
    let mut cuts: Vec<(usize, f64)> = Vec::new();
    for plan in &plans {
        for c in &plan.crossings {
            if c.corner.is_none()
                && !cuts
                    .iter()
                    .any(|(e, t)| *e == c.edge && (t - c.t).abs() < 1e-9)
            {
                cuts.push((c.edge, c.t));
            }
        }
    }
    let mut made: Vec<(usize, f64, usize)> = Vec::new();
    let mut edges: Vec<usize> = cuts.iter().map(|c| c.0).collect();
    edges.sort_unstable();
    edges.dedup();
    for edge in edges {
        let mut places: Vec<f64> = cuts.iter().filter(|c| c.0 == edge).map(|c| c.1).collect();
        places.sort_by(f64::total_cmp);
        let first = solid.vertices().len();
        crate::seam::split(solid, edge, places.clone());
        if solid.vertices().len() != first + places.len() {
            let e = &solid.edges()[edge];
            return Err(untraced(
                "two cuts of an edge fall on one place",
                e.curve.point(e.middle()),
            ));
        }
        made.extend(
            places
                .iter()
                .enumerate()
                .map(|(k, t)| (edge, *t, first + k)),
        );
    }
    for plan in plans {
        let corner_of = |c: &Crossing| -> usize {
            c.corner.unwrap_or_else(|| {
                made.iter()
                    .filter(|m| m.0 == c.edge)
                    .min_by(|a, b| (a.1 - c.t).abs().total_cmp(&(b.1 - c.t).abs()))
                    .expect("a cut that was made")
                    .2
            })
        };
        let Some(line) = plan.surface.iso(1 - plan.way, plan.value) else {
            return Err(untraced(
                "a closed face has no line to be cut along",
                plan.surface.point([0.0, 0.0]),
            ));
        };
        let line = Arc::new(line);
        let face = plan.face;
        solid.faces_mut()[face].surface = Arc::clone(&plan.surface);
        // The corner at an end of a stretch: its crossing's, or one at the
        // pole.
        let corner_at = |solid: &mut Solid, end: Option<usize>, p: V| -> usize {
            match end {
                Some(i) => {
                    let v = corner_of(&plan.crossings[i]);
                    let gap = dist(solid.vertices()[v].p, p);
                    solid.vertices_mut()[v].tol = solid.vertices()[v].tol.max(1.1 * gap);
                    v
                }
                None => {
                    let known = solid.faces()[face]
                        .loops
                        .iter()
                        .flatten()
                        .flat_map(|u| solid.edges()[u.edge].ends)
                        .chain(solid.faces()[face].points.iter().copied())
                        .find(|v| {
                            dist(solid.vertices()[*v].p, p) <= 1e-6 + solid.vertices()[*v].tol
                        });
                    known.unwrap_or_else(|| {
                        solid.vertices_mut().push(Vertex { p, tol: 0.0 });
                        solid.vertices().len() - 1
                    })
                }
            }
        };
        let mut seams: Vec<usize> = Vec::new();
        if plan.ring {
            let turn = Shape::of(&plan.surface).periods[1 - plan.way].expect("a line that closes");
            // A line along a profile runs from where the profile starts.
            let from = match &*plan.surface {
                Surface::Revolution { range, .. } if plan.way == 0 => range[0],
                _ => 0.0,
            };
            let (curve, range) = within_the_curve(&line, [from, from + turn]);
            let v = corner_at(solid, None, curve.point(range[0]));
            solid.edges_mut().push(Edge {
                curve,
                range,
                ends: [v, v],
                tol: 0.0,
            });
            let s = solid.edges().len() - 1;
            for forward in [true, false] {
                solid.faces_mut()[face]
                    .loops
                    .push(vec![Use { edge: s, forward }]);
            }
            continue;
        }
        for stretch in &plan.stretches {
            let (line, own) = within_the_curve(&line, stretch.range);
            let ends = [0, 1].map(|k| corner_at(solid, stretch.ends[k], line.point(own[k])));
            // A seam ends where its corner is on it. The curve that it was found to
            // cross there may be fitted and end a little beside the corner, and a
            // reader measures the seam from the corner ("gate::outlines").
            let range = [0, 1].map(|k| {
                let p = solid.vertices()[ends[k]].p;
                let t = match &*line {
                    Curve::Spline(s) => line.refine(p, own[k], Some(s.domain())),
                    _ => line.project(p, own[k]),
                };
                let off = dist(line.point(t), line.point(own[k]));
                if off <= crate::close::CLOSE {
                    t
                } else {
                    own[k]
                }
            });
            solid.edges_mut().push(Edge {
                curve: line,
                range,
                ends,
                tol: 0.0,
            });
            seams.push(solid.edges().len() - 1);
        }
        // Every use of the face, the seams' among them, and what follows each
        // at a pole: the next of its boundary, and a seam turns back.
        let rows = solid.faces()[face].loops.clone();
        let mut uses: Vec<Use> = rows.iter().flatten().copied().collect();
        let mut given: Vec<usize> = Vec::with_capacity(uses.len() + 2 * seams.len());
        let mut start = 0;
        for row in &rows {
            given.extend((0..row.len()).map(|k| start + (k + 1) % row.len()));
            start += row.len();
        }
        let shape = Shape::of(&plan.surface);
        for s in &seams {
            let (on, back) = (uses.len(), uses.len() + 1);
            uses.push(Use {
                edge: *s,
                forward: true,
            });
            uses.push(Use {
                edge: *s,
                forward: false,
            });
            given.extend([back, on]);
        }
        let loops = walks(solid, face, &uses, &given, &plan.surface, &shape)?;
        // A corner that is now on a boundary is no boundary of its own.
        let on: Vec<usize> = loops
            .iter()
            .flatten()
            .flat_map(|u| solid.edges()[u.edge].ends)
            .collect();
        solid.faces_mut()[face].points.retain(|p| !on.contains(p));
        solid.faces_mut()[face].loops = loops;
    }
    Ok(())
}

/// What some places span of each parameter.
pub fn spans(places: &[Uv]) -> [[f64; 2]; 2] {
    std::array::from_fn(|i| {
        let all = places.iter().map(|uv| uv[i]);
        all.fold([f64::INFINITY, f64::NEG_INFINITY], |[low, high], x| {
            [low.min(x), high.max(x)]
        })
    })
}

/// The whole turns that bring a place onto a stretch of its parameter, with the
/// last one before the stretch and the first one past it. Each boundary is read from
/// where it starts, so two of one face may lie any number of turns apart.
pub fn onto(place: f64, [low, high]: [f64; 2], turn: Option<f64>) -> impl Iterator<Item = f64> {
    let (from, to) = turn.map_or((0, 0), |turn| {
        (
            ((low - place) / turn).floor() as i64,
            ((high - place) / turn).ceil() as i64,
        )
    });
    (from..=to).map(move |k| k as f64 * turn.unwrap_or(0.0))
}

/// Whether a point of a surface's parameters is inside a closed path of
/// them, on any turn of a parameter that closes.
fn within(ring: &[Uv], shape: &Shape, p: Uv) -> bool {
    let reach = spans(ring);
    let turns = |i: usize| onto(p[i], reach[i], shape.periods[i]);
    turns(0).any(|a| {
        turns(1).any(|b| {
            let p = [p[0] + a, p[1] + b];
            let mut odd = false;
            for m in 0..ring.len() {
                let (x, y) = (ring[m], ring[(m + 1) % ring.len()]);
                if (x[1] > p[1]) != (y[1] > p[1])
                    && p[0] < x[0] + (p[1] - x[1]) / (y[1] - x[1]) * (y[0] - x[0])
                {
                    odd = !odd;
                }
            }
            odd
        })
    })
}

/// Cuts a boundary that comes back to a place it has been at into boundaries
/// that touch there, each of which passes the place once.
///
/// A place is a corner at one point of the surface's parameters. The two
/// ends of a seam are met twice a turn apart, and are two places. A part
/// that goes out along a line and comes back along it goes round nothing,
/// and stays in its boundary.
fn simple(
    solid: &Solid,
    surface: &Surface,
    same: bool,
    shape: &Shape,
    row: &[Use],
) -> Vec<Vec<Use>> {
    let starts: Vec<usize> = row.iter().map(|u| solid.run(*u)[0]).collect();
    if !(0..row.len()).any(|k| starts[..k].contains(&starts[k])) {
        return vec![row.to_vec()];
    }
    let path = flat(solid, surface, same, row, shape);
    // Where each use starts, in the parameters of the surface: nowhere at
    // a pole.
    let places: Vec<Option<Uv>> = row
        .iter()
        .enumerate()
        .map(|(k, u)| {
            if shape.pole_at(solid.vertices()[starts[k]].p).is_some() {
                return None;
            }
            let e = &solid.edges()[u.edge];
            let start = if u.forward { e.range[0] } else { e.range[1] };
            path.samples
                .iter()
                .find(|s| s.at == k && s.t.total_cmp(&start).is_eq())
                .map(|s| s.uv)
        })
        .collect();
    let one = |a: usize, b: usize| -> bool {
        let (Some(p), Some(q)) = (places[a], places[b]) else {
            return false;
        };
        starts[a] == starts[b]
            && (0..2).all(|i| shape.periods[i].is_none_or(|turn| (p[i] - q[i]).abs() < 0.5 * turn))
    };
    let flat_part = |part: &[usize]| {
        part.iter().all(|a| {
            part.iter()
                .any(|b| a != b && both_ways(solid, row[*a], row[*b]))
        })
    };
    let mut out: Vec<Vec<Use>> = Vec::new();
    let mut held: Vec<usize> = Vec::new();
    for k in 0..row.len() {
        if let Some(at) = held.iter().position(|h| one(*h, k))
            && !flat_part(&held[at..])
            && !grazing(solid, row, &held[at..], starts[k])
        {
            let part = held.split_off(at);
            out.push(part.into_iter().map(|i| row[i]).collect());
        }
        held.push(k);
    }
    out.push(held.into_iter().map(|i| row[i]).collect());
    out
}

/// Whether the part of a boundary that would be cut off at a corner leaves the
/// corner along the rest of it, with a loose edge there. A reader tells two
/// boundaries that touch apart by how they leave the corner, and takes loose
/// ones that leave it along each other for boundaries that cross. The one
/// boundary that passes the corner twice is read right.
fn grazing(solid: &Solid, row: &[Use], part: &[usize], corner: usize) -> bool {
    let mut ways: [Vec<(V, f64)>; 2] = [Vec::new(), Vec::new()];
    for (i, u) in row.iter().enumerate() {
        let e = &solid.edges()[u.edge];
        for end in (0..2).filter(|end| e.ends[*end] == corner) {
            if let Some(way) = e.curve.tangent(e.range[end]) {
                ways[usize::from(part.contains(&i))].push((way, e.tol));
            }
        }
    }
    let [rest, own] = ways;
    own.iter().any(|(way, tol)| {
        rest.iter()
            .any(|(other, wide)| tol.max(*wide) > LOOSE_EDGE && norm(cross(*way, *other)) <= 1e-3)
    })
}

/// Gives every face boundaries that each pass a place once, and makes a face
/// of its own of every part that a boundary goes round.
///
/// A face is the part of its surface on the left of its boundaries, and may
/// be pinched to nothing at a corner or lie in separate parts. In the
/// parameters of the surface such a face is the inside of several closed
/// paths. A reader that works there takes one path round a face and holes in
/// it, so each path round a part becomes a face, with the holes that lie in
/// it: what OpenCASCADE's "BOPAlgo_BuilderFace" makes of the edges of a face.
/// Returns the face each face of the solid was part of.
fn parts(solid: &mut Solid, dec: &mut Decider) -> Result<Vec<usize>, Refusal> {
    let count = solid.faces().len();
    let mut sources: Vec<usize> = (0..count).collect();
    for face in 0..count {
        let uses: Vec<Use> = solid.faces()[face]
            .loops
            .iter()
            .flatten()
            .copied()
            .collect();
        let starts: Vec<usize> = uses.iter().map(|u| solid.run(*u)[0]).collect();
        let met_again = (0..uses.len()).any(|k| starts[..k].contains(&starts[k]));
        if !met_again && solid.faces()[face].loops.len() < 2 {
            continue;
        }
        dec.charge_work(8 + 4 * uses.len() as u64)?;
        let surface = crate::lumps::surface_of(solid, face);
        let shape = Shape::of(&surface);
        let same = solid.faces()[face].same;
        if met_again {
            let mut given: Vec<usize> = Vec::with_capacity(uses.len());
            let mut start = 0;
            for row in &solid.faces()[face].loops {
                given.extend((0..row.len()).map(|k| start + (k + 1) % row.len()));
                start += row.len();
            }
            let loops: Vec<Vec<Use>> = walks(solid, face, &uses, &given, &surface, &shape)?
                .iter()
                .flat_map(|row| simple(solid, &surface, same, &shape, row))
                .collect();
            solid.faces_mut()[face].loops = loops;
        }
        let rows = solid.faces()[face].loops.clone();
        if rows.len() < 2 {
            continue;
        }
        let paths: Vec<Flat> = rows
            .iter()
            .map(|row| flat(solid, &surface, same, row, &shape))
            .collect();
        let open = |path: &Flat| {
            path.samples.is_empty()
                || (0..2)
                    .any(|i| shape.periods[i].is_some_and(|turn| path.gap[i].abs() > 1e-6 * turn))
        };
        if paths.iter().any(open) {
            continue;
        }
        let sign = if same { 1.0 } else { -1.0 };
        let round: Vec<usize> = (0..rows.len())
            .filter(|k| sign * paths[*k].area > 0.0)
            .collect();
        if let [one] = round[..] {
            // The boundary round the face comes first, however the
            // boundaries were traced.
            let row = solid.faces_mut()[face].loops.remove(one);
            solid.faces_mut()[face].loops.insert(0, row);
        }
        if round.len() < 2 {
            continue;
        }
        let rings: Vec<Vec<Uv>> = round
            .iter()
            .map(|k| paths[*k].samples.iter().map(|s| s.uv).collect())
            .collect();
        // Each hole goes with the path round it: the one that most of its
        // readings are inside of.
        let mut own: Vec<Vec<usize>> = round.iter().map(|k| vec![*k]).collect();
        for k in (0..rows.len()).filter(|k| !round.contains(k)) {
            let inside = |ring: &Vec<Uv>| {
                paths[k]
                    .samples
                    .iter()
                    .filter(|s| within(ring, &shape, s.uv))
                    .count()
            };
            let best = (0..rings.len())
                .max_by_key(|r| inside(&rings[*r]))
                .expect("two paths round parts");
            own[best].push(k);
        }
        let points = solid.faces()[face].points.clone();
        let part_of = |p: usize| -> usize {
            let at = solid.vertices()[p].p;
            let uv = raw(&surface, &shape, at, None, solid.vertices()[p].tol);
            (0..rings.len())
                .find(|r| within(&rings[*r], &shape, uv))
                .unwrap_or(0)
        };
        let homes: Vec<usize> = points.iter().map(|p| part_of(*p)).collect();
        for (r, picked) in own.iter().enumerate() {
            let mut part = solid.faces()[face].clone();
            part.loops = picked.iter().map(|k| rows[*k].clone()).collect();
            part.points = points
                .iter()
                .zip(&homes)
                .filter(|(_, home)| **home == r)
                .map(|(p, _)| *p)
                .collect();
            if r == 0 {
                solid.faces_mut()[face] = part;
            } else {
                solid.faces_mut().push(part);
                sources.push(face);
            }
        }
    }
    Ok(sources)
}

/// Takes away the lines that part a ball's face from itself or, with
/// "across", from another face of the same ball: a seam, or the lines the
/// face is cut along when it is written. Nothing of the body is on either
/// hand of such a line but the one ball, looking one way, so it bounds
/// nothing, and the faces it parts are one. The one face has the origins of
/// all of them. A seam of another surface goes only where it ends at a pole
/// and lies in pieces.
pub fn rejoin(solid: &mut Solid, across: bool) -> Result<(), Refusal> {
    loop {
        let mut users: Vec<Vec<usize>> = vec![Vec::new(); solid.edges().len()];
        for (i, face) in solid.faces().iter().enumerate() {
            for u in face.loops.iter().flatten() {
                users[u.edge].push(i);
            }
        }
        // An edge with the one ball on both its hands.
        let found = (0..solid.edges().len()).find_map(|edge| {
            let [a, b] = users[edge][..] else {
                return None;
            };
            if a != b && !across {
                return None;
            }
            let (one, other) = (&solid.faces()[a], &solid.faces()[b]);
            if one.same != other.same || one.body != other.body {
                return None;
            }
            // One ball is one surface wherever its poles are put, and no
            // line on it is an edge of its own.
            let ball = match (&*one.surface, &*other.surface) {
                (Surface::Sphere { f, r }, Surface::Sphere { f: g, r: s }) => {
                    dist(f.o, g.o) <= 1e-9 * (1.0 + r) && (r - s).abs() <= 1e-9 * (1.0 + r)
                }
                _ => false,
            };
            if ball {
                return Some((a.min(b), a.max(b), None));
            }
            // A seam of any other surface stays where it is, unless it ends
            // at a pole and lies in pieces: a boundary of the face meets its
            // line between its ends. A piece between a boundary and the pole
            // can be as short as the boundary comes near the pole, and a
            // reader's repair takes an edge that short away and the way
            // through the pole with it. Such a face is cut again, along a
            // line that is clear of its boundaries.
            if a != b {
                return None;
            }
            let shape = Shape::of(&one.surface);
            let e = &solid.edges()[edge];
            let at_pole = e
                .ends
                .iter()
                .any(|v| shape.pole_at(solid.vertices()[*v].p).is_some());
            let pieces = (0..solid.edges().len())
                .filter(|other| {
                    *other != edge
                        && users[*other][..] == [a, a]
                        && *solid.edges()[*other].curve == *e.curve
                })
                .count();
            (at_pole && pieces > 0).then_some((a, a, Some(edge)))
        });
        let Some((a, b, line)) = found else {
            return Ok(());
        };
        // Every edge the two have on both hands goes with it: a line through
        // a pole may lie in pieces, between the boundaries it crosses.
        let all: Vec<Use> = [a, b][..if a == b { 1 } else { 2 }]
            .iter()
            .flat_map(|face| solid.faces()[*face].loops.iter().flatten().copied())
            .collect();
        // A ball's lines all go. Of another surface's, the pieces of the one
        // seam.
        let kept: Vec<Use> = all
            .iter()
            .copied()
            .filter(|u| {
                let twice = all.iter().filter(|v| v.edge == u.edge).count() > 1;
                let own = line
                    .is_none_or(|line| *solid.edges()[line].curve == *solid.edges()[u.edge].curve);
                !(twice && own)
            })
            .collect();
        // The corners the lines ended at.
        let mut ends: Vec<usize> = all
            .iter()
            .filter(|u| !kept.contains(u))
            .flat_map(|u| solid.edges()[u.edge].ends)
            .collect();
        ends.sort_unstable();
        ends.dedup();
        let given: Vec<usize> = (0..kept.len()).map(|k| (k + 1) % kept.len()).collect();
        let surface = Arc::clone(&solid.faces()[a].surface);
        let shape = Shape::of(&surface);
        let loops = walks(solid, a, &kept, &given, &surface, &shape)?;
        let on: Vec<usize> = loops
            .iter()
            .flatten()
            .flat_map(|u| solid.edges()[u.edge].ends)
            .collect();
        if a != b {
            let gone = solid.faces_mut().remove(b);
            let face = &mut solid.faces_mut()[a];
            for origin in gone.origins {
                if !face.origins.contains(&origin) {
                    face.origins.push(origin);
                }
            }
            face.points.extend(gone.points);
            face.tol = face.tol.max(gone.tol);
            face.moved = face.moved.max(gone.moved);
        }
        let face = &mut solid.faces_mut()[a];
        face.points.retain(|p| !on.contains(p));
        face.points.sort_unstable();
        face.points.dedup();
        face.loops = loops;
        // Where a line ended on a boundary it cut an edge in two. With the
        // line gone the two are one edge again.
        for corner in ends {
            mend(solid, corner);
        }
    }
}

/// Makes one edge of the two that meet at a corner, where they are the only
/// edges there and lie on one curve, one after the other.
fn mend(solid: &mut Solid, corner: usize) {
    let mut at: Vec<usize> = solid
        .faces()
        .iter()
        .flat_map(|face| face.loops.iter().flatten())
        .map(|u| u.edge)
        .filter(|edge| solid.edges()[*edge].ends.contains(&corner))
        .collect();
    at.sort_unstable();
    at.dedup();
    let [one, other] = at[..] else {
        return;
    };
    // The one that ends at the corner comes first, the one that starts
    // there second.
    let (first, second) = if solid.edges()[one].ends[1] == corner {
        (one, other)
    } else {
        (other, one)
    };
    let (e, o) = (&solid.edges()[first], &solid.edges()[second]);
    let span = (e.range[1] - e.range[0]).abs() + (o.range[1] - o.range[0]).abs();
    if e.ends[1] != corner
        || o.ends[0] != corner
        || e.ends[0] == corner
        || o.ends[1] == corner
        || *e.curve != *o.curve
        || (e.range[1] - o.range[0]).abs() > 1e-9 * span
    {
        return;
    }
    let (end, to, tol) = (o.range[1], o.ends[1], o.tol);
    let whole = &mut solid.edges_mut()[first];
    whole.range[1] = end;
    whole.ends[1] = to;
    whole.tol = whole.tol.max(tol);
    for face in solid.faces_mut() {
        for row in &mut face.loops {
            row.retain(|u| u.edge != second);
        }
    }
}

/// Cuts every face that goes round its surface open along a seam, so that its
/// boundaries close in the surface's parameters, and makes a face of every
/// part that a boundary goes round. Returns the face each face of the solid
/// was part of before.
///
/// A cone's face that goes up to the tip is cut only where `tips` says so.
pub fn close(
    solid: &mut Solid,
    tips: bool,
    apart: bool,
    dec: &mut Decider,
) -> Result<Vec<usize>, Refusal> {
    // A ball's seam is taken away first: its face is written with its poles
    // off it, or cut again in three.
    rejoin(solid, false)?;
    for way in 0..2 {
        let mut passed = Vec::new();
        let mut plans = self::plans(solid, way, tips, apart, &mut passed, dec)?;
        if !passed.is_empty() {
            corners_at(solid, &passed);
            passed.clear();
            plans = self::plans(solid, way, tips, apart, &mut passed, dec)?;
        }
        if let Some((.., pole)) = passed.first() {
            return Err(untraced(
                "a boundary passes the pole of a face and cannot be cut there",
                *pole,
            ));
        }
        if !plans.is_empty() {
            cut(solid, plans)?;
        }
    }
    parts(solid, dec)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::Frame;
    use crate::solid::Face;

    /// A square as a closed spline whose parameters run from a quarter to one and a
    /// quarter, as a file may give a closed curve.
    #[test]
    fn a_stretch_counted_from_before_a_closed_spline_starts_is_read_on_it() {
        let corners = [[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0], [0.0, 0.0]];
        let line = Arc::new(Curve::Spline(Spline {
            degree: 1,
            knots: vec![0.25, 0.25, 0.5, 0.75, 1.0, 1.25, 1.25],
            controls: corners.map(|[x, y]| [x, y, 0.0]).to_vec(),
            weights: None,
            kept: Default::default(),
        }));
        // Before the start, and over it.
        for (from, to) in [(0.0, 0.25), (1.0 - 0.75, 0.5), (0.125, 0.375)] {
            let (curve, range) = within_the_curve(&line, [from, to]);
            let Curve::Spline(s) = &*curve else {
                panic!("a spline");
            };
            let [low, high] = s.domain();
            assert!(
                range[0] >= low - 1e-9 && range[1] <= high + 1e-9,
                "{range:?}"
            );
            for k in 0..=8 {
                let share = f64::from(k) / 8.0;
                let wanted = from + share * (to - from);
                let same = if wanted < 0.25 { wanted + 1.0 } else { wanted };
                let found = curve.point(range[0] + share * (range[1] - range[0]));
                assert!(dist(found, line.point(same)) < 1e-9, "{from} {to} {share}");
            }
        }
    }

    /// A face with neither a boundary nor a point is all of a ball or a ring, and cannot
    /// be all of a wall that ends nowhere.
    #[test]
    fn only_a_surface_that_ends_nowhere_is_a_face_without_a_boundary() {
        let f = Frame::new([0.0; 3], [0.0, 0.0, 1.0], None).unwrap();
        let whole = |surface: Surface| {
            let face = Face {
                surface: Arc::new(surface),
                same: true,
                loops: Vec::new(),
                points: Vec::new(),
                origins: Vec::new(),
                tol: 0.0,
                moved: 0.0,
                body: 0,
            };
            let solid = Solid::of(Vec::new(), Vec::new(), vec![face]);
            outlined(&solid, 0).is_ok()
        };
        assert!(whole(Surface::Sphere { f, r: 10.0 }));
        assert!(whole(Surface::Torus {
            f,
            major: 10.0,
            minor: 3.0
        }));
        assert!(!whole(Surface::Cylinder { f, r: 10.0 }));
        assert!(!whole(Surface::Cone {
            f,
            r: 10.0,
            slope: 0.5
        }));
    }

    /// A square with a circle inside that touches its lower side at a corner, as one
    /// boundary. With tight edges the circle is a hole of its own. A loose circle
    /// that leaves the corner along the side stays in the boundary.
    #[test]
    fn a_loose_ring_along_its_corner_stays_in_the_boundary() {
        let plane = Surface::Plane(Frame::new([0.0; 3], [0.0, 0.0, 1.0], None).unwrap());
        let corners = [
            [5.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 10.0, 0.0],
            [0.0, 10.0, 0.0],
            [0.0, 0.0, 0.0],
        ];
        let line = |a: usize, b: usize| {
            let d = std::array::from_fn(|i| corners[b][i] - corners[a][i]);
            let long = norm(d);
            Edge {
                curve: Arc::new(Curve::Line {
                    o: corners[a],
                    d: d.map(|x| x / long),
                }),
                range: [0.0, long],
                ends: [a, b],
                tol: 0.0,
            }
        };
        let down = Frame::new([5.0, 1.0, 0.0], [0.0, 0.0, -1.0], Some([0.0, -1.0, 0.0])).unwrap();
        let cut = |tol: f64| {
            let circle = Edge {
                curve: Arc::new(Curve::Ellipse {
                    f: down,
                    a: 1.0,
                    b: 1.0,
                }),
                range: [0.0, TAU],
                ends: [0, 0],
                tol,
            };
            let solid = Solid::of(
                corners.map(|p| Vertex { p, tol: 0.0 }).to_vec(),
                vec![
                    line(4, 0),
                    circle,
                    line(0, 1),
                    line(1, 2),
                    line(2, 3),
                    line(3, 4),
                ],
                Vec::new(),
            );
            let row: Vec<Use> = (0..6)
                .map(|edge| Use {
                    edge,
                    forward: true,
                })
                .collect();
            simple(&solid, &plane, true, &Shape::of(&plane), &row).len()
        };
        assert_eq!(cut(0.0), 2);
        assert_eq!(cut(0.005), 1);
    }

    /// A ball of 10 mm cut by a plane that goes by its pole: the rim goes once round the
    /// pole where that is on its own side, and not where it is on the other.
    #[test]
    fn a_rim_close_by_a_pole_goes_round_it_on_its_own_side() {
        let axis = Frame::new([0.0; 3], [0.0, 0.0, 1.0], None).unwrap();
        let ball = Surface::Sphere { f: axis, r: 10.0 };
        let shape = Shape::of(&ball);
        let (s, c) = libm::sincos(0.5);
        for start in [0.0, 0.2, 2.0] {
            for far in [1.0, 1e-1, 1e-2, 1e-3, 1e-4, 1e-5] {
                for (beside, turns) in [(far, 0.0), (-far, 1.0)] {
                    let away = 10.0 * c + beside;
                    let at = [s * away, 0.0, c * away];
                    let f = Frame::new(at, [s, 0.0, c], Some([0.0, 1.0, 0.0])).unwrap();
                    let circle = Curve::circle(f, (100.0 - away * away).sqrt());
                    let corner = Vertex {
                        p: circle.point(start),
                        tol: 1e-7,
                    };
                    let solid = Solid::of(
                        vec![corner],
                        vec![Edge {
                            curve: Arc::new(circle),
                            range: [start, start + TAU],
                            ends: [0, 0],
                            tol: 1e-7,
                        }],
                        Vec::new(),
                    );
                    let row = [Use {
                        edge: 0,
                        forward: true,
                    }];
                    let went = flat(&solid, &ball, true, &row, &shape).gap[0] / TAU;
                    assert!((went - turns).abs() < 1e-6, "{start} {beside:e}: {went}");
                }
            }
        }
    }

    /// A circle that goes by a pole gets one corner there, both of its parts end on the
    /// pole, and the corner that marked the pole on the face goes.
    #[test]
    fn an_edge_that_passes_a_pole_is_cut_and_drawn_to_it() {
        let ball = Frame::new([0.0; 3], [0.0, 0.0, 1.0], None).unwrap();
        let pole = [0.0, 0.0, 10.0];
        let f = Frame::new([0.0, 0.0, 6.0], [0.0, 1.0, 0.0], Some([1.0, 0.0, 0.0])).unwrap();
        // The circle goes by the pole 1e-5 mm above it.
        let circle = Curve::circle(f, 4.0 + 1e-5);
        let near = circle.project(pole, 0.0);
        let turn = [near - 2.0, near - 2.0 + TAU];
        let corner = |p| Vertex { p, tol: 1e-7 };
        let mut solid = Solid::of(
            vec![corner(circle.point(turn[0])), corner(pole)],
            vec![Edge {
                curve: Arc::new(circle),
                range: turn,
                ends: [0, 0],
                tol: 1e-7,
            }],
            vec![Face {
                surface: Arc::new(Surface::Sphere { f: ball, r: 10.0 }),
                same: true,
                loops: vec![vec![Use {
                    edge: 0,
                    forward: true,
                }]],
                points: vec![1],
                origins: Vec::new(),
                tol: 0.0,
                moved: 0.0,
                body: 0,
            }],
        );
        corners_at(&mut solid, &[(0, near, pole)]);
        assert_eq!((solid.edges().len(), solid.vertices().len()), (2, 3));
        assert!(solid.faces()[0].points.is_empty());
        assert_eq!(solid.faces()[0].loops[0].len(), 2);
        for e in solid.edges() {
            for (t, end) in e.range.into_iter().zip(e.ends) {
                assert!(dist(e.curve.point(t), solid.vertices()[end].p) < 1e-12);
            }
            assert!(e.ends.contains(&2) && e.tol >= 0.99e-5);
        }
        assert!(dist(solid.vertices()[2].p, pole) <= 0.0);
    }
}
