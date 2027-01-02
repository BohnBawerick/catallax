//! The fitted solid as exact numbers.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Rational, Sign};

use super::directions::{
    V, add64, circle, cross64, dot64, frame, is_unit, length64, near, negated, scaled, sum, unit64,
};
use super::relations::{Body, Form, Kind, below, generator, samples};
use crate::exact::{cross, dot, is_zero, sub};
use crate::{Curve, Face, OrientedEdge, Placement, SemiAngle, Surface, Vec3};

/// A wall's fitted surface.
struct Fitted {
    kind: Kind,
    o: Vec3,
    a: Vec3,
    r: Rational,
    big: Rational,
    half: Option<[Rational; 2]>,
}

impl Fitted {
    /// Whether a point is exactly on the surface.
    fn holds(&self, p: &Vec3) -> bool {
        let w = sub(p, &self.o);
        if self.kind == Kind::Flat {
            return dot(&w, &self.a).is_zero();
        }
        let rr = &self.r * &self.r;
        if self.kind == Kind::Ball {
            return dot(&w, &w) == rr;
        }
        let aa = dot(&self.a, &self.a);
        let h = dot(&w, &self.a);
        let up = &(&h * &h) / &aa;
        let across = &dot(&w, &w) - &up;
        match self.kind {
            Kind::Cylinder => across == rr,
            Kind::Cone => {
                let [cos, sin] = self.half.as_ref().expect("a cone");
                !below(&h) && &across * &(cos * cos) == &up * &(sin * sin)
            }
            _ => {
                let big = &self.big * &self.big;
                let side = &(&(&across + &up) + &big) - &rr;
                &side * &side == &(&big * &across) * &Rational::from_i64(4)
            }
        }
    }
}

/// A fitted circle: centre, axis of length 1 and radius.
type Round = (Vec3, Vec3, Rational);

pub(super) struct Written {
    pub faces: Vec<Face>,
    /// How far each face's surface and boundary moved, in millimetres.
    pub moved: Vec<f64>,
}

pub(super) fn write(body: &Body, values: &[Rational], reach: f64) -> Option<Written> {
    let mut walls = Vec::with_capacity(body.walls.len());
    for wall in &body.walls {
        let value = |index: Option<usize>| index.map_or_else(Rational::zero, |i| values[i].clone());
        walls.push(Fitted {
            kind: wall.kind,
            o: wall.at.map(|i| values[i].clone()),
            a: match wall.axis {
                Some(axis) => body.directions.exact(axis)?,
                None => [Rational::zero(), Rational::zero(), Rational::one()],
            },
            r: value(wall.radius),
            big: value(wall.major),
            half: wall.half.clone(),
        });
    }
    let mut rounds: BTreeMap<&str, Round> = BTreeMap::new();
    for (name, joint) in &body.joints {
        if let Some(round) = round(body, &walls, values, joint.edge, joint.form) {
            rounds.insert(name, round);
        }
    }
    let mut at: BTreeMap<&Vec3, Vec<&Round>> = BTreeMap::new();
    for (name, joint) in &body.joints {
        if let Some(round) = rounds.get(name) {
            for p in [&joint.edge.start.point, &joint.edge.end.point] {
                at.entry(p).or_default().push(round);
            }
        }
    }
    let mut points: BTreeMap<&Vec3, Vec3> = BTreeMap::new();
    for (&p, users) in &body.corners {
        let circles = at.get(p).map_or(&[][..], Vec::as_slice);
        let own = body.points.get(p).map(|q| q.map(|i| values[i].clone()));
        let found = corner(body, &walls, p, users, circles, own.as_ref()).find(|q| {
            length64(near(&sub(q, p))) <= reach && users.iter().all(|&wall| walls[wall].holds(q))
        });
        if let Some(found) = found {
            points.insert(p, found);
        }
    }
    let mut edges: BTreeMap<&str, (OrientedEdge, f64)> = BTreeMap::new();
    for (name, joint) in &body.joints {
        let mut edge = joint.edge.clone();
        for vertex in [&mut edge.start, &mut edge.end] {
            if let Some(found) = points.get(&vertex.point) {
                vertex.point = found.clone();
            }
        }
        let curve = match (&joint.edge.curve, rounds.get(name)) {
            (Curve::Circle(p, _), Some((o, a, r))) => {
                let a = if dot(a, &p.axis).sign() == Sign::Negative {
                    negated(a)
                } else {
                    a.clone()
                };
                Some(Curve::Circle(placed(p, o.clone(), a), r.clone()))
            }
            (Curve::Line(_, direction), _) => {
                let both = points.contains_key(&joint.edge.start.point)
                    && points.contains_key(&joint.edge.end.point);
                line(body, &walls, joint.faces, joint.form, &edge, both).map(|(o, d)| {
                    let against = dot(&d, direction).sign() == Sign::Negative;
                    Curve::Line(o, if against { negated(&d) } else { d })
                })
            }
            _ => None,
        };
        if let Some(curve) = curve {
            edge.curve = curve;
        }
        let slid = slide(joint.edge, &edge);
        edges.insert(name, (edge, slid));
    }
    let mut moved = Vec::with_capacity(body.faces.len());
    let mut faces = Vec::with_capacity(body.faces.len());
    for (index, face) in body.faces.iter().enumerate() {
        let wall = body.of[index];
        let mut fitted = face.clone();
        fitted.surface = surface(&face.surface, &walls[wall])?;
        let mut most = shift(body, wall, &walls[wall], face);
        for bound in &mut fitted.loops {
            if let Some(vertex) = &mut bound.vertex {
                let to = match walls[wall].kind {
                    Kind::Cone => Some(walls[wall].o.clone()),
                    _ => pole(&walls[wall], &vertex.point),
                };
                if let Some(to) = to.filter(|to| length64(near(&sub(to, &vertex.point))) <= reach) {
                    vertex.point = to;
                }
            }
            for edge in &mut bound.edges {
                let (now, slid) = &edges[edge.edge.as_str()];
                edge.start.point = now.start.point.clone();
                edge.end.point = now.end.point.clone();
                edge.curve = now.curve.clone();
                most = most.max(*slid);
            }
        }
        moved.push(most);
        faces.push(fitted);
    }
    Some(Written { faces, moved })
}

/// A placement moved to a new origin and axis, its reference turned with it.
fn placed(old: &Placement, origin: Vec3, axis: Vec3) -> Placement {
    let by = &dot(&old.ref_dir, &axis) / &dot(&axis, &axis);
    let ref_dir = sum(&old.ref_dir, &scaled(&axis, &-by));
    Placement {
        origin,
        ref_dir: if is_zero(&ref_dir) {
            let [x, _] = frame(&axis);
            x
        } else {
            ref_dir
        },
        axis,
    }
}

/// The faces with each ring's reference the exact unit direction nearest it, or
/// `None` where no ring's changes. A fitted reference has a length that need not be
/// a fraction, and a point of a ring in fractions is found only from one of length 1.
pub(in crate::build) fn with_unit_seams(faces: &[Face]) -> Option<Vec<Face>> {
    let mut changed = false;
    let mut out = faces.to_vec();
    for face in &mut out {
        let (Surface::Torus(placement, ..) | Surface::TorusSheet(placement, ..)) =
            &mut face.surface
        else {
            continue;
        };
        if !is_unit(&placement.axis) {
            continue;
        }
        let [u, v] = frame(&placement.axis);
        let toward = near(&placement.ref_dir);
        let [c, s] = circle(dot64(toward, near(&u)), dot64(toward, near(&v)));
        let unit = sum(&scaled(&u, &c), &scaled(&v, &s));
        if unit != placement.ref_dir {
            placement.ref_dir = unit;
            changed = true;
        }
    }
    changed.then_some(out)
}

fn surface(old: &Surface, new: &Fitted) -> Option<Surface> {
    let place = |p: &Placement| placed(p, new.o.clone(), new.a.clone());
    Some(match old {
        Surface::Plane(p) => Surface::Plane(place(p)),
        Surface::Cylinder(p, _) => Surface::Cylinder(place(p), new.r.clone()),
        Surface::Sphere(p, _) => Surface::Sphere(
            Placement {
                origin: new.o.clone(),
                ..p.clone()
            },
            new.r.clone(),
        ),
        Surface::Torus(p, ..) => Surface::Torus(place(p), new.big.clone(), new.r.clone()),
        Surface::TorusSheet(p, ..) => Surface::TorusSheet(place(p), new.big.clone(), new.r.clone()),
        Surface::Cone45(p, r) | Surface::Cone(p, r, _) => {
            let [cos, sin] = new.half.as_ref()?;
            let slope = sin.checked_div(cos)?;
            // The file's own radius, at the height the cone now has it.
            let up = r.checked_div(&slope)?;
            let origin = sum(&new.o, &scaled(&new.a, &up));
            let half = match old {
                Surface::Cone(_, _, half) => SemiAngle {
                    slope: Some(slope),
                    ..half.clone()
                },
                _ => SemiAngle {
                    value: Rational::from_i64(45),
                    degrees: true,
                    slope: Some(slope),
                },
            };
            Surface::Cone(placed(p, origin, new.a.clone()), r.clone(), half)
        }
        Surface::BSpline(_) | Surface::Retained(_) => return None,
    })
}

/// The point where a ball's axis leaves it, for a face with a corner there and
/// no edge.
fn pole(ball: &Fitted, p: &Vec3) -> Option<Vec3> {
    if ball.kind != Kind::Ball {
        return None;
    }
    let out = unit64(near(&sub(p, &ball.o)));
    free(&ball.o, &ball.r, out)
}

/// A point of a ball near a direction, in rational numbers.
fn free(o: &Vec3, r: &Rational, out: V) -> Option<Vec3> {
    let i = (0..3).max_by(|&a, &b| out[a].abs().total_cmp(&out[b].abs()))?;
    let across = libm::hypot(out[(i + 1) % 3], out[(i + 2) % 3]);
    let [up, side] = circle(out[i], across);
    let [c, s] = if across == 0.0 {
        [Rational::one(), Rational::zero()]
    } else {
        circle(out[(i + 1) % 3], out[(i + 2) % 3])
    };
    let mut unit = [Rational::zero(), Rational::zero(), Rational::zero()];
    unit[(i + 1) % 3] = &side * &c;
    unit[(i + 2) % 3] = &side * &s;
    unit[i] = up;
    Some(sum(o, &scaled(&unit, r)))
}

/// The exact circle an edge lies on, where its form gives one.
fn round(
    body: &Body,
    walls: &[Fitted],
    values: &[Rational],
    edge: &OrientedEdge,
    form: Form,
) -> Option<Round> {
    let Curve::Circle(p, r) = &edge.curve else {
        return None;
    };
    let about = |wall: &Fitted, height: &Rational| {
        let by = height - &dot(&wall.a, &wall.o);
        sum(&wall.o, &scaled(&wall.a, &by))
    };
    match form {
        Form::Rim {
            on,
            head,
            radius,
            height,
        } => {
            // A ball has no axis of its own: the other surface's is the circle's.
            let axis = &walls[head].a;
            let by = &values[height] - &dot(axis, &walls[on].o);
            is_unit(axis).then(|| {
                (
                    sum(&walls[on].o, &scaled(axis, &by)),
                    axis.clone(),
                    values[radius].clone(),
                )
            })
        }
        Form::Tube { ring, turn } => {
            let wall = &walls[ring];
            let toward = add64(near(&p.origin), body.walls[ring].o, -1.0);
            let spoke = body.spoke(ring, turn, toward)?;
            Some((
                sum(&wall.o, &scaled(&spoke, &wall.big)),
                body.directions.unit(turn)?,
                wall.r.clone(),
            ))
        }
        Form::Split { wall } => {
            let fitted = &walls[wall];
            let r64 = r.to_f64_nearest();
            match fitted.kind {
                Kind::Flat => is_unit(&fitted.a).then(|| {
                    let off = dot(&sub(&p.origin, &fitted.o), &fitted.a);
                    (
                        sum(&p.origin, &scaled(&fitted.a, &-off)),
                        fitted.a.clone(),
                        r.clone(),
                    )
                }),
                Kind::Cylinder | Kind::Cone => {
                    if !is_unit(&fitted.a) {
                        return None;
                    }
                    let centre = about(fitted, &dot(&fitted.a, &p.origin));
                    let radius = match &fitted.half {
                        None => fitted.r.clone(),
                        Some([cos, sin]) => {
                            (&dot(&sub(&centre, &fitted.o), &fitted.a) * sin).checked_div(cos)?
                        }
                    };
                    Some((centre, fitted.a.clone(), radius))
                }
                Kind::Ball => {
                    let axis = unit64(near(&p.axis));
                    let exact = free(
                        &[Rational::zero(), Rational::zero(), Rational::zero()],
                        &Rational::one(),
                        axis,
                    )?;
                    let off = dot64(add64(near(&p.origin), near(&fitted.o), -1.0), axis);
                    let [out, up] = if off.abs() < 1e-9 {
                        [Rational::one(), Rational::zero()]
                    } else {
                        circle(r64, off)
                    };
                    let up = &up * &fitted.r;
                    Some((
                        sum(&fitted.o, &scaled(&exact, &up)),
                        exact,
                        &out * &fitted.r,
                    ))
                }
                Kind::Ring => {
                    if !is_unit(&fitted.a) {
                        return None;
                    }
                    let off = dot64(
                        add64(near(&p.origin), near(&fitted.o), -1.0),
                        near(&fitted.a),
                    );
                    let [out, up] = circle(r64 - fitted.big.to_f64_nearest(), off);
                    Some((
                        sum(&fitted.o, &scaled(&fitted.a, &(&up * &fitted.r))),
                        fitted.a.clone(),
                        &fitted.big + &(&out * &fitted.r),
                    ))
                }
            }
        }
        Form::Free | Form::Along { .. } => None,
    }
}

/// The exact straight line an edge lies on.
fn line(
    body: &Body,
    walls: &[Fitted],
    faces: [usize; 2],
    form: Form,
    edge: &OrientedEdge,
    both: bool,
) -> Option<(Vec3, Vec3)> {
    if let Form::Along { wall, side } = form
        && let Some(out) = body.unit(side)
    {
        let wall = &walls[wall];
        return Some(match &wall.half {
            None => (sum(&wall.o, &scaled(&out, &wall.r)), wall.a.clone()),
            Some([cos, sin]) => (
                wall.o.clone(),
                sum(&scaled(&out, sin), &scaled(&wall.a, cos)),
            ),
        });
    }
    if both {
        let along = sub(&edge.end.point, &edge.start.point);
        return (!is_zero(&along)).then(|| (edge.start.point.clone(), along));
    }
    let [a, b] = faces.map(|face| &walls[body.of[face]]);
    if a.kind != Kind::Flat || b.kind != Kind::Flat {
        return None;
    }
    let along = cross(&a.a, &b.a);
    if length64(near(&along)) < 1e-6 {
        return None;
    }
    let rows = [a, b].map(|flat| (flat.a.clone(), dot(&flat.a, &flat.o)));
    Some((nearest(&edge.start.point, &rows)?, along))
}

/// Exact places for a corner, the best first: the point its flats and straight
/// lines fix, then points of the circles that pass there.
fn corner<'b>(
    body: &'b Body,
    walls: &'b [Fitted],
    p: &'b Vec3,
    users: &'b BTreeSet<usize>,
    circles: &'b [&'b Round],
    own: Option<&Vec3>,
) -> impl Iterator<Item = Vec3> + use<'b> {
    let own = own.cloned();
    let apex = users
        .iter()
        .filter(|&&w| walls[w].kind == Kind::Cone)
        .map(|&w| walls[w].o.clone());
    let linear = std::iter::once_with(move || {
        let mut rows: Vec<(Vec3, Rational)> = Vec::new();
        for &user in users {
            let wall = &walls[user];
            match wall.kind {
                Kind::Flat => rows.push((wall.a.clone(), dot(&wall.a, &wall.o))),
                Kind::Cylinder | Kind::Cone => {
                    let Some(out) = body.sides.get(&(p, user)).and_then(|side| body.unit(*side))
                    else {
                        continue;
                    };
                    let (from, normals) = match &wall.half {
                        None => (sum(&wall.o, &scaled(&out, &wall.r)), frame(&wall.a)),
                        Some(half) => (wall.o.clone(), generator(&wall.a, &out, half)),
                    };
                    rows.extend(normals.map(|normal| {
                        let off = dot(&normal, &from);
                        (normal, off)
                    }));
                }
                Kind::Ball | Kind::Ring => {}
            }
        }
        for (centre, axis, _) in circles {
            rows.push((axis.clone(), dot(axis, centre)));
        }
        nearest(p, &rows)
    })
    .flatten();
    let round = circles.iter().flat_map(move |(centre, axis, radius)| {
        let arm = add64(near(p), near(centre), -1.0);
        let place = move |out: &Vec3| {
            let by = if dot64(near(out), arm) < 0.0 {
                -radius
            } else {
                radius.clone()
            };
            sum(centre, &scaled(out, &by))
        };
        let known = users.iter().flat_map(move |&user| {
            let wall = &walls[user];
            let square = |a: &Vec3| dot(a, axis).is_zero();
            let side = body
                .sides
                .get(&(p, user))
                .and_then(|side| body.unit(*side))
                .filter(square);
            let turn = body
                .turns
                .get(&(p, user))
                .and_then(|turn| body.directions.unit(*turn))
                .filter(square)
                .map(|turn| cross(&turn, axis));
            let flat = (wall.kind == Kind::Flat && is_unit(&wall.a) && square(&wall.a))
                .then(|| cross(&wall.a, axis));
            [side, turn, flat].into_iter().flatten()
        });
        let [x, y] = frame(axis);
        let [c, s] = circle(dot64(arm, near(&x)), dot64(arm, near(&y)));
        let any = sum(&scaled(&x, &c), &scaled(&y, &s));
        known.chain([any]).map(move |out| place(&out))
    });
    own.into_iter().chain(apex).chain(linear).chain(round)
}

/// The point nearest a written one that meets linear conditions, the three
/// that fix it best where there are more.
fn nearest(p: &Vec3, rows: &[(Vec3, Rational)]) -> Option<Vec3> {
    let units: Vec<V> = rows
        .iter()
        .map(|(normal, _)| unit64(near(normal)))
        .collect();
    let first = 0;
    rows.first()?;
    let count = rows.len().min(12);
    let mut second: Option<(usize, f64)> = None;
    let mut third: Option<([usize; 3], f64)> = None;
    for i in 0..count {
        for j in i + 1..count {
            let square = cross64(units[i], units[j]);
            if i == first && second.is_none_or(|(_, most)| length64(square) > most) {
                second = Some((j, length64(square)));
            }
            for (k, unit) in units.iter().enumerate().take(count).skip(j + 1) {
                let size = dot64(square, *unit).abs();
                if third.is_none_or(|(_, most)| size > most) {
                    third = Some(([i, j, k], size));
                }
            }
        }
    }
    let gap = |i: usize| &rows[i].1 - &dot(&rows[i].0, p);
    if let Some((of, size)) = third
        && size > 1e-6
    {
        let [a, b, c] = of.map(|i| &rows[i].0);
        let [da, db, dc] = of.map(|i| rows[i].1.clone());
        let (bc, ca, ab) = (cross(b, c), cross(c, a), cross(a, b));
        let below = dot(a, &bc).recip()?;
        let top = sum(
            &sum(&scaled(&bc, &da), &scaled(&ca, &db)),
            &scaled(&ab, &dc),
        );
        return Some(scaled(&top, &below));
    }
    let a = &rows[first].0;
    let aa = dot(a, a);
    if let Some((j, size)) = second
        && size > 1e-6
    {
        let b = &rows[j].0;
        let (ab, bb) = (dot(a, b), dot(b, b));
        let below = (&(&aa * &bb) - &(&ab * &ab)).recip()?;
        let (ga, gb) = (gap(first), gap(j));
        let x = &(&(&ga * &bb) - &(&gb * &ab)) * &below;
        let y = &(&(&gb * &aa) - &(&ga * &ab)) * &below;
        return Some(sum(p, &sum(&scaled(a, &x), &scaled(b, &y))));
    }
    Some(sum(p, &scaled(a, &gap(first).checked_div(&aa)?)))
}

/// How far an edge moved: its ends, and what the file writes between them.
fn slide(old: &OrientedEdge, new: &OrientedEdge) -> f64 {
    let ends = [(&old.start, &new.start), (&old.end, &new.end)]
        .map(|(old, new)| length64(near(&sub(&new.point, &old.point))))
        .into_iter()
        .fold(0.0, f64::max);
    match (&old.curve, &new.curve) {
        (Curve::Circle(p, r), Curve::Circle(q, s)) => {
            let turn = length64(cross64(unit64(near(&p.axis)), unit64(near(&q.axis))));
            let shift = length64(near(&sub(&q.origin, &p.origin)));
            ends.max(shift + (s - r).abs().to_f64_nearest() + turn * r.to_f64_nearest())
        }
        // Two lines are furthest apart at an end.
        (Curve::Line(o, direction), Curve::Line(..)) => {
            let along = unit64(near(direction));
            [&new.start.point, &new.end.point]
                .map(|p| length64(cross64(near(&sub(p, o)), along)))
                .into_iter()
                .fold(ends, f64::max)
        }
        _ => ends,
    }
}

/// How far a face's surface moved, over all of the face. A flat's distance is
/// linear along it and an axis moves linearly along itself, so the ends of the
/// face bound both.
fn shift(body: &Body, wall: usize, new: &Fitted, face: &Face) -> f64 {
    let old = &body.walls[wall];
    let mut hull: Vec<V> = Vec::new();
    for edge in face.loops.iter().flat_map(|bound| &bound.edges) {
        if let Curve::Circle(p, r) | Curve::Ellipse(p, r, _) = &edge.curve {
            // A square round the circle.
            let (o, r) = (near(&p.origin), r.to_f64_nearest());
            let x = unit64(near(&p.ref_dir));
            let y = cross64(unit64(near(&p.axis)), x);
            for (u, v) in [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)] {
                hull.push(add64(add64(o, x, u * r), y, v * r));
            }
        }
        hull.extend(samples(edge));
    }
    let written = |i: usize| body.unknowns[old.at[i]].written.clone();
    let from: Option<Vec3> = match (written(0), written(1), written(2)) {
        (Some(x), Some(y), Some(z)) => Some([x, y, z]),
        _ => None,
    };
    // The change in the surface's own point, taken exactly where the file
    // writes one.
    let by = match &from {
        Some(from) => near(&sub(&new.o, from)),
        None => add64(near(&new.o), old.o, -1.0),
    };
    let a = unit64(near(&new.a));
    let turn = add64(a, old.a, -1.0);
    let grown = |index: Option<usize>, now: &Rational| {
        index
            .and_then(|i| body.unknowns[i].written.as_ref())
            .map_or(0.0, |then| (now - then).to_f64_nearest().abs())
    };
    let radius = grown(old.radius, &new.r);
    match old.kind {
        Kind::Flat => hull
            .iter()
            .map(|p| {
                let w = add64(*p, old.o, -1.0);
                (dot64(w, turn) - dot64(by, a)).abs()
            })
            .fold(0.0, f64::max),
        Kind::Ball => length64(by) + radius,
        Kind::Ring => {
            length64(by) + radius + grown(old.major, &new.big) + length64(turn) * (old.big + old.r)
        }
        Kind::Cylinder | Kind::Cone => {
            let slope = new.half.as_ref().map_or(0.0, |[_, sin]| {
                (libm::asin(sin.to_f64_nearest()) - old.angle).abs()
            });
            hull.iter()
                .map(|p| {
                    let h = dot64(add64(*p, old.o, -1.0), old.a);
                    let axis = add64(by, turn, h);
                    let across = add64(axis, a, -dot64(axis, a));
                    let along = if old.kind == Kind::Cone {
                        dot64(axis, a).abs()
                    } else {
                        0.0
                    };
                    length64(across) + along + radius + slope * h.abs() / libm::cos(old.angle)
                })
                .fold(0.0, f64::max)
        }
    }
}
