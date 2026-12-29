//! What a file nearly states about a solid's surfaces.
//!
//! Every edge says how its two surfaces meet: they touch, share an axis, or
//! cross along a line or a circle. Every corner of four or more says that they
//! have a common point. Each such relation is linear in positions and radii once
//! the directions are exact, and is read here as that.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Rational, Sign};

use super::directions::{
    Directions, Follows, V, add64, circle, cross64, dot64, frame, is_unit, length64, near, negated,
    scaled, sum, unit64,
};
use super::linear::{Condition, Lin, Need, Unknown};
use crate::exact::{cross, dot, is_zero};
use crate::{Curve, Face, OrientedEdge, Placement, Surface, Vec3};

/// Two normals this close, in radians, may be one: the surfaces may touch.
const SMOOTH: f64 = 2e-3;
/// How far a file may write two things apart that it means to be one, in
/// millimetres. A relation further off is not taken.
const STATED: f64 = 2e-5;
/// Surfaces this close to a relation that no edge states, in millimetres or
/// radians, have it: the file writes it to its last digits. The fit keeps it,
/// so that surfaces with no edge between them do not drift apart.
const HELD: f64 = 1e-9;
/// How far a written edge may lie from the line of contact of surfaces that
/// touch. Walls that cross at a slight angle have theirs further off.
const CONTACT: f64 = 1e-5;

/// The largest number a surface may have, in millimetres.
const FARTHEST: f64 = 1e9;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(in crate::build) enum Kind {
    Flat,
    Cylinder,
    Cone,
    Ball,
    Ring,
}

/// A surface as written, in binary64: its place, its axis or normal, its radius, a
/// ring's major radius and a cone's half angle. A cone's place is its apex.
pub(in crate::build) struct Written {
    pub kind: Kind,
    pub o: V,
    pub a: V,
    pub r: f64,
    pub big: f64,
    pub angle: f64,
}

impl Written {
    /// `None` for a surface with no such numbers, or with some past any part.
    pub(in crate::build) fn read(surface: &Surface) -> Option<Self> {
        let (kind, p, radius, major) = match surface {
            Surface::Plane(p) => (Kind::Flat, p, None, None),
            Surface::Cylinder(p, r) => (Kind::Cylinder, p, Some(r), None),
            Surface::Cone45(p, r) | Surface::Cone(p, r, _) => (Kind::Cone, p, Some(r), None),
            Surface::Sphere(p, r) => (Kind::Ball, p, Some(r), None),
            Surface::Torus(p, major, r) | Surface::TorusSheet(p, major, r) => {
                (Kind::Ring, p, Some(r), Some(major))
            }
            Surface::BSpline(_) | Surface::Retained(_) => return None,
        };
        let angle = match surface {
            Surface::Cone45(..) => std::f64::consts::FRAC_PI_4,
            Surface::Cone(_, _, half) => match &half.slope {
                Some(slope) => libm::atan(slope.to_f64_nearest()),
                None if half.degrees => half.value.to_f64_nearest().to_radians(),
                None => half.value.to_f64_nearest(),
            },
            _ => 0.0,
        };
        let r = radius.map_or(0.0, Rational::to_f64_nearest);
        let a = axis_of(p);
        // An axis of no length has no direction, and numbers past any part
        // overflow what is worked out from them.
        let sound = |value: f64| value.abs() < FARTHEST;
        let big = major.map_or(0.0, Rational::to_f64_nearest);
        if !(near(&p.origin).into_iter().chain(a).all(sound) && sound(r) && sound(big)) {
            return None;
        }
        let mut o = near(&p.origin);
        if kind == Kind::Cone {
            o = add64(o, a, -r / libm::tan(angle));
        }
        Some(Self {
            kind,
            o,
            a,
            r,
            big,
            angle,
        })
    }

    /// How far a point lies off the surface.
    pub(in crate::build) fn off(&self, p: V) -> f64 {
        let w = add64(p, self.o, -1.0);
        let h = dot64(w, self.a);
        let across = length64(add64(w, self.a, -h));
        match self.kind {
            Kind::Flat => h,
            Kind::Ball => length64(w) - self.r,
            Kind::Cylinder => across - self.r,
            Kind::Cone => across * libm::cos(self.angle) - h * libm::sin(self.angle),
            Kind::Ring => libm::hypot(across - self.big, h) - self.r,
        }
    }
}

/// One surface of the solid, which several faces may share.
pub(super) struct Wall {
    pub face: usize,
    /// The unknowns: a point of the surface's axis (a cone's apex, a flat's
    /// point), its radius and a ring's major radius.
    pub at: [usize; 3],
    pub radius: Option<usize>,
    pub major: Option<usize>,
    /// Its axis or normal. A ball has none.
    pub axis: Option<usize>,
    /// The cosine and sine of a cone's half angle.
    pub half: Option<[Rational; 2]>,
    pub written: Written,
}

impl std::ops::Deref for Wall {
    type Target = Written;
    fn deref(&self) -> &Written {
        &self.written
    }
}

impl Wall {
    /// The surface's outward normal at a point.
    pub fn normal(&self, p: V) -> Option<V> {
        if self.kind == Kind::Flat {
            return Some(self.a);
        }
        let w = add64(p, self.o, -1.0);
        if self.kind == Kind::Ball {
            return Some(unit64(w));
        }
        let across = add64(w, self.a, -dot64(w, self.a));
        if length64(across) < 1e-12 {
            return None;
        }
        let e = unit64(across);
        Some(match self.kind {
            Kind::Cone => add64(
                e.map(|v| v * libm::cos(self.angle)),
                self.a,
                -libm::sin(self.angle),
            ),
            Kind::Ring => unit64(add64(w, e, -self.big)),
            _ => e,
        })
    }

    /// The unit direction from the axis to a point.
    pub fn outward(&self, p: V) -> Option<V> {
        let w = add64(p, self.o, -1.0);
        let across = add64(w, self.a, -dot64(w, self.a));
        (length64(across) > 1e-9).then(|| unit64(across))
    }
}

/// A direction or its opposite.
#[derive(Clone, Copy, Debug)]
pub(super) struct Side {
    pub class: usize,
    pub same: bool,
}

/// How a fitted edge follows from its surfaces.
#[derive(Clone, Copy, Debug)]
pub(super) enum Form {
    /// Between its corners, if it is straight. Otherwise nothing gives it in
    /// rational numbers.
    Free,
    /// A circle about the axis of `on`, which its two surfaces share.
    Rim {
        on: usize,
        /// The wall whose axis the height is along.
        head: usize,
        radius: usize,
        height: usize,
    },
    /// A circle round the tube of a ring, in a plane through the ring's axis
    /// with this normal.
    Tube { ring: usize, turn: usize },
    /// A straight line of a cylinder or cone, on this side of its axis.
    Along { wall: usize, side: Side },
    /// A circle inside one surface that the file splits in two.
    Split { wall: usize },
}

pub(super) struct Joint<'f> {
    pub edge: &'f OrientedEdge,
    pub faces: [usize; 2],
    pub form: Form,
}

enum Relation {
    /// One surface the file writes twice.
    Same([usize; 2]),
    /// A ring's tube goes on as another surface with the same section.
    Pipe {
        ring: usize,
        next: usize,
        turn: usize,
    },
    /// Two surfaces about one axis that meet in a circle.
    Rim {
        walls: [usize; 2],
        head: usize,
        radius: usize,
        height: usize,
        /// Each surface's normal there, out from and along the axis.
        normals: [[f64; 2]; 2],
        smooth: bool,
        meet: [f64; 2],
    },
    /// A flat through a ring's centre or a cone's apex.
    Through { flat: usize, wall: usize },
    /// A cylinder touches a flat or another cylinder.
    Touch {
        wall: usize,
        other: usize,
        side: Side,
        outside: bool,
    },
    /// A cylinder crosses a flat or another cylinder along a line on this side
    /// of its axis.
    Cross {
        wall: usize,
        side: usize,
        other: usize,
        far: Option<usize>,
    },
    /// Two cylinders of one radius whose axes meet.
    Mitre([usize; 2]),
    /// A surface through a corner.
    Corner {
        wall: usize,
        point: [usize; 3],
        side: Option<Side>,
        turn: Option<Side>,
    },
}

pub(super) struct Body<'f> {
    pub faces: &'f [Face],
    pub walls: Vec<Wall>,
    /// The wall of each face.
    pub of: Vec<usize>,
    pub joints: BTreeMap<&'f str, Joint<'f>>,
    /// The walls at each written corner.
    pub corners: BTreeMap<&'f Vec3, BTreeSet<usize>>,
    pub directions: Directions,
    pub unknowns: Vec<Unknown>,
    relations: Vec<Relation>,
    /// Cylinders and what they touch or cross.
    links: Vec<[usize; 2]>,
    /// Walls that touch along an edge.
    pub touching: BTreeSet<[usize; 2]>,
    /// The side of a cylinder or cone a corner lies on.
    pub sides: BTreeMap<(&'f Vec3, usize), Side>,
    /// The plane of the tube circle a corner of a ring lies on.
    pub turns: BTreeMap<(&'f Vec3, usize), usize>,
    /// Corners that have unknowns of their own.
    pub points: BTreeMap<&'f Vec3, [usize; 3]>,
}

fn axis_of(p: &Placement) -> V {
    unit64(near(&p.axis))
}

/// Points along an edge, its ends first.
pub(super) fn samples(edge: &OrientedEdge) -> Vec<V> {
    let (start, end) = (near(&edge.start.point), near(&edge.end.point));
    let mut points = vec![start, end];
    let round = match &edge.curve {
        Curve::Circle(p, r) => Some((p, r.to_f64_nearest(), r.to_f64_nearest())),
        Curve::Ellipse(p, a, b) => Some((p, a.to_f64_nearest(), b.to_f64_nearest())),
        Curve::Line(..) => {
            points.push(add64(start, add64(end, start, -1.0), 0.5));
            None
        }
        _ => None,
    };
    if let Some((p, a, b)) = round {
        let (o, x) = (near(&p.origin), unit64(near(&p.ref_dir)));
        let y = cross64(axis_of(p), x);
        let turn = |p: V| {
            let w = add64(p, o, -1.0);
            libm::atan2(dot64(w, y) / b, dot64(w, x) / a)
        };
        let (mut from, mut to) = (turn(start), turn(end));
        if !edge.curve_same_sense {
            std::mem::swap(&mut from, &mut to);
        }
        if to <= from + 1e-9 {
            to += std::f64::consts::TAU;
        }
        for k in 1..4 {
            let t = from + (to - from) * f64::from(k) / 4.0;
            points.push(add64(add64(o, x, a * libm::cos(t)), y, b * libm::sin(t)));
        }
    }
    points
}

impl<'f> Body<'f> {
    /// The solid's surfaces, edges and corners. `None` when the fit has nothing
    /// to say about one of them, such as a spline.
    pub fn read(faces: &'f [Face]) -> Option<Self> {
        let mut body = Self {
            faces,
            walls: Vec::new(),
            of: Vec::new(),
            joints: BTreeMap::new(),
            corners: BTreeMap::new(),
            directions: Directions::default(),
            unknowns: Vec::new(),
            relations: Vec::new(),
            links: Vec::new(),
            touching: BTreeSet::new(),
            sides: BTreeMap::new(),
            turns: BTreeMap::new(),
            points: BTreeMap::new(),
        };
        let mut users: BTreeMap<&str, (&OrientedEdge, Vec<usize>)> = BTreeMap::new();
        for (index, face) in faces.iter().enumerate() {
            let known = body
                .walls
                .iter()
                .position(|wall| same_carrier(&faces[wall.face].surface, &face.surface));
            let wall = match known {
                Some(wall) => wall,
                None => body.wall(index)?,
            };
            body.of.push(wall);
            for edge in face.loops.iter().flat_map(|bound| &bound.edges) {
                if matches!(edge.curve, Curve::BSpline(_) | Curve::Retained(_)) {
                    return None;
                }
                users
                    .entry(&edge.edge)
                    .or_insert((edge, Vec::new()))
                    .1
                    .push(index);
            }
        }
        for (name, (edge, faces)) in users {
            let [a, b] = faces[..] else { return None };
            for p in [&edge.start.point, &edge.end.point] {
                body.corners
                    .entry(p)
                    .or_default()
                    .extend([body.of[a], body.of[b]]);
            }
            body.joints.insert(
                name,
                Joint {
                    edge,
                    faces: [a, b],
                    form: Form::Free,
                },
            );
        }
        body.relate();
        Some(body)
    }

    fn unknown(&mut self, written: Option<&Rational>, start: f64, wall: bool) -> usize {
        self.unknowns.push(Unknown {
            written: written.cloned(),
            start,
            wall,
        });
        self.unknowns.len() - 1
    }

    fn loose(&mut self, start: V) -> [usize; 3] {
        start.map(|value| self.unknown(None, value, false))
    }

    fn wall(&mut self, face: usize) -> Option<usize> {
        let surface = &self.faces[face].surface;
        let written = Written::read(surface)?;
        let (p, radius, major) = match surface {
            Surface::Plane(p) => (p, None, None),
            Surface::Cylinder(p, r) | Surface::Sphere(p, r) => (p, Some(r), None),
            Surface::Cone45(p, _) | Surface::Cone(p, ..) => (p, None, None),
            Surface::Torus(p, major, r) | Surface::TorusSheet(p, major, r) => {
                (p, Some(r), Some(major))
            }
            Surface::BSpline(_) | Surface::Retained(_) => return None,
        };
        let (kind, a, angle) = (written.kind, written.a, written.angle);
        let at = if kind == Kind::Cone {
            written.o.map(|value| self.unknown(None, value, true))
        } else {
            std::array::from_fn(|i| self.unknown(Some(&p.origin[i]), written.o[i], true))
        };
        let wall = Wall {
            face,
            at,
            radius: radius.map(|value| self.unknown(Some(value), written.r, true)),
            major: major.map(|value| self.unknown(Some(value), written.big, true)),
            axis: match kind {
                Kind::Flat => Some(self.directions.add(a, true)),
                Kind::Ball => None,
                _ => Some(self.directions.round(a)),
            },
            half: (kind == Kind::Cone).then(|| circle(libm::cos(angle), libm::sin(angle))),
            written,
        };
        self.walls.push(wall);
        Some(self.walls.len() - 1)
    }

    fn axis(&self, wall: usize) -> usize {
        self.walls[wall].axis.expect("a wall with an axis")
    }

    fn relate(&mut self) {
        let names: Vec<&'f str> = self.joints.keys().copied().collect();
        let mut crossings = Vec::new();
        let mut splits = Vec::new();
        for name in names {
            let joint = &self.joints[name];
            let (edge, faces) = (joint.edge, joint.faces);
            if faces[0] == faces[1] {
                continue;
            }
            let form = match self.join(edge, faces.map(|face| self.of[face])) {
                Found::Form(form) => form,
                Found::Crossing(wall, other) => {
                    crossings.push((name, edge, wall, other));
                    continue;
                }
                Found::Split(wall) => {
                    splits.push((name, edge, wall));
                    continue;
                }
            };
            self.joints.get_mut(name).expect("a joint").form = form;
        }
        self.cross(&crossings);
        for (name, edge, wall) in splits {
            let form = self.split(edge, wall);
            self.joints.get_mut(name).expect("a joint").form = form;
        }
        self.meet();
        self.directions.align(HELD);
        // A flat's distance from a ball's centre decides whether they touch.
        if self.walls.iter().any(|wall| wall.kind == Kind::Ball) {
            for wall in self.walls.iter().filter(|wall| wall.kind == Kind::Flat) {
                self.directions.measure(wall.axis.expect("a flat's normal"));
            }
        }
    }

    /// The relation an edge between two surfaces states.
    fn join(&mut self, edge: &'f OrientedEdge, [a, b]: [usize; 2]) -> Found {
        if a == b {
            return Found::Split(a);
        }
        let points = samples(edge);
        let reach = points
            .iter()
            .map(|p| length64(add64(*p, points[0], -1.0)))
            .fold(1.0, f64::max);
        let normals: Vec<(V, V)> = points
            .iter()
            .filter_map(|p| Some((self.walls[a].normal(*p)?, self.walls[b].normal(*p)?)))
            .collect();
        let smooth = normals
            .iter()
            .all(|(x, y)| length64(cross64(*x, *y)) < SMOOTH);
        if smooth {
            self.touching.insert([a.min(b), a.max(b)]);
        }
        if smooth && self.same(a, b, reach) {
            if let (Some(x), Some(y)) = (self.walls[a].axis, self.walls[b].axis) {
                self.directions.join(x, y);
            }
            self.walls[b].half = self.walls[a].half.clone();
            self.relations.push(Relation::Same([a, b]));
            return Found::Split(a);
        }
        Found::Form(match &edge.curve {
            Curve::Circle(p, r) => {
                let circle = (near(&p.origin), axis_of(p), r.to_f64_nearest());
                self.round(edge, [a, b], circle, points[0], reach, smooth)
            }
            Curve::Line(_, direction) => {
                let along = unit64(near(direction));
                return self.straight(edge, [a, b], along, points[0], reach, smooth);
            }
            Curve::Ellipse(..) => {
                let (x, y) = (&self.walls[a], &self.walls[b]);
                let square = cross64(x.a, y.a);
                if x.kind == Kind::Cylinder
                    && y.kind == Kind::Cylinder
                    && (x.r - y.r).abs() < STATED
                    && length64(square) > SMOOTH
                    && dot64(add64(y.o, x.o, -1.0), unit64(square)).abs() < STATED
                {
                    self.relations.push(Relation::Mitre([a, b]));
                }
                Form::Free
            }
            _ => Form::Free,
        })
    }

    /// Whether two walls are one surface, written twice.
    fn same(&self, a: usize, b: usize, reach: f64) -> bool {
        let (x, y) = (&self.walls[a], &self.walls[b]);
        if x.kind != y.kind {
            return false;
        }
        let apart = add64(y.o, x.o, -1.0);
        let parallel = length64(cross64(x.a, y.a)) * reach < STATED;
        let radii = (x.r - y.r).abs() < STATED && (x.big - y.big).abs() < STATED;
        match x.kind {
            Kind::Flat => parallel && dot64(apart, x.a).abs() < STATED,
            Kind::Cylinder => parallel && radii && length64(cross64(apart, x.a)) < STATED,
            Kind::Cone => {
                parallel
                    && dot64(x.a, y.a) > 0.0
                    && (x.angle - y.angle).abs() * reach < STATED
                    && length64(apart) < STATED
            }
            Kind::Ball => radii && length64(apart) < STATED,
            Kind::Ring => parallel && radii && length64(apart) < STATED,
        }
    }

    fn round(
        &mut self,
        edge: &'f OrientedEdge,
        walls: [usize; 2],
        (o, axis, r): (V, V, f64),
        start: V,
        reach: f64,
        smooth: bool,
    ) -> Form {
        let tube = |wall: &Wall| match wall.kind {
            Kind::Ring => dot64(wall.a, axis).abs() * reach < STATED && (r - wall.r).abs() < STATED,
            Kind::Cylinder => {
                length64(cross64(wall.a, axis)) * reach < STATED && (r - wall.r).abs() < STATED
            }
            Kind::Ball => (r - wall.r).abs() < STATED && length64(add64(wall.o, o, -1.0)) < STATED,
            _ => false,
        };
        let ring = walls
            .into_iter()
            .find(|&w| self.walls[w].kind == Kind::Ring);
        if let Some(ring) = ring
            && smooth
            && walls.iter().all(|&w| tube(&self.walls[w]))
        {
            let next = if walls[0] == ring { walls[1] } else { walls[0] };
            let turn = self.directions.add(axis, false);
            for wall in walls {
                match self.walls[wall].kind {
                    Kind::Cylinder => self.directions.join(self.axis(wall), turn),
                    Kind::Ring => self.directions.square(self.axis(wall), turn),
                    _ => {}
                }
            }
            for p in [&edge.start.point, &edge.end.point] {
                for wall in walls {
                    if self.walls[wall].kind == Kind::Ring {
                        self.turns.insert((p, wall), turn);
                    }
                }
            }
            self.relations.push(Relation::Pipe { ring, next, turn });
            return Form::Tube { ring, turn };
        }
        let about = |wall: &Wall| {
            let centred = length64(cross64(add64(wall.o, o, -1.0), axis)) < STATED * 5.0;
            match wall.kind {
                Kind::Ball => centred,
                Kind::Flat => length64(cross64(wall.a, axis)) * reach < STATED,
                _ => length64(cross64(wall.a, axis)) * reach < STATED && centred,
            }
        };
        if walls.iter().all(|&w| about(&self.walls[w])) {
            let Some(head) = walls.into_iter().find(|&w| self.walls[w].axis.is_some()) else {
                return Form::Free;
            };
            for wall in walls {
                if wall != head && self.walls[wall].axis.is_some() {
                    self.directions.join(self.axis(head), self.axis(wall));
                }
            }
            let up = self.walls[head].a;
            let across = add64(start, o, -1.0);
            let out = unit64(add64(across, up, -dot64(across, up)));
            let normals = walls.map(|wall| {
                let normal = self.walls[wall].normal(start).unwrap_or(up);
                [dot64(normal, out), dot64(normal, up)]
            });
            // Rims of surfaces that only nearly touch are crossings.
            let bend = walls
                .iter()
                .map(|&w| &self.walls[w])
                .filter(|w| matches!(w.kind, Kind::Ball | Kind::Ring))
                .map(|w| w.r)
                .fold(f64::INFINITY, f64::min);
            let slip = (normals[0][0] * normals[1][1] - normals[0][1] * normals[1][0]).abs();
            let smooth = smooth && bend.is_finite() && slip * bend < CONTACT * 10.0;
            let meet = [r, dot64(o, up)];
            let radius = self.unknown(None, meet[0], false);
            let height = self.unknown(None, meet[1], false);
            let on = walls
                .into_iter()
                .find(|&w| self.walls[w].kind != Kind::Flat)
                .unwrap_or(head);
            self.relations.push(Relation::Rim {
                walls,
                head,
                radius,
                height,
                normals,
                smooth,
                meet,
            });
            return Form::Rim {
                on,
                head,
                radius,
                height,
            };
        }
        let flat = walls
            .into_iter()
            .find(|&w| self.walls[w].kind == Kind::Flat);
        if let (Some(flat), Some(ring)) = (flat, ring) {
            let (f, t) = (&self.walls[flat], &self.walls[ring]);
            if dot64(f.a, t.a).abs() * reach < STATED
                && dot64(add64(t.o, f.o, -1.0), f.a).abs() < STATED
            {
                let turn = self.axis(flat);
                let tube = tube(t);
                self.directions.square(turn, self.axis(ring));
                self.relations.push(Relation::Through { flat, wall: ring });
                if tube {
                    for p in [&edge.start.point, &edge.end.point] {
                        self.turns.insert((p, ring), turn);
                    }
                    return Form::Tube { ring, turn };
                }
            }
        }
        Form::Free
    }

    fn straight(
        &mut self,
        edge: &'f OrientedEdge,
        walls: [usize; 2],
        along: V,
        start: V,
        reach: f64,
        smooth: bool,
    ) -> Found {
        let ends = [&edge.start.point, &edge.end.point];
        let kinds = walls.map(|w| self.walls[w].kind);
        let cylinders: Vec<usize> = walls
            .into_iter()
            .filter(|&w| self.walls[w].kind == Kind::Cylinder)
            .collect();
        let known = kinds
            .iter()
            .all(|kind| matches!(kind, Kind::Cylinder | Kind::Flat));
        if known
            && let Some(&wall) = cylinders.first()
            && cylinders
                .iter()
                .all(|&w| length64(cross64(self.walls[w].a, along)) * reach < STATED)
        {
            let other = if walls[0] == wall { walls[1] } else { walls[0] };
            let flat = self.walls[other].kind == Kind::Flat;
            if flat {
                self.directions.square(self.axis(wall), self.axis(other));
            } else {
                self.directions.join(self.axis(wall), self.axis(other));
            }
            self.links.push([wall, other]);
            let (x, y) = (&self.walls[wall], &self.walls[other]);
            let normal = x.outward(start).unwrap_or(x.a);
            // The line of contact lies toward the other surface. Walls that
            // cross at a slight angle have their edge away from it.
            let toward = if flat {
                y.a
            } else {
                let apart = add64(y.o, x.o, -1.0);
                let across = add64(apart, x.a, -dot64(apart, x.a));
                if length64(across) > 1e-6 {
                    unit64(across)
                } else {
                    normal
                }
            };
            if !smooth || length64(cross64(toward, normal)) * x.r > CONTACT {
                return Found::Crossing(wall, other);
            }
            let outside = flat || dot64(y.outward(start).unwrap_or(normal), normal) > 0.0;
            let side = if flat {
                Side {
                    class: self.axis(other),
                    same: dot64(y.a, normal) > 0.0,
                }
            } else {
                let class = self.directions.add(normal, false);
                self.directions.square(class, self.axis(wall));
                Side { class, same: true }
            };
            for p in ends {
                self.sides.insert((p, wall), side);
                if !flat {
                    let same = side.same == outside;
                    self.sides.insert((p, other), Side { same, ..side });
                }
            }
            self.relations.push(Relation::Touch {
                wall,
                other,
                side,
                outside,
            });
            return Found::Form(Form::Along { wall, side });
        }
        let cone = walls
            .into_iter()
            .find(|&w| self.walls[w].kind == Kind::Cone);
        let flat = walls
            .into_iter()
            .find(|&w| self.walls[w].kind == Kind::Flat);
        if let (Some(cone), Some(flat)) = (cone, flat) {
            let (c, f) = (&self.walls[cone], &self.walls[flat]);
            if dot64(add64(c.o, f.o, -1.0), f.a).abs() > STATED * 5.0 {
                return Found::Form(Form::Free);
            }
            let middle = add64(start, add64(near(ends[1]), start, -1.0), 0.5);
            let Some(out) = c.outward(middle) else {
                return Found::Form(Form::Free);
            };
            let (axis, normal) = (self.axis(cone), self.axis(flat));
            let class = if smooth {
                let same = dot64(f.a, out) > 0.0;
                let half = c.half.clone().expect("a cone");
                self.directions.lean(normal, axis, half);
                self.directions.follow(
                    out,
                    Follows::Touching {
                        flat: normal,
                        same,
                        cone: axis,
                    },
                )
            } else if dot64(f.a, c.a).abs() * reach < STATED {
                self.directions.square(normal, axis);
                let class = self.directions.follow(
                    out,
                    Follows::Turned {
                        from: normal,
                        about: axis,
                    },
                );
                self.directions.square(class, axis);
                class
            } else {
                self.relations.push(Relation::Through { flat, wall: cone });
                return Found::Form(Form::Free);
            };
            self.relations.push(Relation::Through { flat, wall: cone });
            let side = Side { class, same: true };
            for p in ends {
                self.sides.entry((p, cone)).or_insert(side);
            }
            return Found::Form(Form::Along { wall: cone, side });
        }
        Found::Form(Form::Free)
    }

    /// Walls that cross along lines: an exact direction from each axis to its
    /// line, so that the line is a rational one.
    fn cross(&mut self, crossings: &[(&'f str, &'f OrientedEdge, usize, usize)]) {
        let mut pairs: BTreeMap<[usize; 2], usize> = BTreeMap::new();
        for (_, _, wall, other) in crossings {
            *pairs.entry([*wall, *other]).or_default() += 1;
        }
        let mut centres: BTreeMap<[usize; 2], usize> = BTreeMap::new();
        for &(name, edge, wall, other) in crossings {
            let start = near(&edge.start.point);
            let (x, y) = (&self.walls[wall], &self.walls[other]);
            let Some(out) = x.outward(start) else {
                continue;
            };
            let axis = self.axis(wall);
            let ends = [&edge.start.point, &edge.end.point];
            let (class, far) = if y.kind == Kind::Flat {
                let follows = Follows::Turned {
                    from: self.axis(other),
                    about: axis,
                };
                (self.directions.follow(out, follows), None)
            } else {
                let Some(from_other) = y.outward(start) else {
                    continue;
                };
                if pairs[&[wall, other]] > 1 {
                    // Two lines of one pair are mirror images about the line of
                    // centres.
                    let apart = add64(y.o, x.o, -1.0);
                    let apart = add64(apart, x.a, -dot64(apart, x.a));
                    let toward = if length64(apart) > 1e-6 { apart } else { out };
                    let centre = match centres.get(&[wall, other]) {
                        Some(centre) => *centre,
                        None => {
                            let centre = self.directions.add(toward, false);
                            self.directions.square(centre, axis);
                            centres.insert([wall, other], centre);
                            centre
                        }
                    };
                    let follows = Follows::Turned {
                        from: centre,
                        about: axis,
                    };
                    (
                        self.directions.follow(out, follows),
                        Some(self.directions.follow(from_other, follows)),
                    )
                } else {
                    (
                        self.directions.add(out, false),
                        Some(self.directions.add(from_other, false)),
                    )
                }
            };
            self.directions.square(class, axis);
            if let Some(far) = far {
                self.directions.square(far, axis);
            }
            for p in ends {
                self.sides
                    .entry((p, wall))
                    .or_insert(Side { class, same: true });
                if let Some(class) = far {
                    self.sides
                        .entry((p, other))
                        .or_insert(Side { class, same: true });
                }
            }
            self.relations.push(Relation::Cross {
                wall,
                side: class,
                other,
                far,
            });
            self.joints.get_mut(name).expect("a joint").form = Form::Along {
                wall,
                side: Side { class, same: true },
            };
        }
    }

    /// An edge inside one surface that the file splits in two.
    fn split(&mut self, edge: &'f OrientedEdge, wall: usize) -> Form {
        let ends = [&edge.start.point, &edge.end.point];
        let surface = &self.walls[wall];
        match (&edge.curve, surface.kind) {
            (Curve::Line(..), Kind::Cylinder | Kind::Cone) => {
                let (start, end) = (near(ends[0]), near(ends[1]));
                let middle = add64(start, add64(end, start, -1.0), 0.5);
                let Some(out) = surface.outward(middle) else {
                    return Form::Free;
                };
                let held = ends
                    .iter()
                    .find_map(|p| self.sides.get(&(*p, wall)).copied());
                let side = held.unwrap_or_else(|| {
                    let class = self.directions.add(out, false);
                    self.directions.square(class, self.axis(wall));
                    Side { class, same: true }
                });
                for p in ends {
                    self.sides.entry((p, wall)).or_insert(side);
                }
                Form::Along { wall, side }
            }
            (Curve::Circle(p, _), Kind::Ring) => {
                let axis = axis_of(p);
                if dot64(axis, surface.a).abs() < SMOOTH {
                    let held = ends
                        .iter()
                        .find_map(|p| self.turns.get(&(*p, wall)).copied());
                    let turn = held.unwrap_or_else(|| {
                        let turn = self.directions.add(axis, false);
                        self.directions.square(turn, self.axis(wall));
                        turn
                    });
                    for p in ends {
                        self.turns.entry((p, wall)).or_insert(turn);
                    }
                    Form::Tube { ring: wall, turn }
                } else {
                    Form::Split { wall }
                }
            }
            (Curve::Circle(..), _) => Form::Split { wall },
            _ => Form::Free,
        }
    }

    /// A common point for the surfaces of every corner that three of them do
    /// not already fix: one where more meet, or where two touch that no edge
    /// joins, such as a round hole and the side of the square one it fits.
    fn meet(&mut self) {
        let corners: Vec<(&'f Vec3, Vec<usize>)> = self
            .corners
            .iter()
            .filter(|(_, walls)| walls.len() > 2)
            .map(|(p, walls)| (*p, walls.iter().copied().collect()))
            .collect();
        for (p, mut walls) in corners {
            let at = near(p);
            if walls.iter().any(|&w| self.walls[w].off(at).abs() > STATED) {
                continue;
            }
            let normals: Option<BTreeMap<usize, V>> = walls
                .iter()
                .map(|&w| Some((w, self.walls[w].normal(at)?)))
                .collect();
            let Some(normals) = normals else { continue };
            let touch = |(i, a): (usize, &usize)| {
                walls[i + 1..].iter().any(|b| {
                    length64(cross64(normals[a], normals[b])) < SMOOTH
                        && !self.touching.contains(&[*a.min(b), *a.max(b)])
                })
            };
            if walls.len() == 3 && !walls.iter().enumerate().any(touch) {
                continue;
            }
            walls.sort_by_key(|&w| match self.walls[w].kind {
                Kind::Flat => 0,
                Kind::Cylinder => 1,
                Kind::Cone => 2,
                Kind::Ball | Kind::Ring => 3,
            });
            let point = self.loose(at);
            self.points.insert(p, point);
            for &wall in &walls {
                let kind = self.walls[wall].kind;
                let normal = normals[&wall];
                // A surface that shares its normal here shares its direction.
                let shared = walls.iter().find_map(|&other| {
                    if other == wall || length64(cross64(normal, normals[&other])) > SMOOTH {
                        return None;
                    }
                    let same = dot64(normal, normals[&other]) > 0.0;
                    match self.walls[other].kind {
                        Kind::Flat => Some(Side {
                            class: self.axis(other),
                            same,
                        }),
                        Kind::Cylinder => self.sides.get(&(p, other)).map(|side| Side {
                            class: side.class,
                            same: side.same == same,
                        }),
                        _ => None,
                    }
                });
                let (side, turn) = match kind {
                    Kind::Flat => (None, None),
                    Kind::Cylinder | Kind::Cone => {
                        let side = match self.sides.get(&(p, wall)) {
                            Some(side) => *side,
                            None => {
                                let shared = shared.filter(|_| kind == Kind::Cylinder);
                                let out = self.walls[wall].outward(at).expect("off the axis");
                                let side = shared.unwrap_or_else(|| Side {
                                    class: self.directions.add(out, false),
                                    same: true,
                                });
                                self.sides.insert((p, wall), side);
                                side
                            }
                        };
                        self.directions.square(side.class, self.axis(wall));
                        (Some(side), None)
                    }
                    Kind::Ball | Kind::Ring => {
                        let side = shared.unwrap_or_else(|| Side {
                            class: self.directions.add(normal, false),
                            same: true,
                        });
                        let turn = (kind == Kind::Ring).then(|| {
                            let out = self.walls[wall].outward(at).expect("off the axis");
                            let across = cross64(self.walls[wall].a, out);
                            let held = self.turns.get(&(p, wall)).copied();
                            let class = held.unwrap_or_else(|| self.directions.add(across, false));
                            self.directions.square(class, self.axis(wall));
                            self.directions.square(class, side.class);
                            self.turns.insert((p, wall), class);
                            Side { class, same: true }
                        });
                        (Some(side), turn)
                    }
                };
                self.relations.push(Relation::Corner {
                    wall,
                    point,
                    side,
                    turn,
                });
            }
        }
    }

    fn at(&self, wall: usize) -> [Lin; 3] {
        self.walls[wall].at.map(Lin::unknown)
    }

    fn radius(&self, wall: usize) -> Lin {
        Lin::unknown(self.walls[wall].radius.expect("a radius"))
    }

    fn major(&self, wall: usize) -> Lin {
        Lin::unknown(self.walls[wall].major.expect("a ring"))
    }

    pub fn unit(&self, side: Side) -> Option<Vec3> {
        let exact = self.directions.unit(side.class)?;
        Some(if side.same { exact } else { negated(&exact) })
    }

    /// The direction from a ring's axis to the centre of a tube circle, in the
    /// plane with this normal.
    pub fn spoke(&self, ring: usize, turn: usize, toward: V) -> Option<Vec3> {
        let axis = self.directions.unit(self.axis(ring))?;
        let across = cross(&self.directions.unit(turn)?, &axis);
        let sign = dot64(near(&across), toward);
        Some(if sign > 0.0 { across } else { negated(&across) })
    }

    /// Every relation as conditions on the unknowns. One whose directions could
    /// not be made exact, or that the file is too far from, is left out.
    pub fn conditions(&self) -> Vec<Condition> {
        let start = |index: usize| self.unknowns[index].start;
        let mut all = Vec::new();
        for relation in &self.relations {
            let Some(rows) = self.rows(relation) else {
                continue;
            };
            if rows
                .iter()
                .all(|(_, row)| row.near(start).abs() < STATED * 5.0)
            {
                all.extend(
                    rows.into_iter()
                        .map(|(need, form)| Condition { need, form }),
                );
            }
        }
        all.extend(self.held().into_iter().map(|form| Condition {
            need: Need::Held,
            form,
        }));
        all
    }

    /// Relations no edge states but the file still holds: walls about one axis,
    /// flats in one plane, a flat through an axis or a centre, and a flat that
    /// touches a round wall.
    fn held(&self) -> Vec<Lin> {
        let start = |index: usize| self.unknowns[index].start;
        let mut rows = Vec::new();
        let mut keep = |row: Lin| {
            let near = row.near(start).abs() < HELD;
            if near {
                rows.push(row);
            }
            near
        };
        // The first of each group stands for the rest where only its plane or axis
        // counts.
        let mut flats: Vec<(usize, Vec3)> = Vec::new();
        let mut axes: Vec<(usize, Vec3)> = Vec::new();
        let mut round: Vec<(usize, Vec3)> = Vec::new();
        for (index, wall) in self.walls.iter().enumerate() {
            let Some(axis) = wall.axis.and_then(|class| self.directions.exact(class)) else {
                continue;
            };
            if matches!(wall.kind, Kind::Cylinder | Kind::Ring) {
                round.push((index, axis.clone()));
            }
            let group = if wall.kind == Kind::Flat {
                &mut flats
            } else {
                &mut axes
            };
            let mut known = false;
            for (first, direction) in group.iter() {
                if *direction != axis && *direction != negated(&axis) {
                    continue;
                }
                let other = &self.walls[*first];
                let apart = add64(wall.o, other.o, -1.0);
                let off = if wall.kind == Kind::Flat {
                    dot64(apart, wall.a).abs()
                } else {
                    length64(cross64(apart, wall.a))
                };
                if off > HELD {
                    continue;
                }
                let apart = minus(&self.at(index), &self.at(*first));
                if wall.kind == Kind::Flat {
                    keep(along(&axis, &apart));
                } else {
                    for row in across(&axis, &apart) {
                        keep(row);
                    }
                    if wall.kind == other.kind && wall.kind != Kind::Cone {
                        keep(self.radius(index).minus(&self.radius(*first)));
                    }
                }
                known = true;
                break;
            }
            if !known {
                group.push((index, axis));
            }
        }
        let one = Rational::one();
        let balls: Vec<usize> = (0..self.walls.len())
            .filter(|&w| self.walls[w].kind == Kind::Ball)
            .collect();
        for &index in &balls {
            let wall = &self.walls[index];
            for (first, axis) in &axes {
                let apart = add64(wall.o, self.walls[*first].o, -1.0);
                if length64(cross64(apart, self.walls[*first].a)) < HELD {
                    for row in across(axis, &minus(&self.at(index), &self.at(*first))) {
                        keep(row);
                    }
                    break;
                }
            }
        }
        for (flat, normal) in &flats {
            // Without a length of 1 nothing can be measured from it.
            let unit = is_unit(normal);
            let touch = |keep: &mut dyn FnMut(Lin) -> bool, level: Lin, reach: &Lin, off: f64| {
                if unit {
                    let away = if off > 0.0 { -&one } else { one.clone() };
                    keep(level.plus(reach, &away));
                }
            };
            let plane = &self.walls[*flat];
            let from = |wall: &Wall| dot64(add64(wall.o, plane.o, -1.0), plane.a);
            let level = |wall: usize| along(normal, &minus(&self.at(wall), &self.at(*flat)));
            for (wall, axis) in &axes {
                if from(&self.walls[*wall]).abs() < HELD && dot(normal, axis).is_zero() {
                    keep(level(*wall));
                }
            }
            for (wall, axis) in &round {
                let surface = &self.walls[*wall];
                let off = from(surface).abs();
                let ring = surface.kind == Kind::Ring;
                let (beside, above) = (surface.big + surface.r, surface.r);
                if (off - beside).abs() < HELD && dot(normal, axis).is_zero() {
                    let mut reach = self.radius(*wall);
                    if ring {
                        reach = reach.plus(&self.major(*wall), &one);
                    }
                    touch(&mut keep, level(*wall), &reach, from(surface));
                } else if ring && (off - above).abs() < HELD && is_zero(&cross(normal, axis)) {
                    touch(&mut keep, level(*wall), &self.radius(*wall), from(surface));
                }
            }
            for ball in &balls {
                let off = from(&self.walls[*ball]);
                if off.abs() < HELD {
                    keep(level(*ball));
                } else {
                    touch(&mut keep, level(*ball), &self.radius(*ball), off);
                }
            }
        }
        rows
    }

    #[allow(clippy::too_many_lines)]
    fn rows(&self, relation: &Relation) -> Option<Vec<(Need, Lin)>> {
        let always = |rows: Vec<Lin>| rows.into_iter().map(|row| (Need::Always, row)).collect();
        let one = Rational::one();
        Some(match relation {
            Relation::Same([a, b]) => {
                let apart = minus(&self.at(*b), &self.at(*a));
                let kind = self.walls[*a].kind;
                let mut rows = match kind {
                    Kind::Flat => vec![along(&self.directions.exact(self.axis(*a))?, &apart)],
                    Kind::Cylinder => across(&self.directions.exact(self.axis(*a))?, &apart),
                    _ => apart.to_vec(),
                };
                if !matches!(kind, Kind::Flat | Kind::Cone) {
                    rows.push(self.radius(*a).minus(&self.radius(*b)));
                }
                if kind == Kind::Ring {
                    rows.push(self.major(*a).minus(&self.major(*b)));
                }
                always(rows)
            }
            Relation::Pipe { ring, next, turn } => {
                let toward = |wall: usize| {
                    // The tube's centre, from the shared circle.
                    let w = add64(
                        self.pipe_centre(*ring, *next, *turn),
                        self.walls[wall].o,
                        -1.0,
                    );
                    self.spoke(wall, *turn, w)
                };
                let centre = |wall: usize| {
                    let spoke = toward(wall)?;
                    let at = self.at(wall);
                    Some(plus(&at, &self.major(wall), &spoke))
                };
                let here = centre(*ring)?;
                let mut rows = vec![self.radius(*ring).minus(&self.radius(*next))];
                match self.walls[*next].kind {
                    Kind::Ring => rows.extend(minus(&here, &centre(*next)?)),
                    Kind::Ball => rows.extend(minus(&here, &self.at(*next))),
                    _ => rows.extend(across(
                        &self.directions.exact(self.axis(*next))?,
                        &minus(&here, &self.at(*next)),
                    )),
                }
                always(rows)
            }
            Relation::Rim {
                walls,
                head,
                radius,
                height,
                normals,
                smooth,
                meet,
            } => {
                let axis = self.directions.exact(self.axis(*head))?;
                let mut rows = Vec::new();
                let about: Vec<usize> = walls
                    .iter()
                    .copied()
                    .filter(|&w| self.walls[w].kind != Kind::Flat)
                    .collect();
                if let [x, y] = about[..] {
                    rows.extend(
                        across(&axis, &minus(&self.at(y), &self.at(x)))
                            .into_iter()
                            .map(|row| (Need::Always, row)),
                    );
                }
                let Some(axis) = self.directions.unit(self.axis(*head)) else {
                    return Some(rows);
                };
                let shared = smooth
                    .then(|| self.shared(*walls, *head, normals[0]))
                    .flatten();
                let (rho, z) = (Lin::unknown(*radius), Lin::unknown(*height));
                let need = if *smooth {
                    Need::Always
                } else {
                    Need::IfItFits
                };
                for (wall, own) in walls.iter().zip(normals) {
                    let level = along(&axis, &self.at(*wall));
                    match self.walls[*wall].kind {
                        Kind::Flat => rows.push((need, z.clone().minus(&level))),
                        Kind::Cylinder => rows.push((need, rho.clone().minus(&self.radius(*wall)))),
                        Kind::Cone => {
                            let [cos, sin] = self.walls[*wall].half.as_ref()?;
                            let sin = if self.agrees(*wall, *head) {
                                sin.clone()
                            } else {
                                -sin
                            };
                            let row = Lin::constant(Rational::zero())
                                .plus(&rho, cos)
                                .plus(&z, &-&sin)
                                .plus(&level, &sin);
                            rows.push((need, row));
                        }
                        Kind::Ball | Kind::Ring => {
                            let ring = self.walls[*wall].kind == Kind::Ring;
                            let [out, up] =
                                shared.clone().unwrap_or_else(|| circle(own[0], own[1]));
                            let from = [
                                meet[0] - self.walls[*wall].big,
                                meet[1] - dot64(self.walls[*wall].o, self.walls[*head].a),
                            ];
                            let outside = from[0] * out.to_f64_nearest()
                                + from[1] * up.to_f64_nearest()
                                > 0.0;
                            let sign = if outside { -&one } else { one.clone() };
                            let r = self.radius(*wall);
                            let mut row = rho.clone().plus(&r, &(&out * &sign));
                            if ring {
                                row = row.minus(&self.major(*wall));
                            }
                            rows.push((need, row));
                            rows.push((need, z.clone().minus(&level).plus(&r, &(&up * &sign))));
                        }
                    }
                }
                rows
            }
            Relation::Through { flat, wall } => {
                let normal = self.directions.exact(self.axis(*flat))?;
                always(vec![along(
                    &normal,
                    &minus(&self.at(*wall), &self.at(*flat)),
                )])
            }
            Relation::Touch {
                wall,
                other,
                side,
                outside,
            } => {
                let out = self.unit(*side)?;
                if self.walls[*other].kind == Kind::Flat {
                    let row = along(&out, &minus(&self.at(*wall), &self.at(*other)));
                    return Some(vec![(Need::Always, row.plus(&self.radius(*wall), &one))]);
                }
                let sign = if *outside { -&one } else { one.clone() };
                let apart = minus(&self.at(*other), &self.at(*wall));
                let gap = self.radius(*wall).plus(&self.radius(*other), &sign);
                let axis = self.directions.exact(self.axis(*wall))?;
                always(across(&axis, &plus(&apart, &gap, &negated(&out))))
            }
            Relation::Cross {
                wall,
                side,
                other,
                far,
            } => {
                let out = self.directions.unit(*side)?;
                let line = plus(&self.at(*wall), &self.radius(*wall), &out);
                let rows = match far {
                    None => {
                        let normal = self.directions.exact(self.axis(*other))?;
                        vec![along(&normal, &minus(&line, &self.at(*other)))]
                    }
                    Some(far) => {
                        let far = self.directions.unit(*far)?;
                        let there = plus(&self.at(*other), &self.radius(*other), &far);
                        let axis = self.directions.exact(self.axis(*wall))?;
                        across(&axis, &minus(&line, &there))
                    }
                };
                rows.into_iter().map(|row| (Need::IfItFits, row)).collect()
            }
            Relation::Mitre([a, b]) => {
                let [x, y] = [*a, *b].map(|wall| self.directions.exact(self.axis(wall)));
                let square = cross(&x?, &y?);
                always(vec![
                    self.radius(*a).minus(&self.radius(*b)),
                    along(&square, &minus(&self.at(*b), &self.at(*a))),
                ])
            }
            Relation::Corner {
                wall,
                point,
                side,
                turn,
            } => {
                let apart = minus(&point.map(Lin::unknown), &self.at(*wall));
                let surface = &self.walls[*wall];
                always(match (surface.kind, side) {
                    (Kind::Flat, _) => {
                        vec![along(&self.directions.exact(self.axis(*wall))?, &apart)]
                    }
                    (Kind::Cylinder, Some(side)) => {
                        let out = negated(&self.unit(*side)?);
                        let axis = self.directions.exact(self.axis(*wall))?;
                        across(&axis, &plus(&apart, &self.radius(*wall), &out))
                    }
                    (Kind::Cone, Some(side)) => {
                        let axis = self.directions.unit(self.axis(*wall))?;
                        generator(&axis, &self.unit(*side)?, surface.half.as_ref()?)
                            .map(|normal| along(&normal, &apart))
                            .to_vec()
                    }
                    (Kind::Ball, Some(side)) => {
                        plus(&apart, &self.radius(*wall), &negated(&self.unit(*side)?)).to_vec()
                    }
                    (Kind::Ring, Some(side)) => {
                        let start = point.map(|index| self.unknowns[index].start);
                        let toward = surface.outward(start)?;
                        let spoke = self.spoke(*wall, turn.as_ref()?.class, toward)?;
                        let tube = plus(&apart, &self.major(*wall), &negated(&spoke));
                        plus(&tube, &self.radius(*wall), &negated(&self.unit(*side)?)).to_vec()
                    }
                    _ => return None,
                })
            }
        })
    }

    fn agrees(&self, wall: usize, head: usize) -> bool {
        dot64(self.walls[wall].a, self.walls[head].a) > 0.0
    }

    /// Roughly where the circle that a ring shares with the next surface is
    /// centred.
    fn pipe_centre(&self, ring: usize, next: usize, turn: usize) -> V {
        self.joints
            .values()
            .find(|joint| {
                let walls = joint.faces.map(|face| self.of[face]);
                (walls == [ring, next] || walls == [next, ring])
                    && matches!(joint.form, Form::Tube { turn: other, .. } if other == turn)
            })
            .and_then(|joint| match &joint.edge.curve {
                Curve::Circle(p, _) => Some(near(&p.origin)),
                _ => None,
            })
            .unwrap_or(self.walls[ring].o)
    }

    /// The normal two surfaces share where they touch along a circle, out from
    /// and along the axis. A flat, cylinder or cone fixes it.
    fn shared(&self, walls: [usize; 2], head: usize, near: [f64; 2]) -> Option<[Rational; 2]> {
        let signed = |value: Rational, by: f64| if by < 0.0 { -value } else { value };
        for wall in walls {
            let surface = &self.walls[wall];
            match surface.kind {
                Kind::Flat => return Some([Rational::zero(), signed(Rational::one(), near[1])]),
                Kind::Cylinder => {
                    return Some([signed(Rational::one(), near[0]), Rational::zero()]);
                }
                Kind::Cone => {
                    let [cos, sin] = surface.half.clone()?;
                    let up = if self.agrees(wall, head) { -sin } else { sin };
                    let along = cos.to_f64_nearest() * near[0] + up.to_f64_nearest() * near[1];
                    return Some([signed(cos, along), signed(up, along)]);
                }
                Kind::Ball | Kind::Ring => {}
            }
        }
        Some(circle(near[0], near[1]))
    }

    /// Choices of cylinders along each chain to give short centres, so that the
    /// numbers do not grow from one arc to the next.
    pub fn pins(&self) -> Vec<Vec<usize>> {
        let mut beside: BTreeMap<usize, BTreeSet<usize>> = BTreeMap::new();
        for [a, b] in &self.links {
            beside.entry(*a).or_default().insert(*b);
            beside.entry(*b).or_default().insert(*a);
        }
        let mut order: Vec<usize> = beside.keys().copied().collect();
        order.sort_by_key(|wall| beside[wall].len());
        let mut depth: BTreeMap<usize, usize> = BTreeMap::new();
        for first in order {
            if depth.contains_key(&first) {
                continue;
            }
            depth.insert(first, 0);
            let mut next = std::collections::VecDeque::from([first]);
            while let Some(wall) = next.pop_front() {
                let deeper = depth[&wall] + 1;
                for &other in &beside[&wall] {
                    if let std::collections::btree_map::Entry::Vacant(free) = depth.entry(other) {
                        free.insert(deeper);
                        next.push_back(other);
                    }
                }
            }
        }
        [4, 3, 2]
            .into_iter()
            .map(|every| {
                depth
                    .iter()
                    .filter(|(wall, depth)| {
                        self.walls[**wall].kind == Kind::Cylinder && *depth % every == 2 % every
                    })
                    .flat_map(|(wall, _)| self.walls[*wall].at)
                    .collect()
            })
            .collect()
    }
}

/// What an edge turns out to be.
enum Found {
    Form(Form),
    /// A cylinder crosses another surface along the edge.
    Crossing(usize, usize),
    /// The edge lies inside this one surface.
    Split(usize),
}

/// Whether two faces are written on the very same surface.
fn same_carrier(a: &Surface, b: &Surface) -> bool {
    let placed = |a: &Placement, b: &Placement| a.origin == b.origin && a.axis == b.axis;
    match (a, b) {
        (Surface::Plane(a), Surface::Plane(b)) => placed(a, b),
        (Surface::Cylinder(a, r), Surface::Cylinder(b, s))
        | (Surface::Cone45(a, r), Surface::Cone45(b, s)) => placed(a, b) && r == s,
        (Surface::Sphere(a, r), Surface::Sphere(b, s)) => a.origin == b.origin && r == s,
        (Surface::Cone(a, r, x), Surface::Cone(b, s, y)) => placed(a, b) && r == s && x == y,
        (Surface::Torus(a, m, r), Surface::Torus(b, n, s))
        | (Surface::TorusSheet(a, m, r), Surface::TorusSheet(b, n, s)) => {
            placed(a, b) && m == n && r == s
        }
        _ => false,
    }
}

/// The normals of two planes through a cone's straight line on one side: one
/// through the axis, one touching the cone.
pub(super) fn generator(axis: &Vec3, out: &Vec3, [cos, sin]: &[Rational; 2]) -> [Vec3; 2] {
    [
        cross(out, axis),
        sum(&scaled(out, cos), &scaled(axis, &-sin)),
    ]
}

fn along(direction: &Vec3, of: &[Lin; 3]) -> Lin {
    direction
        .iter()
        .zip(of)
        .fold(Lin::constant(Rational::zero()), |sum, (by, lin)| {
            sum.plus(lin, by)
        })
}

/// The parts of a vector of forms square to a direction.
fn across(direction: &Vec3, of: &[Lin; 3]) -> Vec<Lin> {
    frame(direction)
        .iter()
        .map(|side| along(side, of))
        .collect()
}

fn minus(a: &[Lin; 3], b: &[Lin; 3]) -> [Lin; 3] {
    std::array::from_fn(|i| a[i].clone().minus(&b[i]))
}

/// A point moved by a length along a direction.
fn plus(a: &[Lin; 3], length: &Lin, direction: &Vec3) -> [Lin; 3] {
    std::array::from_fn(|i| a[i].clone().plus(length, &direction[i]))
}

/// Whether an exact number is negative.
pub(super) fn below(value: &Rational) -> bool {
    value.sign() == Sign::Negative
}
