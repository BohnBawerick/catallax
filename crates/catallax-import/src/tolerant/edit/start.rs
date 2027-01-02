//! Where a hole starts: how far its tool goes above the placement point.
//!
//! A hole starts on a face and goes one way. Its tool has to clear the lip of
//! that face, the material of a slanted or curved start face that rises above
//! the placement point within the tool's mouth. What stands in front of the
//! face is no part of the hole (docs/RECIPE.md section 4.3).
//!
//! The start face is the one the placement point lies on or, for a point
//! inside the material, the first one met on the way back out. Above the
//! point, the tool takes what lies behind that face and nothing else. Where
//! nothing stands in front of the face, a tool that goes on past the body
//! makes the same cut, and that simpler tool is used.

use catallax_numbers::{Decider, Refusal};
use catallax_recipe::Origin;

use std::sync::Arc;

use super::EditSolid;
use super::boolean::{self, Kind};
use super::drill::{self, DrillBand};
use super::geom::{
    Bounds, Curve, Frame, Map, Surface, V, add, along, cross, dist, dot, mul, norm, sub, unit,
};
use super::solid::{Edge, Face, Place, Read, Solid, Use, Vertex, rays, refuse};

/// Closer than this, in millimetres, a place is on a face.
const ON: f64 = 1e-6;

/// Faces this near one place, in millimetres, meet there: a place is written to
/// three or four decimals.
const NEAR: f64 = 1e-3;

/// The least room, in millimetres, for a tool to start in the open: a height a
/// face is bounded by may be higher than the face.
const ROOM: f64 = 1e-3;

/// How far the tool of a hole goes above its placement point.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum HoleStart {
    /// Nothing stands in front of the start face, so the tool may go on past
    /// the body.
    Beyond,
    /// To this height, which is in open space between the lip and what stands
    /// in front, or the placement point's own where there is no lip.
    Height(f64),
    /// To this plane, the start face's own, which is square to the axis.
    Flush {
        /// A point of the plane.
        point: [f64; 3],
        /// Its outward unit normal.
        normal: [f64; 3],
    },
    /// Above the placement point, only what lies behind this plane, which
    /// leans.
    Behind {
        /// A point of the plane.
        point: [f64; 3],
        /// Its outward unit normal.
        normal: [f64; 3],
    },
}

/// The round column in front of a placement point.
struct Column {
    p: V,
    /// The drilling direction.
    w: V,
    r: f64,
}

impl Column {
    /// How far a place is above the placement point, against the drilling.
    fn height(&self, q: V) -> f64 {
        -dot(sub(q, self.p), self.w)
    }

    fn aside(&self, q: V) -> f64 {
        let d = sub(q, self.p);
        norm(along(d, self.w, -dot(d, self.w)))
    }

    /// The least and greatest height a face can have in the column. `None`
    /// where it cannot reach the column. The range may be too wide, and never
    /// too narrow.
    fn heights(&self, read: &Read, face: usize) -> Option<[f64; 2]> {
        let bounds = &read.boxes[face];
        let middle = mul(add(bounds.low, bounds.high), 0.5);
        if self.aside(middle) > self.r + 0.5 * bounds.size() + ON {
            return None;
        }
        let mut range = [f64::INFINITY, f64::NEG_INFINITY];
        let mut take = |h: f64, room: f64| {
            range = [range[0].min(h - room), range[1].max(h + room)];
        };
        match &*read.solid.faces[face].surface {
            Surface::Plane(f) => {
                let lean = dot(f.z, self.w);
                let slope = (1.0 - lean * lean).max(0.0).sqrt();
                let from = dot(sub(f.o, self.p), f.z);
                if lean.abs() < 1e-9 {
                    if from.abs() > self.r + ON {
                        return None;
                    }
                } else {
                    // Where the plane is over the mouth.
                    take(-from / lean, self.r * slope / lean.abs() + 1e-9);
                }
                // A flat face lies in the hull of its boundary.
                let mut own = [f64::INFINITY, f64::NEG_INFINITY];
                for u in read.solid.faces[face].loops.iter().flatten() {
                    let chords = &read.chords[u.edge];
                    let room = if chords.p.len() > 2 { chords.sag } else { 1e-9 };
                    for q in &chords.p {
                        let h = self.height(*q);
                        own = [own[0].min(h - room), own[1].max(h + room)];
                    }
                }
                range = if range[0] > range[1] {
                    own
                } else {
                    [range[0].max(own[0]), range[1].min(own[1])]
                };
                return (range[0] <= range[1]).then_some(range);
            }
            Surface::Cylinder { f, r } if dot(f.z, self.w).abs() > 1.0 - 1e-12 => {
                let aside = self.aside(f.o);
                if aside + self.r < r - ON || aside - self.r > r + ON {
                    return None;
                }
            }
            _ => {}
        }
        for q in bounds.corners() {
            take(self.height(q), 1e-9);
        }
        Some(range)
    }
}

/// A plane, by a point and its outward normal.
type Side = (V, V);

/// What a hole starts on.
enum Start {
    Flat(Side),
    /// Its number in the solid.
    Curved(usize),
    /// Several that do not share a plane, as at a drill centred on an edge.
    Several(Vec<usize>),
    /// The placement point is in open space.
    None,
}

fn entered(read: &Read, face: usize, q: V, w: V) -> bool {
    dot(read.normal(face, q), w) < -1e-6
}

fn reaches(read: &Read, face: usize, q: V) -> bool {
    let f = &read.solid.faces[face];
    f.surface.foot(q, None).signed.abs() <= NEAR + f.tol
}

/// One start face from faces that may share a surface.
fn one(read: &Read, faces: &[usize], q: V) -> Start {
    let Some(&first) = faces.first() else {
        return Start::None;
    };
    let side = |face: usize| {
        let f = read.solid.faces[face].surface.plane_frame()?;
        Some((f.o, read.normal(face, q)))
    };
    let Some((point, normal)) = side(first) else {
        return if faces.len() == 1 {
            Start::Curved(first)
        } else {
            Start::Several(faces.to_vec())
        };
    };
    let together = faces.iter().all(|face| {
        side(*face).is_some_and(|(o, n)| {
            dist(n, normal) < 1e-9 && dot(sub(o, point), normal).abs() <= 2.0 * ON
        })
    });
    if together {
        Start::Flat((point, normal))
    } else {
        Start::Several(faces.to_vec())
    }
}

/// A place where the hole's axis crosses a face that the hole can enter.
struct Crossing {
    /// How far it is above the placement point.
    height: f64,
    at: V,
    face: usize,
}

/// The start face of a hole ([`HoleStart`]): of the faces that the axis
/// crosses, in the face or in an opening of it, and that the hole can enter
/// there, the nearest to the placement point.
///
/// A placement point is a number somebody wrote. On a slanted face written to
/// four decimals it is a little above the face or a little under it, and the
/// hole is the same one. So the rule asks for the nearest face and never
/// whether the point is on one.
///
/// A face above the point counts only where the material the tool starts in
/// goes up to it without a break: from a point inside the material the first
/// face on the way out, and from a point in the mouth of an older bore the face
/// that the material round the bore ends at. A roof over the point does not.
fn start_face(read: &Read, column: &Column, dec: &mut Decider) -> Result<Start, Refusal> {
    let Column { p, w, r } = *column;
    let up = mul(w, -1.0);
    // Where the axis runs along a wall, a line just inside it tells of the
    // material.
    let wall = (0..read.solid.faces.len()).find(|face| {
        read.boxes[*face].grown(NEAR).holds(p)
            && read.solid.faces[*face].surface.foot(p, None).signed.abs() <= ON
            && read.beside(*face, p, ON) != Place::Out
            && dot(read.normal(*face, p), w).abs() <= 1e-6
    });
    let inner = wall.map_or(p, |face| along(p, read.normal(face, p), -1e-3 * r));
    let far = 1.0 + read.bounds.size() + read.bounds.away(p);
    let path = Curve::Line { o: p, d: up };
    let mut found: Vec<(Crossing, bool)> = Vec::new();
    for face in 0..read.solid.faces.len() {
        if column.heights(read, face).is_none() {
            continue;
        }
        let surface = &read.solid.faces[face].surface;
        for hit in super::roots::crossings(&path, [-far, far], surface, ON, dec)? {
            let at = path.point(hit.t);
            if !entered(read, face, at, w) {
                continue;
            }
            let inside = read.beside(face, at, NEAR) != Place::Out;
            if inside || surrounds(read, face, at, column) {
                let height = hit.t;
                found.push((Crossing { height, at, face }, inside));
            }
        }
    }
    read.charge(dec)?;
    found.sort_by(|a, b| a.0.height.abs().total_cmp(&b.0.height.abs()));
    let near = |(crossing, _): &(Crossing, bool)| crossing.height.abs() <= NEAR;
    let held = !found.first().is_some_and(near) && read.contains(inner, dec)?;
    for (crossing, inside) in &found {
        let starts = if crossing.height.abs() <= NEAR {
            true
        } else if held {
            // Out of the material on the way back, and not into what comes
            // after it.
            *inside && crossing.height > 0.0 && !broken(read, inner, up, crossing.height, dec)?
        } else if crossing.height > 0.0 {
            !*inside && rises_to(read, crossing, column, dec)?
        } else {
            true
        };
        if !starts {
            continue;
        }
        // Every face the hole can enter at this place starts it, as the two
        // sides of a groove do.
        let here: Vec<usize> = (0..read.solid.faces.len())
            .filter(|face| {
                read.boxes[*face].grown(NEAR).holds(crossing.at)
                    && reaches(read, *face, crossing.at)
                    && read.beside(*face, crossing.at, NEAR) != Place::Out
                    && entered(read, *face, crossing.at, w)
            })
            .chain([crossing.face])
            .collect::<std::collections::BTreeSet<_>>()
            .into_iter()
            .collect();
        return Ok(one(read, &here, crossing.at));
    }
    Ok(Start::None)
}

/// The directions round the axis that are asked, and how far out.
fn round_about(column: &Column) -> impl Iterator<Item = (usize, V)> {
    let f = Frame::new(column.p, column.w, None).expect("a unit axis");
    let r = column.r;
    (0..AROUND).flat_map(move |k| {
        let (sin, cos) = libm::sincos(std::f64::consts::TAU * (k as f64 + 0.31) / AROUND as f64);
        [0.35, 0.7, 0.985].map(|share| (k, f.vector([share * r * cos, share * r * sin, 0.0])))
    })
}

/// How many directions round the axis are asked.
const AROUND: usize = 16;

/// Whether a face lies round a place of its surface that it does not hold, so
/// that the place is in an opening of it: seen from there within the mouth, it
/// leaves no gap of half a turn.
fn surrounds(read: &Read, face: usize, at: V, column: &Column) -> bool {
    let surface = &read.solid.faces[face].surface;
    let mut seen = [false; AROUND];
    for (k, aside) in round_about(column) {
        if !seen[k] {
            let q = add(at, aside);
            // The place of the surface over or under that one.
            let foot = surface.foot(q, None);
            let lean = dot(foot.normal, column.w);
            if lean.abs() > 1e-6 {
                let on = surface.point(
                    surface
                        .foot(along(q, column.w, -foot.signed / lean), None)
                        .uv,
                );
                seen[k] = read.place(face, on, ON) != Place::Out;
            }
        }
    }
    (0..AROUND).all(|k| (0..AROUND / 2).any(|i| seen[(k + i) % AROUND]))
}

/// Whether a line leaves the material before a height.
fn broken(read: &Read, p: V, up: V, height: f64, dec: &mut Decider) -> Result<bool, Refusal> {
    // A line that meets an edge tells nothing, and one beside it does.
    let aside = rays().filter_map(|d| unit(along(d, up, -dot(d, up))));
    for from in std::iter::once(p).chain(aside.map(|d| along(p, d, 1e-4))) {
        if let Some(passes) = read.passes(from, up, 1e-9, dec)? {
            return Ok(passes
                .first()
                .is_some_and(|pass| pass.t < height - 2.0 * NEAR));
        }
    }
    Ok(true)
}

/// Whether the material beside an opening goes up to the opening's face from
/// the level of the placement point, on any line within the mouth.
fn rises_to(
    read: &Read,
    crossing: &Crossing,
    column: &Column,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let up = mul(column.w, -1.0);
    for (_, aside) in round_about(column) {
        let from = add(column.p, aside);
        if let Some(passes) = read.passes(from, up, 0.0, dec)?
            && let Some(first) = passes.first()
            && first.face == crossing.face
            && first.lean > 0.0
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The least height above the placement point at which something of the body
/// may stand in front of its start face's plane over the mouth: endless where
/// nothing does.
fn front_from(read: &Read, column: &Column, (point, normal): Side) -> f64 {
    let front = |q: V| dot(sub(q, point), normal) > ON;
    let ahead = |face: usize| {
        if read.solid.faces[face].surface.plane_frame().is_some() {
            let mut uses = read.solid.faces[face].loops.iter().flatten();
            uses.any(|u| read.chords[u.edge].p.iter().any(|q| front(*q)))
        } else {
            read.boxes[face].corners().iter().any(|q| front(*q))
        }
    };
    (0..read.solid.faces.len())
        .filter_map(|face| Some((face, column.heights(read, face)?)))
        .filter(|(face, [_, high])| *high > ON && ahead(*face))
        .fold(f64::INFINITY, |least, (_, [low, _])| least.min(low))
}

/// A height in the open space between two, where there is room for one.
fn between(top: f64, front: f64) -> Option<HoleStart> {
    (front - top > ROOM).then_some(HoleStart::Height(0.5 * (top + front)))
}

pub(crate) fn find(
    solid: &Solid,
    p: V,
    w: V,
    r: f64,
    dec: &mut Decider,
) -> Result<HoleStart, Refusal> {
    let Some(w) = unit(w) else {
        return Err(refuse(
            "hole.zero-direction",
            "drilling direction must not be zero",
        ));
    };
    let read = Read::new(solid, dec)?;
    let column = Column { p, w, r };
    let above = |face: usize| column.heights(&read, face).is_some_and(|h| h[1] > ON);
    if !(0..solid.faces.len()).any(above) {
        return Ok(HoleStart::Beyond);
    }
    match start_face(&read, &column, dec)? {
        Start::None => {
            let low = |face: usize| column.heights(&read, face).filter(|h| h[1] > ON);
            let front = (0..solid.faces.len())
                .filter_map(low)
                .fold(f64::INFINITY, |least, [low, _]| least.min(low));
            Ok(between(0.0, front).unwrap_or(HoleStart::Height(0.0)))
        }
        Start::Flat((point, normal)) => {
            let front = front_from(&read, &column, (point, normal));
            if front == f64::INFINITY {
                return Ok(HoleStart::Beyond);
            }
            // The highest place of the plane over the mouth.
            let lean = dot(normal, w);
            let lip = r * (1.0 - lean * lean).max(0.0).sqrt() / -lean;
            let level = dot(sub(p, point), normal) / lean;
            let top = level + lip;
            // A tool that starts in the open touches nothing where it starts.
            Ok(between(top.max(0.0), front).unwrap_or(if top <= 0.0 {
                // The face is below the tool's start all over the mouth.
                HoleStart::Height(0.0)
            } else if lip <= 1e-9 {
                HoleStart::Flush { point, normal }
            } else {
                HoleStart::Behind { point, normal }
            }))
        }
        Start::Curved(start) => in_front(&read, &column, &[start], dec),
        Start::Several(starts) => in_front(&read, &column, &starts, dec),
    }
}

/// The height between the lip of a start face that is not one plane and what
/// stands in front of it. The material over the mouth is cut out as a body:
/// its pieces that reach down to the placement point are the lip, and the
/// others stand in front.
fn in_front(
    read: &Read,
    column: &Column,
    starts: &[usize],
    dec: &mut Decider,
) -> Result<HoleStart, Refusal> {
    let Column { p, w, r } = *column;
    let far = read
        .bounds
        .corners()
        .iter()
        .fold(1.0, |far: f64, q| far.max(column.height(*q) + 1.0));
    let band = DrillBand {
        depth: [-far, 0.0],
        radius: [r, r],
        wall: Vec::new(),
        end: Vec::new(),
    };
    let tool = drill::solid(p, w, &[band]).expect("a band with a length");
    let over = match boolean::boolean(read.solid, &tool, Kind::Intersect, dec) {
        Ok(over) => over,
        Err(refusal) if refusal.code == "tolerant.empty" => return Ok(HoleStart::Beyond),
        Err(refusal) => return Err(refusal),
    };
    // With the axis upright, a face's box gives its heights.
    let f = Frame::new(p, mul(w, -1.0), None).expect("a unit axis");
    let rows = [f.x, f.y, f.z];
    let upright = Map {
        rows,
        shift: mul(rows.map(|row| dot(row, p)), -1.0),
    };
    let over = over.placed(&upright);
    let over = Read::new(&over, dec)?;
    let mut lip = Vec::new();
    let mut front = f64::INFINITY;
    let mut top = 0.0f64;
    for piece in over.solid.shells() {
        let mut held = Bounds::EMPTY;
        for face in &piece {
            held.join(&over.boxes[*face]);
        }
        if held.low[2] <= ON {
            top = top.max(held.high[2]);
            lip.extend(piece);
        } else {
            front = front.min(held.low[2]);
        }
    }
    // The faces that end the lip: the start faces, and those that go on from
    // them over a smooth or an outward edge. A wall that stands on the start
    // face goes on over an inward one.
    let start = |face: usize, q: V| {
        let normal = f.vector(over.normal(face, q));
        let q = f.point(q);
        starts.iter().any(|own| {
            read.solid.faces[*own].surface.foot(q, None).signed.abs() <= 1e-5
                && dot(read.normal(*own, q), normal) > 0.0
        })
    };
    let up = |face: usize, q: V| over.normal(face, q)[2] > 1e-6;
    let inside = |face: usize| over.points_in(face).first().copied();
    let mut known: Vec<usize> = lip
        .iter()
        .copied()
        .filter(|face| inside(*face).is_some_and(|q| up(*face, q) && start(*face, q)))
        .collect();
    if known.is_empty() && !lip.is_empty() {
        // Only walls beside the mouth rise from here: there is no lip.
        return Ok(HoleStart::Height(0.0));
    }
    let mut next = 0;
    while let Some(&face) = known.get(next) {
        catallax_numbers::tick();
        next += 1;
        for u in over.solid.faces[face].loops.iter().flatten() {
            let e = &over.solid.edges[u.edge];
            let q = e.curve.point(e.middle());
            for (other, _) in &over.users[u.edge] {
                catallax_numbers::tick();
                if known.contains(other) {
                    continue;
                }
                let Some(within) = inside(*other) else {
                    continue;
                };
                let (own, theirs) = (over.normal(face, q), over.normal(*other, q));
                let smooth = dot(own, theirs) > 1.0 - 1e-6;
                // Into the other face, away from the edge.
                let into = e.curve.tangent(e.middle()).and_then(|t| {
                    let way = cross(theirs, t);
                    unit(mul(way, 1.0f64.copysign(dot(way, sub(within, q)))))
                });
                if smooth || into.is_some_and(|into| dot(own, into) < 0.0) {
                    known.push(*other);
                }
            }
        }
    }
    let beside = lip
        .iter()
        .any(|face| !known.contains(face) && inside(*face).is_some_and(|q| up(*face, q)));
    if front == f64::INFINITY && !beside {
        return Ok(HoleStart::Beyond);
    }
    between(top, front).filter(|_| !beside).ok_or_else(|| {
        refuse(
            "hole.start-beside-wall",
            "part of the body stands beside the curved face this hole starts on, \
             within the width of the hole, so start the hole farther from it or cut it \
             with a tool of its own",
        )
    })
}

/// The space above a placement point and in front of a leaning plane, as wide
/// and as high as asked. A drill without it starts on the plane.
fn front(p: V, w: V, (point, normal): Side, wide: f64, high: f64) -> Option<Solid> {
    let up = mul(unit(w)?, -1.0);
    let lean = unit(along(normal, up, -dot(normal, up)))?;
    let third = cross(lean, up);
    // In the plane of the axis and the lean, cut by the start plane.
    let ahead = |[a, h]: [f64; 2]| {
        let q = along(along(p, lean, a), up, h);
        dot(sub(q, point), normal)
    };
    let corners = [[-wide, 0.0], [wide, 0.0], [wide, high], [-wide, high]];
    let mut outline: Vec<[f64; 2]> = Vec::new();
    for i in 0..4 {
        let (a, b) = (corners[i], corners[(i + 1) % 4]);
        let (s, t) = (ahead(a), ahead(b));
        if s >= 0.0 {
            outline.push(a);
        }
        if (s > 0.0 && t < 0.0) || (s < 0.0 && t > 0.0) {
            let k = s / (s - t);
            outline.push([a[0] + (b[0] - a[0]) * k, a[1] + (b[1] - a[1]) * k]);
        }
    }
    if outline.len() < 3 {
        return None;
    }
    let at = |[a, h]: [f64; 2], k: f64| along(along(along(p, lean, a), up, h), third, k * wide);
    let ends = [-1.0, 1.0].map(|k| outline.iter().map(|q| at(*q, k)).collect());
    prism(&ends)
}

/// A straight body between two copies of one outline. The outline runs
/// anticlockwise about the direction from the first copy to the second.
pub(super) fn prism(ends: &[Vec<V>; 2]) -> Option<Solid> {
    let n = ends[0].len();
    let mut out = Solid::default();
    for p in ends.iter().flatten() {
        out.vertices.push(Vertex { p: *p, tol: 0.0 });
    }
    // Along the first copy, along the second, and from one to the other.
    let next = |i: usize| (i + 1) % n;
    let pairs = (0..n).map(|i| [i, next(i)]);
    let runs = pairs
        .clone()
        .chain(pairs.map(|pair| pair.map(|v| v + n)))
        .chain((0..n).map(|i| [i, i + n]));
    for ends in runs {
        let [a, b] = ends.map(|v| out.vertices[v].p);
        out.edges.push(Edge {
            curve: Arc::new(Curve::Line {
                o: a,
                d: unit(sub(b, a))?,
            }),
            range: [0.0, dist(a, b)],
            ends,
            tol: 0.0,
        });
    }
    let one = |edge: usize, forward: bool| Use { edge, forward };
    let mut flat = |o: V, normal: V, row: Vec<Use>| -> Option<()> {
        out.faces.push(Face {
            surface: Arc::new(Surface::Plane(Frame::new(o, normal, None)?)),
            same: true,
            loops: vec![row],
            points: Vec::new(),
            origins: Vec::new(),
            tol: 0.0,
            moved: 0.0,
            body: 0,
        });
        Some(())
    };
    let way = sub(ends[1][0], ends[0][0]);
    flat(
        ends[0][0],
        mul(way, -1.0),
        (0..n).rev().map(|i| one(i, false)).collect(),
    )?;
    flat(ends[1][0], way, (0..n).map(|i| one(n + i, true)).collect())?;
    for i in 0..n {
        let along = sub(ends[0][next(i)], ends[0][i]);
        let row = vec![
            one(i, true),
            one(2 * n + next(i), true),
            one(n + i, false),
            one(2 * n + i, false),
        ];
        flat(ends[0][i], cross(along, way), row)?;
    }
    Some(out)
}

impl EditSolid {
    /// How far the tool of a hole may go above its placement point: `radius`
    /// is that of its mouth.
    pub fn hole_start(
        &self,
        point: [f64; 3],
        direction: [f64; 3],
        radius: f64,
        dec: &mut Decider,
    ) -> Result<HoleStart, Refusal> {
        find(&self.solid, point, direction, radius, dec)
    }

    /// A drill without what lies in front of a leaning start plane above its
    /// placement point. The faces it starts with carry `start`.
    pub fn drill_behind(
        &self,
        point: [f64; 3],
        direction: [f64; 3],
        plane: [[f64; 3]; 2],
        [wide, high]: [f64; 2],
        start: &[Origin],
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let [on, normal] = plane;
        let Some(mut front) = front(point, direction, (on, normal), wide, high) else {
            return Ok(self.clone());
        };
        for face in &mut front.faces {
            face.origins = start.to_vec();
        }
        Ok(Self {
            solid: boolean::boolean(&self.solid, &front, Kind::Subtract, dec)?,
            kept: None,
            copies: None,
        })
    }
}
