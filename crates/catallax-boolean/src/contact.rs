//! Whether two solids share no interior, decided where their boundaries meet.
//!
//! No overlap is built. Every point where the two boundaries meet lies in one
//! place of each solid: inside a face, inside an edge, or at a vertex. For
//! every pair of places that may meet, the faces round them must be told
//! apart by a surface that already carries one of those faces:
//!
//! - One surface between them: every face of one solid at the place lies
//!   behind the outward side of that surface, and every face of the other
//!   solid in front of it.
//! - Every face of one solid at the place lies in front of every face of the
//!   other there. This is the shoulder of a pin in its bore, where no single
//!   surface runs between.
//! - Round a corner or an edge between flat faces of both solids, no cone that
//!   the planes cut out lies in both. This settles corners where neither solid is
//!   on one side of anything, as where a square peg fills its hole.
//!
//! Two places need none of these where they cannot meet: one lies strictly to
//! one side of a surface that carries or divides the other, or both only end at
//! a plane between them, and their ends are places of their own.
//!
//! All comparisons are closed: a face on the surface is on both sides of it.
//! Each of these proves that near the meeting point the boundary of one solid,
//! say A, holds no point strictly inside the other, B. Follow a shell of
//! either solid: where it touches, the material there is either separate, or
//! one solid lies in the other on both sides of the touching point. So a
//! shell with one point strictly outside the other solid is nowhere inside
//! it, and when every shell of both has such a point the interiors are
//! disjoint.
//!
//! The step from place to place would fail only across a patch that both
//! boundaries have in common with the material of both on one side of it: into
//! it from outside, and out of it to the inside. So a surface tells two places
//! apart only if the faces in front of it do not lie on it with their material
//! behind. Then an edge of one flush face never passes inside the other, and
//! the two faces are one or have no patch in common. A point of one off the
//! other rules out that they are one.
//!
//! Faces that have a bound may lie on either side of each other where they come
//! near. There the outward normals must be opposed, or at right angles, for a
//! surface to tell anything.
//!
//! Deciding coincidence first is the order of D. J. Jackson, "Boundary
//! representation modelling with local tolerances", Solid Modeling 1995. The
//! separating surfaces are those of the separating axis theorem (S. Gottschalk,
//! M. Lin and D. Manocha, "OBBTree", SIGGRAPH 1996), taken locally at each
//! meeting place and from curved faces as well as flat ones.
//!
//! The side of a face is found from its boundary and from the points where
//! the surface's own equation has an extremum on the face's carrier. When the
//! boundary keeps to one side, every piece of the face on the other side
//! would hold such a point.

use std::collections::{BTreeMap, BTreeSet};

use catallax_intersect::{CurveForm, curve_form};
use catallax_numbers::{Ball, Decider, Outcome, Rational, Real, Refusal, Sign};
use catallax_shapes::{Plane, Point3, SplineSupport, Surface, SurfaceId, Vector3};
use catallax_topology::{BodyId, EdgeId, FaceId, Loop, Model, Sense, VertexId};

use crate::Containment;
use crate::geometry::{coincident, natural_ends, sign};
use crate::trim_bounds::{Box3, TrimBounds};

mod corner;
mod facing;
mod side;
use side::{Round, Side, misses_arc};

const CODE: &str = "boolean.contact-ambiguous";

/// Two solids proven to share no interior.
#[derive(Clone, Debug)]
pub struct Contact {
    /// Whether a point on both boundaries was found. Without one the solids
    /// may still touch, or be apart.
    pub touching: bool,
    /// How far the faces that decide this may lie from the faces they stand
    /// for. Zero where every such face is exact.
    pub within: Rational,
}

/// What the places where two solids meet say about them.
#[derive(Clone, Debug)]
pub enum Interiors {
    /// They share none.
    Disjoint(Contact),
    /// These faces, one of each solid, are not told apart. The solids may
    /// overlap, or lie in a way this does not settle.
    Open(FaceId, FaceId),
}

/// A piece of a solid's boundary without its own boundary.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
enum Place {
    Vertex(VertexId),
    Edge(EdgeId),
    Face(FaceId),
}

/// How a place must keep to a side of a surface.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
enum Reach {
    /// It may touch the surface.
    Closed,
    /// It may not.
    Strict,
    /// It lies farther from it than the faces may lie from those they stand for.
    Clear,
}

struct Solid {
    faces: Vec<FaceId>,
    /// Every place with the faces round it.
    places: BTreeMap<Place, Vec<FaceId>>,
    shells: Vec<Vec<FaceId>>,
}

impl Solid {
    fn new(model: &Model, body: BodyId) -> Self {
        let faces = model.faces_of_body(body);
        let mut places: BTreeMap<Place, Vec<FaceId>> = BTreeMap::new();
        for &face in &faces {
            let mut add = |place| {
                let round = places.entry(place).or_default();
                if !round.contains(&face) {
                    round.push(face);
                }
            };
            add(Place::Face(face));
            for &lp in &model.face(face).loops {
                match model.loop_(lp) {
                    Loop::Vertex(v) => add(Place::Vertex(*v)),
                    Loop::Coedges(coedges) => {
                        for &coedge in coedges {
                            let id = model.coedge(coedge).edge;
                            add(Place::Edge(id));
                            let edge = model.edge(id);
                            for v in [edge.start, edge.end].into_iter().flatten() {
                                add(Place::Vertex(v));
                            }
                        }
                    }
                }
            }
        }
        let shells = model
            .body(body)
            .lumps
            .iter()
            .flat_map(|&lump| &model.lump(lump).shells)
            .map(|&shell| model.shell(shell).faces.clone())
            .collect();
        Self {
            faces,
            places,
            shells,
        }
    }

    /// Faces that share an edge or a corner with `face`.
    fn neighbours(&self, face: FaceId) -> BTreeSet<FaceId> {
        self.places
            .values()
            .filter(|round| round.contains(&face))
            .flatten()
            .copied()
            .filter(|&f| f != face)
            .collect()
    }
}

/// Whether `a` and `b` share no interior, by the places where their
/// boundaries meet. `bound` gives how
/// far a face may lie from the face it stands for: zero for an exact one.
pub fn share_no_interior(
    model: &Model,
    a: BodyId,
    b: BodyId,
    bound: &dyn Fn(FaceId) -> Rational,
    dec: &mut Decider,
) -> Result<Interiors, Refusal> {
    let solids = [Solid::new(model, a), Solid::new(model, b)];
    let [Some(&f), Some(&g)] = [&solids[0], &solids[1]].map(|s| s.faces.first()) else {
        return Err(Refusal::new(
            "boolean.contact-empty",
            "an empty solid has no boundary to compare",
        ));
    };
    if a == b {
        return Ok(Interiors::Open(f, g));
    }
    let mut rounds: BTreeMap<Place, Vec<FaceId>> = BTreeMap::new();
    let mut give = BTreeMap::new();
    for solid in &solids {
        rounds.extend(solid.places.iter().map(|(&p, round)| (p, round.clone())));
        give.extend(solid.faces.iter().map(|&face| (face, bound(face))));
    }
    let most = |solid: &Solid| {
        let bounds = solid.faces.iter().map(|face| &give[face]);
        bounds.max().cloned().unwrap_or_else(Rational::zero)
    };
    let room = &most(&solids[0]) + &most(&solids[1]);
    let mut soft: BTreeMap<SurfaceId, Rational> = BTreeMap::new();
    for (&face, bound) in give.iter().filter(|(_, bound)| !bound.is_zero()) {
        let known = soft
            .entry(model.face(face).surface)
            .or_insert_with(Rational::zero);
        *known = known.clone().max(bound.clone());
    }
    let mut flat = BTreeMap::new();
    for &face in solids.iter().flat_map(|solid| &solid.faces) {
        let surface = model.face(face).surface;
        if let Some(plane) = settled(side::flat(model.geom().surface(surface), dec), dec)? {
            flat.insert(surface, Surface::Plane(plane));
        }
    }
    let mut check = Check {
        model,
        flat: &flat,
        scratch: model.clone(),
        boxes: TrimBounds::for_bodies(model, a, b),
        rounds,
        give,
        room,
        soft,
        pieces: BTreeMap::new(),
        sides: BTreeMap::new(),
        same: BTreeMap::new(),
        alike: BTreeMap::new(),
    };
    check.run(&solids, dec)
}

struct Check<'m> {
    model: &'m Model,
    /// The planes that flat spline surfaces are.
    flat: &'m BTreeMap<SurfaceId, Surface>,
    /// Takes the points of exact membership questions.
    scratch: Model,
    boxes: TrimBounds,
    /// The faces round each place of either solid.
    rounds: BTreeMap<Place, Vec<FaceId>>,
    /// How far each face may lie from the face it stands for.
    give: BTreeMap<FaceId, Rational>,
    /// The most two faces, one of each solid, may lie off together.
    room: Rational,
    /// How far a surface may lie from the one it stands for, where it may.
    soft: BTreeMap<SurfaceId, Rational>,
    /// Boxes that hold each spline face.
    pieces: BTreeMap<FaceId, Vec<Box3>>,
    sides: BTreeMap<(SurfaceId, Place, bool, Reach), bool>,
    same: BTreeMap<(SurfaceId, SurfaceId), Option<bool>>,
    alike: BTreeMap<(FaceId, FaceId), bool>,
}

fn zero(value: &Real, dec: &mut Decider) -> Result<bool, Refusal> {
    Ok(sign(value, dec, CODE)? == Sign::Zero)
}

/// A failed proof is no proof. Only spent work stops the check.
fn settled<T: Default>(found: Result<T, Refusal>, dec: &mut Decider) -> Result<T, Refusal> {
    match found {
        Ok(value) => Ok(value),
        Err(_) => dec.check_deadline().map(|()| T::default()),
    }
}

fn gap(a: &Box3, b: &Box3) -> Rational {
    (0..3)
        .map(|i| (a[i].lo() - b[i].hi()).max(b[i].lo() - a[i].hi()))
        .fold(Rational::zero(), Rational::max)
}

/// Where two places between flat faces meet.
enum Meeting {
    /// Not inside both: at most where one of them ends.
    Nowhere,
    /// At any one of these points, or at another like them.
    At(Vec<corner::V>),
    Unknown,
}

fn one_plane(p: &Plane, q: &Plane, dec: &mut Decider) -> Result<bool, Refusal> {
    Ok(zero(&p.normal.cross(&q.normal).norm_squared(), dec)?
        && zero(&p.normal.dot(&q.origin.minus(&p.origin)), dec)?)
}

/// Some points inside a segment.
fn spread(from: &Point3, to: &Point3) -> Vec<corner::V> {
    let whole = to.minus(from);
    [(1, 2), (3, 7), (5, 8)]
        .into_iter()
        .map(|(n, d)| {
            let share = Real::from(Rational::from_ratio(n, d).expect("a positive count"));
            near(&from.plus(&whole.scaled(&share)))
        })
        .collect()
}

fn near(p: &Point3) -> corner::V {
    [p.x.to_f64(), p.y.to_f64(), p.z.to_f64()]
}

fn rational(p: corner::V) -> Option<Point3> {
    let [x, y, z] = p.map(Rational::from_f64_exact);
    Some(Point3::new(x?.into(), y?.into(), z?.into()))
}

fn grown(bounds: &Box3, room: &Rational) -> Box3 {
    let room = Ball::from_rational(room, 128);
    std::array::from_fn(|i| (&bounds[i] - &room).hull(&(&bounds[i] + &room)))
}

/// Pieces a knot span of a spline face is cut into along each parameter before
/// their boxes are compared. A face these do not settle stays open.
const PIECES: i64 = 4;

/// Boxes that together hold a finite spline carrier, none for any other.
fn pieces(carrier: &Surface, dec: &mut Decider) -> Result<Vec<Box3>, Refusal> {
    let Surface::BSpline(
        support @ (SplineSupport::RollingEnvelope(_)
        | SplineSupport::RollingSaddle(_)
        | SplineSupport::RollingSphere(_)
        | SplineSupport::RationalPatch(_)),
    ) = carrier
    else {
        return Ok(Vec::new());
    };
    let carrier = support.carrier();
    let cut = |axis: usize| -> Vec<[Rational; 2]> {
        let part = |[lo, hi]: [&Rational; 2], i: i64| {
            let share = Rational::from_ratio(i, PIECES).expect("a positive count");
            lo + &(&(hi - lo) * &share)
        };
        carrier
            .spans(axis)
            .flat_map(|span| (0..PIECES).map(move |i| [part(span, i), part(span, i + 1)]))
            .collect()
    };
    let across = cut(1);
    let mut boxes = Vec::new();
    for u in cut(0) {
        for v in &across {
            boxes.push(carrier.evaluate_box(u.each_ref(), v.each_ref(), 128, dec)?);
        }
    }
    Ok(boxes)
}

impl<'m> Check<'m> {
    fn run(&mut self, solids: &[Solid; 2], dec: &mut Decider) -> Result<Interiors, Refusal> {
        // Two places can meet only where all the faces round them do.
        let mut near = BTreeSet::new();
        for &f in &solids[0].faces {
            for &g in &solids[1].faces {
                dec.check_deadline()?;
                if !self.apart(Place::Face(f), &[f], Place::Face(g), &[g], dec)? {
                    if !self.no_common_patch(f, g, dec)? {
                        return Ok(Interiors::Open(f, g));
                    }
                    near.insert((f, g));
                }
            }
        }
        let mut within = Rational::zero();
        let mut meetings = Vec::new();
        for (&p, round) in &solids[0].places {
            if !round.iter().all(|f| near.iter().any(|(x, _)| x == f)) {
                continue;
            }
            for (&q, other) in &solids[1].places {
                if !round
                    .iter()
                    .all(|&f| other.iter().all(|&g| near.contains(&(f, g))))
                {
                    continue;
                }
                dec.check_deadline()?;
                if self.apart(p, round, q, other, dec)? {
                    continue;
                }
                if !self.told_apart(round, other, dec)? {
                    if self.beside(solids, p, round, q, other, dec)? {
                        continue;
                    }
                    if self.end_between(solids, p, q, dec)? {
                        continue;
                    }
                    match self.flat_meeting(p, q, dec)? {
                        Meeting::Nowhere => continue,
                        Meeting::At(points) => {
                            // One point may be a corner of something else.
                            let mut apart = None;
                            for at in points {
                                if apart.is_none() {
                                    apart = self.cones_apart(solids, p, q, at, dec)?;
                                }
                            }
                            if apart != Some(true) {
                                return Ok(Interiors::Open(round[0], other[0]));
                            }
                        }
                        Meeting::Unknown => return Ok(Interiors::Open(round[0], other[0])),
                    }
                }
                within = within.max(&self.most(round) + &self.most(other));
                meetings.push((p, q));
            }
        }
        for i in 0..2 {
            let all = self.boxes.solid_box(self.model, &solids[1 - i].faces, dec);
            let give = &self.most(&solids[0].faces) + &self.most(&solids[1].faces);
            for shell in &solids[i].shells {
                if !self.reaches_outside(shell, &solids[1 - i].faces, all.as_ref(), &give, dec)? {
                    let (own, far) = (shell[0], solids[1 - i].faces[0]);
                    return Ok(if i == 0 {
                        Interiors::Open(own, far)
                    } else {
                        Interiors::Open(far, own)
                    });
                }
            }
        }
        let touching = self.touching(&meetings, dec)?;
        Ok(Interiors::Disjoint(Contact { touching, within }))
    }

    fn most(&self, faces: &[FaceId]) -> Rational {
        faces
            .iter()
            .map(|face| self.give[face].clone())
            .fold(Rational::zero(), Rational::max)
    }

    fn surface(&self, face: FaceId) -> &'m Surface {
        self.carrier(self.model.face(face).surface)
    }

    fn carrier(&self, surface: SurfaceId) -> &'m Surface {
        let stored = || self.model.geom().surface(surface);
        self.flat.get(&surface).unwrap_or_else(stored)
    }

    fn place_box(&mut self, place: Place, dec: &mut Decider) -> Option<Box3> {
        match place {
            Place::Face(face) => self.boxes.face(self.model, face, dec),
            Place::Edge(edge) => self.boxes.edge(self.model, edge, dec),
            Place::Vertex(vertex) => TrimBounds::point(
                &self.model.geom().position(self.model.vertex(vertex).point),
                dec,
            ),
        }
    }

    /// Whether two places are proven to share no point, also where their
    /// faces lie as far from the faces they stand for as they may.
    fn apart(
        &mut self,
        p: Place,
        round: &[FaceId],
        q: Place,
        other: &[FaceId],
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let give = &self.most(round) + &self.most(other);
        let boxes = [self.place_box(p, dec), self.place_box(q, dec)];
        dec.check_deadline()?;
        if let [Some(x), Some(y)] = &boxes
            && gap(x, y) > give
        {
            return Ok(true);
        }
        let reach = if give.is_zero() {
            Reach::Strict
        } else {
            Reach::Clear
        };
        // A place lies on the surface of every face round it, so another
        // strictly to one side of such a surface does not meet it.
        for (place, faces) in [(p, other), (q, round)] {
            for &face in faces {
                let surface = self.model.face(face).surface;
                for positive in [true, false] {
                    if self.place_keeps(surface, place, positive, reach, dec)? {
                        return Ok(true);
                    }
                }
            }
        }
        Ok(false)
    }

    /// Whether two surfaces are proven to be one.
    fn same(&mut self, a: SurfaceId, b: SurfaceId, dec: &mut Decider) -> Result<bool, Refusal> {
        Ok(self.compared(a, b, dec)? == Some(true))
    }

    /// Whether two surfaces are one, or `None` where that stays undecided.
    fn compared(
        &mut self,
        a: SurfaceId,
        b: SurfaceId,
        dec: &mut Decider,
    ) -> Result<Option<bool>, Refusal> {
        if a == b {
            return Ok(Some(true));
        }
        let key = (a.min(b), a.max(b));
        if let Some(&same) = self.same.get(&key) {
            return Ok(same);
        }
        let flat = self.flat.contains_key(&a) || self.flat.contains_key(&b);
        let same = match (self.carrier(a), self.carrier(b)) {
            (Surface::Plane(p), Surface::Plane(q)) if flat => one_plane(p, q, dec),
            // Another kind of surface is no plane, however the plane was given.
            (Surface::Plane(_), _) | (_, Surface::Plane(_)) if flat => Ok(false),
            _ => coincident(self.model.geom().same_surface(a, b, dec), CODE),
        };
        let same = settled(same.map(Some), dec)?;
        self.same.insert(key, same);
        Ok(same)
    }

    /// Whether two faces may run along each other with the material of both on
    /// one side. Exact faces do so on one surface only, and faces that have a
    /// bound wherever they come that near each other.
    fn alike(&mut self, f: FaceId, g: FaceId, dec: &mut Decider) -> Result<bool, Refusal> {
        let key = (f.min(g), f.max(g));
        if let Some(&alike) = self.alike.get(&key) {
            return Ok(alike);
        }
        let [x, y] = [f, g].map(|face| self.model.face(face).clone());
        let loose = &self.give[&f] + &self.give[&g];
        let alike = if loose.is_zero() {
            match self.compared(x.surface, y.surface, dec)? {
                Some(true) => match (self.surface(f), self.surface(g)) {
                    (Surface::Plane(p), Surface::Plane(q)) => {
                        match sign(&p.normal.dot(&q.normal), dec, CODE) {
                            Ok(s) => (s == Sign::Positive) == (x.sense == y.sense),
                            Err(_) => dec.check_deadline().map(|()| true)?,
                        }
                    }
                    // Every other carrier is oriented away from its axis or centre.
                    (Surface::BSpline(_), _) if x.surface != y.surface => true,
                    _ => x.sense == y.sense,
                },
                found => found.is_none(),
            }
        } else {
            self.facing(f, g).is_none_or(|most| most > facing::LEVEL)
        };
        self.alike.insert(key, alike);
        Ok(alike)
    }

    /// The most the outward normals of two faces agree where the faces meet.
    fn facing(&self, f: FaceId, g: FaceId) -> Option<f64> {
        let out = [f, g].map(|face| self.model.face(face).sense == Sense::Same);
        let loose = (&self.give[&f] + &self.give[&g]).to_f64_nearest();
        facing::most([self.surface(f), self.surface(g)], out, loose)
    }

    /// Whether faces of one solid that keep in front of a face of the other have
    /// their material there too, and not behind that face as well.
    fn opposed(
        &mut self,
        face: FaceId,
        far: &[FaceId],
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let mut opposed = true;
        for &other in far {
            opposed = opposed && !self.alike(face, other, dec)?;
        }
        if opposed {
            return Ok(true);
        }
        // No face of theirs is behind this one, so what is right behind any of
        // it is there for all. One face that lies against it tells.
        let surface = self.model.face(face).surface;
        for &other in far {
            if self.facing(face, other).is_some_and(|most| most < -0.5)
                && self.keeps(surface, other, true, dec)?
                && self.keeps(surface, other, false, dec)?
            {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Two faces that may run along each other, material on one side, share no
    /// patch. No edge of one enters the other: no rule tells the solids apart
    /// there, since the two faces are alike. So each is either all on the other
    /// or nowhere on it, and one point of either that is off the other settles
    /// it for both.
    fn no_common_patch(
        &mut self,
        f: FaceId,
        g: FaceId,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        if !self.alike(f, g, dec)? {
            return Ok(true);
        }
        let loose = &self.give[&f] + &self.give[&g];
        for (one, two) in [(f, g), (g, f)] {
            let Some(point) = self.sample(one, dec)? else {
                continue;
            };
            let off = if loose.is_zero() {
                let on = crate::face_contains(&mut self.scratch, two, &point, dec);
                settled(on.map(Some), dec)? == Some(false)
            } else {
                self.far_from(&point, &[two], &loose, dec)?
            };
            if off {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Where two places meet when all the faces round them are flat.
    ///
    /// Two flat faces that cross do so along a line that ends at an edge or a
    /// corner of one of them. Right there each boundary would run through the
    /// inside of the other solid, which no rule at that place lets pass. So the
    /// insides of such faces need no proof of their own.
    fn flat_meeting(&mut self, p: Place, q: Place, dec: &mut Decider) -> Result<Meeting, Refusal> {
        let found = match (p, q) {
            (Place::Face(f), Place::Face(g)) => {
                let (Surface::Plane(x), Surface::Plane(y)) = (self.surface(f), self.surface(g))
                else {
                    return Ok(Meeting::Unknown);
                };
                // Faces that have a bound must cross at an angle it cannot hide.
                let turned = x.normal.cross(&y.normal).norm_squared();
                let least = if self.room.is_zero() {
                    Real::zero()
                } else {
                    let share = Real::from(Rational::from_ratio(1, 100).expect("fixed ratio"));
                    &(&x.normal.norm_squared() * &y.normal.norm_squared()) * &share
                };
                sign(&(&turned - &least), dec, CODE).map(|found| match found {
                    Sign::Positive => Meeting::Nowhere,
                    _ => Meeting::Unknown,
                })
            }
            (Place::Face(face), place) | (place, Place::Face(face)) => {
                self.on_flat_face(place, face, dec)
            }
            (Place::Vertex(v), Place::Vertex(w)) => {
                let [a, b] = [v, w].map(|v| self.position(v));
                let one = zero(&a.minus(&b).norm_squared(), dec);
                one.map(|one| self.at(one, &a))
            }
            (Place::Vertex(v), Place::Edge(e)) | (Place::Edge(e), Place::Vertex(v)) => {
                let point = self.position(v);
                let on = self.straight(e, dec).and_then(|ends| match ends {
                    Some([a, b]) => side::on_segment(&point, &a, &b, dec).map(Some),
                    None => Ok(None),
                });
                on.map(|on| on.map_or(Meeting::Unknown, |on| self.at(on, &point)))
            }
            (Place::Edge(e), Place::Edge(g)) => self.of_edges(e, g, dec),
        };
        match found {
            Ok(meeting) => Ok(meeting),
            Err(_) => dec.check_deadline().map(|()| Meeting::Unknown),
        }
    }

    /// A point of both places, or none. Faces that have a bound may still meet
    /// where the places are apart by less than that.
    fn at(&self, on: bool, point: &Point3) -> Meeting {
        match on {
            true => Meeting::At(vec![near(point)]),
            false if self.room.is_zero() => Meeting::Nowhere,
            false => Meeting::Unknown,
        }
    }

    fn position(&self, v: VertexId) -> Point3 {
        self.model.geom().position(self.model.vertex(v).point)
    }

    /// The ends of a straight edge.
    fn straight(&self, edge: EdgeId, dec: &mut Decider) -> Result<Option<[Point3; 2]>, Refusal> {
        let stored = self.model.edge(edge);
        let form = curve_form(self.model.geom(), stored.curve, dec)?;
        Ok(match (form, stored.start, stored.end) {
            (CurveForm::Line { .. }, Some(a), Some(b)) => {
                Some([self.position(a), self.position(b)])
            }
            _ => None,
        })
    }

    /// Where a corner or a straight edge meets the inside of a flat face.
    fn on_flat_face(
        &mut self,
        place: Place,
        face: FaceId,
        dec: &mut Decider,
    ) -> Result<Meeting, Refusal> {
        let Surface::Plane(plane) = self.surface(face) else {
            return Ok(Meeting::Unknown);
        };
        let normal = &plane.normal;
        let height = |p: &Point3| normal.dot(&p.minus(&plane.origin));
        let ends = match place {
            Place::Face(_) => return Ok(Meeting::Unknown),
            Place::Vertex(v) => vec![self.position(v)],
            Place::Edge(edge) => {
                let Some([a, b]) = self.straight(edge, dec)? else {
                    return Ok(Meeting::Unknown);
                };
                let climb = b.minus(&a);
                let rise = normal.dot(&climb);
                if zero(&rise, dec)? {
                    vec![a, b]
                } else {
                    // The edge meets the plane at one point and nowhere else.
                    let share = &-height(&a) / &rise;
                    let past = &share - &Real::one();
                    if sign(&share, dec, CODE)? != Sign::Positive
                        || sign(&past, dec, CODE)? != Sign::Negative
                    {
                        return Ok(Meeting::Nowhere);
                    }
                    vec![a.plus(&climb.scaled(&share))]
                }
            }
        };
        // All of it is at one height over the plane, which the faces' bounds
        // may make up for. What counts is then where it stands on the plane.
        let above = height(&ends[0]);
        let ends = if self.room.is_zero() {
            if !zero(&above, dec)? {
                return Ok(Meeting::Nowhere);
            }
            ends
        } else {
            let square = normal.norm_squared();
            let room = Real::from(self.room.clone()).square();
            let past = &above.square() - &(&room * &square);
            if sign(&past, dec, CODE)? == Sign::Positive {
                return Ok(Meeting::Nowhere);
            }
            let down = normal.scaled(&-(&above / &square));
            ends.iter().map(|p| p.plus(&down)).collect()
        };
        if self.on_rim(&ends, face, dec)? {
            return Ok(Meeting::Nowhere);
        }
        let [from, to] = &ends[..] else {
            let point = &ends[0];
            let on = crate::face_contains(&mut self.scratch, face, point, dec)?;
            return Ok(if on {
                Meeting::At(vec![near(point)])
            } else {
                Meeting::Nowhere
            });
        };
        let half = Real::from(Rational::from_ratio(1, 2).expect("fixed ratio"));
        let middle = |a: &Point3, b: &Point3| a.plus(&b.minus(a).scaled(&half));
        let Some(stretches) = self.stretches(from, to, face, dec)? else {
            // The middle still tells where it is on the face: what is round the
            // edge is the same all along it.
            let point = middle(from, to);
            let on = crate::face_contains(&mut self.scratch, face, &point, dec)?;
            return Ok(if on {
                Meeting::At(vec![near(&point)])
            } else {
                Meeting::Unknown
            });
        };
        for [a, b] in stretches {
            let point = middle(&a, &b);
            if crate::face_contains(&mut self.scratch, face, &point, dec)?
                && !self.on_rim(std::slice::from_ref(&point), face, dec)?
            {
                return Ok(Meeting::At(spread(&a, &b)));
            }
        }
        Ok(Meeting::Nowhere)
    }

    /// The stretches into which the outline of a flat face cuts a segment in its
    /// plane. Between two cuts it is all on the face or all off.
    /// Nothing where the outline has a curve that may cut it.
    fn stretches(
        &self,
        from: &Point3,
        to: &Point3,
        face: FaceId,
        dec: &mut Decider,
    ) -> Result<Option<Vec<[Point3; 2]>>, Refusal> {
        let along = to.minus(from);
        let whole = along.norm_squared();
        let mut cuts = vec![Real::zero(), Real::one()];
        for &lp in &self.model.face(face).loops {
            let Loop::Coedges(coedges) = self.model.loop_(lp) else {
                return Ok(None);
            };
            for &coedge in coedges {
                let edge = self.model.coedge(coedge).edge;
                let Some([a, b]) = self.straight(edge, dec)? else {
                    let form = curve_form(self.model.geom(), self.model.edge(edge).curve, dec)?;
                    if self.passes_circle(&form, from, &along) {
                        continue;
                    }
                    return Ok(None);
                };
                let (rim, away) = (b.minus(&a), a.minus(from));
                let common = along.cross(&rim);
                let turned = common.norm_squared();
                let shares = if zero(&turned, dec)? {
                    [&a, &b]
                        .map(|end| &end.minus(from).dot(&along) / &whole)
                        .to_vec()
                } else {
                    vec![&away.cross(&rim).dot(&common) / &turned]
                };
                for share in shares {
                    let past = &share - &Real::one();
                    if sign(&share, dec, CODE)? == Sign::Positive
                        && sign(&past, dec, CODE)? == Sign::Negative
                    {
                        cuts.push(share);
                    }
                }
            }
        }
        cuts.sort_by(|x, y| x.to_f64().total_cmp(&y.to_f64()));
        let mut stretches = Vec::new();
        for pair in cuts.windows(2) {
            if !zero(&(&pair[1] - &pair[0]), dec)? {
                stretches.push([&pair[0], &pair[1]].map(|cut| from.plus(&along.scaled(cut))));
            }
        }
        Ok(Some(stretches))
    }

    /// Whether a segment stays well off a circle in its plane, outside or inside.
    fn passes_circle(&self, form: &CurveForm, from: &Point3, along: &Vector3) -> bool {
        let CurveForm::Circle {
            center, radius_sq, ..
        } = form
        else {
            return false;
        };
        let seen = |v: Vector3| [v.x.to_f64(), v.y.to_f64(), v.z.to_f64()];
        let (away, along) = (seen(center.minus(from)), seen(along.clone()));
        let radius = radius_sq.to_f64().sqrt();
        let long = |v: corner::V| corner::dot(v, v).sqrt();
        let share = corner::dot(away, along) / corner::dot(along, along);
        let nearest = long(corner::plus(away, along, -share.clamp(0.0, 1.0)));
        let farthest = long(away).max(long(corner::plus(away, along, -1.0)));
        let room = (radius + farthest).mul_add(1e-9, 2.0 * self.room.to_f64_nearest());
        nearest > radius + room || farthest < radius - room
    }

    /// Whether some points lie along one straight edge of a face, and with them
    /// all that is between.
    fn on_rim(&self, points: &[Point3], face: FaceId, dec: &mut Decider) -> Result<bool, Refusal> {
        for &lp in &self.model.face(face).loops {
            let Loop::Coedges(coedges) = self.model.loop_(lp) else {
                continue;
            };
            for &coedge in coedges {
                let Some([a, b]) = self.straight(self.model.coedge(coedge).edge, dec)? else {
                    continue;
                };
                let mut along = true;
                for point in points {
                    along = along && side::on_segment(point, &a, &b, dec)?;
                }
                if along {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// Where the insides of two straight edges meet.
    fn of_edges(&self, e: EdgeId, g: EdgeId, dec: &mut Decider) -> Result<Meeting, Refusal> {
        let (Some([a, b]), Some([c, d])) = (self.straight(e, dec)?, self.straight(g, dec)?) else {
            return Ok(Meeting::Unknown);
        };
        let (u, v, w) = (b.minus(&a), d.minus(&c), c.minus(&a));
        let common = u.cross(&v);
        let turned = common.norm_squared();
        if zero(&turned, dec)? {
            if !zero(&w.cross(&u).norm_squared(), dec)? {
                return Ok(self.at(false, &a));
            }
            // One line. What the two edges share of it, or
            // nothing where one ends before the other begins.
            let mut ends = [(Real::zero(), &a), (u.norm_squared(), &b)];
            let mut others = [&c, &d].map(|end| (u.dot(&end.minus(&a)), end));
            if sign(&(&others[0].0 - &others[1].0), dec, CODE)? == Sign::Positive {
                others.swap(0, 1);
            }
            if sign(&(&others[0].0 - &ends[0].0), dec, CODE)? == Sign::Positive {
                ends[0] = others[0].clone();
            }
            if sign(&(&others[1].0 - &ends[1].0), dec, CODE)? == Sign::Negative {
                ends[1] = others[1].clone();
            }
            if sign(&(&ends[1].0 - &ends[0].0), dec, CODE)? != Sign::Positive {
                return Ok(Meeting::Nowhere);
            }
            return Ok(Meeting::At(spread(ends[0].1, ends[1].1)));
        }
        if !zero(&w.dot(&common), dec)? {
            return Ok(self.at(false, &a));
        }
        for along in [w.cross(&v).dot(&common), w.cross(&u).dot(&common)] {
            // Both are shares of `turned`.
            if sign(&along, dec, CODE)? != Sign::Positive
                || sign(&(&along - &turned), dec, CODE)? != Sign::Negative
            {
                return Ok(Meeting::Nowhere);
            }
        }
        let share = &w.cross(&v).dot(&common) / &turned;
        Ok(Meeting::At(vec![near(&a.plus(&u.scaled(&share)))]))
    }

    /// Whether two solids share no interior round a point where flat faces of
    /// both meet, by the cones their planes cut the space into there. Planes
    /// that differ by no more than their faces' bounds count as one plane.
    fn cones_apart(
        &mut self,
        solids: &[Solid; 2],
        p: Place,
        q: Place,
        at: corner::V,
        dec: &mut Decider,
    ) -> Result<Option<bool>, Refusal> {
        let mut faces: Vec<FaceId> = Vec::new();
        for place in [p, q] {
            faces.extend(&self.rounds[&place]);
        }
        let loose = self.room.to_f64_nearest();
        let mut span = 0.0_f64;
        let mut planes: Vec<(corner::V, &Vector3)> = Vec::new();
        for &face in &faces {
            let Surface::Plane(plane) = self.surface(face) else {
                return Ok(None);
            };
            let normal = &plane.normal;
            let near = [normal.x.to_f64(), normal.y.to_f64(), normal.z.to_f64()];
            let Some(bounds) = self.place_box(Place::Face(face), dec) else {
                return dec.check_deadline().map(|()| None);
            };
            for side in &bounds {
                span = span.max((side.hi() - side.lo()).to_f64_nearest());
            }
            let Some(unit) = corner::unit(near) else {
                return Ok(None);
            };
            let close = planes.iter().find(|(other, _)| {
                let turned = corner::cross(unit, *other);
                corner::dot(turned, turned).sqrt() <= corner::DOUBT
            });
            match close {
                None => planes.push((unit, normal)),
                Some((_, exact)) => {
                    let one = zero(&normal.cross(exact).norm_squared(), dec);
                    if !settled(one, dec)? {
                        return Ok(None);
                    }
                }
            }
        }
        // More planes than this at one point are left open.
        if planes.len() > 8 {
            return Ok(None);
        }
        let normals: Vec<corner::V> = planes.iter().map(|(unit, _)| *unit).collect();
        let cones = corner::cones(&normals);
        if cones.thin {
            return Ok(None);
        }
        for [i, j, k] in cones.lines {
            let volume = planes[i].1.dot(&planes[j].1.cross(planes[k].1));
            if !settled(zero(&volume, dec), dec)? {
                return Ok(None);
            }
        }
        let Some(radius) = self.alone(solids, [p, q], &faces, at, span, dec)? else {
            return Ok(None);
        };
        let far = at.iter().fold(span, |most, x| most.max(x.abs()));
        for (into, height) in cones.into {
            // Far enough into the cone to be on its side of every plane, also
            // with the faces as far off as they may be.
            if height * radius <= 8.0 * loose + far * 1e-12 {
                return Ok(None);
            }
            let Some(point) = rational(corner::plus(at, into, radius * 0.9)) else {
                return Ok(None);
            };
            let mut both = true;
            for solid in solids {
                let found = crate::containment::faces(&mut self.scratch, &solid.faces, &point, dec);
                match found {
                    Outcome::Proven(Containment::Inside) => {}
                    Outcome::Proven(Containment::Outside) => {
                        both = false;
                        break;
                    }
                    _ => return dec.check_deadline().map(|()| None),
                }
            }
            if both {
                return Ok(Some(false));
            }
        }
        Ok(Some(true))
    }

    /// The radius of a ball round a point that no face of either solid reaches
    /// but those round two places, and those only where they pass the places.
    fn alone(
        &mut self,
        solids: &[Solid; 2],
        places: [Place; 2],
        round: &[FaceId],
        at: corner::V,
        span: f64,
        dec: &mut Decider,
    ) -> Result<Option<f64>, Refusal> {
        let Some(point) = rational(at) else {
            return Ok(None);
        };
        let others: Vec<FaceId> = solids
            .iter()
            .flat_map(|solid| solid.faces.iter().copied())
            .filter(|face| !round.contains(face))
            .collect();
        // An edge between two of the faces themselves has no other face to tell.
        let mut edges = Vec::new();
        for (solid, place) in solids.iter().zip(places) {
            for (&other, faces) in &solid.places {
                let inner = faces.iter().all(|face| round.contains(face));
                if matches!(other, Place::Edge(_)) && inner && !self.ends_in(other, place) {
                    let Some(bounds) = self.place_box(other, dec) else {
                        return dec.check_deadline().map(|()| None);
                    };
                    edges.push(bounds);
                }
            }
        }
        let Some(here) = TrimBounds::point(&point, dec) else {
            return dec.check_deadline().map(|()| None);
        };
        let mut radius = span / 4.0;
        for _ in 0..12 {
            let Some(reach) = Rational::from_f64_exact(radius) else {
                return Ok(None);
            };
            if edges.iter().all(|edge| gap(edge, &here) > reach)
                && self.far_from(&point, &others, &reach, dec)?
            {
                return Ok(Some(radius));
            }
            radius /= 4.0;
        }
        Ok(None)
    }

    /// Whether an edge is the place or ends there.
    fn ends_in(&self, edge: Place, place: Place) -> bool {
        let Place::Edge(id) = edge else { return false };
        let stored = self.model.edge(id);
        edge == place
            || [stored.start, stored.end]
                .into_iter()
                .flatten()
                .any(|v| Place::Vertex(v) == place)
    }

    /// The surfaces of the faces at and next to two places, and whether one may
    /// lie off the surface it stands for.
    fn dividers(&self, solids: &[Solid; 2], p: Place, q: Place) -> BTreeMap<SurfaceId, bool> {
        let mut dividers = BTreeMap::new();
        for (solid, place) in solids.iter().zip([p, q]) {
            for &face in &self.rounds[&place] {
                for next in solid.neighbours(face).into_iter().chain([face]) {
                    let soft = !self.give[&next].is_zero();
                    *dividers.entry(self.model.face(next).surface).or_default() |= soft;
                }
            }
        }
        dividers
    }

    /// Whether two places can meet only where one of them ends: a plane next to
    /// them has one on each side, and one of the two reaches it only there. Its
    /// ends are places of their own.
    fn end_between(
        &mut self,
        solids: &[Solid; 2],
        p: Place,
        q: Place,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        for surface in self.dividers(solids, p, q).into_keys() {
            let Surface::Plane(plane) = self.carrier(surface) else {
                continue;
            };
            for (one, two) in [(p, q), (q, p)] {
                for positive in [true, false] {
                    if self.place_keeps(surface, one, positive, Reach::Closed, dec)?
                        && self.place_keeps(surface, two, !positive, Reach::Closed, dec)?
                    {
                        for place in [one, two] {
                            let ends = self.ends_at(plane, place, dec);
                            if settled(ends, dec)? {
                                return Ok(true);
                            }
                        }
                    }
                }
            }
        }
        Ok(false)
    }

    /// Whether a place that keeps to one side of a plane reaches it only at its
    /// own ends.
    fn ends_at(&self, plane: &Plane, place: Place, dec: &mut Decider) -> Result<bool, Refusal> {
        let edge = match place {
            Place::Face(face) => return side::crosses(plane, self.surface(face), dec),
            Place::Vertex(_) => return Ok(false),
            Place::Edge(edge) => self.model.edge(edge),
        };
        let farthest = match curve_form(self.model.geom(), edge.curve, dec)? {
            CurveForm::Line { dir, .. } => return Ok(!zero(&plane.normal.dot(&dir), dec)?),
            CurveForm::Circle {
                center,
                normal,
                radius_sq,
                ref_dir,
            } => side::farthest(
                plane,
                &center,
                &normal,
                &ref_dir,
                [&radius_sq, &radius_sq],
                dec,
            )?,
            CurveForm::Ellipse {
                center,
                normal,
                major_dir,
                major_sq,
                minor_sq,
            } => side::farthest(
                plane,
                &center,
                &normal,
                &major_dir,
                [&major_sq, &minor_sq],
                dec,
            )?,
            _ => return Ok(false),
        };
        // The curve touches the plane at one of these two points or nowhere.
        for point in farthest {
            if !zero(&plane.normal.dot(&point.minus(&plane.origin)), dec)? {
                continue;
            }
            for end in [edge.start, edge.end].into_iter().flatten() {
                let end = self.model.geom().position(self.model.vertex(end).point);
                if zero(&end.minus(&point).norm_squared(), dec)? {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// The faces round two places that may meet lie on opposite sides there.
    fn told_apart(
        &mut self,
        round: &[FaceId],
        other: &[FaceId],
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        // Two flush faces lie on each other's surfaces wherever they are. Their
        // edges tell whether they have a patch in common.
        let inside = round.len() == 1 && other.len() == 1;
        for (own, far) in [(other, round), (round, other)] {
            for &face in own {
                if self.all(face, far, true, dec)?
                    && self.all(face, own, false, dec)?
                    && (inside || self.opposed(face, far, dec)?)
                {
                    return Ok(true);
                }
            }
            // With up to three faces, or flat ones, a point in front of every
            // face at a place is outside the solid there: a path from it
            // into the solid first crosses one of them inwards.
            let simple = own.len() <= 3
                || own
                    .iter()
                    .all(|&face| matches!(self.surface(face), Surface::Plane(_)));
            if simple {
                let mut front = true;
                for &face in own {
                    front = front
                        && self.all(face, far, true, dec)?
                        && (inside || self.opposed(face, far, dec)?);
                }
                if front {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// Whether two places do not meet because a surface next to them has them on
    /// different sides, one of them without touching it.
    fn beside(
        &mut self,
        solids: &[Solid; 2],
        p: Place,
        round: &[FaceId],
        q: Place,
        other: &[FaceId],
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let give = &self.most(round) + &self.most(other);
        for (surface, soft) in self.dividers(solids, p, q) {
            let reach = if give.is_zero() && !soft {
                Reach::Strict
            } else {
                Reach::Clear
            };
            for (one, two) in [(p, q), (q, p)] {
                for positive in [true, false] {
                    if self.place_keeps(surface, one, positive, reach, dec)?
                        && self.place_keeps(surface, two, !positive, Reach::Closed, dec)?
                    {
                        return Ok(true);
                    }
                }
            }
        }
        Ok(false)
    }

    /// Every one of `faces` lies in front of the outward side of `face`, or
    /// behind it.
    fn all(
        &mut self,
        face: FaceId,
        faces: &[FaceId],
        front: bool,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let stored = self.model.face(face);
        let (surface, positive) = (stored.surface, (stored.sense == Sense::Same) == front);
        for &other in faces {
            if !self.keeps(surface, other, positive, dec)? {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Whether `face` lies wholly on the closed positive side of `surface`, or
    /// on the negative one. Positive is the side its normal points to.
    fn keeps(
        &mut self,
        surface: SurfaceId,
        face: FaceId,
        positive: bool,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        self.place_keeps(surface, Place::Face(face), positive, Reach::Closed, dec)
    }

    /// The same for any place, and for any reach.
    fn place_keeps(
        &mut self,
        surface: SurfaceId,
        place: Place,
        positive: bool,
        reach: Reach,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let key = (surface, place, positive, reach);
        if let Some(&kept) = self.sides.get(&key) {
            return Ok(kept);
        }
        let give = match (reach, place) {
            // Farther than any two faces may lie off, and a little more for
            // the squares that stand for lengths.
            (Reach::Clear, _) => &self.room * &Rational::from_ratio(-17, 16).expect("fixed ratio"),
            (_, Place::Face(face)) => self.give[&face].clone(),
            _ => Rational::zero(),
        };
        let give = match self.soft.get(&surface) {
            Some(own) if reach == Reach::Closed => &give + own,
            _ => give,
        };
        let side = Side {
            surface: self.carrier(surface),
            positive,
            give: &give,
            strict: reach != Reach::Closed,
        };
        let kept = match place {
            _ if reach == Reach::Clear && self.clears(&side, place, dec)? => true,
            _ if reach == Reach::Clear && !side.measures() => false,
            Place::Face(face) => self.face_keeps(Some(surface), &side, face, dec)?,
            Place::Edge(edge) => self.edge_keeps(Some(surface), &side, edge, dec)?,
            Place::Vertex(v) => {
                let p = self.model.geom().position(self.model.vertex(v).point);
                settled(side.point(&p, dec), dec)?
            }
        };
        self.sides.insert(key, kept);
        Ok(kept)
    }

    /// Whether a place, and every place as far off it as faces may lie, keeps
    /// to a side.
    fn clears(
        &mut self,
        side: &Side<'_>,
        place: Place,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let room = self.room.clone();
        if let Some(bounds) = self.place_box(place, dec)
            && settled(side.strictly(&grown(&bounds, &room), dec), dec)?
        {
            return Ok(true);
        }
        // An edge or a corner lies on every face round it.
        for face in self.rounds[&place].clone() {
            if self.pieces_clear(side, face, &room, dec)? {
                return Ok(true);
            }
        }
        dec.check_deadline().map(|()| false)
    }

    /// Finds the boxes of a spline face's pieces, once.
    fn cut_up(&mut self, face: FaceId, dec: &mut Decider) -> Result<(), Refusal> {
        if !self.pieces.contains_key(&face) {
            let found = settled(pieces(self.surface(face), dec), dec)?;
            self.pieces.insert(face, found);
        }
        Ok(())
    }

    /// The same for a spline face by the boxes of its pieces.
    fn pieces_clear(
        &mut self,
        side: &Side<'_>,
        face: FaceId,
        room: &Rational,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        self.cut_up(face, dec)?;
        let pieces = &self.pieces[&face];
        for piece in pieces {
            if !settled(side.strictly(&grown(piece, room), dec), dec)? {
                return Ok(false);
            }
        }
        Ok(!pieces.is_empty())
    }

    fn face_keeps(
        &mut self,
        id: Option<SurfaceId>,
        side: &Side<'_>,
        face: FaceId,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let own = self.model.face(face).surface;
        if let Some(id) = id
            && self.same(id, own, dec)?
        {
            return Ok(!side.strict);
        }
        if settled(side.carrier(self.carrier(own), dec), dec)? {
            return Ok(true);
        }
        if let Some(bounds) = self.place_box(Place::Face(face), dec)
            && !side.demands()
            && settled(side.strictly(&bounds, dec), dec)?
        {
            return Ok(true);
        }
        dec.check_deadline()?;
        let model = self.model;
        let mut edges = Vec::new();
        for &lp in &model.face(face).loops {
            match model.loop_(lp) {
                Loop::Vertex(v) => {
                    let p = model.geom().position(model.vertex(*v).point);
                    if !settled(side.point(&p, dec), dec)? {
                        return Ok(false);
                    }
                }
                Loop::Coedges(coedges) => {
                    edges.extend(coedges.iter().map(|&c| model.coedge(c).edge));
                }
            }
        }
        if self.model.face(face).loops.is_empty() {
            return Ok(false);
        }
        if !side.demands() && self.pieces_clear(side, face, &Rational::zero(), dec)? {
            return Ok(true);
        }
        edges.sort_unstable();
        edges.dedup();
        for edge in edges {
            if !self.edge_keeps(id, side, edge, dec)? {
                return Ok(false);
            }
        }
        let extrema = side.extrema(self.carrier(own), dec);
        let Some(extrema) = settled(extrema, dec)? else {
            return Ok(false);
        };
        for point in extrema {
            if settled(side.point(&point, dec), dec)? {
                continue;
            }
            match crate::face_contains(&mut self.scratch, face, &point, dec) {
                Ok(false) => {}
                Ok(true) => return Ok(false),
                Err(_) => return dec.check_deadline().map(|()| false),
            }
        }
        Ok(true)
    }

    fn edge_keeps(
        &mut self,
        id: Option<SurfaceId>,
        side: &Side<'_>,
        edge: EdgeId,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        // An edge lies on both its faces' carriers, wherever they are.
        for face in self.rounds[&Place::Edge(edge)].clone() {
            let own = self.model.face(face).surface;
            if let Some(id) = id
                && self.same(id, own, dec)?
            {
                return Ok(!side.strict);
            }
            if settled(side.carrier(self.carrier(own), dec), dec)? {
                return Ok(true);
            }
        }
        if let Some(bounds) = self.place_box(Place::Edge(edge), dec)
            && !side.demands()
            && settled(side.strictly(&bounds, dec), dec)?
        {
            return Ok(true);
        }
        dec.check_deadline()?;
        let stored = self.model.edge(edge);
        let form = curve_form(self.model.geom(), stored.curve, dec);
        let ends = [stored.start, stored.end]
            .map(|v| v.map(|v| self.model.geom().position(self.model.vertex(v).point)));
        match form {
            Ok(CurveForm::Line { .. }) => {
                let [Some(from), Some(to)] = ends else {
                    return Ok(false);
                };
                settled(side.segment(&from, &to, dec), dec)
            }
            Ok(CurveForm::Circle {
                center,
                normal,
                radius_sq,
                ref_dir,
            }) => {
                let on = match &ends[0] {
                    Some(p) => p.clone(),
                    None => {
                        center.plus(&ref_dir.scaled(&(&radius_sq / &ref_dir.norm_squared()).sqrt()))
                    }
                };
                let found = settled(side.circle(&center, &normal, &radius_sq, &on, dec), dec)?;
                match found {
                    Round::Unknown => Ok(false),
                    Round::Kept => Ok(true),
                    // The circle leaves the side round this point. An arc
                    // that keeps its ends there and misses the point does not.
                    Round::Leaves(worst) => {
                        for end in ends.iter() {
                            let Some(end) = end else { return Ok(false) };
                            if !settled(side.point(end, dec), dec)? {
                                return Ok(false);
                            }
                        }
                        let (Some(a), Some(b)) = natural_ends(self.model, edge) else {
                            return Ok(false);
                        };
                        let position = |p| self.model.geom().position(p);
                        settled(
                            misses_arc(&center, &normal, &position(a), &position(b), &worst, dec),
                            dec,
                        )
                    }
                }
            }
            _ => dec.check_deadline().map(|()| false),
        }
    }

    /// Whether a shell has a point strictly outside the other solid, by more
    /// than the faces may lie off where one of them is not exact.
    fn reaches_outside(
        &mut self,
        shell: &[FaceId],
        other: &[FaceId],
        all: Option<&Box3>,
        give: &Rational,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let mut vertices = BTreeSet::new();
        for &face in shell {
            for &lp in &self.model.face(face).loops {
                match self.model.loop_(lp) {
                    Loop::Vertex(v) => {
                        vertices.insert(*v);
                    }
                    Loop::Coedges(coedges) => {
                        for &c in coedges {
                            let edge = self.model.edge(self.model.coedge(c).edge);
                            vertices.extend([edge.start, edge.end].into_iter().flatten());
                        }
                    }
                }
            }
        }
        if let Some(all) = all {
            for &face in shell {
                let place = self.place_box(Place::Face(face), dec);
                if place.is_some_and(|b| gap(&b, all) > *give) {
                    return Ok(true);
                }
            }
            for &v in &vertices {
                let place = self.place_box(Place::Vertex(v), dec);
                if place.is_some_and(|b| gap(&b, all) > *give) {
                    return Ok(true);
                }
            }
        }
        dec.check_deadline()?;
        let vertices = vertices.into_iter().map(Place::Vertex);
        for place in vertices.chain(shell.iter().map(|&face| Place::Face(face))) {
            let Some(point) = self.point_in(place, dec)? else {
                continue;
            };
            match crate::containment::faces(&mut self.scratch, other, &point, dec) {
                Outcome::Proven(Containment::Outside) => {
                    if give.is_zero() || self.far_from(&point, other, give, dec)? {
                        return Ok(true);
                    }
                }
                Outcome::Proven(Containment::Inside) => return Ok(false),
                _ => dec.check_deadline()?,
            }
        }
        Ok(false)
    }

    /// Whether a point is farther than `give` from every one of some faces.
    fn far_from(
        &mut self,
        point: &Point3,
        faces: &[FaceId],
        give: &Rational,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let Some(at) = TrimBounds::point(point, dec) else {
            return dec.check_deadline().map(|()| false);
        };
        let round = grown(&at, give);
        for &face in faces {
            if let Some(bounds) = self.place_box(Place::Face(face), dec)
                && gap(&bounds, &at) > *give
            {
                continue;
            }
            let value = crate::bounds::support_box(self.surface(face), &round, dec);
            if settled(value, dec)?.is_some_and(|value| !value.contains_zero()) {
                continue;
            }
            if self.off_flat(face, point, give, dec)? {
                continue;
            }
            self.cut_up(face, dec)?;
            let pieces = &self.pieces[&face];
            if pieces.is_empty() || pieces.iter().any(|piece| gap(piece, &at) <= *give) {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Whether a point is farther than `give` from a flat face whose plane may
    /// pass through it: the nearest point of the face is then on its outline.
    fn off_flat(
        &mut self,
        face: FaceId,
        point: &Point3,
        give: &Rational,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let Surface::Plane(plane) = self.surface(face) else {
            return Ok(false);
        };
        let height = &point.minus(&plane.origin).dot(&plane.normal) / &plane.normal.norm_squared();
        let foot = point.plus(&plane.normal.scaled(&-height));
        let on = crate::face_contains(&mut self.scratch, face, &foot, dec);
        if settled(on.map(Some), dec)? != Some(false) {
            return Ok(false);
        }
        let give = Real::from(give.clone());
        for &lp in &self.model.face(face).loops {
            let Loop::Coedges(coedges) = self.model.loop_(lp) else {
                return Ok(false);
            };
            for &coedge in coedges {
                let curve = self.model.edge(self.model.coedge(coedge).edge).curve;
                let form = curve_form(self.model.geom(), curve, dec);
                let Some(away) = form
                    .ok()
                    .and_then(|form| side::curve_distance(&form, point))
                else {
                    return dec.check_deadline().map(|()| false);
                };
                let found = sign(&(&away - &give), dec, CODE);
                if settled(found.map(Some), dec)? != Some(Sign::Positive) {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    fn sample(&mut self, face: FaceId, dec: &mut Decider) -> Result<Option<Point3>, Refusal> {
        let point = crate::points::face_point(&mut self.scratch, face, dec);
        settled(point.map(|p| Some(p.value)), dec)
    }

    /// A point on both boundaries, among the places that may meet.
    fn touching(
        &mut self,
        meetings: &[(Place, Place)],
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        for &(p, q) in meetings {
            for (place, face) in [(p, q), (q, p)] {
                let Place::Face(face) = face else { continue };
                let Some(point) = self.point_in(place, dec)? else {
                    continue;
                };
                let on = crate::face_contains(&mut self.scratch, face, &point, dec);
                if settled(on, dec)? {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// Some point of a place.
    fn point_in(&mut self, place: Place, dec: &mut Decider) -> Result<Option<Point3>, Refusal> {
        let model = self.model;
        let position = |v: VertexId| model.geom().position(model.vertex(v).point);
        match place {
            Place::Vertex(v) => Ok(Some(position(v))),
            Place::Face(face) => self.sample(face, dec),
            Place::Edge(edge) => {
                let stored = self.model.edge(edge);
                let form = curve_form(self.model.geom(), stored.curve, dec);
                Ok(match (form, stored.start, stored.end) {
                    (Ok(CurveForm::Line { .. }), Some(a), Some(b)) => {
                        let (a, b) = (position(a), position(b));
                        let half = Real::from(Rational::from_ratio(1, 2).expect("fixed ratio"));
                        Some(a.plus(&b.minus(&a).scaled(&half)))
                    }
                    (
                        Ok(CurveForm::Circle {
                            center,
                            radius_sq,
                            ref_dir,
                            ..
                        }),
                        None,
                        None,
                    ) => Some(
                        center
                            .plus(&ref_dir.scaled(&(&radius_sq / &ref_dir.norm_squared()).sqrt())),
                    ),
                    _ => {
                        dec.check_deadline()?;
                        None
                    }
                })
            }
        }
    }
}
