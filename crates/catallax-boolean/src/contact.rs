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
//! - Two straight edges that cross touch across the plane both lie in.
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
//! disjoint. The step from place to place would fail only where both solids
//! fill the same side of a shared patch, so faces on one surface that look the
//! same way must be proven to share no patch.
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
    let mut check = Check {
        model,
        scratch: model.clone(),
        boxes: TrimBounds::for_bodies(model, a, b),
        rounds,
        give,
        room,
        soft,
        pieces: BTreeMap::new(),
        sides: BTreeMap::new(),
        same: BTreeMap::new(),
    };
    check.run(&solids, dec)
}

struct Check<'m> {
    model: &'m Model,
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
    same: BTreeMap<(SurfaceId, SurfaceId), bool>,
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
                    if !self.no_common_patch(solids, f, g, dec)? {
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
                if !self.told_apart(p, round, q, other, dec)? {
                    if self.beside(solids, p, round, q, other, dec)? {
                        continue;
                    }
                    if self.end_between(solids, p, q, dec)? {
                        continue;
                    }
                    return Ok(Interiors::Open(round[0], other[0]));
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
        self.model.geom().surface(self.model.face(face).surface)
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

    fn same(&mut self, a: SurfaceId, b: SurfaceId, dec: &mut Decider) -> Result<bool, Refusal> {
        if a == b {
            return Ok(true);
        }
        let key = (a.min(b), a.max(b));
        if let Some(&same) = self.same.get(&key) {
            return Ok(same);
        }
        let same = coincident(self.model.geom().same_surface(a, b, dec), CODE);
        let same = settled(same, dec)?;
        self.same.insert(key, same);
        Ok(same)
    }

    /// Faces on one surface that look the same way share no patch when some
    /// other surface at their edges has one on each side.
    fn no_common_patch(
        &mut self,
        solids: &[Solid; 2],
        f: FaceId,
        g: FaceId,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let [x, y] = [f, g].map(|face| self.model.face(face).clone());
        if !self.same(x.surface, y.surface, dec)? {
            return Ok(true);
        }
        let agree = match (self.surface(f), self.surface(g)) {
            (Surface::Plane(p), Surface::Plane(q)) => {
                match sign(&p.normal.dot(&q.normal), dec, CODE) {
                    Ok(s) => (s == Sign::Positive) == (x.sense == y.sense),
                    Err(_) => return dec.check_deadline().map(|()| false),
                }
            }
            // Every other carrier is oriented away from its axis or centre.
            (Surface::BSpline(_), _) if x.surface != y.surface => true,
            _ => x.sense == y.sense,
        };
        if !agree {
            return Ok(true);
        }
        for surface in self
            .dividers(solids, Place::Face(f), Place::Face(g))
            .into_keys()
        {
            if !self.same(surface, x.surface, dec)? && self.divides(surface, f, g, dec)? {
                return Ok(true);
            }
        }
        Ok(false)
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

    /// Whether `surface` has one of two faces on each side.
    fn divides(
        &mut self,
        surface: SurfaceId,
        f: FaceId,
        g: FaceId,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        for (one, two) in [(f, g), (g, f)] {
            if self.keeps(surface, one, true, dec)? && self.keeps(surface, two, false, dec)? {
                return Ok(true);
            }
        }
        Ok(false)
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
            let Surface::Plane(plane) = self.model.geom().surface(surface) else {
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
        p: Place,
        round: &[FaceId],
        q: Place,
        other: &[FaceId],
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        for (own, far) in [(other, round), (round, other)] {
            for &face in own {
                if self.all(face, far, true, dec)? && self.all(face, own, false, dec)? {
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
                    front = front && self.all(face, far, true, dec)?;
                }
                if front {
                    return Ok(true);
                }
            }
        }
        if let (Place::Edge(p), Place::Edge(q)) = (p, q)
            && self.crossed(p, round, q, other, dec)?
        {
            return Ok(true);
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

    /// Two straight edges that cross, with the plane both lie in between them.
    fn crossed(
        &mut self,
        p: EdgeId,
        round: &[FaceId],
        q: EdgeId,
        other: &[FaceId],
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let mut lines = Vec::new();
        for edge in [p, q] {
            let form = curve_form(self.model.geom(), self.model.edge(edge).curve, dec);
            let Ok(CurveForm::Line { origin, dir, .. }) = form else {
                return dec.check_deadline().map(|()| false);
            };
            lines.push((origin, dir));
        }
        let normal = lines[0].1.cross(&lines[1].1);
        if settled(zero(&normal.norm_squared(), dec).map(Some), dec)? != Some(false) {
            return Ok(false);
        }
        let plane = Surface::Plane(Plane {
            origin: lines[0].0.clone(),
            ref_dir: lines[0].1.clone(),
            normal: normal.clone(),
        });
        for (one, two) in [(round, other), (other, round)] {
            let mut between = true;
            for (faces, positive) in [(one, true), (two, false)] {
                between = between && settled(self.fills(faces, &normal, positive, dec), dec)?;
                for &face in faces {
                    let give = self.give[&face].clone();
                    let side = Side {
                        surface: &plane,
                        positive,
                        give: &give,
                        strict: false,
                    };
                    between = between && self.face_keeps(None, &side, face, dec)?;
                }
            }
            if between {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Whether the material at a straight edge between two planes, whose faces
    /// lie on one side of the plane across `normal`, is on that side too. The
    /// plane carries no face, so its own sides do not tell. The outward
    /// normals of a wedge point away from it on the whole, and those of the
    /// solid round a groove point into the groove.
    fn fills(
        &self,
        faces: &[FaceId],
        normal: &Vector3,
        positive: bool,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let mut sum = Real::zero();
        for &face in faces {
            let Surface::Plane(plane) = self.surface(face) else {
                return Ok(false);
            };
            let height = &plane.normal.dot(normal) / &plane.normal.norm_squared().sqrt();
            sum = if self.model.face(face).sense == Sense::Same {
                &sum + &height
            } else {
                &sum - &height
            };
        }
        let away = if positive {
            Sign::Negative
        } else {
            Sign::Positive
        };
        Ok(faces.len() == 2 && sign(&sum, dec, CODE)? == away)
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
        let give = match place {
            Place::Face(face) => self.give[&face].clone(),
            _ => Rational::zero(),
        };
        let give = match self.soft.get(&surface) {
            Some(own) if reach == Reach::Closed => &give + own,
            _ => give,
        };
        let side = Side {
            surface: self.model.geom().surface(surface),
            positive,
            give: &give,
            strict: reach != Reach::Closed,
        };
        let kept = match place {
            _ if reach == Reach::Clear => self.clears(&side, place, dec)?,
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
        if settled(side.carrier(self.model.geom().surface(own), dec), dec)? {
            return Ok(true);
        }
        if let Some(bounds) = self.place_box(Place::Face(face), dec)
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
        if self.pieces_clear(side, face, &Rational::zero(), dec)? {
            return Ok(true);
        }
        edges.sort_unstable();
        edges.dedup();
        for edge in edges {
            if !self.edge_keeps(id, side, edge, dec)? {
                return Ok(false);
            }
        }
        let extrema = side.extrema(self.model.geom().surface(own), dec);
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
            if settled(side.carrier(self.model.geom().surface(own), dec), dec)? {
                return Ok(true);
            }
        }
        if let Some(bounds) = self.place_box(Place::Edge(edge), dec)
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
            self.cut_up(face, dec)?;
            let pieces = &self.pieces[&face];
            if pieces.is_empty() || pieces.iter().any(|piece| gap(piece, &at) <= *give) {
                return Ok(false);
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
