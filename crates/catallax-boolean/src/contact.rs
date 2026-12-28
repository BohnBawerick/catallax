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
//! Two parts that are made to fit are rarely placed to the last digit. With a
//! tolerance, faces of one solid may reach that far past a face of the other, or
//! stay that far short of it. Within one solid nothing is loosened. What this
//! proves is that no point of either boundary lies deeper than that in the other
//! solid. Take one that did, just so deep, with a ball round it inside the other
//! solid that touches its boundary. The surface that tells the two places apart
//! has the ball's point on one side and that boundary on the other, both but for
//! the tolerance, so the other solid would have to go on behind the surface. It
//! does not, since its faces there have their material in front. Such a proof
//! holds only where no neighbouring place is left out, so places are compared up
//! to several tolerances apart, and those that are neither within one tolerance
//! nor that far apart are left open. Two faces that run along each other with
//! their material on one side tell nothing unless neither leaves the other.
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
use side::{Round, Side, Slack, misses_arc};

const CODE: &str = "boolean.contact-ambiguous";

/// Two solids proven to share no interior.
#[derive(Clone, Debug)]
pub struct Contact {
    /// Whether a point on both boundaries was found, or two no farther apart than
    /// `within`. Without them the solids may still touch, or be apart.
    pub touching: bool,
    /// How thick anything they share may be where they meet: the tolerance used
    /// there, and how far the faces may lie from the faces they stand for. Zero
    /// where all is exact.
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
/// boundaries meet, or nothing thicker than `tolerance` there. `bound` gives how
/// far a face may lie from the face it stands for: zero for an exact one. A
/// tolerance above zero grows by the rounding of binary64 coordinates as large
/// as those at each place, and by no more.
pub fn share_no_interior(
    model: &Model,
    a: BodyId,
    b: BodyId,
    bound: &dyn Fn(FaceId) -> Rational,
    tolerance: &Rational,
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
    let mut owners: BTreeMap<SurfaceId, [bool; 2]> = BTreeMap::new();
    for (i, solid) in solids.iter().enumerate() {
        for &face in &solid.faces {
            owners.entry(model.face(face).surface).or_default()[i] = true;
        }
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
        tolerance: tolerance.clone(),
        owners,
        first: solids[0].faces.iter().copied().collect(),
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
    /// How thick anything the two solids share may be.
    tolerance: Rational,
    /// Which of the two solids have a face on each surface.
    owners: BTreeMap<SurfaceId, [bool; 2]>,
    first: BTreeSet<FaceId>,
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

/// How near two places have to be to meet, and how far apart not to.
struct Gaps {
    on: Rational,
    /// Nothing where the faces have a bound: their corners may be farther off.
    off: Option<Rational>,
    /// The same for the height over a plane, which the faces' bounds add to.
    high: [Rational; 2],
}

impl Gaps {
    /// Whether two places meet, for the square of the distance between them.
    /// Nothing where they neither do nor are clearly apart.
    fn meet(&self, square: &Real, dec: &mut Decider) -> Result<Option<bool>, Refusal> {
        if side::within(square, &self.on, dec)? {
            return Ok(Some(true));
        }
        Ok(match &self.off {
            Some(off) if *off == self.on => Some(false),
            Some(off) if !side::within(square, off, dec)? => Some(false),
            _ => None,
        })
    }
}

/// Where two places between flat faces meet.
enum Meeting {
    /// Not inside both: at most where one of them ends.
    Nowhere,
    /// At any one of these points, or at another like them.
    At(Vec<corner::V>),
    Unknown,
}

impl Meeting {
    /// At a point, nowhere, or neither for sure.
    fn of(met: Option<bool>, point: &Point3) -> Self {
        match met {
            Some(true) => Self::At(vec![near(point)]),
            Some(false) => Self::Nowhere,
            None => Self::Unknown,
        }
    }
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

/// Bits of the last place of a binary64 number that a coordinate may be off by
/// where a tolerance is asked for: four units, the rounding of the few products
/// and sums that place a point.
const LAST_PLACES: i64 = 2;

/// Places farther apart than this many tolerances have nothing to do with each
/// other. Those between one and this many are compared like any that meet, so
/// that no place is left out next to where another ends.
const NEAR: i64 = 16;

/// Two directions meet plainly where the squared sine between them is above
/// this: at six degrees or more.
const PLAIN: (i64, i64) = (1, 100);

/// The cosine of that angle.
const PLAIN_COSINE: f64 = 0.994;

/// Outward normals within a tolerance that agree by no more than this are
/// opposed or at right angles. What is behind both faces is then a crack too
/// sharp for anything thicker than the tolerance to come out of it.
const STEEP: f64 = 0.01;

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
                    if self.beside(solids, p, q, dec)? {
                        continue;
                    }
                    if self.end_between(solids, p, q, dec)? || self.ends_on(p, q, dec)? {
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
                within = within.max(self.between([p, q], 1, dec));
                meetings.push((p, q));
            }
        }
        for i in 0..2 {
            let all = self.boxes.solid_box(self.model, &solids[1 - i].faces, dec);
            let give = &self.room + &self.allowed(all.as_ref());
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

    /// The tolerance at coordinates as large as those of a box. Zero stays zero.
    fn allowed(&self, bounds: Option<&Box3>) -> Rational {
        if self.tolerance.is_zero() {
            return Rational::zero();
        }
        let far = bounds.map_or_else(Rational::zero, |bounds| {
            let ends = bounds.iter().flat_map(|b| [b.lo().abs(), b.hi().abs()]);
            ends.fold(Rational::zero(), Rational::max)
        });
        &self.tolerance + &far.mul_pow2(LAST_PLACES - 52)
    }

    /// How far two places may be from where they stand, or deep in each other,
    /// with that many tolerances.
    fn between(&mut self, [p, q]: [Place; 2], times: i64, dec: &mut Decider) -> Rational {
        let bounds = &self.most(&self.rounds[&p]) + &self.most(&self.rounds[&q]);
        if self.tolerance.is_zero() {
            return bounds;
        }
        let [x, y] = [self.place_box(p, dec), self.place_box(q, dec)];
        let allowed = self.allowed(x.as_ref()).max(self.allowed(y.as_ref()));
        &bounds + &(&allowed * &Rational::from_i64(times))
    }

    /// The distances that tell whether two places between flat faces meet.
    fn gaps(&mut self, p: Place, q: Place, dec: &mut Decider) -> Gaps {
        if self.tolerance.is_zero() {
            return Gaps {
                on: Rational::zero(),
                off: self.room.is_zero().then(Rational::zero),
                high: [self.room.clone(), self.room.clone()],
            };
        }
        let [x, y] = [self.place_box(p, dec), self.place_box(q, dec)];
        let allowed = self.allowed(x.as_ref()).max(self.allowed(y.as_ref()));
        // Planes that count as one may take the rest.
        let on = &allowed * &Rational::from_ratio(7, 8).expect("fixed ratio");
        let off = &allowed * &Rational::from_i64(NEAR);
        Gaps {
            high: [&self.room + &on, &self.room + &off],
            on,
            off: self.room.is_zero().then_some(off),
        }
    }

    /// How far two faces may be from each other and still have to be compared.
    fn beyond(&self, bounds: Option<&Box3>) -> Rational {
        &self.room + &(&self.allowed(bounds) * &Rational::from_i64(NEAR))
    }

    /// Whether a surface has a face of the same solid as a place.
    fn own(&self, surface: SurfaceId, place: Place) -> bool {
        let first = self.first.contains(&self.rounds[&place][0]);
        self.owners[&surface][usize::from(!first)]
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
        let give = self.between([p, q], NEAR, dec);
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
    /// bound, or a tolerance between them, wherever they come that near each
    /// other.
    fn alike(&mut self, f: FaceId, g: FaceId, dec: &mut Decider) -> Result<bool, Refusal> {
        let key = (f.min(g), f.max(g));
        if let Some(&alike) = self.alike.get(&key) {
            return Ok(alike);
        }
        let level = if self.tolerance.is_zero() {
            facing::LEVEL
        } else {
            STEEP
        };
        let exact = self.give[&f].is_zero() && self.give[&g].is_zero();
        let alike = if exact && self.tolerance.is_zero() {
            self.on_one_surface(f, g, dec)?.unwrap_or(false)
        } else {
            match self.facing(f, g, dec) {
                Some(most) => {
                    most > level && !self.bar_on(f, g, dec)? && !self.bar_on(g, f, dec)?
                }
                // One surface tells also where its shape is not known here.
                None => !exact || self.on_one_surface(f, g, dec)?.unwrap_or(true),
            }
        };
        self.alike.insert(key, alike);
        Ok(alike)
    }

    /// Whether the outward normals of two faces on one surface agree. Nothing for
    /// faces on two surfaces.
    fn on_one_surface(
        &mut self,
        f: FaceId,
        g: FaceId,
        dec: &mut Decider,
    ) -> Result<Option<bool>, Refusal> {
        let [x, y] = [f, g].map(|face| self.model.face(face).clone());
        Ok(match self.compared(x.surface, y.surface, dec)? {
            Some(true) => Some(match (self.surface(f), self.surface(g)) {
                (Surface::Plane(p), Surface::Plane(q)) => {
                    match sign(&p.normal.dot(&q.normal), dec, CODE) {
                        Ok(s) => (s == Sign::Positive) == (x.sense == y.sense),
                        Err(_) => dec.check_deadline().map(|()| true)?,
                    }
                }
                // Every other carrier is oriented away from its axis or centre.
                (Surface::BSpline(_), _) if x.surface != y.surface => true,
                _ => x.sense == y.sense,
            }),
            Some(false) => None,
            None => Some(true),
        })
    }

    /// Whether a face is the whole skin of a round bar in front of a flat face.
    /// Each of its circles has its lowest point where its normal points down, so
    /// near the flat face the normals of the two are opposed.
    fn bar_on(&mut self, flat: FaceId, bar: FaceId, dec: &mut Decider) -> Result<bool, Refusal> {
        let model = self.model;
        let skin = model.face(bar);
        let whole = |lp: &catallax_topology::LoopId| match model.loop_(*lp) {
            Loop::Coedges(coedges) => {
                coedges.len() == 1 && model.edge(model.coedge(coedges[0]).edge).start.is_none()
            }
            Loop::Vertex(_) => false,
        };
        Ok(matches!(self.surface(flat), Surface::Plane(_))
            && matches!(self.surface(bar), Surface::Cylinder(_))
            && skin.sense == Sense::Same
            && skin.loops.iter().all(whole)
            && self.all(flat, &[bar], true, dec)?)
    }

    /// The most the outward normals of two faces agree where the faces meet.
    fn facing(&mut self, f: FaceId, g: FaceId, dec: &mut Decider) -> Option<f64> {
        let out = [f, g].map(|face| self.model.face(face).sense == Sense::Same);
        self.agreement(f, g, out, dec)
    }

    /// The same for the surfaces of the faces, facing outwards or inwards.
    fn agreement(
        &mut self,
        f: FaceId,
        g: FaceId,
        out: [bool; 2],
        dec: &mut Decider,
    ) -> Option<f64> {
        let places = [Place::Face(f), Place::Face(g)];
        let loose = self.between(places, NEAR, dec).to_f64_nearest();
        // A tolerance makes directions one that differ by more than rounding.
        let turned = if self.tolerance.is_zero() {
            facing::TURNED
        } else {
            100.0 * facing::TURNED
        };
        facing::most([self.surface(f), self.surface(g)], out, loose, turned)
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
            if self
                .facing(face, other, dec)
                .is_some_and(|most| most < -0.5)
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
        let loose = self.between([Place::Face(f), Place::Face(g)], NEAR, dec);
        for (one, two) in [(f, g), (g, f)] {
            let Some(point) = self.sample(one, dec)? else {
                continue;
            };
            let off = if loose.is_zero() {
                let on = crate::face_contains(&mut self.scratch, two, &point, dec);
                settled(on.map(Some), dec)? == Some(false)
            } else {
                self.far_from(&point, &[two], &loose, dec)?
                    || (!self.tolerance.is_zero() && self.off_face(two, &point, &loose, dec)?)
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
        let gaps = self.gaps(p, q, dec);
        let found = match (p, q) {
            (Place::Face(f), Place::Face(g)) => {
                let (Surface::Plane(x), Surface::Plane(y)) = (self.surface(f), self.surface(g))
                else {
                    return Ok(Meeting::Unknown);
                };
                // Faces that have a bound, or a tolerance between them, must cross
                // at an angle it cannot hide.
                let turned = x.normal.cross(&y.normal).norm_squared();
                let least = if gaps.high[0].is_zero() {
                    Real::zero()
                } else {
                    let (over, under) = PLAIN;
                    let share = Real::from(Rational::from_ratio(over, under).expect("a ratio"));
                    &(&x.normal.norm_squared() * &y.normal.norm_squared()) * &share
                };
                sign(&(&turned - &least), dec, CODE).map(|found| match found {
                    Sign::Positive => Meeting::Nowhere,
                    _ => Meeting::Unknown,
                })
            }
            (Place::Face(face), place) | (place, Place::Face(face)) => {
                self.on_flat_face(place, face, &gaps, dec)
            }
            (Place::Vertex(v), Place::Vertex(w)) => {
                let [a, b] = [v, w].map(|v| self.position(v));
                let met = gaps.meet(&a.minus(&b).norm_squared(), dec);
                met.map(|met| Meeting::of(met, &a))
            }
            (Place::Vertex(v), Place::Edge(e)) | (Place::Edge(e), Place::Vertex(v)) => {
                self.on_edge(v, e, &gaps, dec)
            }
            (Place::Edge(e), Place::Edge(g)) => self.of_edges(e, g, &gaps, dec),
        };
        match found {
            Ok(meeting) => Ok(meeting),
            Err(_) => dec.check_deadline().map(|()| Meeting::Unknown),
        }
    }

    /// Where a corner meets a straight edge between its ends, which are corners
    /// of their own.
    fn on_edge(
        &self,
        v: VertexId,
        e: EdgeId,
        gaps: &Gaps,
        dec: &mut Decider,
    ) -> Result<Meeting, Refusal> {
        let point = self.position(v);
        let Some([a, b]) = self.straight(e, dec)? else {
            return Ok(Meeting::Unknown);
        };
        if side::on_segment(&point, &a, &b, &gaps.on, dec)? {
            for end in [&a, &b] {
                if side::within(&point.minus(end).norm_squared(), &gaps.on, dec)? {
                    return Ok(Meeting::Nowhere);
                }
            }
            return Ok(Meeting::of(Some(true), &point));
        }
        let apart = match &gaps.off {
            Some(off) => *off == gaps.on || !side::on_segment(&point, &a, &b, off, dec)?,
            None => false,
        };
        Ok(Meeting::of(apart.then_some(false), &point))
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
        gaps: &Gaps,
        dec: &mut Decider,
    ) -> Result<Meeting, Refusal> {
        let Surface::Plane(plane) = self.surface(face) else {
            return Ok(Meeting::Unknown);
        };
        let normal = &plane.normal;
        let square = normal.norm_squared();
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
                let level = if self.tolerance.is_zero() {
                    zero(&rise, dec)?
                } else {
                    let slight = &gaps.on * &Rational::from_ratio(1, 7).expect("fixed ratio");
                    side::within(&(&rise.square() / &square), &slight, dec)?
                };
                if level {
                    vec![a, b]
                } else {
                    if !self.tolerance.is_zero() {
                        if !side::crossed_by(plane, &climb, true, dec)? {
                            return Ok(Meeting::Unknown);
                        }
                        // An end that near the plane is a place of its own.
                        for end in [&a, &b] {
                            let high = &height(end).square() / &square;
                            if side::within(&high, &gaps.high[0], dec)? {
                                return Ok(Meeting::Nowhere);
                            }
                            if side::within(&high, &gaps.high[1], dec)? {
                                return Ok(Meeting::Unknown);
                            }
                        }
                    }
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
        // All of it is at one height over the plane, which the faces' bounds and
        // the tolerance may make up for. What counts is then where it stands on
        // the plane.
        let above = height(&ends[0]);
        let ends = if gaps.high[1].is_zero() {
            if !zero(&above, dec)? {
                return Ok(Meeting::Nowhere);
            }
            ends
        } else {
            let high = &above.square() / &square;
            if !side::within(&high, &gaps.high[0], dec)? {
                let near = gaps.high[0] != gaps.high[1] && side::within(&high, &gaps.high[1], dec)?;
                return Ok(if near {
                    Meeting::Unknown
                } else {
                    Meeting::Nowhere
                });
            }
            let foot = |p: &Point3| p.plus(&normal.scaled(&-(&height(p) / &square)));
            ends.iter().map(foot).collect()
        };
        if self.on_rim(&ends, face, &gaps.on, dec)? {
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
        let Some(mut stretches) = self.stretches(from, to, face, &gaps.high[1], dec)? else {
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
        // Lines that a small turn keeps from being one may cut off slivers.
        if !self.tolerance.is_zero() {
            let long = |[a, b]: &[Point3; 2]| b.minus(a).norm_squared().to_f64();
            stretches.sort_by(|x, y| long(y).total_cmp(&long(x)));
        }
        for [a, b] in stretches {
            let point = middle(&a, &b);
            if crate::face_contains(&mut self.scratch, face, &point, dec)?
                && !self.on_rim(std::slice::from_ref(&point), face, &gaps.on, dec)?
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
        loose: &Rational,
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
                    if Self::passes_circle(&form, from, &along, loose.to_f64_nearest()) {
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

    /// Whether a segment stays off a circle in its plane by more than `loose`,
    /// outside or inside.
    fn passes_circle(form: &CurveForm, from: &Point3, along: &Vector3, loose: f64) -> bool {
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
        let room = (radius + farthest).mul_add(1e-9, 2.0 * loose);
        nearest > radius + room || farthest < radius - room
    }

    /// Whether some points lie along one straight edge of a face, and with them
    /// all that is between.
    fn on_rim(
        &self,
        points: &[Point3],
        face: FaceId,
        loose: &Rational,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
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
                    along = along && side::on_segment(point, &a, &b, loose, dec)?;
                }
                if along {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// Where the insides of two straight edges meet.
    fn of_edges(
        &self,
        e: EdgeId,
        g: EdgeId,
        gaps: &Gaps,
        dec: &mut Decider,
    ) -> Result<Meeting, Refusal> {
        let (Some([a, b]), Some([c, d])) = (self.straight(e, dec)?, self.straight(g, dec)?) else {
            return Ok(Meeting::Unknown);
        };
        let (u, v, w) = (b.minus(&a), d.minus(&c), c.minus(&a));
        let common = u.cross(&v);
        let turned = common.norm_squared();
        let long = u.norm_squared();
        let exact = self.tolerance.is_zero();
        // How far the end of one edge is off the other's direction.
        let one_way = if exact {
            zero(&turned, dec)?
        } else {
            let slight = &gaps.on * &Rational::from_ratio(1, 7).expect("fixed ratio");
            side::within(&(&turned / &long), &slight, dec)?
        };
        if one_way {
            let away = w.cross(&u).norm_squared();
            let away = if exact { away } else { &away / &long };
            let met = gaps.meet(&away, dec)?;
            if met != Some(true) {
                return Ok(Meeting::of(met, &a));
            }
            // One line. What the two edges share of it, or
            // nothing where one ends before the other begins.
            let mut ends = [(Real::zero(), &a), (long.clone(), &b)];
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
            let mut shared = &ends[1].0 - &ends[0].0;
            if !exact {
                shared = &(&shared / &long.sqrt()) - &Real::from(gaps.on.clone());
            }
            if sign(&shared, dec, CODE)? != Sign::Positive {
                return Ok(Meeting::Nowhere);
            }
            return Ok(Meeting::At(spread(ends[0].1, ends[1].1)));
        }
        let off = w.dot(&common);
        if exact {
            if !zero(&off, dec)? {
                return Ok(Meeting::of(gaps.off.is_some().then_some(false), &a));
            }
        } else {
            let (over, under) = PLAIN;
            let share = Real::from(Rational::from_ratio(over, under).expect("a ratio"));
            let plain = &turned - &(&(&long * &v.norm_squared()) * &share);
            // The two lines come no nearer to each other than this.
            let met = gaps.meet(&(&off.square() / &turned), dec)?;
            if met == Some(false) {
                return Ok(Meeting::Nowhere);
            }
            if met.is_none() || sign(&plain, dec, CODE)? != Sign::Positive {
                return Ok(Meeting::Unknown);
            }
        }
        let mut on = Vec::new();
        for (along, from, way) in [
            (w.cross(&v).dot(&common), &a, &u),
            (w.cross(&u).dot(&common), &c, &v),
        ] {
            // Both are shares of `turned`.
            if sign(&along, dec, CODE)? != Sign::Positive
                || sign(&(&along - &turned), dec, CODE)? != Sign::Negative
            {
                return Ok(Meeting::Nowhere);
            }
            on.push(from.plus(&way.scaled(&(&along / &turned))));
        }
        if !exact {
            // Within the tolerance of an end they meet at that end, if at all.
            for (point, ends) in [(&on[0], [&a, &b]), (&on[1], [&c, &d])] {
                for end in ends {
                    if side::within(&point.minus(end).norm_squared(), &gaps.on, dec)? {
                        return Ok(Meeting::Nowhere);
                    }
                }
            }
        }
        Ok(Meeting::At(vec![near(&on[0])]))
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
        let loose = self.between([p, q], 1, dec).to_f64_nearest();
        // How far planes that count as one may come apart over the faces.
        let slight = if self.tolerance.is_zero() {
            0.0
        } else {
            self.gaps(p, q, dec).on.to_f64_nearest() / 14.0
        };
        let mut span = 0.0_f64;
        for &face in &faces {
            let Some(bounds) = self.place_box(Place::Face(face), dec) else {
                return dec.check_deadline().map(|()| None);
            };
            for side in &bounds {
                span = span.max((side.hi() - side.lo()).to_f64_nearest());
            }
        }
        // With what binary64 leaves in doubt of the sine of a small angle.
        let hidden = |turned: f64| (turned + 1e-15) * span <= slight;
        let mut planes: Vec<(corner::V, &Vector3)> = Vec::new();
        for &face in &faces {
            let Surface::Plane(plane) = self.surface(face) else {
                return Ok(None);
            };
            let normal = &plane.normal;
            let near = [normal.x.to_f64(), normal.y.to_f64(), normal.z.to_f64()];
            let Some(unit) = corner::unit(near) else {
                return Ok(None);
            };
            let turned = |other: corner::V| {
                let turned = corner::cross(unit, other);
                corner::dot(turned, turned).sqrt()
            };
            let close = planes.iter().find(|(other, _)| {
                let turned = turned(*other);
                turned <= corner::DOUBT || hidden(turned)
            });
            match close {
                None => planes.push((unit, normal)),
                Some((other, _)) if hidden(turned(*other)) => {}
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
            // How far one plane turns off the line that the other two share.
            let volume = corner::dot(normals[i], corner::cross(normals[j], normals[k]));
            let sine = |a: usize, b: usize| {
                let common = corner::cross(normals[a], normals[b]);
                corner::dot(common, common).sqrt()
            };
            let widest = sine(i, j).max(sine(j, k)).max(sine(i, k));
            if hidden(volume.abs() / widest) {
                continue;
            }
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
                    edges.push((other, bounds));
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
            let mut clear = true;
            for (edge, bounds) in &edges {
                clear = clear
                    && (gap(bounds, &here) > reach || self.off_line(*edge, &point, &reach, dec)?);
            }
            if clear && self.far_from(&point, &others, &reach, dec)? {
                return Ok(Some(radius));
            }
            radius /= 4.0;
        }
        Ok(None)
    }

    /// Whether a point is farther than `give` from the line of a straight edge. The
    /// box of a leaning one may be wide.
    fn off_line(
        &self,
        edge: Place,
        point: &Point3,
        give: &Rational,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let Place::Edge(edge) = edge else {
            return Ok(false);
        };
        let form = curve_form(self.model.geom(), self.model.edge(edge).curve, dec);
        let Some(form @ CurveForm::Line { .. }) = form.ok() else {
            return dec.check_deadline().map(|()| false);
        };
        let Some(away) = side::curve_distance(&form, point) else {
            return Ok(false);
        };
        let found = sign(&(&away - &Real::from(give.clone())), dec, CODE);
        Ok(settled(found.map(Some), dec)? == Some(Sign::Positive))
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

    /// Whether a face lies on a surface, or along it as closely as asked.
    fn along(
        &mut self,
        surface: SurfaceId,
        face: FaceId,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        if self.same(surface, self.model.face(face).surface, dec)? {
            return Ok(true);
        }
        let exact = self.tolerance.is_zero() && self.room.is_zero();
        Ok(!exact
            && !self.own(surface, Place::Face(face))
            && self.keeps(surface, face, true, dec)?
            && self.keeps(surface, face, false, dec)?)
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

    /// The same within a tolerance for a face that keeps to one side of a surface
    /// the other place lies on, and crosses it plainly wherever it reaches it.
    fn ends_on(&mut self, p: Place, q: Place, dec: &mut Decider) -> Result<bool, Refusal> {
        if self.tolerance.is_zero() {
            return Ok(false);
        }
        for (place, other) in [(p, q), (q, p)] {
            let Place::Face(face) = place else { continue };
            for next in self.rounds[&other].clone() {
                let surface = self.model.face(next).surface;
                if self.crosses_plainly(face, next, dec)
                    && (self.keeps(surface, face, true, dec)?
                        || self.keeps(surface, face, false, dec)?)
                {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// Whether the surfaces of two faces meet at six degrees or more everywhere.
    fn crosses_plainly(&mut self, f: FaceId, g: FaceId, dec: &mut Decider) -> bool {
        [true, false].into_iter().all(|out| {
            self.agreement(f, g, [true, out], dec)
                .is_some_and(|most| most < PLAIN_COSINE)
        })
    }

    /// Whether a place that keeps to one side of a plane reaches it only at its
    /// own ends.
    fn ends_at(&self, plane: &Plane, place: Place, dec: &mut Decider) -> Result<bool, Refusal> {
        let plain = !self.tolerance.is_zero();
        let edge = match place {
            Place::Face(face) => return side::crosses(plane, self.surface(face), plain, dec),
            Place::Vertex(_) => return Ok(false),
            Place::Edge(edge) => self.model.edge(edge),
        };
        let farthest = match curve_form(self.model.geom(), edge.curve, dec)? {
            CurveForm::Line { dir, .. } => return side::crossed_by(plane, &dir, plain, dec),
            _ if plain => return Ok(false),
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
        // edges tell whether they have a patch in common. Where they may lie off,
        // they are flush only if neither leaves the other.
        let inside = round.len() == 1
            && other.len() == 1
            && self.along(self.model.face(other[0]).surface, round[0], dec)?;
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
        q: Place,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let give = self.between([p, q], NEAR, dec);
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
        let carrier = self.carrier(surface);
        let slack = match reach {
            Reach::Strict => None,
            Reach::Clear => {
                let demand = self.demand(carrier, place, dec);
                if demand.is_none() {
                    let side = Side {
                        surface: carrier,
                        positive,
                        slack: None,
                        strict: true,
                    };
                    let kept = self.clears(&side, place, dec)?;
                    self.sides.insert(key, kept);
                    return Ok(kept);
                }
                demand
            }
            Reach::Closed => {
                // What the faces may lie off, and between the two solids the
                // tolerance.
                let mut give = match place {
                    Place::Face(face) => self.give[&face].clone(),
                    _ => Rational::zero(),
                };
                if let Some(own) = self.soft.get(&surface) {
                    give = &give + own;
                }
                if !self.tolerance.is_zero() && !self.own(surface, place) {
                    let bounds = self.place_box(place, dec);
                    give = &give + &self.allowed(bounds.as_ref());
                }
                self.slack(carrier, place, give, dec)
            }
        };
        let mut side = Side {
            surface: carrier,
            positive,
            slack: slack.as_ref(),
            strict: reach != Reach::Closed,
        };
        let mut kept = self.side_keeps(surface, &side, place, dec)?;
        // Round faces that lean against each other by more than a trace of the
        // tolerance get another share of it for that.
        let round = |surface: &Surface| !matches!(surface, Surface::Plane(_));
        if !kept
            && reach == Reach::Closed
            && !self.tolerance.is_zero()
            && let Some(slack) = &slack
            && (round(carrier) || self.rounds[&place].iter().any(|&f| round(self.surface(f))))
        {
            let leaning = slack.leaning();
            side.slack = Some(&leaning);
            kept = self.side_keeps(surface, &side, place, dec)?;
        }
        self.sides.insert(key, kept);
        Ok(kept)
    }

    fn side_keeps(
        &mut self,
        surface: SurfaceId,
        side: &Side<'_>,
        place: Place,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        if side.strict && !side.boxed() && self.clears(side, place, dec)? {
            return Ok(true);
        }
        match place {
            Place::Face(face) => self.face_keeps(Some(surface), side, face, dec),
            Place::Edge(edge) => self.edge_keeps(Some(surface), side, edge, dec),
            Place::Vertex(v) => {
                let p = self.model.geom().position(self.model.vertex(v).point);
                settled(side.point(&p, dec), dec)
            }
        }
    }

    /// The slack of a comparison, none where nothing may lie off.
    fn slack(
        &mut self,
        surface: &Surface,
        place: Place,
        give: Rational,
        dec: &mut Decider,
    ) -> Option<Slack> {
        if give.is_zero() {
            return None;
        }
        Some(Slack::upright(&give, self.reach(surface, place, dec)?))
    }

    /// The slack of a place that has to be farther away than any two may lie off.
    fn demand(&mut self, surface: &Surface, place: Place, dec: &mut Decider) -> Option<Slack> {
        let bounds = self.place_box(place, dec);
        let room = self.beyond(bounds.as_ref());
        let reach = self.reach(surface, place, dec)?;
        Some(Slack::apart(&room, reach))
    }

    /// A bound of the squared distances between the points of a place and the origins of
    /// its faces' surfaces and of another surface.
    fn reach(&mut self, surface: &Surface, place: Place, dec: &mut Decider) -> Option<Rational> {
        let mut all = self.place_box(place, dec)?;
        let faces = self.rounds[&place].clone();
        let carriers = faces.into_iter().map(|face| self.surface(face));
        for carrier in carriers.chain([surface]) {
            if let Some(origin) = side::origin(carrier) {
                let at = TrimBounds::point(origin, dec)?;
                all = std::array::from_fn(|i| all[i].hull(&at[i]));
            }
        }
        Some(
            all.iter()
                .map(|b| b.hi() - b.lo())
                .fold(Rational::zero(), |sum, width| &sum + &(&width * &width)),
        )
    }

    /// Whether a place, and every place as far off it as faces may lie, keeps
    /// to a side.
    fn clears(
        &mut self,
        side: &Side<'_>,
        place: Place,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let bounds = self.place_box(place, dec);
        let room = self.beyond(bounds.as_ref());
        if let Some(bounds) = bounds
            && settled(side.strictly(&grown(&bounds, &room), dec), dec)?
        {
            return Ok(true);
        }
        // An edge or a corner lies on every face round it.
        let faces = self.rounds[&place].clone();
        for face in faces {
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
            && side.boxed()
            && settled(side.strictly(&bounds, dec), dec)?
        {
            return Ok(true);
        }
        dec.check_deadline()?;
        if self.model.face(face).loops.is_empty() {
            return Ok(false);
        }
        if !self.corners_keep(side, face, dec)? {
            return Ok(false);
        }
        if side.boxed() && self.pieces_clear(side, face, &Rational::zero(), dec)? {
            return Ok(true);
        }
        if !self.outline_keeps(id, side, face, dec)? {
            return Ok(false);
        }
        let mut shift = Rational::zero();
        let extrema = side.extrema(self.carrier(own), &mut shift, dec);
        let Some(extrema) = settled(extrema, dec)? else {
            return Ok(false);
        };
        let left = side.left(&shift);
        let side = &side.with(left.as_ref());
        if !shift.is_zero()
            && !(self.corners_keep(side, face, dec)? && self.outline_keeps(id, side, face, dec)?)
        {
            return Ok(false);
        }
        for point in extrema {
            if settled(side.point(&point, dec), dec)? {
                continue;
            }
            // With slack the point is only near the carrier, and beside it no face
            // would hold it.
            let point = match side.slack {
                None => Some(point),
                Some(_) => rational(near(&point)).and_then(|p| side::foot(self.carrier(own), &p)),
            };
            let Some(point) = point else {
                return Ok(false);
            };
            match crate::face_contains(&mut self.scratch, face, &point, dec) {
                Ok(false) => {}
                Ok(true) => return Ok(false),
                Err(_) => return dec.check_deadline().map(|()| false),
            }
        }
        Ok(true)
    }

    /// Whether the lone corners of a face's outline keep to a side.
    fn corners_keep(
        &self,
        side: &Side<'_>,
        face: FaceId,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        for &lp in &self.model.face(face).loops {
            if let Loop::Vertex(v) = self.model.loop_(lp)
                && !settled(side.point(&self.position(*v), dec), dec)?
            {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Whether every edge of a face keeps to a side.
    fn outline_keeps(
        &mut self,
        id: Option<SurfaceId>,
        side: &Side<'_>,
        face: FaceId,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let model = self.model;
        let mut edges = Vec::new();
        for &lp in &model.face(face).loops {
            if let Loop::Coedges(coedges) = model.loop_(lp) {
                edges.extend(coedges.iter().map(|&c| model.coedge(c).edge));
            }
        }
        edges.sort_unstable();
        edges.dedup();
        for edge in edges {
            if !self.edge_keeps(id, side, edge, dec)? {
                return Ok(false);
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
            && side.boxed()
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
        let mut samples = Vec::new();
        for place in vertices.into_iter().map(Place::Vertex) {
            samples.extend(self.point_in(place, dec)?);
        }
        let mut faces = shell.iter();
        let mut round = shell.iter().filter(|_| !give.is_zero());
        loop {
            // Corners first, then a point in each face. Within a tolerance that
            // one may be where the solids touch, so round faces give more.
            let point = if samples.is_empty() {
                if let Some(&face) = faces.next() {
                    samples.extend(self.sample(face, dec)?);
                } else if let Some(&face) = round.next() {
                    for point in side::around(self.surface(face)) {
                        let on = crate::face_contains(&mut self.scratch, face, &point, dec);
                        if settled(on, dec)? {
                            samples.push(point);
                        }
                    }
                } else {
                    break;
                }
                continue;
            } else {
                samples.remove(0)
            };
            let inside = match crate::containment::faces(&mut self.scratch, other, &point, dec) {
                Outcome::Proven(Containment::Outside) => false,
                Outcome::Proven(Containment::Inside) => true,
                _ => {
                    dec.check_deadline()?;
                    continue;
                }
            };
            // A point that near the other solid's boundary tells nothing.
            if give.is_zero() || self.far_from(&point, other, give, dec)? {
                return Ok(!inside);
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
        self.off_rim(face, point, give, dec)
    }

    /// The same for a point near a curved surface.
    fn off_face(
        &mut self,
        face: FaceId,
        point: &Point3,
        give: &Rational,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let Some(foot) = side::foot(self.surface(face), point) else {
            return Ok(false);
        };
        let on = crate::face_contains(&mut self.scratch, face, &foot, dec);
        Ok(settled(on.map(Some), dec)? == Some(false) && self.off_rim(face, point, give, dec)?)
    }

    /// Whether a point is farther than `give` from every edge of a face.
    fn off_rim(
        &self,
        face: FaceId,
        point: &Point3,
        give: &Rational,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let length = Real::from(give.clone());
        for &lp in &self.model.face(face).loops {
            let Loop::Coedges(coedges) = self.model.loop_(lp) else {
                return Ok(false);
            };
            for &coedge in coedges {
                let edge = self.model.coedge(coedge).edge;
                let form = curve_form(self.model.geom(), self.model.edge(edge).curve, dec);
                let Some(away) = form
                    .ok()
                    .and_then(|form| side::curve_distance(&form, point))
                else {
                    return dec.check_deadline().map(|()| false);
                };
                let found = sign(&(&away - &length), dec, CODE);
                if settled(found.map(Some), dec)? == Some(Sign::Positive) {
                    continue;
                }
                // The point may lie on the line of an edge beyond its ends.
                let beyond = self.straight(edge, dec).and_then(|ends| match ends {
                    Some([a, b]) => side::on_segment(point, &a, &b, give, dec).map(|on| !on),
                    None => Ok(false),
                });
                if !settled(beyond, dec)? {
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
                if settled(on, dec)? || self.near(place, face, &point, dec)? {
                    return Ok(true);
                }
            }
        }
        // Round faces may come together where neither has a point of its own.
        for &(p, q) in meetings {
            if let (Place::Face(f), Place::Face(g)) = (p, q)
                && !self.tolerance.is_zero()
                && (self.closest(f, g, dec)? || self.closest(g, f, dec)?)
            {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Whether the points of a face's surface that come farthest to another
    /// surface are on the face, and no farther from the other than the tolerance.
    fn closest(&mut self, face: FaceId, other: FaceId, dec: &mut Decider) -> Result<bool, Refusal> {
        let slack = self.slack(
            self.surface(other),
            Place::Face(face),
            self.tolerance.clone(),
            dec,
        );
        let slack = slack.map(|slack| slack.leaning());
        for positive in [true, false] {
            let side = Side {
                surface: self.surface(other),
                positive,
                slack: slack.as_ref(),
                strict: false,
            };
            let points = side.extrema(self.surface(face), &mut Rational::zero(), dec);
            for point in settled(points, dec)?.unwrap_or_default() {
                let Some(point) = rational(near(&point)) else {
                    continue;
                };
                let feet = [face, other].map(|face| side::foot(self.surface(face), &point));
                let [Some(one), Some(two)] = feet else {
                    continue;
                };
                let at = TrimBounds::point(&point, dec);
                let allowed = self.allowed(at.as_ref());
                let apart = one.minus(&two).norm_squared();
                if settled(side::within(&apart, &allowed, dec), dec)? {
                    let mut on = true;
                    for (face, foot) in [(face, &one), (other, &two)] {
                        let found = crate::face_contains(&mut self.scratch, face, foot, dec);
                        on = on && settled(found, dec)?;
                    }
                    if on {
                        return Ok(true);
                    }
                }
            }
        }
        Ok(false)
    }

    /// Whether a point of a place is no farther from a face than the tolerance:
    /// its foot on the surface lies in the face.
    fn near(
        &mut self,
        place: Place,
        face: FaceId,
        point: &Point3,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        if self.tolerance.is_zero() {
            return Ok(false);
        }
        let surface = self.surface(face);
        let bounds = self.place_box(place, dec);
        let slack = Slack {
            give: self.allowed(bounds.as_ref()),
            reach: Rational::zero(),
            turn: Rational::zero(),
        };
        for positive in [true, false] {
            let side = Side {
                surface,
                positive,
                slack: Some(&slack),
                strict: false,
            };
            if !settled(side.point(point, dec), dec)? {
                return Ok(false);
            }
        }
        let Some(foot) = side::foot(surface, point) else {
            return Ok(false);
        };
        let on = crate::face_contains(&mut self.scratch, face, &foot, dec);
        settled(on, dec)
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
