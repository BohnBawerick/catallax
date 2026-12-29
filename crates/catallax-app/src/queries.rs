//! Exact application queries on retained B-rep bodies, independent of display.
//!
//! Inputs and source handles belong to one model. Sections and contact patches
//! own a private model containing their new definitions. Persist origins rather
//! than handles across edits. Refusals keep the underlying decision and input
//! counts. Queries spend the caller's active allowance, or the application
//! 100M default when called alone. They never publish a partial answer.

use std::collections::{BTreeMap, BTreeSet};

use catallax_boolean::{
    BoolOp, FaceClass, Interiors, boolean, boundaries_meet, classify, imprint, intersect,
    share_no_interior,
};
use catallax_features::Built;
use catallax_measure::{Accuracy, Enclosure, Fit};
use catallax_numbers::{
    Answer, Answered, Decider, MarkLog, Outcome, Rational, Real, Refusal, StrictSign,
    operation_budget_active, with_operation_budget,
};
use catallax_recipe::StepId;
use catallax_shapes::{
    Circle, Curve, CurveId, Isometry, Point3, PointId, RPoint3, RVector3, SplineSupport, Surface,
    Vector3,
};
use catallax_topology::{BodyId, EdgeId, FaceId, Loop, Model, Sense, transformed_body};

use crate::{
    ApplicationBody, DEFAULT_BUILD_WORK,
    curves::{CurveSpan, EdgeCurve, edge_curve},
};

/// Size of one queried operand, available even when the query refuses.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BodyCounts {
    /// Model-local operand.
    pub body: BodyId,
    /// Number of faces.
    pub faces: usize,
    /// Number of non-planar faces.
    pub curved_faces: usize,
    /// Number of edges.
    pub edges: usize,
    /// Number of vertices.
    pub vertices: usize,
}

/// A query stopped without replacing exact geometry by display samples.
#[derive(Clone, Debug)]
pub struct QueryRefusal {
    /// Stable underlying code, explanation and any undecided numeric bound.
    pub refusal: Refusal,
    /// Operand sizes in argument order.
    pub operands: Vec<BodyCounts>,
}

impl std::fmt::Display for QueryRefusal {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}; operands: {:?}", self.refusal, self.operands)
    }
}
impl std::error::Error for QueryRefusal {}

/// A plane with exact rational coordinates. Normal length has no meaning.
#[derive(Clone, Debug)]
pub struct SectionPlane {
    /// A point on the plane, in millimetres.
    pub origin: RPoint3,
    /// Nonzero normal, in model coordinates.
    pub normal: RVector3,
}

/// One exact piece of a section: a cut across one face, or an edge of the
/// body that lies in the plane.
#[derive(Clone, Debug)]
pub struct SectionArc {
    /// Carrier in [`SectionCurves::model`]: the exact intersection of a
    /// face's surface with the plane, or the edge's own curve.
    pub curve: CurveId,
    /// Start along the carrier's natural direction; `None` with `end` for
    /// the whole closed carrier. An edge with one vertex on a closed carrier
    /// starts and ends there.
    pub start: Option<PointId>,
    /// End along the carrier's natural direction.
    pub end: Option<PointId>,
    /// Faces of the body the piece lies on, in `faces_of_body` order: the
    /// one face it cuts across, or the faces of the edge.
    pub faces: Vec<FaceId>,
    /// The edge, for an edge of the body that lies in the plane.
    pub edge: Option<EdgeId>,
}

/// Trimmed section definitions and isolated contact points.
#[derive(Clone, Debug)]
pub struct SectionCurves {
    /// Owns every curve and point handle below. The input model is untouched;
    /// edge and face ids are the input body's.
    pub model: Model,
    /// Edges in the plane in edge order, then cuts in face order, each face's
    /// cuts in carrier order and then along the carrier.
    pub curves: Vec<SectionArc>,
    /// Isolated contacts, not silently discarded as an empty section: tangent
    /// points, and vertices that touch the plane off every curve.
    pub points: Vec<PointId>,
}

/// An immediate source of section topology.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SectionSource<Id> {
    /// A face or edge of the original input body, not of the cutter.
    Original(Id),
    /// A cap face in [`SectionSolid::model`]. For a cap face this is its own
    /// ID; for an edge it is a cap whose boundary uses that edge.
    Cap(FaceId),
}

/// A closed solid clipped to the retained side of a drawing section.
#[derive(Clone, Debug)]
pub struct SectionSolid {
    /// Owns the clipped body. The input model is unchanged.
    pub model: Model,
    /// The body on the side opposite the section normal.
    pub body: BodyId,
    /// Every retained face's sources, keyed by face ID in the clipped body.
    /// A merged face may have more than one source.
    pub face_sources: BTreeMap<FaceId, Vec<SectionSource<FaceId>>>,
    /// Every retained edge's sources, keyed by edge ID in the clipped body.
    /// A new cut edge points to its cap instead of claiming an input edge.
    pub edge_sources: BTreeMap<EdgeId, Vec<SectionSource<EdgeId>>>,
}

/// Orthographic outline generators in model coordinates, before projection.
#[derive(Clone, Debug)]
pub struct Silhouette {
    /// Exact visible boundary edges of a proven convex polyhedron.
    pub edges: Vec<EdgeCurve>,
    /// Smooth contours of whole spheres, paired with their source face.
    pub circles: Vec<(FaceId, Circle)>,
}

/// One exact shared boundary patch, split at the other body's trims.
#[derive(Clone, Debug)]
pub struct ContactPatch {
    /// Face in [`ContactFaces::model`]. Origins retain its source identity.
    pub face: FaceId,
    /// `OnSame` for equally oriented shared boundaries; `OnOpposite` for
    /// opposing boundaries. These are area contacts, not edge or point touches.
    pub orientation: FaceClass,
}

/// Shared boundary patches on both operands, including partial-face contacts.
#[derive(Clone, Debug)]
pub struct ContactFaces {
    /// Owns the clipped faces and their exact boundary definitions.
    pub model: Model,
    /// Patches of the first operand.
    pub first: Vec<ContactPatch>,
    /// Patches of the second operand, without assuming a one-to-one pairing.
    pub second: Vec<ContactPatch>,
}

/// Proven relation between two closed B-rep solids. Undecided distances
/// return a [`QueryRefusal`], never an inferred clear answer.
#[derive(Clone, Debug)]
pub enum BodyRelation {
    /// Strictly positive overlap volume, in cubic millimetres.
    Clash {
        /// Enclosure with a strictly positive lower endpoint. It may be too wide
        /// to show as a volume; see [`Self::size`].
        overlap: Enclosure,
    },
    /// Global minimum distance between disjoint solids, in millimetres.
    /// The lower endpoint is strictly positive.
    Clear {
        /// Enclosure of the minimum over both complete solids. It may be too
        /// wide to show as a gap; see [`Self::size`]. The solids keep its lower
        /// endpoint for certain.
        gap: Enclosure,
    },
    /// The boundaries meet and the interiors are disjoint: the overlap
    /// volume and the minimum gap are both proven zero, as for a part
    /// resting flush on another.
    Contact,
}

impl BodyRelation {
    /// The overlap volume or the gap as a number to show, or `None` where its
    /// size is not known, and for a contact. A range is a size where it leaves
    /// no more open than it proves. A wider one shows that the solids overlap,
    /// or are apart, and not by how much.
    pub fn size(&self) -> Option<&Enclosure> {
        match self {
            Self::Clash { overlap: range } | Self::Clear { gap: range } => {
                (range.width() <= range.lo).then_some(range)
            }
            Self::Contact => None,
        }
    }
}

/// Code of the mark on a contact between faces that are not all exact. Its
/// bound is how far apart, or how deep in each other, the parts may be there.
pub const CONTACT_WITHIN: &str = "app.contact-within";

pub(crate) fn query<T>(
    model: &Model,
    bodies: &[BodyId],
    run: impl FnOnce() -> Answered<T>,
) -> Result<Answer<T>, QueryRefusal> {
    query_with_allowance(model, bodies, DEFAULT_BUILD_WORK, run)
}

/// Drawing queries have no application work limit. An explicit caller
/// allowance and the decider's cancellation checkpoints still apply.
pub(crate) fn drawing_query<T>(
    model: &Model,
    bodies: &[BodyId],
    run: impl FnOnce() -> Answered<T>,
) -> Result<Answer<T>, QueryRefusal> {
    query_with_allowance(model, bodies, u64::MAX, run)
}

fn query_with_allowance<T>(
    model: &Model,
    bodies: &[BodyId],
    allowance: u64,
    run: impl FnOnce() -> Answered<T>,
) -> Result<Answer<T>, QueryRefusal> {
    let run = || catallax_numbers::guard(run).and_then(|answer| answer);
    let result = if operation_budget_active() {
        run()
    } else {
        let (result, work) = with_operation_budget(allowance, run);
        if work.exhausted && result.is_ok() {
            Err(Refusal::new(
                "application.work-limit",
                "aggregate query work exhausted",
            ))
        } else {
            result
        }
    };
    result.map_err(|refusal| query_refusal(model, bodies, refusal))
}

/// `refusal` with the sizes of the query's operands, in argument order.
pub(crate) fn query_refusal(model: &Model, bodies: &[BodyId], refusal: Refusal) -> QueryRefusal {
    QueryRefusal {
        refusal,
        operands: bodies
            .iter()
            .map(|&body| {
                let faces = model.faces_of_body(body);
                BodyCounts {
                    body,
                    faces: faces.len(),
                    curved_faces: faces
                        .iter()
                        .filter(|&&face| {
                            !matches!(
                                model.geom().surface(model.face(face).surface),
                                Surface::Plane(_)
                            )
                        })
                        .count(),
                    edges: model.edges_of_body(body).len(),
                    vertices: model.vertices_of_body(body).len(),
                }
            })
            .collect(),
    }
}

pub(crate) fn sign(value: &Real, dec: &mut Decider) -> Result<i8, Refusal> {
    match dec.sign(value) {
        Outcome::Proven(StrictSign::Positive) => Ok(1),
        Outcome::Proven(StrictSign::Negative) => Ok(-1),
        Outcome::ProvenCoincident(_) => Ok(0),
        Outcome::NotExact(n) => Err(Refusal::from(n)),
        Outcome::Refused(r) => Err(r),
    }
}

/// Section a body by a rational plane, face by face (`views/section.rs`,
/// OpenCASCADE's `BOPAlgo_Section` pattern against an unbounded plane). Each
/// face's surface meets the plane in exact curves, cut where the face
/// boundary crosses the plane and kept where the face holds them. A planar
/// face in the plane contributes its boundary edges; every edge of the body
/// that lies in the plane appears once, under its own id. Intersection and
/// membership refusals keep their own codes.
pub fn section_curves(
    model: &Model,
    body: BodyId,
    plane: &SectionPlane,
    dec: &mut Decider,
) -> Result<Answer<SectionCurves>, QueryRefusal> {
    drawing_query(model, &[body], || {
        dec.check_deadline()?;
        if plane.normal.is_zero() {
            return Err(Refusal::new("app.section-normal", "section normal is zero"));
        }
        crate::views::section::plane_section(model, body, &plane.origin, &plane.normal, dec)
    })
}

/// Clip a solid to the negative half-space of a rational plane. The new
/// planar face caps the cut so a hidden-line view along the normal sees the
/// section and the geometry behind it. The section maps the view's face
/// and edge IDs to original body IDs or cap faces. Use [`section_curves`]
/// for the cut curves alone, including isolated contacts.
pub fn section_solid(
    model: &Model,
    body: BodyId,
    plane: &SectionPlane,
    dec: &mut Decider,
) -> Result<Answer<SectionSolid>, QueryRefusal> {
    drawing_query(model, &[body], || {
        dec.check_deadline()?;
        if plane.normal.is_zero() {
            return Err(Refusal::new("app.section-normal", "section normal is zero"));
        }
        crate::views::section::cut_solid(model, body, plane, dec)
    })
}

/// Exact orthographic outline for a single convex planar solid or a whole
/// sphere, with or without hollows. Direction points toward the viewer. Every polyhedral vertex must
/// lie in every outward face halfspace; nonconvex and other curved bodies
/// refuse rather than returning hidden or incomplete contour edges.
pub fn silhouette(
    model: &Model,
    body: BodyId,
    direction: &RVector3,
    dec: &mut Decider,
) -> Result<Answer<Silhouette>, QueryRefusal> {
    drawing_query(model, &[body], || {
        dec.check_deadline()?;
        if direction.is_zero() {
            return Err(Refusal::new(
                "app.silhouette-direction",
                "view direction is zero",
            ));
        }
        let faces = model.faces_of_body(body);
        let empty = || Silhouette {
            edges: Vec::new(),
            circles: Vec::new(),
        };
        let marks = model.body(body).marks.clone();
        if faces.is_empty() {
            return Ok(Answer::with_marks(empty(), marks));
        }
        let [lump] = model.body(body).lumps[..] else {
            return Err(Refusal::new(
                "app.silhouette-occlusion",
                "outline needs one piece; occlusion between pieces is unfinished",
            ));
        };
        // A hollow lies inside the outer shell and never shows in the outline.
        let faces = model.shell(model.lump(lump).shells[0]).faces.clone();
        let direction = direction.to_real();
        if faces.len() == 1 {
            let face = model.face(faces[0]);
            if face.loops.is_empty()
                && face.sense == Sense::Same
                && let Surface::Sphere(sphere) = model.geom().surface(face.surface)
            {
                let reference = perpendicular(&direction, dec)?;
                let circle = Circle {
                    center: sphere.center.clone(),
                    normal: direction,
                    radius_sq: sphere.radius.square(),
                    ref_dir: reference,
                };
                return Ok(Answer::with_marks(
                    Silhouette {
                        edges: Vec::new(),
                        circles: vec![(faces[0], circle)],
                    },
                    marks,
                ));
            }
        }
        let vertices = model.vertices_of_body(body);
        let mut uses: BTreeMap<EdgeId, Vec<i8>> = BTreeMap::new();
        for &face in &faces {
            dec.check_deadline()?;
            let stored = model.face(face);
            let Surface::Plane(plane) = model.geom().surface(stored.surface) else {
                return Err(Refusal::new(
                    "app.silhouette-surface",
                    "smooth contour trimming is unfinished for this surface",
                ));
            };
            let normal = plane
                .normal
                .scaled(&Real::from(if stored.sense == Sense::Same {
                    1
                } else {
                    -1
                }));
            for &vertex in &vertices {
                let point = model.geom().position(model.vertex(vertex).point);
                if sign(&point.minus(&plane.origin).dot(&normal), dec)? > 0 {
                    return Err(Refusal::new(
                        "app.silhouette-nonconvex",
                        "a vertex lies outside an outward face halfspace; visibility splitting is unfinished",
                    ));
                }
            }
            let facing = sign(&normal.dot(&direction), dec)?;
            for &lp in &stored.loops {
                let Loop::Coedges(coedges) = model.loop_(lp) else {
                    return Err(Refusal::new(
                        "app.silhouette-boundary",
                        "convex planar contour requires finite line boundaries",
                    ));
                };
                for &coedge in coedges {
                    uses.entry(model.coedge(coedge).edge)
                        .or_default()
                        .push(facing);
                }
            }
        }
        let mut result = empty();
        for (edge, facing) in uses {
            let curve = edge_curve(model, body, edge, dec)?;
            if !matches!(curve.span, CurveSpan::Line) || facing.len() != 2 {
                return Err(Refusal::new(
                    "app.silhouette-boundary",
                    "convex planar contour requires two face uses per finite line",
                ));
            }
            if facing.contains(&1) && facing.iter().any(|&f| f <= 0) {
                result.edges.push(curve);
            }
        }
        Ok(Answer::with_marks(result, marks))
    })
}

pub(crate) fn perpendicular(normal: &Vector3, dec: &mut Decider) -> Result<Vector3, Refusal> {
    for axis in [
        Vector3::new(Real::one(), Real::zero(), Real::zero()),
        Vector3::new(Real::zero(), Real::one(), Real::zero()),
    ] {
        let cross = normal.cross(&axis);
        if sign(&cross.norm_squared(), dec)? != 0 {
            return Ok(cross);
        }
    }
    Err(Refusal::new(
        "app.silhouette-direction",
        "view direction is zero",
    ))
}

/// Two turned bodies where the first was made, in a copy of the model. What
/// stands between two bodies does not change with a turn that both share, and
/// their numbers are plainer without it. Nothing for bodies without one.
fn in_common_frame(
    model: &Model,
    bodies: [BodyId; 2],
    dec: &mut Decider,
) -> Result<Option<(Model, [BodyId; 2])>, Refusal> {
    if bodies.iter().any(|&body| model.placement(body).is_none()) {
        return Ok(None);
    }
    let mut scratch = model.clone();
    let frame = catallax_topology::common_frame(&mut scratch, bodies, dec)?;
    Ok(frame.map(|frame| (scratch, frame.bodies)))
}

/// Proved overlap volume by regularised exact intersection and the existing
/// volume integrator. Empty intersection is a successful zero, never an error.
/// Volume is an enclosure at the requested accuracy, with all marks retained.
pub fn overlap_volume(
    model: &Model,
    first: BodyId,
    second: BodyId,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Result<Answer<Enclosure>, QueryRefusal> {
    query(model, &[first, second], || {
        dec.check_deadline()?;
        let framed = in_common_frame(model, [first, second], dec)?;
        let (mut scratch, [first, second]) =
            framed.unwrap_or_else(|| (model.clone(), [first, second]));
        let result =
            boolean(&mut scratch, first, second, BoolOp::Intersect, dec).map_err(|e| e.refusal)?;
        let mut volume = catallax_measure::volume(&scratch, result.body, accuracy, dec)?;
        volume.marks.extend(&result.marks);
        Ok(volume)
    })
}

/// Classify retained, already placed bodies using the existing exact overlap
/// query, then the minimum distance between their closed boundaries
/// ([`catallax_measure::solid_gap`]). Zero overlap must be proved before that
/// query's noncrossing precondition holds; solids whose proven boxes are
/// strictly apart have zero overlap without the Boolean. Empty operands
/// retain a typed refusal. A gap whose lower bound is proven positive is
/// clear; an enclosure wider than the caller's accuracy carries the
/// `measure.accuracy-not-reached` mark, the bounded answer kind. Zero
/// overlap with a proven zero gap is [`BodyRelation::Contact`].
///
/// Solids that may touch are first told apart where their boundaries come
/// together ([`share_no_interior`]): a face on a face, a pin in its bore, a
/// line or a corner on a face. A proof there needs no Boolean, whatever the
/// rest of the parts looks like.
///
/// Where the overlap Boolean refuses or leaves the overlap unresolved, the
/// pair is decided from boundary samples instead: a boundary point strictly
/// inside the other solid proves a clash, boundaries proven apart with every
/// shell outside the other solid prove a clear pair, and one solid wholly
/// inside the other overlaps by its own volume. A clash proven from a sample
/// encloses the overlap between an inscribed ball and the boxes' overlap,
/// the bounded kind. A pair still undecided keeps the Boolean's refusal.
///
/// Solids whose proven boxes are apart, in the model axes or in a frame of a
/// planar face normal, are clear without a Boolean. So are solids whose
/// boundaries the search for their nearest place proves apart
/// ([`catallax_measure::clear_gap`]) with every shell outside the other
/// solid. This holds for any faces in any position.
///
/// Two solids that were turned are compared where the first was made, because
/// a turn that both share says nothing about the pair.
///
/// Only where the path above spends the request, in the Boolean or in the
/// samples, does its work go back to the allowance and a staged search run
/// in its place: a sample whose classification spends the request is then
/// unknown, with its work given back, up to the work the first path spent. A pair the first path answers keeps its answer, marks and
/// work at any allowance.
///
/// A body whose construction carries a distance bound, such as a fitted
/// rolling-ball fillet, answers for its definition, which lies within that
/// bound of the built faces: clear only when the solids are proven apart by
/// more than the two bodies' bounds together, with the gap widened by them on
/// both sides. The bound belongs to the faces that have it, so solids that
/// touch where every face is exact are in contact as any others are. Where a
/// face with a bound is among those that meet, contact holds to within that
/// bound and carries the [`CONTACT_WITHIN`] mark. Planes merged below the
/// modelling tolerance leave no such doubt: the merged solid is the one meant. A clash needs a ball inside
/// both solids larger than the bounds. Any other pair refuses
/// `app.relation-construction-bound`. A tolerance a part's faces, edges or
/// corners store counts as such a bound.
///
/// This is the exact relation: parts that miss each other by one digit are clear,
/// and parts that overlap by one clash. A clash check asks
/// [`body_relation_within`].
pub fn body_relation(
    model: &Model,
    first: BodyId,
    second: BodyId,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Result<Answer<BodyRelation>, QueryRefusal> {
    body_relation_within(model, first, second, &Rational::zero(), accuracy, dec)
}

/// How thick what two parts share, or what separates them, may be where they
/// touch: 1e-6 mm. Parasolid takes 1e-5 and OpenCASCADE 1e-7.
pub fn contact_tolerance() -> Rational {
    Rational::from_ratio(1, 1_000_000).expect("fixed ratio")
}

/// [`body_relation`] for parts placed to fit, not to the last digit: the rule for
/// a clash check. Two lengths decide, for any faces in any position: how deep a
/// place of either boundary lies in the other solid at most, and how far apart
/// the boundaries are at least. Solids are in contact where neither is more than
/// `tolerance`. Nothing is moved or rounded for it. The tolerance grows only by
/// the rounding of binary64 coordinates as large as those where the solids meet,
/// and by the bounds that imported or fitted faces carry where those faces meet.
///
/// Contact without the [`CONTACT_WITHIN`] mark is exact. With it, the mark's
/// bound is the length proved. A clash has a place deeper than the tolerance,
/// and a gap a lower end above it. Solids that are too near the tolerance to
/// tell refuse `app.relation-overlap`. A tolerance of zero is `body_relation`.
pub fn body_relation_within(
    model: &Model,
    first: BodyId,
    second: BodyId,
    tolerance: &Rational,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Result<Answer<BodyRelation>, QueryRefusal> {
    if *tolerance < Rational::zero() {
        return query(model, &[first, second], || {
            Err(Refusal::new(
                "app.relation-tolerance",
                "a contact tolerance must be nonnegative",
            ))
        });
    }
    query(model, &[first, second], || {
        relate(model, first, second, tolerance, accuracy, dec)
    })
}

/// Contact, with the thickness it is proved to where that is not zero.
fn touch(mut marks: MarkLog, within: Rational) -> Answer<BodyRelation> {
    if !within.is_zero() {
        marks.push(catallax_numbers::Mark::new(
            CONTACT_WITHIN,
            catallax_numbers::BoundKind::Distance,
            within,
            "the parts touch: what they share or what separates them is no thicker than this",
        ));
    }
    Answer::with_marks(BodyRelation::Contact, marks)
}

/// Four units in the last place of the largest coordinate that both bodies
/// reach, which is what placing them in binary64 may be off by.
fn rounding(model: &Model, bodies: [BodyId; 2]) -> Rational {
    let far = bodies.map(|body| {
        let far = places(model, body).into_iter();
        far.flat_map(|(place, reach)| place.map(|x| x.abs() + reach))
            .fold(0.0, f64::max)
    });
    let least = Rational::from_f64_exact(far[0].min(far[1]));
    least.map_or_else(Rational::zero, |least| least.mul_pow2(-50))
}

/// The relation of two solids for parts that are made to fit: they touch where
/// neither goes deeper into the other than `limit`, and they come that near.
///
/// Both lengths are measured for any faces in any position
/// ([`catallax_measure::fit`]). The exact path below says the rest: whether a
/// touch is exact, how much two solids share, and how far apart they are where
/// the search of the nearest place leaves it open. Its answer stands only where
/// it is on one side of the limit. A clash needs a place deeper than that, and a
/// gap a lower end above it, so what is too near to tell stays undecided.
fn fitted(
    model: &Model,
    [first, second]: [BodyId; 2],
    limit: &Rational,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Answered<BodyRelation> {
    let slack = Slack::new(model, [first, second])?;
    let bounds = slack.as_ref().map(|slack| slack.faces(model));
    let loose = |face: FaceId| {
        bounds
            .as_ref()
            .and_then(|bounds| bounds.get(&face).cloned())
            .unwrap_or_else(Rational::zero)
    };
    // Where the parts meet to the last digit, the exact proof is cheap and says
    // more than any length.
    let mut meet =
        |dec: &mut Decider| slack.is_none() && meet_exactly(model, first, second, accuracy, dec);
    let found = catallax_numbers::refund_on_refusal(|| {
        catallax_measure::fit(
            model, first, second, limit, &loose, &mut meet, accuracy, dec,
        )
    });
    dec.check_deadline()?;
    let marks = || {
        let mut marks = model.body(first).marks.clone();
        marks.extend(&model.body(second).marks);
        marks
    };
    let mut deep = None;
    let mut near = None;
    match found {
        Ok(found) => match found.value {
            Fit::Touching { within, .. } => {
                return Ok(touch(marks(), within));
            }
            Fit::Apart(gap) if slack.is_none() => {
                return clear_relation(Answer::with_marks(gap, found.marks), marks(), accuracy);
            }
            Fit::Deep { room, .. } => deep = Some(room),
            Fit::Apart(gap) => near = Some(gap),
            Fit::Open { gap } => near = gap,
        },
        Err(_) => near = None,
    }
    let slack = slack.map_or_else(Rational::zero, |slack| slack.total);
    let open = |near: &Option<Enclosure>| {
        let gap = near.as_ref().map_or_else(String::new, |gap| {
            format!(
                "; the boundaries are between {} and {} mm apart",
                gap.lo.to_decimal_bounds(4).0,
                gap.hi.to_decimal_bounds(4).1
            )
        });
        Refusal::new(
            "app.relation-overlap",
            format!(
                "what the solids share is proved neither thinner nor thicker than {} mm{gap}",
                limit.to_decimal_bounds(6).1
            ),
        )
    };
    let bodies = [first, second];
    // With the clash proved, an exact answer only adds what the solids share. It
    // may take all the work there is, and gives it back then.
    if let Some(room) = &deep {
        let answered = unless_spent(|| related(model, first, second, accuracy, dec));
        return match answered.unwrap_or_else(|(spent, _)| spent) {
            Ok(answer) => Ok(answer),
            Err(refused) => {
                dec.check_deadline()?;
                arrangement::with_ball(model, bodies, room, &slack, accuracy, dec)?.ok_or(refused)
            }
        };
    }
    let answer = related(model, first, second, accuracy, dec)?;
    match &answer.value {
        BodyRelation::Contact => Ok(answer),
        BodyRelation::Clear { gap } if gap.lo > *limit => Ok(answer),
        BodyRelation::Clear { gap } if gap.hi <= *limit => {
            let within = gap.hi.clone();
            Ok(touch(answer.marks, within))
        }
        BodyRelation::Clear { gap } => Err(open(&Some(gap.clone()))),
        BodyRelation::Clash { .. } => {
            let least = limit + &slack;
            arrangement::deeper_than(model, bodies, &least, accuracy, dec)?
                .map(|_| answer)
                .ok_or_else(|| open(&near))
        }
    }
}

/// Whether two solids are proved to touch exactly: they share nothing, and their
/// boundaries meet. Parts that meet to the last digit show it for little work, and
/// the rest need not be asked for long.
fn meet_exactly(
    model: &Model,
    first: BodyId,
    second: BodyId,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> bool {
    const WORK: u64 = 400_000;
    let exact = |_: FaceId| Rational::zero();
    let open = || Refusal::new("app.relation-overlap", "no exact contact is proved");
    let found = catallax_numbers::capped_attempt(|| {
        catallax_numbers::cap_attempt(WORK);
        let apart = catallax_numbers::refund_on_refusal(|| {
            match share_no_interior(model, first, second, &exact, dec) {
                Ok(Interiors::Disjoint(contact)) => Ok(contact.touching),
                _ => Err(()),
            }
        });
        if apart == Ok(true) {
            return Ok(());
        }
        if apart.is_err() {
            let shared = overlap_volume(model, first, second, accuracy, dec)
                .map_err(|refused| refused.refusal)?;
            if !shared.value.hi.is_zero() {
                return Err(open());
            }
        }
        let meet = boundaries_meet(&mut model.clone(), first, second, dec)?;
        meet.value.then_some(()).ok_or_else(open)
    });
    found.is_ok()
}

fn relate(
    model: &Model,
    first: BodyId,
    second: BodyId,
    tolerance: &Rational,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Answered<BodyRelation> {
    if accuracy.absolute < Rational::zero() || accuracy.relative < Rational::zero() {
        return Err(Refusal::new(
            "app.relation-accuracy",
            "accuracy must be nonnegative",
        ));
    }
    // The numbers of the common frame are smaller than those the parts were
    // placed with, and it is those that were rounded.
    let rounding = rounding(model, [first, second]);
    let framed = in_common_frame(model, [first, second], dec)?;
    let (model, [first, second]) = framed
        .as_ref()
        .map_or((model, [first, second]), |(model, bodies)| (model, *bodies));
    if model.faces_of_body(first).is_empty() || model.faces_of_body(second).is_empty() {
        return Err(Refusal::new(
            "app.relation-empty",
            "empty operand has no minimum gap",
        ));
    }
    if tolerance.is_zero() {
        return related(model, first, second, accuracy, dec);
    }
    let limit = tolerance + &rounding;
    let near = brought_near(model, [first, second]);
    let (model, bodies) = near
        .as_ref()
        .map_or((model, [first, second]), |(model, bodies)| (model, *bodies));
    fitted(model, bodies, &limit, accuracy, dec)
}

/// Two solids that are far from the origin, moved next to it by whole numbers.
/// The last digits of places far out are as large as what parts that fit miss each
/// other by, and measuring them there takes long and tells little.
fn brought_near(model: &Model, bodies: [BodyId; 2]) -> Option<(Model, [BodyId; 2])> {
    const FAR: f64 = 1e5;
    let mut places = bodies.into_iter().flat_map(|body| places(model, body));
    let (place, _) = places.next()?;
    if place.iter().all(|x| x.abs() < FAR) || !place.iter().all(|x| x.is_finite()) {
        return None;
    }
    let [x, y, z] = place.map(|x| Rational::from_f64_exact(-x.round()));
    let back = Isometry::translation(RVector3::new(x?, y?, z?));
    let mut model = model.clone();
    let moved = bodies.map(|body| transformed_body(&mut model, body, &back, Clone::clone));
    Some((model, moved))
}

/// The corners, rims and balls of a solid in plain numbers: a place, and how far
/// it reaches from there.
fn places(model: &Model, body: BodyId) -> Vec<([f64; 3], f64)> {
    let geom = model.geom();
    let plain = |p: &Point3| [&p.x, &p.y, &p.z].map(|x| x.approx().mid());
    let mut out = Vec::new();
    for edge in model.edges_of_body(body) {
        let edge = model.edge(edge);
        for corner in [edge.start, edge.end].into_iter().flatten() {
            out.push((plain(&geom.position(model.vertex(corner).point)), 0.0));
        }
        if let Curve::Circle(rim) = geom.curve(edge.curve) {
            out.push((plain(&rim.center), rim.radius_sq.approx().mid().sqrt()));
        }
    }
    for face in model.faces_of_body(body) {
        out.extend(match geom.surface(model.face(face).surface) {
            Surface::Sphere(ball) => Some((plain(&ball.center), ball.radius.approx().mid())),
            Surface::Torus(ring) => Some((
                plain(&ring.center),
                ring.major.approx().mid() + ring.minor.approx().mid(),
            )),
            _ => None,
        });
    }
    out
}

/// The exact relation of two solids where the first was made.
fn related(
    model: &Model,
    first: BodyId,
    second: BodyId,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Answered<BodyRelation> {
    if let Some(slack) = Slack::new(model, [first, second])? {
        return bounds::tolerant_relation(model, first, second, &slack, accuracy, dec);
    }
    // The search for the nearest place charges next to nothing and proves most
    // clear pairs by itself, whatever their faces. A pair that it does not
    // prove clear gives its work back.
    let found = catallax_numbers::refund_on_refusal(|| {
        let gap = catallax_measure::clear_gap(model, first, second, accuracy, dec);
        gap.ok()
            .and_then(|gap| Some(Answer::with_marks(gap.value?, gap.marks)))
            .ok_or(())
    });
    dec.check_deadline()?;
    if let Ok(gap) = found {
        let mut marks = model.body(first).marks.clone();
        marks.extend(&model.body(second).marks);
        return clear_relation(gap, marks, accuracy);
    }
    // Solids whose proven boxes are strictly apart share no point, so their
    // overlap is zero without a Boolean. Where the boxes in the model axes
    // meet, boxes in the frame of a planar face normal may be apart. They
    // cost a few boxes, and nothing where every normal is a model axis.
    let apart = boxes_apart(model, first, second, dec);
    let floor = if apart {
        None
    } else {
        // Frames that prove no gap give their work back, so every pair
        // the Boolean decides keeps its answer at any allowance.
        let found = catallax_numbers::refund_on_refusal(|| {
            separation::separation(model, &mut model.clone(), first, second, false, dec)
                .ok()
                .flatten()
                .ok_or(())
        });
        found.ok()
    };
    // Solids that only touch, or that fit into each other without
    // meeting, are told apart where their boundaries come together. A
    // pair this leaves open gives its work back.
    if !apart && floor.is_none() {
        let exact = |_: FaceId| Rational::zero();
        let found = catallax_numbers::refund_on_refusal(|| {
            match share_no_interior(model, first, second, &exact, dec) {
                Ok(Interiors::Disjoint(contact)) => Ok(contact),
                _ => Err(()),
            }
        });
        let mut marks = model.body(first).marks.clone();
        marks.extend(&model.body(second).marks);
        if found.as_ref().is_ok_and(|contact| contact.touching) {
            return Ok(Answer::with_marks(BodyRelation::Contact, marks));
        }
        if found.is_ok() {
            return disjoint_relation(model, first, second, marks, None, accuracy, dec);
        }
    }
    let overlap = if apart || floor.is_some() {
        let mut marks = model.body(first).marks.clone();
        marks.extend(&model.body(second).marks);
        Answer::with_marks(
            Enclosure {
                lo: Rational::zero(),
                hi: Rational::zero(),
            },
            marks,
        )
    } else {
        // Where the Boolean refuses, the arrangement search answers. A
        // Boolean that spends the request gives its work back to the
        // staged search.
        match unless_spent(|| {
            overlap_volume(model, first, second, accuracy, dec).map_err(|e| e.refusal)
        }) {
            Ok(Ok(overlap)) => overlap,
            Ok(Err(refused)) => {
                return arrangement_relation(model, first, second, accuracy, refused, dec);
            }
            Err((volume, left)) => {
                let refused = volume.err().unwrap_or_else(|| {
                    Refusal::new(
                        "numbers.operation-budget",
                        "operation work allowance exhausted",
                    )
                });
                return arrangement::relation(
                    model,
                    first,
                    second,
                    accuracy,
                    refused,
                    Some(left),
                    dec,
                );
            }
        }
    };
    if overlap.value.lo > Rational::zero() {
        return Ok(Answer::with_marks(
            BodyRelation::Clash {
                overlap: overlap.value,
            },
            overlap.marks,
        ));
    }
    if !overlap.value.hi.is_zero() {
        let refused = Refusal::new(
            "app.relation-overlap",
            format!("overlap volume is unresolved in {:?} mm^3", overlap.value),
        );
        return arrangement_relation(model, first, second, accuracy, refused, dec);
    }
    disjoint_relation(
        model,
        first,
        second,
        overlap.marks,
        floor.as_ref(),
        accuracy,
        dec,
    )
}

/// Clear by a gap whose lower end is proven positive. An enclosure wider than
/// requested is the bounded kind and carries the accuracy mark.
fn clear_relation(
    gap: Answer<Enclosure>,
    mut marks: MarkLog,
    accuracy: &Accuracy,
) -> Answered<BodyRelation> {
    marks.extend(&gap.marks);
    let gap = gap.value;
    mark_width(
        &mut marks,
        &gap,
        accuracy,
        "minimum gap width exceeds the requested accuracy",
    );
    Ok(Answer::with_marks(BodyRelation::Clear { gap }, marks))
}

/// Clear or contact for two exact solids proven to share no interior. No
/// search of distances can prove a gap of zero in general, so where it leaves
/// the gap open the places where the two boundaries meet decide.
fn disjoint_relation(
    model: &Model,
    first: BodyId,
    second: BodyId,
    marks: MarkLog,
    floor: Option<&Rational>,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Answered<BodyRelation> {
    let open = match gap_relation(model, first, second, marks.clone(), floor, accuracy, dec) {
        Err(open) if floor.is_none() => open,
        answered => return answered,
    };
    dec.check_deadline()?;
    let mut scratch = model.clone();
    if let Some(floor) = separation::passage(model, &mut scratch, first, second, dec)
        && floor > Rational::zero()
    {
        return gap_relation(model, first, second, marks, Some(&floor), accuracy, dec);
    }
    match boundaries_meet(&mut scratch, first, second, dec) {
        Ok(meet) if meet.value => Ok(Answer::with_marks(BodyRelation::Contact, marks)),
        _ => dec.check_deadline().and(Err(open)),
    }
}

/// Runs `run` with every charge kept, as if inline, unless it spends the
/// request. Then its work goes back to the allowance, the exhaustion is
/// cleared, and the result comes back as `Err` with the units it spent.
pub(crate) fn unless_spent<T>(run: impl FnOnce() -> T) -> Result<T, (T, u64)> {
    let before = catallax_numbers::current_operation_work().refunded;
    catallax_numbers::refund_on_refusal(|| {
        let result = run();
        if catallax_numbers::current_operation_work().exhausted {
            Err(result)
        } else {
            Ok(result)
        }
    })
    .map_err(|result| {
        let after = catallax_numbers::current_operation_work().refunded;
        (result, after.saturating_sub(before))
    })
}

/// The arrangement search where the overlap Boolean refused or left the
/// overlap unresolved. The search without the staged steps runs first; only
/// where it spends the request does the staged search run, with the work
/// given back.
fn arrangement_relation(
    model: &Model,
    first: BodyId,
    second: BodyId,
    accuracy: &Accuracy,
    refused: Refusal,
    dec: &mut Decider,
) -> Answered<BodyRelation> {
    match unless_spent(|| {
        arrangement::relation(model, first, second, accuracy, refused.clone(), None, dec)
    }) {
        Ok(result) => result,
        Err((_, left)) => {
            arrangement::relation(model, first, second, accuracy, refused, Some(left), dec)
        }
    }
}

/// How far two solids may lie from the solids they stand for.
///
/// A body's marks and the tolerances its entities store say how far off it
/// may be somewhere. A fitted face carries its own share, so the other faces
/// of its body are as exact as those of any other.
struct Slack {
    /// Both bodies' bounds together.
    total: Rational,
    /// The part of each body's bounds that no face accounts for.
    loose: BTreeMap<BodyId, Rational>,
    what: String,
}

impl Slack {
    /// `None` for two exact solids. A nonzero angle bound refuses.
    fn new(model: &Model, bodies: [BodyId; 2]) -> Result<Option<Self>, Refusal> {
        let mut slack = Self {
            total: Rational::zero(),
            loose: BTreeMap::new(),
            what: String::new(),
        };
        let say = |what: String, slack: &mut Self| {
            if !slack.what.is_empty() {
                slack.what.push_str("; ");
            }
            slack.what.push_str(&what);
        };
        for body in bodies {
            let faces = model.faces_of_body(body);
            let mut loose = Rational::zero();
            for mark in model.body(body).marks.iter() {
                if mark.kind == catallax_numbers::BoundKind::Value
                    || mark.bound.is_zero()
                    || defines(mark)
                {
                    continue;
                }
                let what = format!(
                    "{} has {:?} bound {}",
                    mark.code,
                    mark.kind,
                    mark.bound.to_decimal_bounds(10).1
                );
                if mark.kind != catallax_numbers::BoundKind::Distance {
                    return Err(Refusal::new(
                        "app.relation-construction-bound",
                        format!("{what}; relation to the original definition is not certified"),
                    ));
                }
                slack.total = &slack.total + &mark.bound;
                // A mark belongs to faces only by where it comes from. A bound
                // of any other origin may concern every face of the body.
                let made = fitted_by(mark);
                let theirs = faces
                    .iter()
                    .filter(|&&face| made.is_some_and(|by| by(model, face)));
                let covered = theirs
                    .filter_map(|&face| carrier_bound(model, face))
                    .any(|bound| *bound >= mark.bound);
                if !covered {
                    loose = &loose + &mark.bound;
                }
                say(what, &mut slack);
            }
            // No mark tells of a fit between two spline faces.
            let spline = faces
                .iter()
                .filter(|&&face| spline_fitted(model, face))
                .filter_map(|&face| carrier_bound(model, face))
                .max();
            if let Some(bound) = spline.filter(|bound| !bound.is_zero()) {
                slack.total = &slack.total + bound;
                let bound = bound.to_decimal_bounds(10).1;
                say(
                    format!("a round between spline faces has a bound of {bound} mm"),
                    &mut slack,
                );
            }
            let stored = faces
                .iter()
                .map(|&face| stored_tolerance(model, face))
                .fold(Rational::zero(), Rational::max);
            if !stored.is_zero() {
                slack.total = &slack.total + &stored;
                let bound = stored.to_decimal_bounds(10).1;
                say(format!("a part has a tolerance of {bound} mm"), &mut slack);
            }
            slack.loose.insert(body, loose);
        }
        Ok((!slack.total.is_zero()).then_some(slack))
    }

    /// How far each face of the two solids may lie from the one it stands for.
    fn faces(&self, model: &Model) -> BTreeMap<FaceId, Rational> {
        let mut bounds = BTreeMap::new();
        for (&body, loose) in &self.loose {
            for face in model.faces_of_body(body) {
                let own = carrier_bound(model, face)
                    .cloned()
                    .unwrap_or_else(Rational::zero);
                bounds.insert(face, &(&own + &stored_tolerance(model, face)) + loose);
            }
        }
        bounds
    }
}

/// Whether a mark tells how a solid came to be defined, not how far it lies
/// from its definition. A Boolean takes two planes nearer than the modelling
/// tolerance for one plane, as where a face was drawn flush by hand. The solid
/// it makes is the one the model means from then on.
fn defines(mark: &catallax_numbers::Mark) -> bool {
    mark.code == catallax_boolean::SUB_TOLERANCE_MERGE
}

/// Which faces a mark speaks of, for the marks that a fit of faces leaves.
fn fitted_by(mark: &catallax_numbers::Mark) -> Option<fn(&Model, FaceId) -> bool> {
    match mark.code {
        catallax_topology::FIT_MARK => {
            Some(|model, face| catallax_topology::fitted_bound(model, face).is_some())
        }
        "features.certified-offset" => Some(|model, face| {
            matches!(
                model.geom().surface(model.face(face).surface),
                Surface::BSpline(SplineSupport::EllipticOffset(_))
            )
        }),
        _ => None,
    }
}

fn spline_fitted(model: &Model, face: FaceId) -> bool {
    matches!(
        model.geom().surface(model.face(face).surface),
        Surface::BSpline(SplineSupport::SplineFillet(_))
    )
}

/// The measured distance of a fitted carrier from its definition.
fn carrier_bound(model: &Model, face: FaceId) -> Option<&Rational> {
    match model.geom().surface(model.face(face).surface) {
        Surface::BSpline(SplineSupport::EllipticOffset(fit)) => Some(&fit.bound().upper),
        Surface::BSpline(SplineSupport::SplineFillet(fit)) => Some(&fit.bound().upper),
        _ => catallax_topology::fitted_bound(model, face),
    }
}

/// The largest tolerance a face stores, on itself, its edges or its corners.
fn stored_tolerance(model: &Model, face: FaceId) -> Rational {
    let stored = model.face(face);
    let mut found = vec![&stored.tolerance];
    for &lp in &stored.loops {
        match model.loop_(lp) {
            Loop::Vertex(v) => found.push(&model.vertex(*v).tolerance),
            Loop::Coedges(coedges) => {
                for &coedge in coedges {
                    let edge = model.edge(model.coedge(coedge).edge);
                    found.push(&edge.tolerance);
                    for v in [edge.start, edge.end].into_iter().flatten() {
                        found.push(&model.vertex(v).tolerance);
                    }
                }
            }
        }
    }
    found
        .into_iter()
        .flatten()
        .map(|t| t.mm().clone())
        .fold(Rational::zero(), Rational::max)
}

/// Clear by the minimum gap between two solids proven not to overlap, contact
/// for a proven zero gap, or a typed refusal for a gap not proven positive.
/// `floor` is a lower bound of the gap proven by another route, such as
/// faces proven apart.
fn gap_relation(
    model: &Model,
    first: BodyId,
    second: BodyId,
    mut marks: MarkLog,
    floor: Option<&Rational>,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Answered<BodyRelation> {
    let distance = catallax_measure::solid_gap(model, first, second, accuracy, dec)?;
    marks.extend(&distance.marks);
    let mut gap = distance.value;
    if let Some(floor) = floor
        && *floor > gap.lo
    {
        gap.lo = floor.clone().min(gap.hi.clone());
    }
    if gap.hi.is_zero() {
        return Ok(Answer::with_marks(BodyRelation::Contact, marks));
    }
    if gap.lo <= Rational::zero() {
        return Err(Refusal::new(
            "app.relation-gap",
            format!(
                "minimum gap is not proven positive: [{}, {}] mm",
                gap.lo.to_decimal_bounds(6).0,
                gap.hi.to_decimal_bounds(6).1
            ),
        ));
    }
    // A proven positive gap is a clear answer. An enclosure wider than
    // requested is the bounded kind and carries the accuracy mark.
    mark_width(
        &mut marks,
        &gap,
        accuracy,
        "minimum gap width exceeds the requested accuracy",
    );
    Ok(Answer::with_marks(BodyRelation::Clear { gap }, marks))
}

/// Adds the `measure.accuracy-not-reached` mark once when a positive
/// enclosure is wider than the caller's accuracy allows at its lower end.
fn mark_width(marks: &mut MarkLog, value: &Enclosure, accuracy: &Accuracy, detail: &str) {
    let allowed = accuracy
        .absolute
        .clone()
        .max(&accuracy.relative * &value.lo);
    if value.width() > allowed
        && !marks
            .iter()
            .any(|mark| mark.code == "measure.accuracy-not-reached")
    {
        marks.push(catallax_numbers::Mark::new(
            "measure.accuracy-not-reached",
            catallax_numbers::BoundKind::Value,
            value.width(),
            detail,
        ));
    }
}

/// Accuracy of the proven boxes that relation queries compare: 1e-6 mm, the
/// box accuracy of `catallax_measure::distance::PreparedFace`.
fn box_accuracy() -> Accuracy {
    Accuracy {
        relative: Rational::zero(),
        absolute: Rational::from_ratio(1, 1_000_000).unwrap(),
    }
}

/// Whether two solids' proven boxes are strictly apart along some axis.
fn boxes_apart(model: &Model, a: BodyId, b: BodyId, dec: &mut Decider) -> bool {
    let accuracy = box_accuracy();
    let [Some(x), Some(y)] = [a, b].map(|body| {
        catallax_measure::bounding_box(model, body, &accuracy, dec)
            .ok()
            .filter(|bounds| bounds.marks.iter().all(defines))
            .and_then(|bounds| bounds.value)
    }) else {
        return false;
    };
    (0..3).any(|i| x.max[i] < y.min[i] || y.max[i] < x.min[i])
}

/// The marks that do not define the bodies themselves.
fn undefined(marks: &MarkLog) -> MarkLog {
    let mut kept = MarkLog::new();
    for mark in marks.iter().filter(|&mark| !defines(mark)) {
        kept.push(mark.clone());
    }
    kept
}

/// Whether a face of one body may lie on the surface of a face of the other.
/// Only such faces have an area in common. Parts that are placed in binary64
/// mostly have none, while where their faces meet is the hardest question there
/// is, so this comes first.
fn may_share_a_surface(model: &Model, first: BodyId, second: BodyId, dec: &mut Decider) -> bool {
    let [first, second] = [first, second].map(|body| {
        let faces = model.faces_of_body(body);
        let surfaces: BTreeSet<_> = faces.iter().map(|&f| model.face(f).surface).collect();
        surfaces
    });
    let geom = model.geom();
    first.iter().any(|&a| {
        second
            .iter()
            .any(|&b| a == b || !surfaces_differ(geom.surface(a), geom.surface(b), dec))
    })
}

/// Whether two surfaces are proved to be two. Different planes, cylinders, cones,
/// spheres or rings meet in curves and points only.
fn surfaces_differ(a: &Surface, b: &Surface, dec: &mut Decider) -> bool {
    use Surface::{Cone, Cylinder, Plane, Sphere, Torus};
    let mut unlike = |x: &Real, y: &Real| {
        let gap = x - y;
        !gap.approx().contains_zero() || matches!(dec.sign(&gap), Outcome::Proven(_))
    };
    let nothing = Real::from_i64(0);
    match (a, b) {
        (Plane(a), Plane(b)) => {
            unlike(&a.normal.dot(&b.origin.minus(&a.origin)), &nothing)
                || unlike(&a.normal.cross(&b.normal).norm_squared(), &nothing)
        }
        (Cylinder(a), Cylinder(b)) => {
            let across = a.axis.cross(&b.origin.minus(&a.origin));
            unlike(&a.radius_sq, &b.radius_sq)
                || unlike(&across.norm_squared(), &nothing)
                || unlike(&a.axis.cross(&b.axis).norm_squared(), &nothing)
        }
        (Cone(a), Cone(b)) => {
            unlike(&(&a.slope * &a.slope), &(&b.slope * &b.slope))
                || unlike(&b.apex.minus(&a.apex).norm_squared(), &nothing)
                || unlike(&a.axis.cross(&b.axis).norm_squared(), &nothing)
        }
        (Sphere(a), Sphere(b)) => {
            unlike(&a.radius, &b.radius)
                || unlike(&b.center.minus(&a.center).norm_squared(), &nothing)
        }
        (Torus(a), Torus(b)) => {
            unlike(&a.major, &b.major)
                || unlike(&a.minor, &b.minor)
                || unlike(&b.center.minus(&a.center).norm_squared(), &nothing)
                || unlike(&a.axis.cross(&b.axis).norm_squared(), &nothing)
        }
        (
            Plane(_) | Cylinder(_) | Cone(_) | Sphere(_) | Torus(_),
            Plane(_) | Cylinder(_) | Cone(_) | Sphere(_) | Torus(_),
        ) => true,
        _ => false,
    }
}

/// Exact shared area patches through intersect, imprint and classify. Faces that
/// miss each other by one digit share none, though [`body_relation_within`] calls
/// such parts touching. Edge and
/// point touches produce no contact faces. No overlap volume is needed, so a
/// measurement refusal does not hide a decidable boundary contact.
pub fn contact_faces(
    model: &Model,
    first: BodyId,
    second: BodyId,
    dec: &mut Decider,
) -> Result<Answer<ContactFaces>, QueryRefusal> {
    query(model, &[first, second], || {
        dec.check_deadline()?;
        let mut scratch = model.clone();
        let mut marks = model.body(first).marks.clone();
        marks.extend(&model.body(second).marks);
        if first == second {
            let patches = model
                .faces_of_body(first)
                .into_iter()
                .map(|face| ContactPatch {
                    face,
                    orientation: FaceClass::OnSame,
                })
                .collect::<Vec<_>>();
            return Ok(Answer::with_marks(
                ContactFaces {
                    model: scratch,
                    first: patches.clone(),
                    second: patches,
                },
                marks,
            ));
        }
        if !may_share_a_surface(model, first, second, dec) {
            let nothing = ContactFaces {
                model: scratch,
                first: Vec::new(),
                second: Vec::new(),
            };
            let marks = catallax_topology::without_fit_mark(&marks);
            return Ok(Answer::with_marks(nothing, undefined(&marks)));
        }
        let graph = intersect(&mut scratch, first, second, dec)?;
        let split = imprint(&mut scratch, &graph.value, dec)?;
        let classes = classify(&mut scratch, &split.value, dec)?;
        marks.extend(&graph.marks);
        marks.extend(&split.marks);
        marks.extend(&classes.marks);
        let patches = |faces: Vec<FaceId>| -> Vec<ContactPatch> {
            faces
                .into_iter()
                .filter_map(|face| {
                    let orientation = classes.value.class_of(face)?;
                    matches!(orientation, FaceClass::OnSame | FaceClass::OnOpposite)
                        .then_some(ContactPatch { face, orientation })
                })
                .collect()
        };
        let first = patches(split.value.pieces_of_first());
        let second = patches(split.value.pieces_of_second());
        // A fit bound belongs to the fitted faces, and to a patch only where
        // it is one or ends at one.
        let edges = |faces: &[FaceId]| -> BTreeSet<EdgeId> {
            let loops = faces.iter().flat_map(|&face| &scratch.face(face).loops);
            loops
                .filter_map(|&lp| match scratch.loop_(lp) {
                    Loop::Coedges(coedges) => Some(coedges),
                    Loop::Vertex(_) => None,
                })
                .flatten()
                .map(|&coedge| scratch.coedge(coedge).edge)
                .collect()
        };
        let mut fitted = split.value.pieces_of_first();
        fitted.extend(split.value.pieces_of_second());
        fitted.retain(|&face| catallax_topology::fitted_bound(&scratch, face).is_some());
        let shared: Vec<FaceId> = first.iter().chain(&second).map(|p| p.face).collect();
        if edges(&fitted).is_disjoint(&edges(&shared))
            && !shared.iter().any(|face| fitted.contains(face))
        {
            marks = catallax_topology::without_fit_mark(&marks);
        }
        Ok(Answer::with_marks(
            ContactFaces {
                model: scratch,
                first,
                second,
            },
            undefined(&marks),
        ))
    })
}

/// Why a B-rep relation must not use `step`'s body, if it must not. A lattice
/// or gyroid step is field-only: the B-rep carries its region's envelope in
/// its place (PRD section 7, [`catallax_features::StandIn`]), and so does
/// every step that reads it, directly or through other steps. The part's
/// material lies only on the beams or the sheet, so a gap, overlap or contact
/// measured on the envelope is not the part's: the envelope can state a
/// smaller gap than the part has, or an overlap the part does not have. The
/// field kernel holds the material. Mass refuses the same envelope as
/// `assembly.mass-envelope` ([`crate::assembly::uniform_mass`]).
pub fn field_only_envelope(built: &Built, step: &StepId) -> Option<Refusal> {
    let envelopes = envelope_steps(built);
    envelopes
        .get(step)
        .map(|stand_in| envelope_refusal(step, stand_in))
}

/// Each step whose body the B-rep carries as a field-only envelope, with the
/// field-only step it reads. A step reads only steps before it, so one pass
/// in recipe order finds every step that reads one through others.
fn envelope_steps(built: &Built) -> BTreeMap<StepId, StepId> {
    let mut envelopes: BTreeMap<StepId, StepId> = built
        .stand_ins
        .iter()
        .map(|s| (s.step.clone(), s.step.clone()))
        .collect();
    if envelopes.is_empty() {
        return envelopes;
    }
    for step in &built.recipe().steps {
        let read = step
            .op
            .inputs()
            .into_iter()
            .find_map(|(input, _)| envelopes.get(input).cloned());
        if let Some(stand_in) = read {
            envelopes.entry(step.id.clone()).or_insert(stand_in);
        }
    }
    envelopes
}

fn envelope_refusal(step: &StepId, stand_in: &StepId) -> Refusal {
    Refusal::new(
        "app.relation-envelope",
        format!(
            "{step} carries the field-only step {stand_in} as its region's envelope, not its material"
        ),
    )
}

impl ApplicationBody {
    /// The refusal for a relation between this result and `other` when
    /// either body is a field-only envelope ([`field_only_envelope`]). A
    /// lattice step's body is its region's body, so the region refuses too.
    fn envelope_operand(&self, other: BodyId) -> Option<Refusal> {
        let built = &self.built;
        envelope_steps(built)
            .iter()
            .find(|(step, _)| {
                built
                    .bodies
                    .get(*step)
                    .is_some_and(|&body| body == built.result || body == other)
            })
            .map(|(step, stand_in)| envelope_refusal(step, stand_in))
    }
    /// Refuses `refusal` with both operands' counts, as the query would.
    fn refused<T>(&self, other: BodyId, refusal: Refusal) -> Result<Answer<T>, QueryRefusal> {
        query(&self.built.model, &[self.built.result, other], || {
            Err(refusal)
        })
    }
    /// Clash, contact or proven minimum gap to another retained, placed
    /// body. A side that carries a field-only envelope is related through
    /// its envelope and its solid core ([`relation_within_bounds`]). This is the
    /// exact relation, as [`body_relation`] gives it.
    pub fn body_relation(
        &self,
        other: BodyId,
        accuracy: &Accuracy,
        dec: &mut Decider,
    ) -> Result<Answer<BodyRelation>, QueryRefusal> {
        self.body_relation_within(other, &Rational::zero(), accuracy, dec)
    }
    /// [`ApplicationBody::body_relation`] for parts that are made to fit, with the
    /// tolerance of [`body_relation_within`].
    pub fn body_relation_within(
        &self,
        other: BodyId,
        tolerance: &Rational,
        accuracy: &Accuracy,
        dec: &mut Decider,
    ) -> Result<Answer<BodyRelation>, QueryRefusal> {
        if self.envelope_operand(other).is_none() {
            let (model, own) = (&self.built.model, self.built.result);
            return body_relation_within(model, own, other, tolerance, accuracy, dec);
        }
        let mut built = self.built.clone();
        let result = built.recipe().result.clone();
        // The other body's step, when it is one. A field-only step's body is
        // its region's, so a step that carries an envelope stands for the
        // body before any exact step with the same body.
        let envelopes = envelope_steps(&built);
        let steps: Vec<&StepId> = built
            .recipe()
            .steps
            .iter()
            .map(|s| &s.id)
            .filter(|id| built.bodies.get(*id) == Some(&other))
            .collect();
        let other_step = steps
            .iter()
            .find(|id| envelopes.contains_key(**id))
            .or(steps.first())
            .map(|id| (*id).clone());
        let bounds = |built: &mut Built, step: Option<&StepId>, body: BodyId, dec: &mut Decider| {
            match step {
                Some(step) => material_bounds(built, step, dec),
                None => Ok(MaterialBounds::exact(body)),
            }
        };
        let first = bounds(&mut built, Some(&result), self.built.result, dec);
        let second = bounds(&mut built, other_step.as_ref(), other, dec);
        match (first, second) {
            (Ok(first), Ok(second)) => {
                material_relation(&built.model, &first, &second, tolerance, accuracy, dec)
            }
            (Err(refusal), _) | (_, Err(refusal)) => self.refused(other, refusal),
        }
    }
    /// Exact section of this result, independent of its display.
    pub fn section_curves(
        &self,
        plane: &SectionPlane,
        dec: &mut Decider,
    ) -> Result<Answer<SectionCurves>, QueryRefusal> {
        section_curves(&self.built.model, self.built.result, plane, dec)
    }
    /// Exact outline of this result for a direction toward the viewer.
    pub fn silhouette(
        &self,
        direction: &RVector3,
        dec: &mut Decider,
    ) -> Result<Answer<Silhouette>, QueryRefusal> {
        silhouette(&self.built.model, self.built.result, direction, dec)
    }
    /// Overlap with another body retained in this build's model. A
    /// field-only envelope on either side refuses `app.relation-envelope`;
    /// [`ApplicationBody::body_relation`] bounds such a pair instead.
    pub fn overlap_volume(
        &self,
        other: BodyId,
        accuracy: &Accuracy,
        dec: &mut Decider,
    ) -> Result<Answer<Enclosure>, QueryRefusal> {
        if let Some(refusal) = self.envelope_operand(other) {
            return self.refused(other, refusal);
        }
        overlap_volume(&self.built.model, self.built.result, other, accuracy, dec)
    }
    /// Shared boundary patches with another body in this build's model. A
    /// field-only envelope on either side refuses `app.relation-envelope`.
    pub fn contact_faces(
        &self,
        other: BodyId,
        dec: &mut Decider,
    ) -> Result<Answer<ContactFaces>, QueryRefusal> {
        if let Some(refusal) = self.envelope_operand(other) {
            return self.refused(other, refusal);
        }
        contact_faces(&self.built.model, self.built.result, other, dec)
    }
}

mod arrangement;
mod bounds;
pub(crate) mod separation;
#[cfg(test)]
mod tests;

pub use bounds::{MaterialBounds, material_bounds, material_relation, relation_within_bounds};
