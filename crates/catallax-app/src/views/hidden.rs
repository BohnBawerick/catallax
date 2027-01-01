//! Hidden-line views: every edge and contour generator of a solid, cut where
//! visibility can change and marked visible, hidden or uncertain.
//!
//! The method is OpenCASCADE's `HLRBRep_Algo`, which SMLib's `SmHCR` shares:
//! add the contour generators to the edges, cut every curve where its
//! projection crosses another's, and classify each piece by one interior
//! point. Visibility along a curve changes only where its projection passes
//! a visual contour of the solid (Appel, "The notion of quantitative
//! invisibility and the machine rendering of solids", ACM National
//! Conference 1967): a contour generator, or an edge whose two faces do not
//! both face the viewer or both face away. An edge between two planes that
//! both strictly face the same way is not one, and cuts nothing.
//!
//! Cuts are exact where the pair reduces to a curve against a plane: lines,
//! conics seen edge on, a line against a conic, and conics in parallel planes
//! (`exact.rs`). Other pairs, and every fitted arc, are cut by a binary64
//! search (`cross.rs`) at an exact point of the stroke's own carrier near the
//! crossing; the answer then carries a [`VIEW_SPLIT_MARK`] mark, decision
//! Q14. Each piece is classified by an exact ray toward the viewer from an
//! exact point inside it (`ray.rs`), or for a fitted generator from an exact
//! point of its face beside it (`surface.rs`). Rational patch faces meet the
//! rays through SMLib's bounded binary64 solver, checked on the exact patch,
//! and the answer then carries a [`VIEW_RAY_MARK`] mark, decision Q12's
//! filtered decision for a face no exact intersection serves cheaply.
//!
//! An edge keeps its id along every piece, including where a contour
//! generator runs along it: that generator is not drawn again, and the
//! edge's pieces under it are outline, not smooth.
//!
//! Edges on intersection branches, patch sections and patch pairs have no
//! closed form. Each is traced and fitted over its span as its drawing is
//! (`drawing.rs`), as OpenCASCADE's HLR works on an intersection edge's
//! approximated 3D curve, and the stroke keeps the fit. Such a piece is
//! hidden by its own faces when both face away beside it (SMLib's
//! `SmHCR::IsBackFacingEdge`); otherwise its ray starts from an exact point
//! of a facing face just beside it (`surface.rs`), and the answer carries a
//! [`super::DRAWING_FIT_MARK`] mark. That point lies no farther from the
//! edge than the piece's own ends. A piece whose ends lie nearer its sample
//! than twice the fit's tolerance has no such point: it takes the visibility
//! of the piece before it, and the answer carries a
//! [`VIEW_SHORT_PIECE_MARK`] mark. OpenCASCADE's `HLRBRep_Hider::Hide` leaves
//! visible a hidden interval no longer than 1e-7 in parameter, and SMLib's
//! `SmHCR` places a projected vertex within its zone tolerance of an interval
//! end on that end (`FindInterval`); the tolerance here is the fit's own.
//!
//! A view does not refuse for one face or piece it cannot decide. As in
//! solidcore's `hlr`, SolidCraft's hidden-line views, each piece is visible,
//! hidden or uncertain, and a face the view cannot handle is listed, never
//! guessed. Here a curved face whose contour generators refuse is listed as
//! an [`UnsupportedFace`] with its refusal. Its edges are still drawn. Every
//! stretch of a piece it may cover, by its proven box on the sheet and in
//! depth, is [`Visibility::Uncertain`], because a generator that would cut
//! the piece there is missing. A piece whose ray refuses, or may pass
//! through an unsupported face without a crossing that proves it hidden, is
//! uncertain too. The answer then carries a [`VIEW_UNCERTAIN_MARK`] mark.
//! Only the operation's deadline and work allowance stop the whole view.
//!
//! `assembly.rs` lets several placed solids hide each other: it starts from
//! the runs each solid shows alone and cuts and classifies them again against
//! the others.

use std::f64::consts::{PI, TAU};

use catallax_intersect::{
    CurveForm, Cyclic, arc_point, curve_form, curve_is_closed, cyclic_order, order_on_curve,
};
use catallax_numbers::{
    Answer, BoundKind, Decider, Mark, MarkLog, Outcome, Rational, Real, Refusal, StrictOrder,
};
use catallax_shapes::{
    BSplineCurve, Circle, Curve, CurveId, Ellipse, Line, Point3, PointId, RVector3, Surface,
    Vector3,
};
use catallax_topology::numerical::tolerance;
use catallax_topology::{BodyId, BodyKind, EdgeId, FaceId, Model, Sense};

use super::float::{
    conic_point, double, native_parameter, rational, root, shifted_knots, unit_direction,
};
use super::{ContourFit, Contours, UnsupportedFace, same_point};
use crate::ApplicationBody;
use crate::queries::{QueryRefusal, drawing_query, sign};

mod assembly;
mod cross;
mod exact;
mod generator;
pub(super) mod geo;
mod open_conic;
mod ray;
mod sampled;

/// Whether a solid of a model is exact only within a tolerance, or has a face on a
/// fitted surface, so that no exact construction holds all of it.
pub(super) fn held_within(model: &Model, body: BodyId) -> bool {
    model.body(body).kind == BodyKind::Solid && sampled::serves(model, body)
}
mod surface;

pub use sampled::VIEW_SAMPLED_MARK;

pub use assembly::{AssemblyStroke, AssemblyView, InstanceView, assembly_drawing, assembly_view};
use geo::{Box3, Geo, Sheet, V3};
use open_conic::OpenConic;

/// Code of the mark a [`HiddenLineView`] carries when a cut was placed by
/// the binary64 search. Its bound is the largest sheet distance left between
/// the two curves at such a cut: a measured value, not a proof.
pub const VIEW_SPLIT_MARK: &str = "app.view-split";

/// Code of the mark a [`HiddenLineView`] carries when a piece's visibility
/// was decided by a binary64 ray against a rational patch face. Its bound is
/// the tolerance those meetings were checked to: a measured value, not a
/// proof.
pub const VIEW_RAY_MARK: &str = "app.view-ray";

/// Code of the mark a [`HiddenLineView`] carries when a piece of a fitted
/// edge was too short to classify by itself: no point beside it clears the
/// fit's tolerance within the piece's own ends, so it took the visibility of
/// the piece before it. Its bound is the longest such piece: a measured
/// value, not a proof.
pub const VIEW_SHORT_PIECE_MARK: &str = "app.view-short-piece";

/// Code of the mark a [`HiddenLineView`] carries when a piece's visibility
/// is [`Visibility::Uncertain`] or a face is unsupported. Its bound is the
/// number of uncertain pieces.
pub const VIEW_UNCERTAIN_MARK: &str = "app.view-uncertain";

/// Whether the solid hides a piece from the viewer.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Visibility {
    /// Nothing of the solid lies between the piece and the viewer.
    Visible,
    /// The solid hides the piece.
    Hidden,
    /// Not decided: an unsupported face may cover the piece, or its ray
    /// refused. A drawing shows it apart from both, never as hidden.
    Uncertain,
}

/// What a stroke draws.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum StrokeSource {
    /// All or part of an edge of the body, under its own id.
    Edge(EdgeId),
    /// All or part of a contour generator of a curved face that runs along
    /// no edge.
    Contour(FaceId),
}

/// One piece of a hidden-line view: a stretch of one edge or contour
/// generator with one visibility.
#[derive(Clone, Debug)]
pub struct ViewStroke {
    /// The edge or face it comes from.
    pub source: StrokeSource,
    /// Carrier in [`HiddenLineView::model`]: a plain line, circle, ellipse
    /// or B-spline holding the stroke.
    pub curve: CurveId,
    /// Start in the carrier's natural direction; `None` with `end` for the
    /// whole closed carrier.
    pub start: Option<PointId>,
    /// End in the carrier's natural direction.
    pub end: Option<PointId>,
    /// Whether the solid hides it from the viewer.
    pub visibility: Visibility,
    /// An edge between faces tangent along it, away from the outline:
    /// drawings show it thin or leave it out.
    pub smooth: bool,
    /// An edge with the same face on both sides.
    pub seam: bool,
    /// The fit of a fitted contour generator, as in
    /// [`super::ContourArc::fit`], or of a fitted edge's carrier: an edge on
    /// an intersection branch, patch section or patch pair.
    pub fit: Option<ContourFit>,
}

/// A hidden-line view of one solid for one direction.
#[derive(Clone, Debug)]
pub struct HiddenLineView {
    /// Owns every curve and point handle below; edge and face ids are the
    /// input body's.
    pub model: Model,
    /// Strokes in edge order, then contour order, each run along its
    /// carrier.
    pub strokes: Vec<ViewStroke>,
    /// Curved faces whose contour generators the view could not find, in
    /// face order.
    pub unsupported: Vec<UnsupportedFace>,
}

/// Exact shape of a stroke's carrier, as far as the exact cuts read it.
enum Form {
    Line {
        origin: Point3,
        dir: Vector3,
    },
    Conic {
        center: Point3,
        normal: Vector3,
        /// For a circle; an ellipse has none.
        radius_sq: Option<Real>,
        /// The conic's plane holds the view direction.
        edge_on: bool,
    },
    OpenConic(OpenConic),
    Spline,
}

struct Carrier {
    curve: CurveId,
    form: Form,
    /// For a conic, `u` and `w` of `c + cos t u + sin t w`, exactly.
    axes: Option<[Vector3; 2]>,
    geo: Geo,
    closed: bool,
    /// The fit of a traced curve's fitted carrier.
    fit: Option<ContourFit>,
}

/// The carrier of an exact B-spline already in `scratch`.
fn spline_carrier(
    scratch: &Model,
    curve: CurveId,
    spline: &BSplineCurve,
    floor: &Rational,
    dec: &mut Decider,
) -> Result<Carrier, Refusal> {
    let knots = shifted_knots(spline).ok_or_else(|| {
        Refusal::new(
            "app.view-curve",
            "two B-spline knots are closer than binary64 separates",
        )
    })?;
    let mut ctrl = Vec::with_capacity(spline.control_count());
    for i in 0..spline.control_count() {
        let p = point64(spline.control(i), floor, dec)?;
        let w = double(spline.weight(i), floor, dec)?;
        ctrl.push([w * p[0], w * p[1], w * p[2], w]);
    }
    let geo = Geo::Spline {
        spans: geo::decompose(spline.degree(), &knots, &ctrl),
        whole: Default::default(),
    };
    let closed = curve_is_closed(scratch.geom(), curve, dec)?;
    Ok(Carrier {
        curve,
        form: Form::Spline,
        axes: None,
        geo,
        closed,
        fit: None,
    })
}

/// An intersection branch, patch section or patch pair between `ends`,
/// traced and fitted as its drawing is (`drawing::traced`), held as an
/// exact cubic B-spline whose controls are the fit's binary64 values. The
/// fit's knots and controls are binary64 numbers, so the carrier is exactly
/// the fitted curve.
fn fitted_carrier(
    scratch: &mut Model,
    curve: CurveId,
    ends: Option<[PointId; 2]>,
    floor: &Rational,
    marks: &mut MarkLog,
    dec: &mut Decider,
) -> Result<Carrier, Refusal> {
    // Two ends at one point ask for the whole closed curve from there.
    let ends = match ends {
        Some([a, b]) if same_point(scratch, a, b, dec)? => Some([a, a]),
        other => other,
    };
    let drawn = super::drawing::traced(scratch, curve, ends, dec)?;
    marks.extend(&drawn.marks);
    let super::DrawingCurve::Nurbs {
        degree,
        knots,
        points,
        ..
    } = drawn.value.curve
    else {
        unreachable!("a traced curve is fitted as a NURBS");
    };
    let knots = knots
        .iter()
        .map(|&k| rational(k))
        .collect::<Result<Vec<_>, _>>()?;
    let mut controls = Vec::with_capacity(points.len());
    for p in &points {
        controls.push(Point3::new(
            Real::from(rational(p[0])?),
            Real::from(rational(p[1])?),
            Real::from(rational(p[2])?),
        ));
    }
    let weights = vec![Real::one(); controls.len()];
    let spline = BSplineCurve::new(degree, knots, controls, weights, dec)?;
    let plain = scratch.geom_mut().add_curve(Curve::BSpline(spline.clone()));
    let mut c = spline_carrier(scratch, plain, &spline, floor, dec)?;
    c.fit = drawn.value.fit;
    Ok(c)
}

pub(super) struct Stroke {
    source: StrokeSource,
    drawn: bool,
    occluder: bool,
    faces: Vec<FaceId>,
    seam: bool,
    fit: Option<ContourFit>,
    pub(super) curve: CurveId,
    form: Form,
    axes: Option<[Vector3; 2]>,
    geo: Geo,
    /// Ends in the carrier's natural direction; `None` for a whole closed
    /// carrier.
    pub(super) ends: Option<[PointId; 2]>,
    /// The two ends are one point: the whole closed carrier from there.
    anchored: bool,
    closed: bool,
    /// A finite line with ends on its exact carrier.
    exact_line_trim: bool,
    /// Binary64 parameters of the span, unwrapped.
    range: [f64; 2],
    /// Sheet bounds of the span.
    sheet: [f64; 4],
}

impl Stroke {
    /// Drawn all the way round a closed carrier.
    fn whole(&self) -> bool {
        self.ends.is_none() || self.anchored
    }
}

fn point64(p: &Point3, floor: &Rational, dec: &mut Decider) -> Result<V3, Refusal> {
    Ok([
        double(&p.x, floor, dec)?,
        double(&p.y, floor, dec)?,
        double(&p.z, floor, dec)?,
    ])
}

fn vector64(v: &Vector3, floor: &Rational, dec: &mut Decider) -> Result<V3, Refusal> {
    Ok([
        double(&v.x, floor, dec)?,
        double(&v.y, floor, dec)?,
        double(&v.z, floor, dec)?,
    ])
}

/// A plain carrier for `curve` between `ends`: its closed form as a line,
/// circle, ellipse or B-spline. Intersection components are read through
/// their closed form, so later curve-plane meetings take the direct conic
/// paths. Intersection branches, patch sections and patch pairs have none,
/// and take a fitted B-spline over exactly the span (`fitted_carrier`).
#[allow(clippy::too_many_arguments)]
fn carrier(
    scratch: &mut Model,
    curve: CurveId,
    ends: Option<[PointId; 2]>,
    d: &Vector3,
    floor: &Rational,
    marks: &mut MarkLog,
    dec: &mut Decider,
) -> Result<Carrier, Refusal> {
    match curve_form(scratch.geom(), curve, dec)? {
        CurveForm::Line { origin, dir } => {
            let geo = Geo::Line {
                o: point64(&origin, floor, dec)?,
                v: vector64(&dir, floor, dec)?,
            };
            let plain = scratch.geom_mut().add_curve(Curve::Line(Line {
                origin: origin.clone(),
                dir: dir.clone(),
            }));
            Ok(Carrier {
                curve: plain,
                form: Form::Line { origin, dir },
                axes: None,
                geo,
                closed: false,
                fit: None,
            })
        }
        CurveForm::Circle {
            center,
            normal,
            radius_sq,
            ref_dir,
        } => {
            let side = normal.cross(&ref_dir);
            let u = ref_dir.scaled(&root(&(&radius_sq / &ref_dir.norm_squared())));
            let w = side.scaled(&root(&(&radius_sq / &side.norm_squared())));
            let geo = Geo::Conic {
                c: point64(&center, floor, dec)?,
                u: vector64(&u, floor, dec)?,
                w: vector64(&w, floor, dec)?,
            };
            let edge_on = sign(&normal.dot(d), dec)? == 0;
            let plain = scratch.geom_mut().add_curve(Curve::Circle(Circle {
                center: center.clone(),
                normal: normal.clone(),
                radius_sq: radius_sq.clone(),
                ref_dir,
            }));
            Ok(Carrier {
                curve: plain,
                form: Form::Conic {
                    center,
                    normal,
                    radius_sq: Some(radius_sq),
                    edge_on,
                },
                axes: Some([u, w]),
                geo,
                closed: true,
                fit: None,
            })
        }
        CurveForm::Ellipse {
            center,
            normal,
            major_dir,
            major_sq,
            minor_sq,
        } => {
            let side = normal.cross(&major_dir);
            let u = major_dir.scaled(&root(&(&major_sq / &major_dir.norm_squared())));
            let w = side.scaled(&root(&(&minor_sq / &side.norm_squared())));
            let geo = Geo::Conic {
                c: point64(&center, floor, dec)?,
                u: vector64(&u, floor, dec)?,
                w: vector64(&w, floor, dec)?,
            };
            let edge_on = sign(&normal.dot(d), dec)? == 0;
            let plain = scratch.geom_mut().add_curve(Curve::Ellipse(Ellipse {
                center: center.clone(),
                normal: normal.clone(),
                major_dir,
                major_sq,
                minor_sq,
            }));
            Ok(Carrier {
                curve: plain,
                form: Form::Conic {
                    center,
                    normal,
                    radius_sq: None,
                    edge_on,
                },
                axes: Some([u, w]),
                geo,
                closed: true,
                fit: None,
            })
        }
        form @ (CurveForm::Parabola { .. } | CurveForm::Hyperbola { .. }) => {
            let ends =
                ends.ok_or_else(|| Refusal::new("app.view-curve", "an open conic needs two ends"))?;
            let open = OpenConic::new(form, ends.map(|p| scratch.geom().position(p)), d, dec)?;
            let geo = open.geo(floor, dec)?;
            Ok(Carrier {
                curve,
                form: Form::OpenConic(open),
                axes: None,
                geo,
                closed: false,
                fit: None,
            })
        }
        CurveForm::BSpline(spline) => {
            let plain = if matches!(scratch.geom().curve(curve), Curve::BSpline(_)) {
                curve
            } else {
                scratch.geom_mut().add_curve(Curve::BSpline(spline.clone()))
            };
            spline_carrier(scratch, plain, &spline, floor, dec)
        }
        CurveForm::Branch | CurveForm::PatchSection(_) | CurveForm::PatchPair(_) => {
            fitted_carrier(scratch, curve, ends, floor, marks, dec)
        }
        _ => Err(Refusal::new(
            "app.view-curve",
            "hidden-line projection does not support this curve form",
        )),
    }
}

/// Builds a stroke on `curve` between `ends`, with its binary64 box and
/// whether it draws anything: a line along the view projects to a point.
#[allow(clippy::too_many_arguments)]
fn stroke(
    scratch: &mut Model,
    source: StrokeSource,
    curve: CurveId,
    ends: Option<[PointId; 2]>,
    sheet: &Sheet,
    d: &Vector3,
    floor: &Rational,
    marks: &mut MarkLog,
    dec: &mut Decider,
) -> Result<(Stroke, Box3, bool), Refusal> {
    let c = carrier(scratch, curve, ends, d, floor, marks, dec)?;
    let on_sheet = match &c.form {
        Form::Line { dir, .. } => sign(&dir.cross(d).norm_squared(), dec)? != 0,
        _ => true,
    };
    let anchored = match ends {
        Some([a, b]) => c.closed && same_point(scratch, a, b, dec)?,
        None => false,
    };
    let range = match ends {
        None => c.geo.whole(),
        Some(_) if anchored && matches!(c.geo, Geo::Spline { .. }) => c.geo.whole(),
        Some(_) if matches!(c.form, Form::OpenConic(_)) => [0.0, 1.0],
        Some([a_end, b]) => {
            let a = point64(&scratch.geom().position(a_end), floor, dec)?;
            let start = c.geo.param(a);
            if anchored {
                [start, start + TAU]
            } else {
                let end = c
                    .geo
                    .param(point64(&scratch.geom().position(b), floor, dec)?);
                if matches!(c.geo, Geo::Conic { .. }) {
                    [
                        start,
                        conic_end(scratch, &c, [a_end, b], start, end, floor, dec)?,
                    ]
                } else {
                    [start, end]
                }
            }
        }
    };
    let bounds = sheet.bounds(&c.geo, range[0], range[1]);
    let mut box3 = geo::box3(&c.geo, range[0], range[1]);
    // The true curve lies within the fit's tolerance of a fitted carrier.
    if let Some(fit) = &c.fit {
        for k in 0..3 {
            box3[0][k] -= fit.tolerance_mm;
            box3[1][k] += fit.tolerance_mm;
        }
    }
    Ok((
        Stroke {
            source,
            drawn: on_sheet,
            occluder: on_sheet,
            faces: Vec::new(),
            seam: false,
            fit: c.fit,
            curve: c.curve,
            form: c.form,
            axes: c.axes,
            geo: c.geo,
            ends,
            anchored,
            closed: c.closed,
            exact_line_trim: false,
            range,
            sheet: bounds,
        },
        box3,
        on_sheet,
    ))
}

/// The binary64 end parameter of a conic stroke from `a` to `b`, its two
/// distinct ends, taken past `start`.
///
/// Binary64 parameters decide where the stroke ends wherever its ends lie
/// farther apart along the carrier than twice their parameter margin: rule
/// T1's floor over the carrier's speed, and the rounding of a binary64 angle
/// of a whole turn. Closer than that, the arc is either shorter than binary64
/// parameters tell apart or a whole turn short of one, and exact cyclic order
/// decides, as for an anchored loop in [`settle`]: the arc is the long one
/// when it passes the carrier's point half a turn from its start. A short arc
/// whose binary64 end does not come after its start is given no width.
///
/// A plane that leans 2e-17 off a cylinder's axis cuts it in an ellipse some
/// 1e17 mm long, whose 20 mm arcs across the cylinder span about one unit in
/// the last place of their angle, and whose binary64 end then lands on its
/// start or one place either side of it, depending on the platform's
/// arctangent's last bit.
#[allow(clippy::too_many_arguments)]
fn conic_end(
    scratch: &mut Model,
    c: &Carrier,
    [a, b]: [PointId; 2],
    start: f64,
    end: f64,
    floor: &Rational,
    dec: &mut Decider,
) -> Result<f64, Refusal> {
    let mut wrapped = end;
    while wrapped <= start {
        wrapped += TAU;
    }
    let (_, dp) = c.geo.jet(start);
    let speed = super::float::dot(dp, dp).sqrt();
    let mu = floor.to_f64_nearest() / speed + 4.0 * f64::EPSILON * TAU;
    let gap = wrapped - start;
    if !(gap <= 2.0 * mu || TAU - gap <= 2.0 * mu) {
        return Ok(wrapped);
    }
    let (Form::Conic { center, .. }, Some([u, w])) = (&c.form, c.axes.as_ref()) else {
        unreachable!("a conic carrier keeps its centre and axes");
    };
    let opposite = conic_point(center, [u, w], start + PI)?;
    let opposite = scratch
        .geom_mut()
        .add_point(catallax_shapes::PointDef::Explicit(opposite));
    let long = match cyclic_order(scratch.geom(), c.curve, [a, opposite, b], dec) {
        Outcome::Proven(order) => order == Cyclic::Forward,
        Outcome::ProvenCoincident(_) => {
            return Err(Refusal::new(
                "app.view-curve",
                "a conic stroke's end lies half a turn from its start",
            ));
        }
        Outcome::NotExact(n) => return Err(Refusal::from(n)),
        Outcome::Refused(r) => return Err(r),
    };
    Ok(match (long, gap > PI) {
        (true, false) => start + TAU,
        (false, true) => start,
        _ => wrapped,
    })
}

/// The outward normal's facing of a planar face: the sign of `n . d`, or
/// `None` for a curved face.
fn plane_facing(
    model: &Model,
    face: FaceId,
    d: &Vector3,
    dec: &mut Decider,
) -> Result<Option<i8>, Refusal> {
    let stored = model.face(face);
    let Surface::Plane(plane) = model.geom().surface(stored.surface) else {
        return Ok(None);
    };
    let s = sign(&plane.normal.dot(d), dec)?;
    Ok(Some(if stored.sense == Sense::Same { s } else { -s }))
}

/// A conservative binary64 box of a face, from its boundary and its
/// surface: a plane, cylinder or cone face lies on segments between its
/// boundary points (and a cone's apex); spheres and tori use their whole
/// box. `None` where no cheap bound exists.
fn face_box(
    model: &Model,
    face: FaceId,
    edge_boxes: &std::collections::BTreeMap<EdgeId, Box3>,
    floor: &Rational,
    dec: &mut Decider,
) -> Result<Option<Box3>, Refusal> {
    fn grow(b: Box3, bounds: &mut Option<Box3>) {
        *bounds = Some(bounds.map_or(b, |a| geo::union(a, b)));
    }
    let stored = model.face(face);
    let mut bounds: Option<Box3> = None;
    let whole = |c: V3, r: f64| -> Box3 {
        [
            [c[0] - r, c[1] - r, c[2] - r],
            [c[0] + r, c[1] + r, c[2] + r],
        ]
    };
    match model.geom().surface(stored.surface) {
        Surface::Plane(_) | Surface::Cylinder(_) | Surface::EllipticCylinder(_) => {}
        Surface::Cone(cone) => grow(
            geo::point_box(point64(&cone.apex, floor, dec)?),
            &mut bounds,
        ),
        Surface::Sphere(s) => {
            let c = point64(&s.center, floor, dec)?;
            return Ok(Some(whole(c, double(&s.radius, floor, dec)?.abs())));
        }
        Surface::Torus(t) => {
            let c = point64(&t.center, floor, dec)?;
            let r = double(&t.major, floor, dec)?.abs() + double(&t.minor, floor, dec)?.abs();
            return Ok(Some(whole(c, r)));
        }
        _ => return Ok(None),
    }
    for &lp in &stored.loops {
        match model.loop_(lp) {
            catallax_topology::Loop::Vertex(v) => {
                let p = point64(&model.geom().position(model.vertex(*v).point), floor, dec)?;
                grow(geo::point_box(p), &mut bounds);
            }
            catallax_topology::Loop::Coedges(coedges) => {
                for &coedge in coedges {
                    let Some(&b) = edge_boxes.get(&model.coedge(coedge).edge) else {
                        return Ok(None);
                    };
                    grow(b, &mut bounds);
                }
            }
        }
    }
    Ok(bounds)
}

/// An exact point of the stroke's carrier at binary64 parameter `t`.
fn exact_point(scratch: &Model, s: &Stroke, t: f64, dec: &mut Decider) -> Result<Point3, Refusal> {
    match &s.form {
        Form::Line { origin, dir } => Ok(origin.plus(&dir.scaled(&Real::from(rational(t)?)))),
        Form::Conic { center, .. } => {
            let [u, w] = s.axes.as_ref().expect("a conic stroke keeps its axes");
            conic_point(center, [u, w], t)
        }
        Form::OpenConic(open) => open.sample(t),
        Form::Spline => {
            let Curve::BSpline(curve) = scratch.geom().curve(s.curve) else {
                unreachable!("a spline stroke's carrier is a B-spline");
            };
            curve.point_at(&Real::from(native_parameter(curve, t)?), dec)
        }
    }
}

/// `t` moved into a closed spline carrier's domain: the last piece of a
/// closed stroke cut into pieces runs past the domain's end.
fn within(s: &Stroke, t: f64) -> f64 {
    let [lo, hi] = s.geo.whole();
    if s.closed && matches!(s.geo, Geo::Spline { .. }) && t > hi {
        t - (hi - lo)
    } else {
        t
    }
}

/// The parameter margin at `t`: rule T1's floor over the carrier's speed.
fn slack(s: &Stroke, t: f64, margin: f64) -> f64 {
    let (_, dp) = s.geo.jet(t);
    let speed = super::float::dot(dp, dp).sqrt();
    if speed > 0.0 {
        margin / speed
    } else {
        f64::INFINITY
    }
}

/// Whether `a` comes before `b` along the stroke: on a closed carrier,
/// going round from `anchor`.
fn ordered(
    scratch: &Model,
    s: &Stroke,
    anchor: Option<PointId>,
    a: PointId,
    b: PointId,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let outcome = if s.closed {
        let Some(anchor) = anchor else {
            return Ok(true);
        };
        if a == anchor {
            return Ok(true);
        }
        match cyclic_order(scratch.geom(), s.curve, [anchor, a, b], dec) {
            Outcome::Proven(order) => Outcome::Proven(order == Cyclic::Forward),
            Outcome::ProvenCoincident(c) => Outcome::ProvenCoincident(c),
            Outcome::NotExact(n) => Outcome::NotExact(n),
            Outcome::Refused(r) => Outcome::Refused(r),
        }
    } else {
        match order_on_curve(scratch.geom(), s.curve, a, b, dec) {
            Outcome::Proven(order) => Outcome::Proven(order == StrictOrder::Less),
            Outcome::ProvenCoincident(c) => Outcome::ProvenCoincident(c),
            Outcome::NotExact(n) => Outcome::NotExact(n),
            Outcome::Refused(r) => Outcome::Refused(r),
        }
    };
    match outcome {
        Outcome::Proven(before) => Ok(before),
        Outcome::ProvenCoincident(_) => Ok(true),
        Outcome::NotExact(n) => Err(Refusal::from(n)),
        Outcome::Refused(r) => Err(r),
    }
}

/// A cut candidate: its point, its binary64 parameter, and the residual of
/// a binary64 cut.
type Cut = (PointId, f64, Option<f64>);

/// The cuts strictly inside a stroke's span, distinct and in order.
///
/// Binary64 parameters decide wherever they are farther apart than twice
/// the parameter margin (rule T1's floor over the carrier's speed): every
/// binary64 image here is within the floor of its exact point. Closer than
/// that, exact predicates decide: membership near the span's ends, identity
/// and order of near neighbours.
fn settle(
    scratch: &mut Model,
    s: &Stroke,
    candidates: Vec<(PointId, Option<f64>)>,
    margin: f64,
    floor: &Rational,
    dec: &mut Decider,
) -> Result<Vec<Cut>, Refusal> {
    let [lo, hi] = s.range;
    let periodic = s.closed && !matches!(s.geo, Geo::Spline { .. });
    // Spline strokes are cut by the binary64 search only, and decide by
    // their binary64 parameters.
    let exact = !matches!(s.form, Form::Spline);
    // On an anchored loop both ends are one point; a point near it is
    // placed by its order against the loop's middle.
    let mut middle: Option<PointId> = None;
    let mut kept: Vec<Cut> = Vec::new();
    for (point, residual) in candidates {
        dec.check_deadline()?;
        let p64 = point64(&scratch.geom().position(point), floor, dec)?;
        let mut t = s.geo.param(p64);
        if periodic {
            t = lo + (t - lo).rem_euclid(TAU);
        }
        let Some([a, b]) = s.ends else {
            kept.push((point, t, residual));
            continue;
        };
        let mu = slack(s, t, margin);
        let near_start = t - lo <= 2.0 * mu || (periodic && lo + TAU - t <= 2.0 * mu);
        let near_end = (hi - t).abs() <= 2.0 * mu || (periodic && t > hi);
        if !near_start && !near_end {
            if t > lo && t < hi {
                kept.push((point, t, residual));
            }
            continue;
        }
        if !exact {
            // A spline stroke's ends need not lie on its fitted carrier;
            // a cut this near one is that end.
            continue;
        }
        if same_point(scratch, point, a, dec)? || same_point(scratch, point, b, dec)? {
            continue;
        }
        let inside = if s.anchored {
            true
        } else if s.closed {
            match cyclic_order(scratch.geom(), s.curve, [a, point, b], dec) {
                Outcome::Proven(order) => order == Cyclic::Forward,
                Outcome::ProvenCoincident(_) => false,
                Outcome::NotExact(n) => return Err(Refusal::from(n)),
                Outcome::Refused(r) => return Err(r),
            }
        } else {
            ordered(scratch, s, None, a, point, dec)? && ordered(scratch, s, None, point, b, dec)?
        };
        if !inside {
            continue;
        }
        let t = if s.anchored {
            let m = match middle {
                Some(m) => m,
                None => {
                    let p = exact_point(scratch, s, lo + PI, dec)?;
                    let m = scratch
                        .geom_mut()
                        .add_point(catallax_shapes::PointDef::Explicit(p));
                    middle = Some(m);
                    m
                }
            };
            if ordered(scratch, s, Some(a), point, m, dec)? {
                lo
            } else {
                hi
            }
        } else if periodic && t > hi {
            if t - hi < lo + TAU - t { hi } else { lo }
        } else {
            t.clamp(lo, hi)
        };
        kept.push((point, t, residual));
    }
    kept.sort_by(|x, y| x.1.total_cmp(&y.1));
    let mut out: Vec<Cut> = Vec::with_capacity(kept.len());
    'next: for cut in kept {
        let mu = slack(s, cut.1, margin);
        for previous in out.iter_mut().rev() {
            if cut.1 - previous.1 > 2.0 * mu.max(slack(s, previous.1, margin)) {
                break;
            }
            if !exact || same_point(scratch, cut.0, previous.0, dec)? {
                if previous.2.is_some() && cut.2.is_none() {
                    *previous = cut;
                }
                continue 'next;
            }
        }
        let anchor = s.ends.map(|e| e[0]).or(out.first().map(|c| c.0));
        let mut at = out.len();
        while exact
            && at > 0
            && cut.1 - out[at - 1].1 <= 2.0 * mu.max(slack(s, out[at - 1].1, margin))
            && !ordered(scratch, s, anchor, out[at - 1].0, cut.0, dec)?
        {
            at -= 1;
        }
        out.insert(at, cut);
    }
    Ok(out)
}

/// The pieces of a stroke between its ends and cuts, with their binary64
/// parameter intervals.
fn pieces(s: &Stroke, cuts: &[Cut]) -> Vec<(Option<PointId>, Option<PointId>, f64, f64)> {
    let [lo, hi] = s.range;
    match s.ends {
        Some([a, b]) if !s.anchored => {
            let mut points = vec![(a, lo)];
            points.extend(cuts.iter().map(|c| (c.0, c.1)));
            points.push((b, hi));
            points
                .windows(2)
                .map(|w| (Some(w[0].0), Some(w[1].0), w[0].1, w[1].1))
                .collect()
        }
        Some([a, _]) => {
            let mut points = vec![(a, lo)];
            points.extend(cuts.iter().map(|c| (c.0, c.1)));
            let n = points.len();
            (0..n)
                .map(|i| {
                    let (p, t0) = points[i];
                    let (q, t1) = if i + 1 < n { points[i + 1] } else { (a, hi) };
                    (Some(p), Some(q), t0, t1)
                })
                .collect()
        }
        None if cuts.is_empty() => vec![(None, None, lo, hi)],
        None => {
            let n = cuts.len();
            let period = hi - lo;
            (0..n)
                .map(|i| {
                    let (p, t0) = (cuts[i].0, cuts[i].1);
                    let (q, t1) = if i + 1 < n {
                        (cuts[i + 1].0, cuts[i + 1].1)
                    } else {
                        (cuts[0].0, cuts[0].1 + period)
                    };
                    (Some(p), Some(q), t0, t1)
                })
                .collect()
        }
    }
}

/// An exact point strictly inside a piece: the carrier's point at the
/// middle binary64 parameter, when the margin or exact order proves it
/// inside; otherwise the intersection crate's arc point.
fn sample(
    scratch: &mut Model,
    s: &Stroke,
    piece: (Option<PointId>, Option<PointId>, f64, f64),
    margin: f64,
    dec: &mut Decider,
) -> Result<Point3, Refusal> {
    let (from, to, t0, t1) = piece;
    let mid = (t0 + t1) / 2.0;
    let mu = slack(s, mid, margin)
        .max(slack(s, t0, margin))
        .max(slack(s, t1, margin));
    let whole = from.is_none() || from == to;
    let spline = matches!(s.form, Form::Spline);
    if whole || spline || (mid - t0 > 2.0 * mu && t1 - mid > 2.0 * mu) {
        return exact_point(scratch, s, within(s, mid), dec);
    }
    // Too short for binary64 to place the middle: the carrier's point there
    // still keeps short numbers when exact order confirms it.
    let candidate = exact_point(scratch, s, mid, dec)?;
    let (Some(a), Some(b)) = (from, to) else {
        unreachable!("a whole piece returned above");
    };
    let c = scratch
        .geom_mut()
        .add_point(catallax_shapes::PointDef::Explicit(candidate.clone()));
    let inside = if s.closed {
        match cyclic_order(scratch.geom(), s.curve, [a, c, b], dec) {
            Outcome::Proven(order) => order == Cyclic::Forward,
            Outcome::ProvenCoincident(_) => false,
            Outcome::NotExact(n) => return Err(Refusal::from(n)),
            Outcome::Refused(r) => return Err(r),
        }
    } else {
        !same_point(scratch, a, c, dec)?
            && !same_point(scratch, c, b, dec)?
            && ordered(scratch, s, None, a, c, dec)?
            && ordered(scratch, s, None, c, b, dec)?
    };
    if inside {
        return Ok(candidate);
    }
    let point = arc_point(scratch.geom(), s.curve, from, to, dec)?;
    Ok(point.value)
}

/// Where the ray of a fitted edge's piece starts, from the binary64 image
/// `p64` of its sample point at the middle of the binary64 interval
/// `(t0, t1)`: an exact point of one of the edge's faces just beside it,
/// moved across the edge by an offset from `start` up to `limit` (see
/// [`classify`]), on a face that faces the viewer there, or failing that one
/// seen edge on; `None` when every face of the edge faces away there, so
/// that they hide the piece themselves. `sides` keeps the side of the edge
/// each face lies on, as `surface::across` confirms it, for the edge's later
/// pieces.
///
/// SMLib's `SmHCR` decides an edge the same way. `IsBackFacingEdge` hides an
/// edge whose faces both face away, and for a concave edge whose faces face
/// opposite ways it tests whether the view runs into the solid's sector; an
/// edge it keeps is classified by a ray that stops short of the edge's own
/// faces by an offset. OpenCASCADE's `HLRBRep_Data` skips the edge's own
/// face instead. Here the ray starts on the face, exactly: from a facing
/// face it leaves the solid at once, then meets the other face just beside
/// the edge exactly when the view runs into a concave edge's sector, so the
/// sector test needs no separate code. A face seen edge on keeps the ray
/// along it, where the ray's own grazing rules decide.
#[allow(clippy::too_many_arguments)]
fn edge_start(
    scratch: &mut Model,
    s: &Stroke,
    (t0, t1): (f64, f64),
    p64: V3,
    (start, limit): (f64, f64),
    scene: &ray::Scene,
    sides: &mut std::collections::BTreeMap<FaceId, f64>,
    d: &Vector3,
    floor: &Rational,
    dec: &mut Decider,
) -> Result<Option<Point3>, Refusal> {
    let (_, tangent) = s.geo.jet(within(s, (t0 + t1) / 2.0));
    let StrokeSource::Edge(edge) = s.source else {
        unreachable!("only edge strokes start beside their faces");
    };
    let mut edge_on = None;
    for &face in &s.faces {
        // The face's other boundary edges, and whether it has a point
        // boundary: where none comes near, the face beside the edge is the
        // side the topology names.
        let mut others = Vec::new();
        let mut point_boundary = false;
        for &lp in &scratch.face(face).loops {
            match scratch.loop_(lp) {
                catallax_topology::Loop::Vertex(_) => point_boundary = true,
                catallax_topology::Loop::Coedges(coedges) => {
                    for &c in coedges {
                        let e = scratch.coedge(c).edge;
                        if e != edge
                            && let Some(&b) = scene.edges.get(&e)
                        {
                            others.push(b);
                        }
                    }
                }
            }
        }
        let others = (!point_boundary).then_some(others.as_slice());
        let known = sides.get(&face).copied();
        let (q, facing, side) = surface::across(
            scratch, face, p64, tangent, known, others, d, start, limit, floor, dec,
        )?;
        sides.insert(face, side);
        if facing > 0 {
            return Ok(Some(q));
        }
        if facing == 0 && edge_on.is_none() {
            edge_on = Some(q);
        }
    }
    Ok(edge_on)
}

/// What [`classify`] finds for one piece.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Label {
    /// Whether the piece is visible, and whether it is smooth.
    Seen(bool, bool),
    /// A fitted edge's piece too short to start its ray beside it within
    /// its own ends, with its length: it takes the label of the piece
    /// before it ([`carry_labels`]).
    Short(f64),
    /// Not decided: an unsupported face may cover it, or its ray refused.
    Uncertain,
}

/// Where the ray that classifies a piece starts.
#[derive(Clone)]
enum Start {
    At(Point3),
    /// Every face of the piece's edge faces away: they hide it themselves.
    Behind,
    /// No start lies within the piece's own ends; its length.
    Short(f64),
}

/// The start of the ray of the piece over the binary64 interval `part`, at
/// its sample point `p`; `sides` as for [`edge_start`].
#[allow(clippy::too_many_arguments)]
fn ray_start(
    scratch: &mut Model,
    s: &Stroke,
    part: (f64, f64),
    p: &Point3,
    scene: &ray::Scene,
    sides: &mut std::collections::BTreeMap<FaceId, f64>,
    d: &Vector3,
    d64: V3,
    floor: &Rational,
    dec: &mut Decider,
) -> Result<Start, Refusal> {
    if let (StrokeSource::Edge(_), Some(fit)) = (s.source, &s.fit) {
        let p64 = point64(p, floor, dec)?;
        let ends = [part.0, part.1].map(|t| geo::distance(p64, s.geo.point(within(s, t))));
        // The carrier lies within the fit's tolerance of the edge (rule
        // T4), and its binary64 images within the floor (rule T1): a point
        // twice as far across the edge lies on the face's own side. The
        // offset grows no farther from the edge than the piece's own ends,
        // where an outline may change what the piece sees; a piece whose
        // ends lie nearer than the first offset has no such point.
        let start = 2.0 * fit.tolerance_mm.max(scene.margin);
        let limit = ends[0].min(ends[1]);
        if limit < start {
            return Ok(Start::Short(ends[0] + ends[1]));
        }
        let Some(q) = edge_start(
            scratch,
            s,
            part,
            p64,
            (start, limit),
            scene,
            sides,
            d,
            floor,
            dec,
        )?
        else {
            return Ok(Start::Behind);
        };
        return Ok(Start::At(q));
    }
    // A fitted generator's ray, and an exact one's on a spline face, starts
    // from the face beside it.
    Ok(Start::At(match s.source {
        StrokeSource::Contour(face)
            if s.fit.is_some()
                || matches!(
                    scratch.geom().surface(scratch.face(face).surface),
                    Surface::BSpline(_)
                ) =>
        {
            let p64 = point64(p, floor, dec)?;
            let offset = s.fit.as_ref().map_or(scene.margin, |f| f.tolerance_mm);
            surface::beside(scratch, face, p64, d64, d, offset, scene.size, floor, dec)?
        }
        _ => p.clone(),
    }))
}

/// The label of one piece, over the binary64 interval `part`, at its sample
/// point `p`; `sides` as for [`edge_start`].
#[allow(clippy::too_many_arguments)]
fn classify(
    scratch: &mut Model,
    s: &Stroke,
    part: (f64, f64),
    p: &Point3,
    scene: &ray::Scene,
    sides: &mut std::collections::BTreeMap<FaceId, f64>,
    d: &Vector3,
    d64: V3,
    floor: &Rational,
    marks: &mut MarkLog,
    numeric: &mut bool,
    dec: &mut Decider,
) -> Result<Label, Refusal> {
    let start = match ray_start(scratch, s, part, p, scene, sides, d, d64, floor, dec)? {
        Start::At(q) => q,
        Start::Behind => return Ok(Label::Seen(false, false)),
        Start::Short(length) => return Ok(Label::Short(length)),
    };
    let p64 = point64(&start, floor, dec)?;
    let hidden = ray::hidden(scratch, scene, &start, p64, d, d64, marks, numeric, dec)?;
    // A fitted edge is never smooth: smoothness compares its faces' normals
    // at an exact point of the edge, and a fitted edge has none at hand.
    if matches!(s.source, StrokeSource::Edge(_)) && s.fit.is_some() {
        return Ok(Label::Seen(!hidden, false));
    }
    let smooth = match (s.source, s.faces.as_slice()) {
        (StrokeSource::Edge(_), &[f, g]) if f != g => {
            let surfaces = [scratch.face(f).surface, scratch.face(g).surface];
            let n1 = scratch.geom().surface(surfaces[0]).normal_at(p, dec)?;
            let n2 = scratch.geom().surface(surfaces[1]).normal_at(p, dec)?;
            sign(&n1.cross(&n2).norm_squared(), dec)? == 0 && sign(&n1.dot(d), dec)? != 0
        }
        _ => false,
    };
    Ok(Label::Seen(!hidden, smooth))
}

/// The visibility and smoothness of a stroke's pieces from their labels. A
/// short piece takes the label of the piece before it; on an open stroke,
/// pieces before the first decided one take its label, and on a closed one,
/// the last decided one's. `longest` keeps the longest short piece. When no
/// piece is decided, every piece is uncertain.
fn carry_labels(
    labels: &[Label],
    closed: bool,
    longest: &mut Option<f64>,
) -> Vec<(Visibility, bool)> {
    let seen = |label: &Label| match *label {
        Label::Seen(true, smooth) => Some((Visibility::Visible, smooth)),
        Label::Seen(false, smooth) => Some((Visibility::Hidden, smooth)),
        Label::Uncertain => Some((Visibility::Uncertain, false)),
        Label::Short(_) => None,
    };
    let carried = if closed {
        labels.iter().rev().find_map(seen)
    } else {
        labels.iter().find_map(seen)
    };
    let mut carry = carried.unwrap_or((Visibility::Uncertain, false));
    let mut out = Vec::with_capacity(labels.len());
    for label in labels {
        match seen(label) {
            Some(decided) => carry = decided,
            None => {
                if let Label::Short(length) = *label {
                    *longest = Some(longest.map_or(length, |l| l.max(length)));
                }
            }
        }
        out.push(carry);
    }
    out
}

/// Where an unsupported face may lie as the viewer sees it: its proven box
/// projected on the sheet, and the nearest depth toward the viewer it
/// reaches. `None` covers everything: the face has no proven box.
type Cover = Option<([f64; 4], f64)>;

/// A proven binary64 box of an unsupported face, before any margin. A
/// spline face lies in its carrier's control hull (its weights are
/// positive); another face takes Catallax's proven face box, or failing
/// that `known`, its box in the scene. `None` where none is found.
fn hull_box(
    model: &Model,
    face: FaceId,
    known: Option<Box3>,
    floor: &Rational,
    dec: &mut Decider,
) -> Result<Option<Box3>, Refusal> {
    let mut find = || -> Result<Option<Box3>, Refusal> {
        if let Surface::BSpline(support) = model.geom().surface(model.face(face).surface) {
            let mut bounds: Option<Box3> = None;
            for c in support.carrier().controls() {
                let b = geo::point_box(point64(c, floor, dec)?);
                bounds = Some(bounds.map_or(b, |a| geo::union(a, b)));
            }
            return Ok(bounds);
        }
        let accuracy = catallax_measure::Accuracy {
            relative: Rational::from_ratio(1, 1000).expect("a nonzero denominator"),
            absolute: Rational::from_ratio(1, 1000).expect("a nonzero denominator"),
        };
        let bounds = catallax_measure::face_bounding_box(model, face, &accuracy, dec)?.value;
        Ok(Some([
            bounds
                .min
                .each_ref()
                .map(|x| x.to_f64_nearest().next_down()),
            bounds.max.each_ref().map(|x| x.to_f64_nearest().next_up()),
        ]))
    };
    match find() {
        Err(refusal) if !super::stops_the_view(&refusal) => Ok(known),
        found => found,
    }
}

/// The cover of an unsupported face with the box `bounds`, widened by the
/// margin; `None` covers the whole view.
fn cover(bounds: Option<Box3>, sheet: &Sheet, d64: V3, margin: f64) -> Cover {
    let bounds = bounds?;
    let wide = [bounds[0].map(|x| x - margin), bounds[1].map(|x| x + margin)];
    Some(shade(&geo::corners(&wide), sheet, d64, margin))
}

/// The sheet box and nearest depth of a box's corners.
fn shade(corners: &[V3; 8], sheet: &Sheet, d64: V3, margin: f64) -> ([f64; 4], f64) {
    let mut flat = [
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    ];
    let mut near = f64::NEG_INFINITY;
    for &corner in corners {
        let q = sheet.project(corner);
        flat = [
            flat[0].min(q[0]),
            flat[1].min(q[1]),
            flat[2].max(q[0]),
            flat[3].max(q[1]),
        ];
        near = near.max(corner[0] * d64[0] + corner[1] * d64[1] + corner[2] * d64[2]);
    }
    (flat, near + margin)
}

/// Source: judgement. Stretches a piece is tried in against the covers of
/// unsupported faces: fine enough that a long edge passing one cover keeps
/// most of its length decided, coarse enough to cost little.
const COVER_STEPS: usize = 32;

/// Pushes `part` of `s` onto `parts`, cut at binary64 parameters where it
/// passes into or out of the covers of unsupported faces, with whether each
/// stretch may be covered onto `under`. A cut is an exact point of the
/// carrier; it marks where a decided stretch ends, not a visibility change,
/// and the box test it comes from is conservative.
#[allow(clippy::type_complexity)]
fn split_covered(
    scratch: &mut Model,
    s: &Stroke,
    part: (Option<PointId>, Option<PointId>, f64, f64),
    (covers, sheet, d64, margin): (&[Cover], &Sheet, V3, f64),
    parts: &mut Vec<(Option<PointId>, Option<PointId>, f64, f64)>,
    under: &mut Vec<bool>,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    if covers.is_empty() {
        parts.push(part);
        under.push(false);
        return Ok(());
    }
    let (from, to, t0, t1) = part;
    let at = |k: usize| {
        if k == COVER_STEPS {
            t1
        } else {
            t0 + (t1 - t0) * k as f64 / COVER_STEPS as f64
        }
    };
    let flags: Vec<bool> = (0..COVER_STEPS)
        .map(|k| covered(covers, sheet, s, (at(k), at(k + 1)), d64, margin))
        .collect();
    if flags.iter().all(|f| *f == flags[0]) {
        parts.push(part);
        under.push(flags[0]);
        return Ok(());
    }
    let point = |t: f64, scratch: &mut Model, dec: &mut Decider| -> Result<PointId, Refusal> {
        let p = exact_point(scratch, s, within(s, t), dec)?;
        Ok(scratch
            .geom_mut()
            .add_point(catallax_shapes::PointDef::Explicit(p)))
    };
    // A whole closed carrier is opened at its own start, where it ends too.
    let (mut start, end) = match from {
        Some(_) => (from, to),
        None => {
            let p = point(t0, scratch, dec)?;
            (Some(p), Some(p))
        }
    };
    let mut first = 0;
    for k in 1..=COVER_STEPS {
        if k < COVER_STEPS && flags[k] == flags[first] {
            continue;
        }
        let stop = if k == COVER_STEPS {
            end
        } else {
            Some(point(at(k), scratch, dec)?)
        };
        parts.push((start, stop, at(first), at(k)));
        under.push(flags[first]);
        start = stop;
        first = k;
    }
    Ok(())
}

/// Whether an unsupported face may cover the piece of `s` over the binary64
/// interval `(t0, t1)`: their boxes meet on the sheet, and the face reaches
/// nearer the viewer than the piece's farthest point.
fn covered(
    covers: &[Cover],
    sheet: &Sheet,
    s: &Stroke,
    (t0, t1): (f64, f64),
    d64: V3,
    margin: f64,
) -> bool {
    if covers.is_empty() {
        return false;
    }
    let reach = margin + s.fit.as_ref().map_or(0.0, |f| f.tolerance_mm);
    // The last piece of a closed spline stroke runs past its domain's end.
    let [lo, hi] = s.geo.whole();
    let spans = if s.closed && matches!(s.geo, Geo::Spline { .. }) && t1 > hi {
        vec![(t0, hi), (lo, t1 - (hi - lo))]
    } else {
        vec![(t0, t1)]
    };
    let mut flat = [
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    ];
    let mut far = f64::INFINITY;
    for (a, z) in spans {
        let f = sheet.bounds(&s.geo, a, z);
        flat = [
            flat[0].min(f[0]),
            flat[1].min(f[1]),
            flat[2].max(f[2]),
            flat[3].max(f[3]),
        ];
        let b = geo::box3(&s.geo, a, z);
        for k in 0..8 {
            let corner: V3 = std::array::from_fn(|c| b[k >> c & 1][c]);
            far = far.min(corner[0] * d64[0] + corner[1] * d64[1] + corner[2] * d64[2]);
        }
    }
    covers.iter().any(|cover| match cover {
        None => true,
        Some((y, near)) => {
            !(flat[0] > y[2] + reach
                || y[0] > flat[2] + reach
                || flat[1] > y[3] + reach
                || y[1] > flat[3] + reach)
                && *near >= far - reach
        }
    })
}

/// One solid's strokes seen along one direction, ready to cut and classify.
struct Part {
    scratch: Model,
    /// Edges in edge order, then contour generators.
    strokes: Vec<Stroke>,
    scene: ray::Scene,
    unsupported: Vec<UnsupportedFace>,
    /// What each unsupported face may cover, and the box it comes from.
    covers: Vec<Cover>,
    cover_boxes: Vec<Option<Box3>>,
    sheet: Sheet,
    d: Vector3,
    d64: V3,
    /// Rule T1's smallest floor, for binary64 images.
    fine: Rational,
    /// Rule T1's floor for the body's coordinate size.
    margin: f64,
    marks: MarkLog,
    /// The fit with the largest tolerance among fitted edges.
    fitted_edges: Option<ContourFit>,
}

/// The strokes of `body` seen along `d`, with the scene its rays meet.
fn prepare(model: &Model, body: BodyId, d: Vector3, dec: &mut Decider) -> Result<Part, Refusal> {
    if model.body(body).kind != BodyKind::Solid {
        return Err(Refusal::new(
            "app.view-solid",
            "a hidden-line view needs one solid body",
        ));
    }
    let contours = super::generators(model, body, &d, true, dec)?;
    let mut marks = contours.marks;
    let (
        Contours {
            model: mut scratch,
            arcs,
        },
        unsupported,
    ) = contours.value;
    let fine = tolerance::floor_minimum_mm();
    let d64 = unit_direction(&d, &fine, dec)?;
    let sheet = Sheet::new(d64);
    let algebraic_trim = model.tolerant_entity(body).is_none()
        && model.faces_of_body(body).iter().any(|&face| {
            matches!(model.geom().surface(model.face(face).surface), Surface::Plane(plane)
                if plane.origin.as_rational().is_none() || plane.normal.as_rational().is_none())
        });

    let mut strokes: Vec<Stroke> = Vec::new();
    let mut edge_boxes = std::collections::BTreeMap::new();
    // The fit with the largest tolerance among fitted edges.
    let mut fitted_edges: Option<ContourFit> = None;
    for edge in model.edges_of_body(body) {
        dec.check_deadline()?;
        let stored = scratch.edge(edge).clone();
        let mut faces: Vec<FaceId> = Vec::new();
        let uses = scratch.coedges_of_edge(edge);
        for &coedge in &uses {
            if let Some((_, face)) = scratch.owner_of_coedge(coedge)
                && !faces.contains(&face)
            {
                faces.push(face);
            }
        }
        let ends = match (stored.start, stored.end) {
            (Some(a), Some(b)) => {
                let (a, b) = (scratch.vertex(a).point, scratch.vertex(b).point);
                Some(match stored.sense {
                    Sense::Same => [a, b],
                    Sense::Reversed => [b, a],
                })
            }
            _ => None,
        };
        let (mut s, box3, on_sheet) = stroke(
            &mut scratch,
            StrokeSource::Edge(edge),
            stored.curve,
            ends,
            &sheet,
            &d,
            &fine,
            &mut marks,
            dec,
        )?;
        edge_boxes.insert(edge, box3);
        if let Some(fit) = &s.fit
            && fitted_edges
                .as_ref()
                .is_none_or(|f: &ContourFit| f.tolerance_mm < fit.tolerance_mm)
        {
            fitted_edges = Some(fit.clone());
        }
        if !on_sheet {
            continue;
        }
        s.exact_line_trim = algebraic_trim && matches!(s.form, Form::Line { .. });
        s.seam = faces.len() == 1 && uses.len() >= 2;
        if let [f, g] = faces.as_slice() {
            let (a, b) = (
                plane_facing(&scratch, *f, &d, dec)?,
                plane_facing(&scratch, *g, &d, dec)?,
            );
            if let (Some(a), Some(b)) = (a, b)
                && a == b
                && a != 0
            {
                s.occluder = false;
            }
        }
        s.faces = faces;
        strokes.push(s);
    }
    for arc in &arcs {
        dec.check_deadline()?;
        let ends = match (arc.start, arc.end) {
            (Some(a), Some(b)) => Some([a, b]),
            _ => None,
        };
        let (mut s, _, on_sheet) = stroke(
            &mut scratch,
            StrokeSource::Contour(arc.face),
            arc.curve,
            ends,
            &sheet,
            &d,
            &fine,
            &mut marks,
            dec,
        )?;
        if !on_sheet {
            continue;
        }
        // A generator along an edge is drawn as that edge; it still
        // bounds what it hides.
        s.drawn = arc.on_faces.len() == 1;
        s.faces = arc.on_faces.clone();
        if arc.fit.is_some() {
            s.fit = arc.fit.clone();
        }
        s.exact_line_trim =
            algebraic_trim && s.fit.is_none() && matches!(s.form, Form::Line { .. });
        strokes.push(s);
    }

    // Rule T1's floor for the body's coordinate size bounds every
    // binary64 image above.
    let mut size = 0.0_f64;
    for b in edge_boxes.values() {
        for corner in b {
            size = corner.iter().fold(size, |m, x| m.max(x.abs()));
        }
    }
    let mut faces = Vec::new();
    for face in model.faces_of_body(body) {
        let b = face_box(&scratch, face, &edge_boxes, &fine, dec)?;
        if let Some(b) = b {
            for corner in &b {
                size = corner.iter().fold(size, |m, x| m.max(x.abs()));
            }
        }
        faces.push((face, b));
    }
    let floor = tolerance::floor_mm(&rational(size.next_up())?);
    let margin = floor.to_f64_nearest().next_up();
    let mut vertices = Vec::new();
    for vertex in model.vertices_of_body(body) {
        let point = scratch.vertex(vertex).point;
        vertices.push((point, point64(&scratch.geom().position(point), &fine, dec)?));
    }
    let mut patches = std::collections::BTreeMap::new();
    for &(face, _) in &faces {
        // A trimmed patch rejected by the contour pass is not a whole
        // row chart for ray tests either. Its control hull below still
        // bounds every stroke that might be hidden.
        if unsupported.iter().any(|u| u.face == face) {
            continue;
        }
        let cells = match scratch.geom().surface(scratch.face(face).surface) {
            Surface::BSpline(catallax_shapes::SplineSupport::RationalPatch(_)) => vec![face],
            Surface::BSpline(catallax_shapes::SplineSupport::RationalAtlas(_)) => scratch
                .face_chart_cover(face)
                .map_or_else(|| vec![face], <[FaceId]>::to_vec),
            _ => continue,
        };
        let mut charts = Vec::with_capacity(cells.len());
        for cell in cells {
            let chart = catallax_topology::RationalPatchFace::of_chart_face(&scratch, cell, dec)?
                .ok_or_else(|| {
                Refusal::new(
                    "app.view-trim",
                    "a hidden-line view of a rational spline face needs complete patch \
                         charts",
                )
            })?;
            let support = chart.support().clone();
            // A positive-weight patch lies in its control hull (Piegl
            // and Tiller, section 4.4), so its control box bounds it.
            let mut bounds: Option<Box3> = None;
            for c in support.carrier().controls() {
                let b = geo::point_box(point64(c, &fine, dec)?);
                bounds = Some(bounds.map_or(b, |a| geo::union(a, b)));
            }
            charts.push((support, bounds.expect("a patch has controls")));
        }
        patches.insert(face, charts);
    }
    // A spline face is bounded by its charts' boxes.
    for (face, bounds) in &mut faces {
        if let Some(charts) = patches.get(face) {
            *bounds = charts.iter().map(|c| c.1).reduce(geo::union);
        }
    }
    // An unsupported face's box bounds its rays and what it may cover.
    let mut covers = Vec::with_capacity(unsupported.len());
    let mut cover_boxes = Vec::with_capacity(unsupported.len());
    for u in &unsupported {
        let entry = faces
            .iter_mut()
            .find(|f| f.0 == u.face)
            .expect("an unsupported face is a face of the body");
        let bounds = hull_box(model, u.face, entry.1, &floor, dec)?;
        entry.1 = bounds;
        covers.push(cover(bounds, &sheet, d64, margin));
        cover_boxes.push(bounds);
    }
    let scene = ray::Scene {
        faces,
        patches,
        vertices,
        edges: edge_boxes,
        margin,
        size,
        unsupported: unsupported.iter().map(|u| u.face).collect(),
    };
    Ok(Part {
        scratch,
        strokes,
        scene,
        unsupported,
        covers,
        cover_boxes,
        sheet,
        d,
        d64,
        fine,
        margin,
        marks,
        fitted_edges,
    })
}

/// A piece of a stroke: its ends, `None` for a whole closed carrier, and its
/// binary64 parameter interval.
type Piece = (Option<PointId>, Option<PointId>, f64, f64);

/// A run of pieces of one stroke with one label.
#[derive(Clone, Copy, Debug)]
struct Run {
    /// Index of the stroke in [`Part::strokes`].
    stroke: usize,
    piece: Piece,
    visibility: Visibility,
    smooth: bool,
}

impl Run {
    fn draw(&self, s: &Stroke) -> ViewStroke {
        ViewStroke {
            source: s.source,
            curve: s.curve,
            start: self.piece.0,
            end: self.piece.1,
            visibility: self.visibility,
            smooth: self.smooth,
            seam: s.seam,
            fit: s.fit.clone(),
        }
    }
}

/// What the pieces of a view leave to say in its marks.
#[derive(Default)]
struct Notes {
    /// A binary64 ray decided a piece.
    numeric: bool,
    /// The largest residual of a binary64 cut.
    worst: Option<f64>,
    /// The longest piece that took its neighbour's visibility.
    short: Option<f64>,
}

impl Notes {
    /// The view's own marks, after those of its strokes. `uncertain` counts
    /// undecided pieces; `partial` says the view lacks some generators.
    fn mark(
        &self,
        marks: &mut MarkLog,
        margin: f64,
        fitted_edges: Option<&ContourFit>,
        uncertain: usize,
        partial: bool,
    ) -> Result<(), Refusal> {
        if self.numeric {
            marks.push(Mark::new(
                VIEW_RAY_MARK,
                BoundKind::Distance,
                rational(margin)?,
                "a visibility decided by a binary64 ray against a rational patch face: the \
             tolerance its meetings were checked to, not a proof",
            ));
        }
        if let Some(worst) = self.worst {
            marks.push(Mark::new(
                VIEW_SPLIT_MARK,
                BoundKind::Distance,
                rational(worst.next_up())?,
                "a visibility change placed by a binary64 crossing search: the sheet distance \
             left between the two curves there, not a proof",
            ));
        }
        if let Some(length) = self.short {
            marks.push(Mark::new(
                VIEW_SHORT_PIECE_MARK,
                BoundKind::Distance,
                rational(length.next_up())?,
                "a piece of a fitted edge too short to start a ray beside it took the visibility \
             of the piece before it: the longest such piece, measured in binary64, not a \
             proof",
            ));
        }
        if let Some(fit) = fitted_edges {
            marks.push(super::drawing::fit_mark(fit)?);
        }
        if uncertain > 0 || partial {
            marks.push(Mark::new(
                VIEW_UNCERTAIN_MARK,
                BoundKind::Value,
                Rational::from_i64(i64::try_from(uncertain).unwrap_or(i64::MAX)),
                "pieces whose visibility the view could not decide, drawn apart from visible \
             and hidden ones, and faces whose contour generators it could not find",
            ));
        }
        Ok(())
    }
}

/// The whole of a drawn stroke, undecided.
fn undecided(stroke: usize, s: &Stroke) -> Run {
    let [from, to] = s.ends.map_or([None, None], |ends| ends.map(Some));
    let [lo, hi] = s.range;
    Run {
        stroke,
        piece: (from, if s.anchored { from } else { to }, lo, hi),
        visibility: Visibility::Uncertain,
        smooth: false,
    }
}

/// Pushes runs of equal labels of a stroke's pieces; a closed loop starts
/// where one run ends.
fn merge(
    stroke: usize,
    s: &Stroke,
    parts: &[Piece],
    labels: &[(Visibility, bool)],
    out: &mut Vec<Run>,
) {
    let mut push = |piece: Piece, label: (Visibility, bool)| {
        out.push(Run {
            stroke,
            piece,
            visibility: label.0,
            smooth: label.1,
        });
    };
    let n = parts.len();
    let closed_loop = s.whole();
    if closed_loop && labels.iter().all(|l| *l == labels[0]) {
        let end = if s.anchored { parts[0].0 } else { None };
        push((end, end, s.range[0], s.range[1]), labels[0]);
        return;
    }
    let first = if closed_loop {
        (0..n)
            .find(|&k| labels[k] != labels[(k + n - 1) % n])
            .unwrap_or(0)
    } else {
        0
    };
    let join = |start: usize, end: usize| {
        // A run past a closed loop's start ends a turn on.
        let turn = if end < start {
            s.range[1] - s.range[0]
        } else {
            0.0
        };
        let (from, to) = (parts[start], parts[end]);
        (from.0, to.1, from.2, to.3 + turn)
    };
    let mut run: Option<(usize, usize)> = None;
    for step in 0..n {
        let k = (first + step) % n;
        if let Some((start, end)) = run
            && labels[k] != labels[start]
        {
            push(join(start, end), labels[start]);
            run = None;
        }
        run = Some(run.map_or((k, k), |(start, _)| (start, k)));
    }
    if let Some((start, end)) = run {
        push(join(start, end), labels[start]);
    }
}

/// The cuts `b`'s projection makes on `a`, pushed onto `out`. `reach` is the
/// margin widened by both fits. `b` may be another part's stroke, placed in
/// `a`'s frame and model.
#[allow(clippy::too_many_arguments)]
fn cut_pair(
    scratch: &mut Model,
    sheet: &Sheet,
    [a, b]: [&Stroke; 2],
    d: &Vector3,
    reach: f64,
    (fine, margin): (&Rational, f64),
    out: &mut Vec<(PointId, Option<f64>)>,
    marks: &mut MarkLog,
    work: &mut u64,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let y = b.sheet;
    match exact::cuts(scratch, a, b, d, marks, dec)? {
        Some(points) => {
            for p in points {
                let q = sheet.project(point64(&scratch.geom().position(p), fine, dec)?);
                if q[0] >= y[0] - margin
                    && q[0] <= y[2] + margin
                    && q[1] >= y[1] - margin
                    && q[1] <= y[3] + margin
                {
                    out.push((p, None));
                }
            }
        }
        None => {
            let found =
                cross::crossings(sheet, &a.geo, a.range, &b.geo, b.range, None, reach, work);
            // An end of another stroke on a fitted edge, within
            // reach in space, is a T-junction: an outline ending
            // on the edge, whose projection the edge's touches
            // there. The leaf search can pass such a tangent
            // meeting by, so the end cuts the carrier itself.
            if a.fit.is_some() && matches!(a.source, StrokeSource::Edge(_)) {
                for e in b.ends.into_iter().flatten() {
                    let e64 = point64(&scratch.geom().position(e), fine, dec)?;
                    let t = a.geo.param(e64);
                    let gap = geo::distance(a.geo.point(t), e64);
                    if gap <= reach {
                        let p = exact_point(scratch, a, t, dec)?;
                        let p = scratch
                            .geom_mut()
                            .add_point(catallax_shapes::PointDef::Explicit(p));
                        out.push((p, Some(gap)));
                    }
                }
            }
            // A fitted carrier's exact ends that lie on A, a
            // fitted edge's vertices or a fitted generator's
            // boundary points, stand for the binary64 cuts near
            // them.
            let mut ends = Vec::new();
            if b.fit.is_some() && !matches!(a.form, Form::Spline) {
                for e in b.ends.into_iter().flatten() {
                    if super::lies_on(scratch, a.curve, e, dec)? {
                        ends.push((e, point64(&scratch.geom().position(e), fine, dec)?));
                    }
                }
            }
            for c in found {
                let at = a.geo.point(c.t);
                if let Some(&(e, _)) = ends
                    .iter()
                    .find(|(_, e64)| geo::distance(at, *e64) <= reach)
                {
                    out.push((e, None));
                    continue;
                }
                let p = exact_point(scratch, a, c.t, dec)?;
                let p = scratch
                    .geom_mut()
                    .add_point(catallax_shapes::PointDef::Explicit(p));
                out.push((p, Some(c.residual)));
            }
        }
    }
    Ok(())
}

/// Runs a step that counts crossing-search work and charges the count. It
/// charges also where the step refuses: the search has run all the same.
fn charged<T>(
    dec: &mut Decider,
    step: impl FnOnce(&mut u64, &mut Decider) -> Result<T, Refusal>,
) -> Result<T, Refusal> {
    let mut work = 0;
    let done = step(&mut work, dec);
    dec.charge_work(work)?;
    done
}

/// Cuts and classifies every drawn stroke of one solid seen alone, in stroke
/// order.
fn resolve(part: &mut Part, notes: &mut Notes, dec: &mut Decider) -> Result<Vec<Run>, Refusal> {
    let Part {
        scratch,
        strokes,
        scene,
        covers,
        sheet,
        d,
        d64,
        fine,
        margin,
        marks,
        ..
    } = part;
    let (strokes, scene, covers, sheet, d, fine) =
        (&*strokes, &*scene, &*covers, &*sheet, &*d, &*fine);
    let (d64, margin) = (*d64, *margin);
    // Cuts: every drawn stroke against every occluder whose sheet
    // bounds meet its own.
    let mut candidates: Vec<Vec<(PointId, Option<f64>)>> = vec![Vec::new(); strokes.len()];
    for i in 0..strokes.len() {
        if !strokes[i].drawn {
            continue;
        }
        dec.check_deadline()?;
        charged(dec, |work, dec| {
            let a = &strokes[i];
            for fold in exact::folds(scratch, a, d, marks, dec)? {
                candidates[i].push((fold, None));
            }
            if matches!(a.form, Form::Spline) {
                let turns = cross::slow_points(
                    sheet,
                    &a.geo,
                    a.range,
                    a.ends.is_none() || a.anchored,
                    work,
                );
                for &t in &turns {
                    let p = exact_point(scratch, a, t, dec)?;
                    let p = scratch
                        .geom_mut()
                        .add_point(catallax_shapes::PointDef::Explicit(p));
                    candidates[i].push((p, Some(0.0)));
                }
                // Two stretches of one fitted carrier each lie within the
                // fit's tolerance of the curve it stands for.
                let reach = margin + 2.0 * a.fit.as_ref().map_or(0.0, |f| f.tolerance_mm);
                for c in cross::crossings(
                    sheet,
                    &a.geo,
                    a.range,
                    &a.geo,
                    a.range,
                    Some((&turns, a.whole())),
                    reach,
                    work,
                ) {
                    for t in [c.t, c.u] {
                        let p = exact_point(scratch, a, t, dec)?;
                        let p = scratch
                            .geom_mut()
                            .add_point(catallax_shapes::PointDef::Explicit(p));
                        candidates[i].push((p, Some(c.residual)));
                    }
                }
            }
            for j in 0..strokes.len() {
                let (a, b) = (&strokes[i], &strokes[j]);
                if i == j || !b.occluder {
                    continue;
                }
                // A fitted carrier lies within its tolerance of the curve
                // it stands for: an edge, or a generator whose ends lie on
                // edges.
                let reach = margin
                    + a.fit.as_ref().map_or(0.0, |f| f.tolerance_mm)
                    + b.fit.as_ref().map_or(0.0, |f| f.tolerance_mm);
                let (x, y) = (a.sheet, b.sheet);
                if x[0] > y[2] + reach
                    || y[0] > x[2] + reach
                    || x[1] > y[3] + reach
                    || y[1] > x[3] + reach
                {
                    continue;
                }
                dec.check_deadline()?;
                cut_pair(
                    scratch,
                    sheet,
                    [a, b],
                    d,
                    reach,
                    (fine, margin),
                    &mut candidates[i],
                    marks,
                    work,
                    dec,
                )?;
            }
            Ok(())
        })?;
    }

    // Pieces, classified and merged.
    let mut out = Vec::new();
    let mut spent = false;
    for (i, s) in strokes.iter().enumerate() {
        if !s.drawn {
            continue;
        }
        if spent {
            dec.check_deadline_if_set()?;
            out.push(undecided(i, s));
            continue;
        }
        let cuts = settle(
            scratch,
            s,
            std::mem::take(&mut candidates[i]),
            margin,
            fine,
            dec,
        )?;
        for cut in &cuts {
            if let Some(r) = cut.2 {
                notes.worst = Some(notes.worst.map_or(r, |w| w.max(r)));
            }
        }
        let mut parts = Vec::new();
        let mut under = Vec::new();
        for part in pieces(s, &cuts) {
            split_covered(
                scratch,
                s,
                part,
                (covers, sheet, d64, margin),
                &mut parts,
                &mut under,
                dec,
            )?;
        }
        let mut labels = Vec::with_capacity(parts.len());
        let mut sides = std::collections::BTreeMap::new();
        for (&part, &covered) in parts.iter().zip(&under) {
            let label = crate::queries::unless_spent(|| {
                dec.check_deadline()?;
                // An unsupported face's missing contour may cut this piece.
                if covered {
                    return Ok(Label::Uncertain);
                }
                sample(scratch, s, part, margin, dec).and_then(|p| {
                    classify(
                        scratch,
                        s,
                        (part.2, part.3),
                        &p,
                        scene,
                        &mut sides,
                        d,
                        d64,
                        fine,
                        marks,
                        &mut notes.numeric,
                        dec,
                    )
                })
            });
            labels.push(match label {
                Ok(Ok(label)) => label,
                Ok(Err(refusal)) if super::stops_the_view(&refusal) => return Err(refusal),
                Ok(Err(_)) => Label::Uncertain,
                Err(_) => {
                    // Only this abandoned ray is refunded. Don't spend its
                    // allowance again. Unsplit later strokes merge to one run.
                    dec.check_deadline_if_set()?;
                    spent = true;
                    labels.resize(parts.len(), Label::Uncertain);
                    break;
                }
            });
        }
        let labels = carry_labels(&labels, s.whole(), &mut notes.short);
        merge(i, s, &parts, &labels, &mut out);
    }
    Ok(out)
}

/// Hidden-line view of `body` seen along `direction`, which points toward
/// the viewer.
///
/// Every edge and every contour generator ([`super::contour_generators`]) comes
/// out in pieces, each wholly visible or wholly hidden. Pieces of edges and
/// exact generators lie on exact carriers; where both curves of a crossing
/// are lines or conics that reduce to a plane, the cut is exact too, and
/// elsewhere it is a binary64 cut on the exact carrier and the answer
/// carries a [`VIEW_SPLIT_MARK`] mark. Fitted generators keep their
/// [`ContourFit`] and the contour answer's mark. A piece is hidden when the
/// open ray from it toward the viewer meets the solid's inside; a ray that
/// only grazes the boundary, as along a face seen edge on, leaves it
/// visible. Rays meet rational patch faces through SMLib's bounded binary64
/// solver, checked on the exact patch, and the answer then carries a
/// [`VIEW_RAY_MARK`] mark. Lines along the view draw nothing and are left
/// out.
///
/// A solid that is not exact, with stored tolerances or faces known by their parameters
/// alone, is drawn from its display mesh instead: contours, edges and visibility are sampled
/// in binary64, and the answer carries a [`VIEW_SAMPLED_MARK`] mark.
///
/// Edges keep their ids. A contour generator that runs along an edge is
/// drawn as that edge, whose pieces there are not smooth. Seams are marked,
/// not dropped. Edges on intersection branches without a closed form, patch
/// sections and patch pairs lie on fitted carriers, keep their fit, are
/// never smooth, and the answer carries a [`super::DRAWING_FIT_MARK`] mark
/// with the largest tolerance. A piece of such an edge too short to classify
/// within the fit's tolerance takes the visibility of the piece before it,
/// and the answer carries a [`VIEW_SHORT_PIECE_MARK`] mark; an edge with no
/// longer piece is [`Visibility::Uncertain`].
///
/// A face whose generators [`super::contour_generators`] refuses is listed in
/// [`HiddenLineView::unsupported`] instead of refusing the view, and every
/// piece it may cover is uncertain, as is a piece whose ray refuses; the
/// answer then carries a [`VIEW_UNCERTAIN_MARK`] mark. If a visibility ray
/// spends the caller's work allowance, its piece and all remaining pieces
/// are uncertain. Cancellation still refuses the view. Edges on parabolas and
/// hyperbolas refuse with `app.view-curve`, and a body that is not one solid
/// refuses with `app.view-solid`.
pub fn hidden_line_view(
    model: &Model,
    body: BodyId,
    direction: &RVector3,
    dec: &mut Decider,
) -> Result<Answer<HiddenLineView>, QueryRefusal> {
    drawing_query(model, &[body], || {
        dec.check_deadline()?;
        if direction.is_zero() {
            return Err(Refusal::new("app.view-direction", "view direction is zero"));
        }
        if model.body(body).kind == BodyKind::Solid && sampled::serves(model, body) {
            return sampled::view(model, body, direction, dec);
        }
        let mut part = prepare(model, body, direction.to_real(), dec)?;
        let mut notes = Notes::default();
        let runs = resolve(&mut part, &mut notes, dec)?;
        let uncertain = runs
            .iter()
            .filter(|r| r.visibility == Visibility::Uncertain)
            .count();
        // No drawing of an ordinary part shows lines that nobody could decide: such a
        // part is drawn from its mesh, and stays as it is where the mesh misses a face.
        if (uncertain > 0 || !part.unsupported.is_empty())
            && model.body(body).kind == BodyKind::Solid
        {
            // Also after a ray spent the allowance: that ray's work was given back, and
            // the mesh costs little beside it.
            match crate::queries::unless_spent(|| sampled::view(model, body, direction, dec)) {
                Ok(Ok(answer)) if answer.value.unsupported.is_empty() => return Ok(answer),
                _ => dec.check_deadline()?,
            }
        }
        let mut marks = std::mem::take(&mut part.marks);
        notes.mark(
            &mut marks,
            part.margin,
            part.fitted_edges.as_ref(),
            uncertain,
            !part.unsupported.is_empty(),
        )?;
        Ok(Answer::with_marks(part.view(&runs), marks))
    })
}

impl Part {
    fn view(self, runs: &[Run]) -> HiddenLineView {
        HiddenLineView {
            strokes: runs
                .iter()
                .map(|r| r.draw(&self.strokes[r.stroke]))
                .collect(),
            model: self.scratch,
            unsupported: self.unsupported,
        }
    }
}

impl ApplicationBody {
    /// Hidden-line view of this result for a direction toward the viewer.
    pub fn hidden_line_view(
        &self,
        direction: &RVector3,
        dec: &mut Decider,
    ) -> Result<Answer<HiddenLineView>, QueryRefusal> {
        hidden_line_view(&self.built.model, self.built.result, direction, dec)
    }
}

#[cfg(test)]
mod tests {
    use catallax_numbers::{Decider, Refusal, with_operation_budget};

    use super::charged;

    #[test]
    fn a_refused_step_is_still_charged_for_its_crossing_search() {
        let (answer, work) = with_operation_budget(1_000, || {
            charged(&mut Decider::default(), |searched, _| {
                *searched += 400;
                Err::<(), _>(Refusal::new("app.view-curve", "refused"))
            })
        });
        assert_eq!(answer.unwrap_err().code, "app.view-curve");
        assert!(work.used >= 400, "{}", work.used);
    }
}
