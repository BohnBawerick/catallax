//! Deterministic per-property refinement and orientation handling.

use catallax_intersect::{CurveTrace, trace};
use catallax_numbers::{
    Answer, Answered, Ball, Decider, FactKind, Outcome, Rational, Real, Refusal,
};
use catallax_shapes::{
    Circle, Curve, Ellipse, GeomKey, Line, Point3, RPoint3, RVector3, RationalPatch, SplineSupport,
    Surface, Vector3,
};
use catallax_topology::{CoedgeId, EdgeId, FaceId, Loop, Model, Sense};
use std::collections::{BTreeSet, HashMap, hash_map::Entry};

use crate::integrate::{ArcInputs, Reduced, Stop, Work};
use crate::planar;
use crate::surface::{self, Compiled, Property};
use crate::{Accuracy, Enclosure};

#[derive(Default)]
pub(crate) struct TraceCache {
    curves: HashMap<EdgeId, std::sync::Arc<CurveTrace>>,
    failed_gauges: BTreeSet<GaugeAttempt>,
    reuse_gauges: bool,
    pub(crate) fitted_patches: bool,
    pub(crate) independent_area: bool,
    carriers: HashMap<catallax_shapes::CurveId, Option<Curve>>,
    reduced: HashMap<EdgeId, Reduced>,
    torus_rectangles: HashMap<FaceId, Option<std::sync::Arc<crate::torus::rectangle::Domain>>>,
    walls: HashMap<FaceId, crate::bezier_extrusion::Wall>,
    arcs: HashMap<EdgeId, Option<ArcInputs>>,
}

impl TraceCache {
    /// The curve as a line, conic or spline of its own, where it is one. An
    /// intersection curve is asked once.
    fn carrier(
        &mut self,
        model: &Model,
        curve: catallax_shapes::CurveId,
        dec: &mut Decider,
    ) -> Result<Option<Curve>, Refusal> {
        dec.check_deadline()?;
        if let Some(value) = self.carriers.get(&curve) {
            return Ok(value.clone());
        }
        let value = match model.geom().curve(curve) {
            value @ (Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_) | Curve::BSpline(_)) => {
                Some(value.clone())
            }
            _ => analytic_carrier(model, curve, dec)?,
        };
        if self.carriers.len() >= 8192 {
            self.carriers.clear();
        }
        self.carriers.insert(curve, value.clone());
        Ok(value)
    }

    pub(crate) fn new() -> Self {
        Self::default()
    }

    pub(crate) fn grouped() -> Self {
        Self {
            reuse_gauges: true,
            ..Self::default()
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct GaugeAttempt {
    face: FaceId,
    depth: u32,
    rectangle: bool,
    precision: u32,
    candidate: usize,
}

struct Arc<'a> {
    trace: Option<std::sync::Arc<CurveTrace>>,
    reversed: bool,
    analytic: Option<crate::integrate::Program>,
    integral: Option<crate::integrate::Analytic>,
    exact: Option<[Rational; 5]>,
    meridian: Option<(&'a Point3, i64)>,
    parallel: Option<Parallel>,
    /// Whether the edge is one of a cone's.
    cone: bool,
    /// A meridian arc of an outer torus sheet: `du` vanishes along it, so it
    /// only advances the lifted tube angle to its exact endpoint value.
    still: bool,
}
impl Arc<'_> {
    /// Whether the boundary form is integrated along the arc's trace.
    fn traced(&self) -> bool {
        self.exact.is_none() && self.analytic.is_none() && self.integral.is_none()
    }
}

struct Parallel {
    cosine: Real,
    sine: Real,
    orientation: i64,
}

struct Curved<'a> {
    id: FaceId,
    surface: &'a Surface,
    sense: Sense,
    boundaries: Vec<Vec<Arc<'a>>>,
    compiled: Vec<Compiled>,
    torus: Option<crate::torus::Programs>,
    rectangle: Option<std::sync::Arc<crate::torus::rectangle::Domain>>,
    /// Whether the torus chart stands for an outer torus sheet.
    sheet: bool,
    analytic_only: bool,
    /// The face's contribution from the latest panel round that evaluated it.
    last: Option<Vec<Ball>>,
    /// A panel contribution already within the face's share of the target.
    /// Only a round that reuses narrow faces reads it.
    kept: Option<Vec<Ball>>,
    /// The latest panel contribution, and whether quadrature dominated it.
    /// Only a round that repeats the one before it for other faces reads it.
    repeated: Option<(Vec<Ball>, bool)>,
    /// The panels along the traces, where they are halved one by one.
    panels: Panels,
    /// Whether every face of the body halves its panels one by one.
    alone: bool,
    /// Whether panels along finite patch sections take the disk-bounded
    /// Gauss rule and halve where their jets refuse. Only a body with a
    /// trimmed patch face does, so every body measured before keeps its
    /// panels and its work.
    sections: bool,
}

/// Which panel contributions of earlier rounds a round may take as they are.
#[derive(Clone, Copy)]
struct Reuse {
    /// Those already within their faces' share of the target.
    narrow: bool,
    /// Those of the round before, which ran at the same depth and precision
    /// and stopped where another face asked for finer panels of its own.
    repeated: bool,
}

impl Curved<'_> {
    /// Whether this face can halve its panels one by one. A torus carries its angle from
    /// one panel to the next, a sphere tries one pole after another, and sections have a
    /// rule of their own.
    fn halves(&self) -> bool {
        self.torus.is_none() && !self.sections && !matches!(self.surface, Surface::Sphere(_))
    }

    /// Whether the panels along an arc are halved one by one: along all of them where
    /// every face of the body can, and else along the edges of a cone, which bend
    /// sharply beside its apex.
    fn halved(&self, arc: &Arc<'_>) -> bool {
        self.halves() && (self.alone || arc.cone)
    }
}

enum Prepared<'a> {
    Curved(Curved<'a>),
    Band(crate::pipe::Band),
    RationalPatch(crate::rational_patch::Band),
    TrimmedPatch(crate::trimmed_patch::Face),
    PlanarArea {
        area_numerator: Rational,
        normal_squared: Rational,
    },
}

/// An arc between two points given in plain numbers.
fn plain_arc(
    model: &Model,
    curve: catallax_shapes::CurveId,
    from: Option<catallax_shapes::PointId>,
    to: Option<catallax_shapes::PointId>,
) -> Option<ArcInputs> {
    let plain = |point: Option<catallax_shapes::PointId>| match model.geom().point(point?) {
        catallax_shapes::PointDef::Explicit(point) => point.as_rational(),
        _ => None,
    };
    ArcInputs::new(model.geom().curve(curve), &plain(from)?, &plain(to)?)
}

pub(crate) fn anchor(model: &Model, faces: &[FaceId]) -> RPoint3 {
    let point = match model.geom().surface(model.face(faces[0]).surface) {
        Surface::Plane(p) => &p.origin,
        Surface::Cylinder(c) => &c.origin,
        Surface::Cone(c) => &c.apex,
        Surface::Sphere(s) => &s.center,
        Surface::Torus(t) => &t.center,
        Surface::TorusSheet(t) => &t.center,
        Surface::EllipticCylinder(c) => &c.origin,
        _ => return RPoint3::origin(),
    };
    point.as_rational().unwrap_or_else(RPoint3::origin)
}

fn budget() -> Refusal {
    Refusal::new(
        "measure.budget-exhausted",
        "no enclosure reached within the measurement budget",
    )
}

fn finite_distance_face(model: &Model, face: FaceId) -> bool {
    let boundary = model.face(face);
    if matches!(model.geom().surface(boundary.surface), Surface::Plane(_)) {
        return false;
    }
    distance_generated(model, face)
        && boundary.loops.iter().any(|lp| {
            matches!(model.loop_(*lp), Loop::Coedges(cs) if cs.iter().any(|c| {
                let edge = model.edge(model.coedge(*c).edge);
                edge.start.is_some() || edge.end.is_some()
            }))
        })
}

fn source_role(origin: &catallax_recipe::Origin) -> &catallax_recipe::Role {
    let mut role = &origin.role;
    while let catallax_recipe::Role::Copy { of, .. } = role {
        role = &of.role;
    }
    role
}

fn distance_generated(model: &Model, face: FaceId) -> bool {
    model.face_origins(face).iter().any(|origin| {
        matches!(
            source_role(origin),
            catallax_recipe::Role::Round { .. }
                | catallax_recipe::Role::RoundCorner { .. }
                | catallax_recipe::Role::Inner { .. }
                | catallax_recipe::Role::Offset { .. }
        )
    })
}

fn analytic_carrier(
    model: &Model,
    curve: catallax_shapes::CurveId,
    dec: &mut Decider,
) -> Result<Option<Curve>, Refusal> {
    if !matches!(model.geom().curve(curve), Curve::Intersection(_)) {
        return Ok(None);
    }
    Ok(Some(
        match catallax_intersect::curve_form(model.geom(), curve, dec)? {
            catallax_intersect::CurveForm::Line { origin, dir } => {
                Curve::Line(Line { origin, dir })
            }
            catallax_intersect::CurveForm::Circle {
                center,
                normal,
                radius_sq,
                ref_dir,
            } => Curve::Circle(Circle {
                center,
                normal,
                radius_sq,
                ref_dir,
            }),
            catallax_intersect::CurveForm::Ellipse {
                center,
                normal,
                major_dir,
                major_sq,
                minor_sq,
            } => Curve::Ellipse(Ellipse {
                center,
                normal,
                major_dir,
                major_sq,
                minor_sq,
            }),
            _ => return Ok(None),
        },
    ))
}

pub(crate) fn measure(
    model: &Model,
    faces: &[FaceId],
    anchor: &RPoint3,
    accuracy: &Accuracy,
    property: Property,
    traces: &mut TraceCache,
    dec: &mut Decider,
) -> Answered<Vec<Enclosure>> {
    let max_work = dec.policy().max_work;
    let work = if matches!(property, Property::SecondMoment(_, _)) {
        max_work / 6
    } else {
        max_work
    };
    measure_with_work(model, faces, anchor, accuracy, property, work, traces, dec)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn measure_with_work(
    model: &Model,
    faces: &[FaceId],
    anchor: &RPoint3,
    accuracy: &Accuracy,
    property: Property,
    work: u64,
    traces: &mut TraceCache,
    dec: &mut Decider,
) -> Answered<Vec<Enclosure>> {
    #[cfg(test)]
    if property == Property::Area {
        crate::junction::area_observations::record(0);
    }
    let indices = match property {
        Property::Area => vec![0],
        Property::Volume => vec![1],
        Property::Centroid | Property::FaceCentroid => vec![1, 2, 3, 4],
        Property::SecondMoment(_, _) => vec![2],
    };
    if let Some(values) = planar::body(model, faces, anchor, property) {
        let result = indices
            .iter()
            .map(|i| Enclosure::exact(values[*i].clone()))
            .collect();
        return finish(result, anchor, property);
    }
    let elliptic_rims = elliptic_cylinder_rims(model, faces);
    let mut exact: [Rational; 5] = std::array::from_fn(|_| Rational::zero());
    let mut pending = Vec::new();
    for id in faces {
        if let Some(planar) = planar::face(model, *id, anchor, property) {
            match property {
                Property::Area => {
                    if let Some(length) = planar::sqrt(&planar.normal_squared) {
                        exact[0] = &exact[0] + &(planar.area_numerator / length);
                    } else {
                        pending.push((*id, Some(planar)));
                    }
                }
                Property::Volume | Property::Centroid => {
                    exact[1] = &exact[1] + &planar.volume;
                    if property == Property::Centroid {
                        for (sum, moment) in exact[2..].iter_mut().zip(planar.moments) {
                            *sum = &*sum + &moment;
                        }
                    }
                }
                Property::SecondMoment(_, _) => {
                    exact[2] = &exact[2] + &planar.moments[0];
                }
                Property::FaceCentroid => {
                    exact[1] = &exact[1] + &planar.area_numerator;
                    let sense = planar::sign(model.face(*id).sense);
                    for (sum, moment) in exact[2..].iter_mut().zip(planar.moments) {
                        *sum = &*sum + &(&moment * &sense);
                    }
                }
            }
        } else {
            pending.push((*id, None));
        }
    }
    if pending.is_empty() {
        let result = indices
            .iter()
            .map(|i| Enclosure::exact(exact[*i].clone()))
            .collect::<Vec<_>>();
        return finish(result, anchor, property);
    }
    if dec.policy().max_precision_bits == 0 || work == 0 {
        return Err(budget());
    }
    // An outer torus sheet uses the ring torus's (u, v) chart and forms. Its
    // trimmed face stays where `major + minor cos v > 0`, so boundary
    // coordinates `cos v = (rho - major)/minor` are those of its own sheet.
    let sheets: HashMap<FaceId, Surface> = pending
        .iter()
        .filter_map(
            |(id, _)| match model.geom().surface(model.face(*id).surface) {
                Surface::TorusSheet(s) if !model.face(*id).loops.is_empty() => Some((
                    *id,
                    Surface::Torus(catallax_shapes::Torus {
                        center: s.center.clone(),
                        axis: s.axis.clone(),
                        major: s.major.clone(),
                        minor: s.minor.clone(),
                        ref_dir: s.ref_dir.clone(),
                    }),
                )),
                _ => None,
            },
        )
        .collect();
    let cones: BTreeSet<EdgeId> = faces
        .iter()
        .filter(|id| {
            matches!(
                model.geom().surface(model.face(**id).surface),
                Surface::Cone(_)
            )
        })
        .flat_map(|id| &model.face(*id).loops)
        .filter_map(|id| match model.loop_(*id) {
            Loop::Coedges(coedges) => Some(coedges),
            Loop::Vertex(_) => None,
        })
        .flatten()
        .map(|coedge| model.coedge(*coedge).edge)
        .collect();
    let mut prepared = Vec::new();
    let mut marginals = crate::rational_patch::Marginals::default();
    for (id, planar) in pending {
        if let Some(planar) = planar {
            prepared.push(Prepared::PlanarArea {
                area_numerator: planar.area_numerator,
                normal_squared: planar.normal_squared,
            });
            continue;
        }
        let face = model.face(id);
        let surface = model.geom().surface(face.surface);
        if let Surface::BSpline(SplineSupport::RationalAtlas(atlas)) = surface
            && crate::rational_patch::atlas_is_whole_face(model, id, atlas, dec)?
        {
            if let Some(band) = crate::rational_patch::prepare_atlas(
                model,
                id,
                atlas,
                anchor,
                property,
                traces.fitted_patches,
                &mut marginals,
                dec,
            )? {
                prepared.push(Prepared::RationalPatch(band));
            }
            continue;
        }
        if matches!(surface, Surface::BSpline(SplineSupport::RationalPatch(_))) {
            match crate::rational_patch::prepare(
                model,
                id,
                anchor,
                property,
                traces.fitted_patches,
                &mut marginals,
                !traces.independent_area,
                dec,
            ) {
                Ok(Some(band)) => prepared.push(Prepared::RationalPatch(band)),
                Ok(None) => {}
                // Only a face the complete patch refuses is tried as a
                // trimmed one; any other face keeps that refusal.
                Err(refusal) if refusal.code == catallax_numbers::GEOMETRIC_GAP_UNPROVEN => {
                    let Some(face) = crate::trimmed_patch::prepare(
                        model,
                        id,
                        anchor,
                        property,
                        traces.fitted_patches,
                        &mut traces.curves,
                        dec,
                    )?
                    else {
                        return Err(refusal);
                    };
                    prepared.push(Prepared::TrimmedPatch(face));
                }
                Err(refusal) => return Err(refusal),
            }
            continue;
        }
        if matches!(surface, Surface::BSpline(SplineSupport::BezierExtrusion(_))) {
            let wall = match traces.walls.entry(id) {
                Entry::Occupied(entry) => Ok(entry.into_mut()),
                Entry::Vacant(entry) => crate::bezier_extrusion::Wall::new(model, id, dec)
                    .map(|wall| entry.insert(wall)),
            };
            let integral = match wall
                .map(|wall| crate::bezier_extrusion::prepare(wall, anchor, property))
            {
                // A wall with a side that is neither a rail nor a generator is
                // measured on its patch.
                Err(refusal)
                    if refusal.code == "measure.unsupported-surface"
                        && let Surface::BSpline(SplineSupport::BezierExtrusion(wall)) = surface =>
                {
                    let patch = RationalPatch::new(wall.carrier().clone(), dec)?;
                    let Some(face) = crate::trimmed_patch::prepare_on(
                        model,
                        id,
                        &patch,
                        anchor,
                        property,
                        false,
                        &mut traces.curves,
                        dec,
                    )?
                    else {
                        return Err(refusal);
                    };
                    prepared.push(Prepared::TrimmedPatch(face));
                    continue;
                }
                answer => answer?,
            };
            match integral {
                crate::bezier_extrusion::Integral::Exact(values) => {
                    for (index, value) in indices.iter().zip(values) {
                        exact[*index] = &exact[*index] + &value;
                    }
                }
                crate::bezier_extrusion::Integral::Band(band) => {
                    prepared.push(Prepared::Band(band));
                }
            }
            continue;
        }
        if let Surface::BSpline(SplineSupport::RollingPipe(pipe)) = surface {
            prepared.push(Prepared::Band(crate::pipe::Band::new(
                model, id, pipe, anchor, property, dec,
            )?));
            continue;
        }
        if let Surface::BSpline(SplineSupport::RollingMitre(band)) = surface {
            prepared.push(Prepared::Band(crate::mitre::prepare(
                model, id, band, anchor, property, dec,
            )?));
            continue;
        }
        if let Surface::BSpline(SplineSupport::LinearFillet(band)) = surface {
            prepared.push(Prepared::Band(crate::linear_fillet::prepare(
                model, id, band, anchor, property, dec,
            )?));
            continue;
        }
        let closed = face.loops.is_empty();
        let surface = sheets.get(&id).unwrap_or(surface);
        let analytic_only = finite_distance_face(model, id);
        let rectangle = match surface {
            Surface::Torus(torus) => {
                let domain = match traces.torus_rectangles.entry(id) {
                    Entry::Occupied(entry) => entry.into_mut(),
                    Entry::Vacant(entry) => entry.insert(
                        crate::torus::rectangle::prepare(model, id, torus, dec)?
                            .map(std::sync::Arc::new),
                    ),
                };
                domain.clone()
            }
            _ => None,
        };
        let torus = match surface {
            Surface::Torus(t) if !closed => Some(crate::torus::compile(
                t,
                anchor,
                property,
                rectangle.is_some(),
            )),
            _ => None,
        };
        let compiled = surface::compile(
            surface,
            anchor,
            property,
            closed || torus.is_some(),
            &gauge(surface, 0),
        )
        .ok_or_else(|| {
            Refusal::new(
                "measure.unsupported-surface",
                "surface kind has no measurement definition",
            )
        })?;
        let sheet = sheets.contains_key(&id);
        let mut boundaries = Vec::new();
        let loops = if rectangle.is_some() {
            &[][..]
        } else {
            &face.loops
        };
        for id in loops {
            let mut arcs = Vec::new();
            match model.loop_(*id) {
                Loop::Vertex(v) => {
                    let width = if accuracy.absolute > Rational::zero() {
                        accuracy.absolute.clone()
                    } else {
                        Rational::one().mul_pow2(-64)
                    };
                    model
                        .geom()
                        .enclose_point(model.vertex(*v).point, &width, dec)?;
                }
                Loop::Coedges(coedges) => {
                    let whole = whole_parallel(model, surface, coedges);
                    let coedges = if whole { &coedges[..1] } else { &coedges[..] };
                    for c in coedges {
                        let c = model.coedge(*c);
                        let edge = model.edge(c.edge);
                        let mut from = edge.start.map(|v| model.vertex(v).point);
                        let mut to = edge.end.map(|v| model.vertex(v).point);
                        if edge.sense == Sense::Reversed {
                            std::mem::swap(&mut from, &mut to);
                        }
                        let exact = if matches!(
                            model.geom().curve(edge.curve),
                            catallax_shapes::Curve::Line(_)
                        ) {
                            planar::line(surface, model.geom(), from, to, anchor, property)
                        } else {
                            None
                        };
                        // Keep ordinary cylinder property enclosures stable.
                        // Finite distance trims need the analytic generator.
                        let exact = if exact.is_none()
                            && (analytic_only || matches!(surface, Surface::Cone(_)))
                        {
                            generator(surface, model, edge.curve, dec)?
                        } else {
                            exact
                        };
                        let circle = match model.geom().curve(edge.curve) {
                            catallax_shapes::Curve::Circle(circle)
                                if whole || edge.start == edge.end =>
                            {
                                Some(circle)
                            }
                            _ => None,
                        };
                        // A whole analytic conic has no endpoint-location
                        // question. Its carrier integral is evaluated directly.
                        let analytic = if let Some(circle) = circle {
                            crate::ring::compile(
                                surface,
                                circle,
                                anchor,
                                &compiled.indices,
                                property,
                                dec,
                            )?
                        } else if let Curve::Ellipse(ellipse) = model.geom().curve(edge.curve)
                            && edge.start == edge.end
                            && elliptic_rims.contains(&c.edge)
                        {
                            crate::ring::compile_ellipse(
                                surface,
                                ellipse,
                                anchor,
                                &compiled.indices,
                                property,
                            )
                        } else {
                            None
                        };
                        let meridian = if coedges.len() == 1 {
                            circle.and_then(|circle| torus_meridian(surface, circle))
                        } else {
                            None
                        };
                        let parallel = if torus.is_some()
                            && coedges.len() == 1
                            && (whole || edge.start == edge.end)
                        {
                            torus_parallel(surface, model, edge.curve, dec)?
                        } else {
                            None
                        };
                        let mut integral =
                            if torus.is_none() && exact.is_none() && analytic.is_none() {
                                traces
                                    .arcs
                                    .entry(c.edge)
                                    .or_insert_with(|| plain_arc(model, edge.curve, from, to))
                                    .as_ref()
                                    .and_then(|arc| compiled.boundary.analytic_along(arc, &[]))
                            } else {
                                None
                            };
                        // Quadrature along a line, conic or spline takes up to
                        // millions of units, and its antiderivative a few
                        // thousand, whatever points it ends at.
                        if torus.is_none()
                            && exact.is_none()
                            && analytic.is_none()
                            && integral.is_none()
                            && let Some((from, to)) = from.zip(to)
                        {
                            if !traces.reduced.contains_key(&c.edge)
                                && let Some(carrier) = traces.carrier(model, edge.curve, dec)?
                            {
                                let arc = Reduced::new(
                                    &carrier,
                                    &model.geom().position(from),
                                    &model.geom().position(to),
                                    [from, to].into_iter().all(|end| {
                                        model.geom().facts().holds(
                                            FactKind::Incident,
                                            GeomKey::Point(end),
                                            GeomKey::Curve(edge.curve),
                                        )
                                    }),
                                    dec,
                                )?;
                                traces.reduced.insert(c.edge, arc);
                            }
                            if let Some(arc) = traces.reduced.get_mut(&c.edge) {
                                integral = compiled.boundary.analytic_reduced(arc, dec)?;
                            }
                        }
                        // Admit a finite distance trim only with a complete
                        // antiderivative. Incidence alone proves no integral.
                        if analytic_only
                            && exact.is_none()
                            && analytic.is_none()
                            && integral.is_none()
                            && meridian.is_none()
                            && parallel.is_none()
                        {
                            return Err(Refusal::new(
                                "measure.budget-exhausted",
                                "finite curved distance-feature trim has no proven analytic property integral",
                            ));
                        }
                        let trace = if exact.is_none()
                            && analytic.is_none()
                            && meridian.is_none()
                            && parallel.is_none()
                            && (integral.is_none()
                                || (matches!(surface, Surface::Sphere(_)) && !analytic_only))
                        {
                            let traced = match traces.curves.entry(c.edge) {
                                Entry::Occupied(entry) => entry.into_mut(),
                                Entry::Vacant(entry) => entry.insert(std::sync::Arc::new(
                                    trace(model.geom(), edge.curve, from, to, dec)?.value,
                                )),
                            };
                            Some(traced.clone())
                        } else {
                            None
                        };
                        let still =
                            sheet && sheet_meridian(surface, model.geom().curve(edge.curve), dec)?;
                        arcs.push(Arc {
                            trace,
                            reversed: (edge.sense == Sense::Reversed)
                                != (c.sense == Sense::Reversed),
                            analytic,
                            integral,
                            exact,
                            meridian,
                            parallel,
                            cone: cones.contains(&c.edge),
                            still,
                        });
                    }
                }
            }
            if !arcs.is_empty() {
                boundaries.push(arcs);
            }
        }
        prepared.push(Prepared::Curved(Curved {
            id,
            surface,
            sense: face.sense,
            boundaries,
            compiled: vec![compiled],
            torus,
            rectangle,
            sheet,
            analytic_only,
            last: None,
            kept: None,
            repeated: None,
            panels: Panels::default(),
            alone: false,
            sections: false,
        }));
    }
    for band in marginals.finish() {
        prepared.push(Prepared::RationalPatch(band));
    }
    if prepared
        .iter()
        .any(|face| matches!(face, Prepared::TrimmedPatch(_)))
    {
        for face in &mut prepared {
            if let Prepared::Curved(face) = face {
                face.sections = true;
            }
        }
    }
    let alone = prepared.iter().all(|face| match face {
        Prepared::Curved(face) => face.halves(),
        Prepared::PlanarArea { .. } => true,
        _ => false,
    });
    for face in &mut prepared {
        if let Prepared::Curved(face) = face {
            face.alone = alone;
        }
    }
    // A band sets its effort by what the other faces leave, so it comes last.
    prepared.sort_by_key(|face| {
        matches!(
            face,
            Prepared::Band(_) | Prepared::RationalPatch(_) | Prepared::TrimmedPatch(_)
        )
    });
    refine(
        prepared, anchor, accuracy, property, &exact, &indices, work, traces, dec,
    )
}

#[allow(clippy::too_many_arguments)]
fn refine(
    mut prepared: Vec<Prepared<'_>>,
    anchor: &RPoint3,
    accuracy: &Accuracy,
    property: Property,
    exact: &[Rational; 5],
    indices: &[usize],
    work: u64,
    traces: &mut TraceCache,
    dec: &mut Decider,
) -> Answered<Vec<Enclosure>> {
    let policy = *dec.policy();
    let mut best = None;
    let mut remaining = work;
    let mut depth = 0u32;
    let mut rectangle = true;
    let mut working_precision =
        if traces.fitted_patches { 64u32 } else { 128u32 }.min(policy.max_precision_bits);
    let mut split_precision = false;
    let mut tensor_depth = [0; 2];
    // Only fitted bands and exact bands with marginal weights carry
    // binary64 area panels.
    let mut native_area = property == Property::Area
        && policy.max_precision_bits >= f64::MANTISSA_DIGITS
        && prepared
            .iter()
            .any(|face| matches!(face, Prepared::RationalPatch(band) if band.has_native_area()));
    let mut volume_enclosure_reached = false;
    let grouped = prepared
        .iter()
        .any(|face| matches!(face, Prepared::RationalPatch(band) if band.is_grouped()));
    // Set once a round has spent the request's allowance and its rerun kept
    // the faces already narrow enough. Later rounds keep reusing them.
    let mut reuse = Reuse {
        narrow: false,
        repeated: false,
    };
    // Set for one rectangle round after the finest one split with no
    // enclosure found; see the split arm below.
    let mut local_rectangle = false;
    loop {
        dec.check_deadline()?;
        let precision = if rectangle {
            64u32.min(policy.max_precision_bits)
        } else {
            working_precision
        };
        let mut work = match Work::new(&policy, precision, remaining, dec) {
            Ok(work) => work,
            Err(Stop::Refusal(refusal)) => return Err(refusal),
            Err(_) => break,
        };
        work.native_area = native_area;
        work.tensor_depth = tensor_depth;
        work.relative = accuracy.relative.clone();
        work.absolute = accuracy.absolute.clone();
        if rectangle && local_rectangle {
            work.local_splits = LOCAL_RECTANGLE_SPLITS;
        }
        // Every round first runs as it always has, refining every face, so a
        // request that fits its allowance keeps its answer and its work. Only
        // when that round spends the request's allowance do its charges go
        // back, and the round runs again with the faces whose last panel
        // contribution is already within their share of the target.
        let narrow = !rectangle
            && !reuse.narrow
            && catallax_numbers::operation_budget_active()
            && prepared
                .iter()
                .any(|face| matches!(face, Prepared::Curved(face) if face.kept.is_some()));
        let mut refunded = false;
        let attempt = if narrow {
            let tried = catallax_numbers::refund_on_refusal(|| {
                match evaluate(
                    &mut prepared,
                    anchor,
                    property,
                    exact,
                    indices,
                    depth,
                    rectangle,
                    reuse,
                    traces,
                    &mut work,
                ) {
                    Err(Stop::Refusal(refusal)) if refusal.code == OPERATION_BUDGET => Err(refusal),
                    attempt => Ok(attempt),
                }
            });
            match tried {
                Ok(attempt) => attempt,
                Err(_) => {
                    // The refused round's charges went back, so what it
                    // found is not there to take.
                    reuse = Reuse {
                        narrow: true,
                        repeated: false,
                    };
                    work = match Work::new(&policy, precision, remaining, dec) {
                        Ok(work) => work,
                        Err(Stop::Refusal(refusal)) => return Err(refusal),
                        Err(_) => break,
                    };
                    work.native_area = native_area;
                    work.tensor_depth = tensor_depth;
                    work.relative = accuracy.relative.clone();
                    work.absolute = accuracy.absolute.clone();
                    evaluate(
                        &mut prepared,
                        anchor,
                        property,
                        exact,
                        indices,
                        depth,
                        rectangle,
                        reuse,
                        traces,
                        &mut work,
                    )
                }
            }
        } else if work.local_splits > 0 {
            // A round that still splits hands its charges back, so a body it
            // does not help costs what it did before.
            catallax_numbers::refund_on_refusal(|| {
                match evaluate(
                    &mut prepared,
                    anchor,
                    property,
                    exact,
                    indices,
                    depth,
                    rectangle,
                    reuse,
                    traces,
                    &mut work,
                ) {
                    Err(Stop::Split | Stop::GaugeSplit) => Err(()),
                    attempt => Ok(attempt),
                }
            })
            .unwrap_or_else(|()| {
                refunded = true;
                Err(Stop::Split)
            })
        } else {
            evaluate(
                &mut prepared,
                anchor,
                property,
                exact,
                indices,
                depth,
                rectangle,
                reuse,
                traces,
                &mut work,
            )
        };
        if !refunded {
            remaining = work.remaining();
        }
        reuse.repeated = false;
        dec.check_deadline()?;
        match attempt {
            Ok(result) => {
                volume_enclosure_reached = true;
                let raw = result.clone();
                let result = finish(result, anchor, property);
                match result {
                    Ok(answer) => {
                        // Standalone volume must retain the separation needed
                        // by mass_properties, even below the absolute floor.
                        let separated = property != Property::Volume
                            || !answer.value[0].contains(&Rational::zero());
                        let reached = separated && answer.value.iter().all(|v| accuracy.reached(v));
                        if !reached && !rectangle {
                            let targets =
                                component_targets(&raw, &answer.value, accuracy, property);
                            keep_narrow_faces(&mut prepared, &targets);
                        }
                        best = Some(answer);
                        if reached {
                            return Ok(best.unwrap());
                        }
                    }
                    Err(r) if r.code == "measure.centroid-not-separated" => {}
                    Err(r) => return Err(r),
                }
                if rectangle {
                    rectangle = false;
                    // The rounds after a local rectangle round run as they
                    // did when the rectangle rounds split.
                    if native_area && depth > 0 && !local_rectangle {
                        tensor_depth[0] = depth;
                        tensor_depth[1] = depth.saturating_sub(1);
                    }
                    local_rectangle = false;
                    depth = 0;
                } else if !grouped {
                    // Without grouped wall areas the loop is the one it was.
                    // A binary64 panel reports its dominance apart, and here
                    // it counts as any other.
                    if work.quadrature_dominates || work.tensor_quadrature_dominates {
                        depth += 1;
                        if native_area {
                            let axis = usize::from(work.tensor_error[0] < work.tensor_error[1]);
                            tensor_depth[axis] += 1;
                        }
                    } else if native_area {
                        // Binary64 has reached its rounding floor. The ball
                        // integrator can still answer tighter requests.
                        native_area = false;
                        depth = tensor_depth[0].max(tensor_depth[1]);
                    } else if working_precision < policy.max_precision_bits {
                        working_precision = working_precision
                            .saturating_mul(2)
                            .min(policy.max_precision_bits);
                    } else {
                        break;
                    }
                } else {
                    // Grouped wall areas keep their panels while the other
                    // faces' error is the larger part of the width.
                    let width = if work.tensor_quadrature_dominates {
                        best.as_ref().map_or(0., |answer: &Answer<Vec<Enclosure>>| {
                            (&answer.value[0].hi - &answer.value[0].lo).to_f64_nearest()
                        })
                    } else {
                        0.
                    };
                    match next_grouped(
                        &work,
                        width,
                        native_area,
                        working_precision == policy.max_precision_bits,
                        &mut depth,
                        &mut tensor_depth,
                    ) {
                        Next::Panels => {}
                        Next::Ball => native_area = false,
                        Next::Precision if working_precision < policy.max_precision_bits => {
                            working_precision = working_precision
                                .saturating_mul(2)
                                .min(policy.max_precision_bits);
                        }
                        Next::Precision => break,
                    }
                }
                // Fitted bodies start their Gauss rounds at 64 bits. A target
                // far below what 64 bits resolve at the body's scale, as the
                // absolute width of a coordinate that is 0, is never met
                // there, so later rounds run where it can be. The allowance
                // counts operations, not bits.
                if !rectangle
                    && traces.fitted_patches
                    && let Some(answer) = &best
                    && let Some(needed) =
                        precision_for_targets(&raw, &answer.value, accuracy, property)
                {
                    working_precision =
                        working_precision.max(needed).min(policy.max_precision_bits);
                }
            }
            Err(Stop::Budget) => break,
            Err(Stop::Refusal(refusal)) => return Err(refusal),
            Err(Stop::Split | Stop::GaugeSplit) => {
                if !rectangle
                    && native_area
                    && work.tensor_split
                    && tensor_depth[0].max(tensor_depth[1]) < 12
                {
                    // Only the grouped wall areas asked for finer panels:
                    // the other faces keep their depth.
                    let axis = usize::from(tensor_depth[0] > tensor_depth[1]);
                    tensor_depth[axis] += 1;
                    reuse.repeated = true;
                } else if rectangle && depth < 2 {
                    depth += 1;
                } else if rectangle
                    && !local_rectangle
                    && best.is_none()
                    && prepared
                        .iter()
                        .any(|face| matches!(face, Prepared::RationalPatch(_)))
                {
                    // No rectangle round has an enclosure yet. A large rational
                    // patch panel often has one once it is cut finer, so one
                    // more round at this depth halves only the panels that
                    // split. The rounds after it are the ones that followed
                    // the split before.
                    local_rectangle = true;
                } else if rectangle {
                    rectangle = false;
                    local_rectangle = false;
                    depth = 0;
                } else if native_area {
                    let axis = usize::from(tensor_depth[0] > tensor_depth[1]);
                    tensor_depth[axis] += 1;
                    depth += 1;
                } else if !split_precision && working_precision < policy.max_precision_bits {
                    working_precision = working_precision
                        .saturating_mul(2)
                        .min(policy.max_precision_bits);
                    split_precision = true;
                } else {
                    depth += 1;
                    split_precision = false;
                }
            }
        }
        if remaining == 0 {
            break;
        }
    }
    best.ok_or_else(|| {
        if matches!(property, Property::Centroid | Property::FaceCentroid)
            && volume_enclosure_reached
        {
            Refusal::new(
                "measure.centroid-not-separated",
                if property == Property::FaceCentroid {
                    "area could not be separated from zero"
                } else {
                    "volume could not be separated from zero"
                },
            )
        } else {
            budget()
        }
    })
}

fn finish(
    result: Vec<Enclosure>,
    anchor: &RPoint3,
    property: Property,
) -> Answered<Vec<Enclosure>> {
    if !matches!(property, Property::Centroid | Property::FaceCentroid) {
        return Ok(Answer::exact(result));
    }
    let volume = &result[0];
    if volume.lo <= Rational::zero() && volume.hi >= Rational::zero() {
        return Err(Refusal::new(
            "measure.centroid-not-separated",
            if property == Property::FaceCentroid {
                "area enclosure includes zero"
            } else {
                "volume enclosure includes zero"
            },
        ));
    }
    let coordinates = planar::components(anchor);
    let result = result[1..]
        .iter()
        .zip(coordinates)
        .map(|(moment, offset)| {
            let quotients = [
                &moment.lo / &volume.lo,
                &moment.lo / &volume.hi,
                &moment.hi / &volume.lo,
                &moment.hi / &volume.hi,
            ];
            Enclosure {
                lo: quotients.iter().min().unwrap() + offset,
                hi: quotients.iter().max().unwrap() + offset,
            }
        })
        .collect();
    Ok(Answer::exact(result))
}

const OPERATION_BUDGET: &str = "numbers.operation-budget";

/// How many times the local rectangle round may halve a split panel.
const LOCAL_RECTANGLE_SPLITS: u32 = 4;

/// The bits a Gauss round needs to resolve each raw component's target at
/// the body's scale, the largest component's size: eight more than that
/// size over the target, in whole 64-bit limbs. `None` until every
/// component is narrower than the largest one's size, since a wider round
/// says nothing of the scale.
fn precision_for_targets(
    raw: &[Enclosure],
    answer: &[Enclosure],
    accuracy: &Accuracy,
    property: Property,
) -> Option<u32> {
    let size = |value: &Enclosure| value.lo.abs().max(value.hi.abs());
    let scale = raw.iter().map(size).max()?;
    if scale.is_zero() || raw.iter().any(|value| value.width() >= scale) {
        return None;
    }
    let targets = component_targets(raw, answer, accuracy, property);
    let mut bits = 64;
    for target in &targets {
        if target.sign() != catallax_numbers::Sign::Positive {
            continue;
        }
        let ratio = (&scale / target).to_f64_nearest();
        let needed = ratio.log2().ceil().max(0.) as u32 + 8;
        bits = bits.max(needed.div_ceil(64) * 64);
    }
    Some(bits)
}

/// The width each raw component may still have when the answer reaches the
/// requested accuracy. A centroid coordinate is a moment over the volume
/// (or area), so its width splits between the moment and the divisor.
fn component_targets(
    raw: &[Enclosure],
    answer: &[Enclosure],
    accuracy: &Accuracy,
    property: Property,
) -> Vec<Rational> {
    if !matches!(property, Property::Centroid | Property::FaceCentroid) {
        return raw
            .iter()
            .map(|value| accuracy.allowed_width(value))
            .collect();
    }
    let divisor = raw[0].lo.abs().min(raw[0].hi.abs());
    let mut targets = vec![accuracy.allowed_width(&raw[0])];
    for (moment, coordinate) in raw[1..].iter().zip(answer) {
        let allowed = accuracy.allowed_width(coordinate);
        let largest = moment.lo.abs().max(moment.hi.abs());
        if !largest.is_zero() {
            let numerator = &(&allowed * &divisor) * &divisor;
            targets[0] = targets[0].clone().min(&numerator / &largest.mul_pow2(1));
        }
        targets.push((&allowed * &divisor).mul_pow2(-1));
    }
    targets
}

/// Decides again, for each curved face this round evaluated, whether its
/// contribution is within a quarter of its share of every target, the share
/// being the target divided among the curved faces. Kept contributions then
/// sum to at most a quarter of each target, so the faces still refined can
/// meet the rest. Should the kept faces ever reach half a target, none is
/// kept and every face refines again.
fn keep_narrow_faces(prepared: &mut [Prepared<'_>], targets: &[Rational]) {
    let width = |value: &Ball| Enclosure::from_ball(value).width();
    let curved = prepared
        .iter()
        .filter(|face| matches!(face, Prepared::Curved(_)))
        .count();
    if curved == 0 {
        return;
    }
    let parts = Rational::from_i64(4 * curved as i64);
    let shares: Vec<_> = targets.iter().map(|target| target / &parts).collect();
    let mut kept = vec![Rational::zero(); targets.len()];
    for face in prepared.iter_mut() {
        let Prepared::Curved(face) = face else {
            continue;
        };
        if let Some(values) = face.last.take() {
            face.kept = values
                .iter()
                .zip(&shares)
                .all(|(value, share)| width(value) <= *share)
                .then_some(values);
        }
        for (sum, value) in kept.iter_mut().zip(face.kept.iter().flatten()) {
            *sum = &*sum + &width(value);
        }
    }
    if kept
        .iter()
        .zip(targets)
        .any(|(sum, target)| sum.mul_pow2(1) > *target)
    {
        for face in prepared.iter_mut() {
            if let Prepared::Curved(face) = face {
                face.kept = None;
            }
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Next {
    Panels,
    Ball,
    Precision,
}

fn next_grouped(
    work: &Work,
    width: f64,
    native_area: bool,
    at_precision_limit: bool,
    depth: &mut u32,
    tensor_depth: &mut [u32; 2],
) -> Next {
    let floor = native_area && !work.native_quadrature_dominates;
    if refine_panels(
        work,
        width,
        at_precision_limit && !floor,
        depth,
        tensor_depth,
    ) {
        Next::Panels
    } else if floor {
        *depth = (*depth).max(tensor_depth[0]).max(tensor_depth[1]);
        Next::Ball
    } else {
        Next::Precision
    }
}

fn refine_panels(
    work: &Work,
    width: f64,
    at_precision_limit: bool,
    depth: &mut u32,
    tensor_depth: &mut [u32; 2],
) -> bool {
    let walls = work.tensor_error[0] + work.tensor_error[1];
    let refine_tensor =
        work.tensor_quadrature_dominates && (walls * 16. >= width || at_precision_limit);
    if refine_tensor {
        let axis = usize::from(work.tensor_error[0] < work.tensor_error[1]);
        tensor_depth[axis] += 1;
    }
    if work.quadrature_dominates {
        *depth += 1;
    }
    refine_tensor || work.quadrature_dominates
}

#[allow(clippy::too_many_arguments)]
fn evaluate(
    prepared: &mut [Prepared<'_>],
    anchor: &RPoint3,
    property: Property,
    exact: &[Rational; 5],
    indices: &[usize],
    depth: u32,
    rectangle: bool,
    reuse: Reuse,
    cache: &mut TraceCache,
    work: &mut Work,
) -> Result<Vec<Enclosure>, Stop> {
    let mut sums: Vec<Ball> = indices
        .iter()
        .map(|i| work.rational(&exact[*i]))
        .collect::<Result<_, _>>()?;
    let helpers_per_batch = if cache.independent_area {
        0
    } else {
        catallax_numbers::threads().saturating_sub(1)
    };
    if !reuse.repeated {
        for face in prepared.iter_mut() {
            if let Prepared::Curved(face) = face {
                face.repeated = None;
            }
        }
    }
    let mut rest = prepared;
    while let Some((face, tail)) = rest.split_first_mut() {
        rest = tail;
        if let Prepared::RationalPatch(band) = face {
            let lookahead = rest
                .iter()
                .take(helpers_per_batch)
                .take_while(|face| {
                    matches!(face, Prepared::RationalPatch(band) if band.can_speculate(depth, rectangle, work))
                })
                .count();
            if lookahead > 0
                && let Some(helpers) = catallax_numbers::Helpers::new(work.dec)
            {
                let (ahead, remaining) = rest.split_at_mut(lookahead);
                integrate_patch_batch(band, ahead, depth, rectangle, &helpers, &mut sums, work)?;
                rest = remaining;
            } else {
                let values = band.integrate(&sums, depth, rectangle, work, None)?;
                add_contribution(&mut sums, values, work)?;
            }
            continue;
        }
        let values = match face {
            Prepared::PlanarArea {
                area_numerator,
                normal_squared,
            } => {
                let numerator = work.rational(area_numerator)?;
                let square = work.rational(normal_squared)?;
                let norm = work.sqrt(&square)?;
                vec![work.div(&numerator, &norm)?]
            }
            Prepared::Band(band) => band.integrate(&sums, depth, rectangle, work)?,
            Prepared::TrimmedPatch(face) => face.integrate(&sums, depth, rectangle, work)?,
            Prepared::RationalPatch(_) => unreachable!(),
            Prepared::Curved(face) if reuse.narrow && !rectangle && face.kept.is_some() => {
                face.kept.clone().expect("kept panel contribution")
            }
            Prepared::Curved(Curved {
                repeated: Some((values, dominated)),
                ..
            }) if reuse.repeated => {
                work.quadrature_dominates |= *dominated;
                values.clone()
            }
            Prepared::Curved(face) => {
                let mut answer = None;
                let dominated = std::mem::take(&mut work.quadrature_dominates);
                let candidates = if matches!(face.surface, Surface::Sphere(_))
                    && !face.boundaries.is_empty()
                    && !face.analytic_only
                {
                    6
                } else {
                    1
                };
                let cacheable = cache.reuse_gauges
                    && candidates == 6
                    && !matches!(property, Property::SecondMoment(_, _))
                    && face.boundaries.iter().flatten().all(|arc| {
                        arc.integral.is_none() && arc.exact.is_none() && arc.analytic.is_none()
                    });
                let face_id = face.id;
                let precision = work.precision;
                let key = |candidate| GaugeAttempt {
                    face: face_id,
                    depth,
                    rectangle,
                    precision,
                    candidate,
                };
                // The area-gauge denominator and its trace zeroth coefficient
                // are identical across these properties. Reuse only a complete
                // set of failed gauges, never a geometric nonmembership claim.
                // Skipping individual gauges in a successful attempt could
                // change its quadrature-dominance flag.
                if cacheable
                    && (0..candidates)
                        .all(|candidate| cache.failed_gauges.contains(&key(candidate)))
                {
                    return Err(Stop::Split);
                }
                for candidate in 0..candidates {
                    if face.compiled.len() <= candidate {
                        face.compiled.push(
                            surface::compile(
                                face.surface,
                                anchor,
                                property,
                                false,
                                &gauge(face.surface, candidate),
                            )
                            .unwrap(),
                        );
                    }
                    let mut panels = std::mem::take(&mut face.panels);
                    let values = integrate_face(
                        face,
                        &face.compiled[candidate],
                        &mut panels,
                        indices,
                        depth,
                        rectangle,
                        work,
                    );
                    face.panels = panels;
                    match values {
                        Ok(values) => {
                            answer = Some(values);
                            break;
                        }
                        Err(Stop::GaugeSplit) => {
                            if cacheable && property != Property::Centroid {
                                cache.failed_gauges.insert(key(candidate));
                            }
                        }
                        Err(Stop::Split) => {}
                        Err(e) => return Err(e),
                    }
                }
                let values = answer.ok_or(Stop::Split)?;
                if !rectangle {
                    face.last = Some(values.clone());
                    face.repeated = Some((values.clone(), work.quadrature_dominates));
                }
                work.quadrature_dominates |= dominated;
                values
            }
        };
        add_contribution(&mut sums, values, work)?;
    }
    Ok(sums.iter().map(Enclosure::from_ball).collect())
}

fn add_contribution(sums: &mut [Ball], values: Vec<Ball>, work: &mut Work) -> Result<(), Stop> {
    for (sum, value) in sums.iter_mut().zip(values) {
        *sum = work.add(sum, &value)?;
    }
    Ok(())
}

/// Panels can run ahead, but the writer still checks each face's local
/// allowance, prefix-dependent reuse and operation charges before adding it.
fn integrate_patch_batch(
    first: &mut crate::rational_patch::Band,
    ahead: &mut [Prepared<'_>],
    depth: u32,
    rectangle: bool,
    helpers: &catallax_numbers::Helpers,
    sums: &mut [Ball],
    work: &mut Work,
) -> Result<(), Stop> {
    let seed = work.panel_worker(work.dec);
    let records = std::thread::scope(|scope| {
        let handles: Vec<_> = ahead
            .iter()
            .map(|face| {
                let Prepared::RationalPatch(band) = face else {
                    unreachable!();
                };
                let seed = &seed;
                std::thread::Builder::new()
                    .name("catallax-measure-face".into())
                    .stack_size(helpers.stack_size())
                    .spawn_scoped(scope, move || {
                        helpers.run(|dec| band.record_panels(depth, rectangle, seed, dec))
                    })
                    .ok()
            })
            .collect();
        let first = first
            .integrate(sums, depth, rectangle, work, None)
            .and_then(|values| add_contribution(sums, values, work));
        if first.is_err() {
            helpers.stop();
        }
        // Join even on refusal so a worker unwind stays on the worker.
        let records: Vec<_> = handles
            .into_iter()
            .map(|handle| handle.and_then(|handle| handle.join().ok().flatten()))
            .collect();
        first.map(|()| records)
    })?;
    for (face, recorded) in ahead.iter_mut().zip(records) {
        let Prepared::RationalPatch(band) = face else {
            unreachable!();
        };
        let values = band.integrate(sums, depth, rectangle, work, recorded)?;
        add_contribution(sums, values, work)?;
    }
    Ok(())
}

/// The refusal of a finite patch section's jets over a range.
pub(crate) const SECTION_JETS: &str = "intersect.rational-patch-section";

/// One panel along a trace piece. Over a wide range a finite section's
/// transverse derivative can lose its strict sign, though it keeps it at
/// every point. Where `halve` allows, such a panel is halved where it
/// refuses, while the jets still hold at its midpoint; any other refusal
/// stands.
#[allow(clippy::too_many_arguments)]
pub(crate) fn trace_panel(
    program: &crate::integrate::Program,
    piece: &catallax_intersect::TracePiece,
    a: &Rational,
    b: &Rational,
    rectangle: bool,
    halve: bool,
    split: u32,
    work: &mut Work,
) -> Result<Vec<Ball>, Stop> {
    let values = if rectangle {
        program.rectangle(piece, a, b, work)
    } else {
        program.panel(piece, a, b, work)
    };
    match values {
        Err(Stop::Refusal(refusal))
            if halve && refusal.code == SECTION_JETS && split < SECTION_SPLITS =>
        {
            let middle = (a + b).mul_pow2(-1);
            let point = work.rational(&middle)?;
            if piece.taylor(&point, 1, work.dec).is_err() {
                return Err(Stop::Refusal(refusal));
            }
            let left = trace_panel(
                program,
                piece,
                a,
                &middle,
                rectangle,
                halve,
                split + 1,
                work,
            )?;
            let right = trace_panel(
                program,
                piece,
                &middle,
                b,
                rectangle,
                halve,
                split + 1,
                work,
            )?;
            left.iter()
                .zip(&right)
                .map(|(l, r)| work.add(l, r))
                .collect()
        }
        other => other,
    }
}

/// How many times a trace panel may halve where its section jets refuse.
pub(crate) const SECTION_SPLITS: u32 = 16;

/// The panels along a face's traces. The first round has one to each piece, and the
/// rounds after it halve only the wide ones.
///
/// Where an edge bends sharply, as it does beside the tip of a cone, the panels there
/// have to be a thousand times shorter than elsewhere. Cutting all of them alike
/// spends the whole allowance on the smooth stretches. So each panel keeps what it
/// came to, and only the ones that are wide beside the others are halved.
#[derive(Default)]
struct Panels {
    precision: u32,
    list: Vec<Panel>,
}

struct Panel {
    boundary: usize,
    arc: usize,
    piece: usize,
    range: [Rational; 2],
    /// What the forms come to along it. None until they have an enclosure.
    values: Option<Vec<Ball>>,
    /// Whether the rule's error is more than what rounding left.
    quadrature: bool,
}

/// How many times one round may halve a panel.
const PASSES: u32 = 48;

impl Panels {
    fn cut(&mut self, face: &Curved<'_>) {
        for (boundary, arcs) in face.boundaries.iter().enumerate() {
            for (at, arc) in arcs
                .iter()
                .enumerate()
                .filter(|(_, arc)| arc.traced() && face.halved(arc))
            {
                for (piece, own) in arc.trace.iter().flat_map(|t| t.pieces()).enumerate() {
                    let (lo, hi) = own.range();
                    self.list.push(Panel {
                        boundary,
                        arc: at,
                        piece,
                        range: [lo, hi],
                        values: None,
                        quadrature: false,
                    });
                }
            }
        }
    }

    /// Halves the wide panels until none is wider than this round asks, against
    /// what all of them come to: a thousandth of the accuracy asked in the second
    /// round, and 2^-20 less in each one after that. Beside a face that cuts all its
    /// panels alike each round costs twice the last, so there they go 2^-20 further and
    /// ask for no other round.
    fn refine(
        &mut self,
        face: &Curved<'_>,
        compiled: &Compiled,
        depth: u32,
        work: &mut Work,
    ) -> Result<(), Stop> {
        if self.list.is_empty() {
            self.cut(face);
        }
        if self.precision != work.precision {
            self.precision = work.precision;
            for panel in &mut self.list {
                panel.values = None;
            }
        }
        let asked = Some(work.relative.to_f64_nearest()).filter(|asked| *asked > 0.0);
        let further = if face.alone { 0 } else { 20 };
        let share = asked.unwrap_or(1e-12) * 0.5_f64.powi(20 * depth as i32 - 10 + further);
        // What one round may add, so that a face with no enclosure at all ends.
        let most = 3 * self.list.len() + 1024;
        for pass in 0..=PASSES {
            for panel in self.list.iter_mut().filter(|panel| panel.values.is_none()) {
                let arc = &face.boundaries[panel.boundary][panel.arc];
                let piece = &arc.trace.as_ref().expect("a traced arc").pieces()[panel.piece];
                let [a, b] = &panel.range;
                let others = std::mem::take(&mut work.quadrature_dominates);
                let values = compiled.boundary.whole_panel(piece, a, b, work);
                panel.quadrature = std::mem::replace(&mut work.quadrature_dominates, others);
                panel.values = match values {
                    Ok(values) => Some(values),
                    Err(Stop::Split | Stop::GaugeSplit) => None,
                    Err(stop) => return Err(stop),
                };
            }
            let wide = self.wide(share);
            let count = wide.iter().filter(|wide| **wide).count();
            let done = depth == 0 && self.list.iter().all(|panel| panel.values.is_some());
            if count == 0 || done || pass == PASSES || self.list.len() + count > most {
                break;
            }
            self.halve(&wide);
        }
        if self.list.iter().any(|panel| panel.values.is_none()) {
            return Err(Stop::Split);
        }
        let least = if face.alone { 0.0 } else { share };
        work.quadrature_dominates |= self.wide(least).contains(&true);
        Ok(())
    }

    /// Which panels to halve: those with no enclosure, or else those that the rule
    /// leaves within a few bits of the widest, and wider than this share of the sum.
    fn wide(&self, share: f64) -> Vec<bool> {
        if self.list.iter().any(|panel| panel.values.is_none()) {
            return self.list.iter().map(|p| p.values.is_none()).collect();
        }
        let read = |panel: &Panel| -> Vec<[f64; 2]> {
            let values = panel.values.iter().flatten();
            values
                .map(|v| [v.rad(), v.mid().abs()].map(|x| x.to_f64_nearest()))
                .collect()
        };
        let read: Vec<_> = self.list.iter().map(read).collect();
        let mut limits = vec![[0.0_f64; 2]; read.first().map_or(0, Vec::len)];
        for values in &read {
            for (limit, [error, size]) in limits.iter_mut().zip(values) {
                *limit = [limit[0].max(*error), limit[1] + size];
            }
        }
        let over = |values: &[[f64; 2]]| {
            values
                .iter()
                .zip(&limits)
                .any(|([error, _], [most, size])| {
                    *error > 0.0 && *error >= most / 256.0 && *error > share * size
                })
        };
        let panels = self.list.iter().zip(&read);
        panels
            .map(|(panel, values)| panel.quadrature && over(values))
            .collect()
    }

    fn halve(&mut self, wide: &[bool]) {
        let mut list = Vec::with_capacity(2 * self.list.len());
        for (panel, wide) in std::mem::take(&mut self.list).into_iter().zip(wide) {
            if !wide {
                list.push(panel);
                continue;
            }
            let [a, b] = panel.range;
            let middle = (&a + &b).mul_pow2(-1);
            for range in [[a, middle.clone()], [middle, b]] {
                list.push(Panel {
                    range,
                    values: None,
                    quadrature: false,
                    ..panel
                });
            }
        }
        self.list = list;
    }
}

fn integrate_face(
    face: &Curved<'_>,
    compiled: &Compiled,
    panels: &mut Panels,
    indices: &[usize],
    depth: u32,
    rectangle: bool,
    work: &mut Work,
) -> Result<Vec<Ball>, Stop> {
    if let Some(torus) = &face.torus {
        return match torus {
            crate::torus::Programs::Boundary(programs) => {
                integrate_torus(face, programs, indices, depth, rectangle, work)
            }
            crate::torus::Programs::Rectangle(programs) => {
                let domain = face.rectangle.as_ref().unwrap();
                let extras = domain.extras(work)?;
                let zero = work.rational(&Rational::zero())?;
                let mut sums =
                    programs
                        .integral
                        .point(&[zero.clone(), zero.clone(), zero], &extras, work)?;
                let orientation = work.rational(&Rational::from_i64(domain.orientation))?;
                for sum in &mut sums {
                    *sum = work.mul(sum, &orientation)?;
                }
                finish_torus(face, sums, &programs.full, &programs.indices, indices, work)
            }
        };
    }
    let zero = work.rational(&Rational::zero())?;
    let sense = work.rational(&planar::sign(face.sense))?;
    let mut sums = vec![zero.clone(); compiled.indices.len()];
    let pi = if compiled.full.is_some()
        || face
            .boundaries
            .iter()
            .flatten()
            .any(|arc| arc.analytic.is_some())
    {
        Some(work.pi()?)
    } else {
        None
    };
    let full = if let Some(full) = &compiled.full {
        Some(full.point(
            &[zero.clone(), zero.clone(), zero.clone()],
            &[pi.as_ref().unwrap().clone()],
            work,
        )?)
    } else {
        None
    };
    if compiled.closed {
        sums = full.unwrap();
    } else {
        let count = 1u64.checked_shl(depth).ok_or(Stop::Budget)?;

        for boundary in &face.boundaries {
            for arc in boundary {
                if let Some(exact) = &arc.exact {
                    for (sum, index) in sums.iter_mut().zip(&compiled.indices) {
                        let value = work.rational(&exact[*index])?;
                        *sum = if arc.reversed {
                            work.sub(sum, &value)?
                        } else {
                            work.add(sum, &value)?
                        };
                    }
                    continue;
                }
                // Each alternate sphere gauge has a different boundary form.
                if std::ptr::eq(compiled, &face.compiled[0])
                    && let Some(integral) = &arc.integral
                {
                    for (sum, value) in sums.iter_mut().zip(integral.evaluate(work)?) {
                        *sum = if arc.reversed {
                            work.sub(sum, &value)?
                        } else {
                            work.add(sum, &value)?
                        };
                    }
                    continue;
                }
                if let Some(analytic) = &arc.analytic {
                    let values = analytic.point(
                        &[zero.clone(), zero.clone(), zero.clone()],
                        &[pi.as_ref().unwrap().clone()],
                        work,
                    )?;
                    for (sum, value) in sums.iter_mut().zip(values) {
                        *sum = if arc.reversed {
                            work.sub(sum, &value)?
                        } else {
                            work.add(sum, &value)?
                        };
                    }
                    continue;
                }
                let halved = face.halved(arc);
                if halved && !rectangle {
                    continue;
                }
                for piece in arc.trace.as_ref().unwrap().pieces() {
                    // Along a finite patch section, Gauss panels whose error
                    // follows from the integrand on a disk round each panel.
                    if face.sections
                        && !rectangle
                        && let Some(section) = piece.section_piece()
                        && !compiled.boundary.has_angles()
                    {
                        let program =
                            crate::integrate::section::arc_program(&compiled.boundary, section);
                        let values =
                            crate::integrate::section::arc(&program, Some(section), depth, work)?;
                        for (sum, value) in sums.iter_mut().zip(values) {
                            *sum = if arc.reversed {
                                work.sub(sum, &value)?
                            } else {
                                work.add(sum, &value)?
                            };
                        }
                        continue;
                    }
                    let (lo, hi) = piece.range();
                    let step = (&hi - &lo)
                        / Rational::from_integer(catallax_numbers::Integer::from_u64(count));
                    for i in 0..count {
                        let a = &lo
                            + &(&step
                                * &Rational::from_integer(catallax_numbers::Integer::from_u64(i)));
                        let b = &a + &step;
                        let values = if halved {
                            compiled.boundary.whole_rectangle(piece, &a, &b, work)?
                        } else {
                            trace_panel(
                                &compiled.boundary,
                                piece,
                                &a,
                                &b,
                                rectangle,
                                face.sections,
                                0,
                                work,
                            )?
                        };
                        for (sum, value) in sums.iter_mut().zip(values) {
                            *sum = if arc.reversed {
                                work.sub(sum, &value)?
                            } else {
                                work.add(sum, &value)?
                            };
                        }
                    }
                }
            }
        }
        if !rectangle && face.halves() {
            panels.refine(face, compiled, depth, work)?;
            for panel in &panels.list {
                let reversed = face.boundaries[panel.boundary][panel.arc].reversed;
                for (sum, value) in sums.iter_mut().zip(panel.values.iter().flatten()) {
                    *sum = if reversed {
                        work.sub(sum, value)?
                    } else {
                        work.add(sum, value)?
                    };
                }
            }
        }
        // Integrals above followed the coedges. Convert to the surface's
        // orientation before selecting the bounded region of a closed surface.
        for sum in &mut sums {
            *sum = work.mul(sum, &sense)?;
        }
        if compiled.sphere {
            let full = full.as_ref().unwrap();
            let area_index = compiled.indices.iter().position(|i| *i == 0).unwrap();
            correct_whole_surface(&mut sums, full, area_index, work)?;
        }
    }
    indices
        .iter()
        .map(|i| {
            let value = &sums[compiled.indices.iter().position(|j| i == j).unwrap()];
            if *i == 0 {
                Ok(value.clone())
            } else {
                work.mul(value, &sense)
            }
        })
        .collect()
}

fn gauge(surface: &Surface, index: usize) -> Vector3 {
    if let Surface::Sphere(sphere) = surface {
        let vector = match index % 3 {
            0 => sphere.axis.clone(),
            1 => sphere.ref_dir.clone(),
            _ => sphere.axis.cross(&sphere.ref_dir),
        };
        return if index < 3 {
            vector
        } else {
            Vector3::new(-vector.x, -vector.y, -vector.z)
        };
    }
    let axes = [
        [0, 0, 1],
        [1, 0, 0],
        [0, 1, 0],
        [0, 0, -1],
        [-1, 0, 0],
        [0, -1, 0],
    ];
    let [x, y, z] = axes[index];
    RVector3::new(
        Rational::from_i64(x),
        Rational::from_i64(y),
        Rational::from_i64(z),
    )
    .to_real()
}

fn integrate_torus(
    face: &Curved<'_>,
    programs: &crate::torus::Boundary,
    indices: &[usize],
    depth: u32,
    rectangle: bool,
    work: &mut Work,
) -> Result<Vec<Ball>, Stop> {
    let zero = work.rational(&Rational::zero())?;
    let mut sums = vec![zero.clone(); programs.indices.len()];
    let count = 1u64.checked_shl(depth).ok_or(Stop::Budget)?;
    for boundary in &face.boundaries {
        let first = &boundary[0];
        if let Some(parallel) = &first.parallel {
            // A full parallel has constant tube angle and makes one exact
            // azimuthal turn. Integrate its Fourier mean, not a traced curve.
            let cosine = work.real(&parallel.cosine)?;
            let sine = work.real(&parallel.sine)?;
            let angle = tube_angle(&cosine, &sine, face.sheet, work)?;
            let pi = work.pi()?;
            let values = programs.parallel.point(
                &[zero.clone(), zero.clone(), zero.clone()],
                &[angle, cosine, sine, pi],
                work,
            )?;
            let orientation = if first.reversed {
                -parallel.orientation
            } else {
                parallel.orientation
            };
            let orientation = work.rational(&Rational::from_i64(orientation))?;
            for (sum, value) in sums.iter_mut().zip(values) {
                let value = work.mul(&value, &orientation)?;
                *sum = work.add(sum, &value)?;
            }
            continue;
        }
        if let Some((core, orientation)) = first.meridian {
            // Along a meridian du is identically zero. Its lifted tube angle
            // makes exactly one turn, so only the holonomy term remains.
            let position = [
                work.real(&core.x)?,
                work.real(&core.y)?,
                work.real(&core.z)?,
            ];
            let coordinates = programs.coordinates.point(&position, &[], work)?;
            let u = crate::integrate::angle(&coordinates[0], &coordinates[1], work)?;
            let correction = programs.correction.point(&position, &[u], work)?;
            let pi = work.pi()?;
            let turns = work.rational(&Rational::from_i64(if first.reversed {
                -2 * orientation
            } else {
                2 * orientation
            }))?;
            let winding = work.mul(&pi, &turns)?;
            for (sum, correction) in sums.iter_mut().zip(correction) {
                let correction = work.mul(&winding, &correction)?;
                *sum = work.add(sum, &correction)?;
            }
            continue;
        }
        let first_trace = first.trace.as_ref().unwrap();
        let piece = if first.reversed {
            first_trace.pieces().last().unwrap()
        } else {
            &first_trace.pieces()[0]
        };
        let (a, b) = piece.range();
        let argument = work.rational(&if first.reversed { b } else { a })?;
        let position = piece.evaluate(&argument, work.dec)?;
        let coordinates = programs.coordinates.point(&position, &[], work)?;
        let u = crate::integrate::angle(&coordinates[0], &coordinates[1], work)?;
        let initial_v = tube_angle(&coordinates[2], &coordinates[3], face.sheet, work)?;
        let correction = programs.correction.point(&position, &[u], work)?;
        let mut v = initial_v.clone();
        for arc in boundary {
            let pieces = arc.trace.as_ref().unwrap().pieces();
            if arc.still
                && let Some(turn) = sheet_turn(arc, pieces, programs, work)?
            {
                v = work.add(&v, &turn)?;
                continue;
            }
            for j in 0..pieces.len() {
                let piece = &pieces[if arc.reversed {
                    pieces.len() - 1 - j
                } else {
                    j
                }];
                let (lo, hi) = piece.range();
                let (lo, hi) = if arc.reversed { (hi, lo) } else { (lo, hi) };
                let step = (&hi - &lo)
                    / Rational::from_integer(catallax_numbers::Integer::from_u64(count));
                for i in 0..count {
                    let a = &lo
                        + &(&step
                            * &Rational::from_integer(catallax_numbers::Integer::from_u64(i)));
                    let b = &a + &step;
                    let (values, end) = programs.boundary.lifted_panel(
                        &programs.angular_derivative,
                        piece,
                        &a,
                        &b,
                        &v,
                        rectangle,
                        work,
                    )?;
                    for (sum, value) in sums.iter_mut().zip(values) {
                        *sum = work.add(sum, &value)?;
                    }
                    v = end;
                }
            }
        }
        let winding = work.sub(&v, &initial_v)?;
        for (sum, correction) in sums.iter_mut().zip(correction) {
            let correction = work.mul(&winding, &correction)?;
            *sum = work.add(sum, &correction)?;
        }
    }
    finish_torus(face, sums, &programs.full, &programs.indices, indices, work)
}

/// The tube angle with the given cosine and sine. Every point of an outer sheet
/// has `major + minor cos v > 0`, so there it is the one in `(-pi, pi)`, where
/// `integrate::angle` returns one in `(-pi/2, 3 pi/2)`.
fn tube_angle(cosine: &Ball, sine: &Ball, sheet: bool, work: &mut Work) -> Result<Ball, Stop> {
    let angle = crate::integrate::angle(cosine, sine, work)?;
    if !sheet {
        return Ok(angle);
    }
    let pi = work.pi()?;
    if angle.hi() < pi.lo() {
        return Ok(angle);
    }
    if angle.lo() <= pi.hi() {
        return Err(Stop::Split);
    }
    let two = work.rational(&Rational::from_i64(2))?;
    let turn = work.mul(&pi, &two)?;
    work.sub(&angle, &turn)
}

/// The tube-angle change along an outer-sheet meridian arc. Every point of
/// the sheet has `major + minor cos v > 0`, so its tube angle has a unique
/// representative in `(-pi, pi)`, and the arc stays inside that interval.
/// An enclosure not separated from the cut at `pi` falls back to quadrature.
fn sheet_turn(
    arc: &Arc<'_>,
    pieces: &[catallax_intersect::TracePiece],
    programs: &crate::torus::Boundary,
    work: &mut Work,
) -> Result<Option<Ball>, Stop> {
    let pi = work.pi()?;
    let two = work.rational(&Rational::from_i64(2))?;
    let turn = work.mul(&pi, &two)?;
    let mut ends = Vec::with_capacity(2);
    for last in [false, true] {
        let piece = if last != arc.reversed {
            pieces.last().unwrap()
        } else {
            &pieces[0]
        };
        let (lo, hi) = piece.range();
        let argument = work.rational(&if last != arc.reversed { hi } else { lo })?;
        let position = piece.evaluate(&argument, work.dec)?;
        let coordinates = programs.coordinates.point(&position, &[], work)?;
        // `angle` returns `(-pi/2, 3pi/2)`; fold `(pi, 3pi/2)` below the cut.
        let mut angle = crate::integrate::angle(&coordinates[2], &coordinates[3], work)?;
        if angle.lo() > pi.hi() {
            angle = work.sub(&angle, &turn)?;
        } else if angle.hi() >= pi.lo() {
            return Ok(None);
        }
        ends.push(angle);
    }
    Ok(Some(work.sub(&ends[1], &ends[0])?))
}

/// Whether a circle is a tube circle of an outer sheet's chart torus: radius
/// `minor`, centred on the core circle, in the meridian plane through it.
fn sheet_meridian(surface: &Surface, curve: &Curve, dec: &mut Decider) -> Result<bool, Refusal> {
    let (Surface::Torus(torus), Curve::Circle(circle)) = (surface, curve) else {
        return Ok(false);
    };
    let offset = circle.center.minus(&torus.center);
    let zero = |value: Real, dec: &mut Decider| -> Result<bool, Refusal> {
        match dec.sign(&value) {
            Outcome::ProvenCoincident(_) => Ok(true),
            Outcome::Proven(_) => Ok(false),
            Outcome::Refused(e) => Err(e),
            Outcome::NotExact(n) => Err(Refusal::from(n)),
        }
    };
    Ok(zero(&circle.radius_sq - &torus.minor.square(), dec)?
        && zero(offset.dot(&torus.axis), dec)?
        && zero(offset.norm_squared() - torus.major.square(), dec)?
        && zero(
            circle
                .normal
                .cross(&offset.cross(&torus.axis))
                .norm_squared(),
            dec,
        )?)
}

fn finish_torus(
    face: &Curved<'_>,
    mut sums: Vec<Ball>,
    full: &crate::integrate::Program,
    source_indices: &[usize],
    indices: &[usize],
    work: &mut Work,
) -> Result<Vec<Ball>, Stop> {
    let sense = work.rational(&planar::sign(face.sense))?;
    for sum in &mut sums {
        *sum = work.mul(sum, &sense)?;
    }
    // A face on an outer sheet never goes round the tube, so its tube angle has
    // one value and the boundary integral is the face's own. The complete chart
    // torus counts its inner part negative and is smaller than some such faces,
    // so its area says nothing of them.
    if !face.sheet {
        let zero = work.rational(&Rational::zero())?;
        let pi = work.pi()?;
        let full = full.point(&[zero.clone(), zero.clone(), zero], &[pi], work)?;
        correct_whole_surface(&mut sums, &full, 0, work)?;
    }
    indices
        .iter()
        .map(|i| {
            let value = &sums[source_indices.iter().position(|j| i == j).unwrap()];
            if *i == 0 {
                Ok(value.clone())
            } else {
                work.mul(value, &sense)
            }
        })
        .collect()
}

fn correct_whole_surface(
    sums: &mut [Ball],
    full: &[Ball],
    area_index: usize,
    work: &mut Work,
) -> Result<(), Stop> {
    let ratio = work.div(&sums[area_index], &full[area_index])?;
    // 0 <= raw_area + k * full_area <= full_area. Both ends are closed:
    // an integer lift can describe either an empty region or a whole surface
    // cut along a seam. Never silently discard the whole-surface possibility.
    let shift_lo = -ratio.hi().floor();
    let shift_hi = catallax_numbers::Integer::one() - ratio.lo().ceil();
    let shift = work.interval(
        &Rational::from_integer(shift_lo),
        &Rational::from_integer(shift_hi),
    )?;
    for (sum, whole) in sums.iter_mut().zip(full) {
        let correction = work.mul(&shift, whole)?;
        *sum = work.add(sum, &correction)?;
    }
    Ok(())
}

// The new reduction covers elliptic-cylinder rims and their caps. Other conic
// intersections keep their established enclosure path.
fn elliptic_cylinder_rims(model: &Model, faces: &[FaceId]) -> BTreeSet<EdgeId> {
    let mut rims = BTreeSet::new();
    for id in faces {
        let face = model.face(*id);
        if !matches!(
            model.geom().surface(face.surface),
            Surface::EllipticCylinder(_)
        ) {
            continue;
        }
        for id in &face.loops {
            if let Loop::Coedges(coedges) = model.loop_(*id) {
                rims.extend(coedges.iter().map(|id| model.coedge(*id).edge));
            }
        }
    }
    rims
}

// Arcs walking one circle one way close only by covering it once, so a cone or
// torus boundary of them integrates as that whole circle. Cylinder and sphere
// trims keep their accepted traced enclosures.
fn whole_parallel(model: &Model, surface: &Surface, coedges: &[CoedgeId]) -> bool {
    let [first, rest @ ..] = coedges else {
        return false;
    };
    if rest.is_empty() || !matches!(surface, Surface::Cone(_) | Surface::Torus(_)) {
        return false;
    }
    let travel = |id: &CoedgeId| {
        let c = model.coedge(*id);
        let e = model.edge(c.edge);
        (
            e.curve,
            (e.sense == Sense::Same) == (c.sense == Sense::Same),
        )
    };
    let walk = travel(first);
    matches!(model.geom().curve(walk.0), Curve::Circle(_))
        && rest.iter().all(|id| travel(id) == walk)
}

fn torus_meridian<'a>(
    surface: &Surface,
    circle: &'a catallax_shapes::Circle,
) -> Option<(&'a Point3, i64)> {
    let Surface::Torus(torus) = surface else {
        return None;
    };
    let offset = circle.center.minus(&torus.center);
    let normal = offset.cross(&torus.axis);
    if !(&circle.radius_sq - &torus.minor.square())
        .as_rational()?
        .is_zero()
        || !(offset.norm_squared() - torus.major.square())
            .as_rational()?
            .is_zero()
        || !offset.dot(&torus.axis).as_rational()?.is_zero()
        || !circle
            .normal
            .cross(&normal)
            .norm_squared()
            .as_rational()?
            .is_zero()
    {
        return None;
    }
    let orientation =
        if circle.normal.dot(&normal).as_rational()?.sign() == catallax_numbers::Sign::Positive {
            1
        } else {
            -1
        };
    Some((&circle.center, orientation))
}

fn torus_parallel(
    surface: &Surface,
    model: &Model,
    curve: catallax_shapes::CurveId,
    dec: &mut Decider,
) -> Result<Option<Parallel>, Refusal> {
    let Surface::Torus(torus) = surface else {
        return Ok(None);
    };
    let catallax_intersect::CurveForm::Circle {
        center,
        normal,
        radius_sq,
        ..
    } = catallax_intersect::curve_form(model.geom(), curve, dec)?
    else {
        return Ok(None);
    };
    match dec.sign(&normal.cross(&torus.axis).norm_squared()) {
        Outcome::ProvenCoincident(_) => {}
        Outcome::Proven(_) => return Ok(None),
        Outcome::Refused(e) => return Err(e),
        Outcome::NotExact(n) => return Err(Refusal::from(n)),
    }
    let axis = &torus.axis;
    let offset = center.minus(&torus.center);
    match dec.sign(&offset.cross(axis).norm_squared()) {
        Outcome::ProvenCoincident(_) => {}
        Outcome::Proven(_) => return Ok(None),
        Outcome::Refused(e) => return Err(e),
        Outcome::NotExact(n) => return Err(Refusal::from(n)),
    }
    let minor = &torus.minor;
    let cosine = &(&radius_sq.sqrt() - &torus.major) / minor;
    let sine = offset.dot(axis) / (minor * &torus.axis.norm_squared().sqrt());
    let orientation = match dec.sign(&normal.dot(axis)) {
        Outcome::Proven(catallax_numbers::StrictSign::Positive) => 1,
        Outcome::Proven(_) | Outcome::ProvenCoincident(_) => -1,
        Outcome::Refused(e) => return Err(e),
        Outcome::NotExact(n) => return Err(Refusal::from(n)),
    };
    Ok(Some(Parallel {
        cosine,
        sine,
        orientation,
    }))
}

fn generator(
    surface: &Surface,
    model: &Model,
    curve: catallax_shapes::CurveId,
    dec: &mut Decider,
) -> Result<Option<[Rational; 5]>, Refusal> {
    if !matches!(surface, Surface::Cylinder(_) | Surface::Cone(_)) {
        return Ok(None);
    }
    if !matches!(
        model.geom().curve(curve),
        catallax_shapes::Curve::Line(_) | catallax_shapes::Curve::Intersection(_)
    ) {
        return Ok(None);
    }
    let catallax_intersect::CurveForm::Line { origin, dir } =
        catallax_intersect::curve_form(model.geom(), curve, dec)?
    else {
        return Ok(None);
    };
    if let Surface::Cylinder(cylinder) = surface {
        return match dec.sign(&dir.cross(&cylinder.axis).norm_squared()) {
            // Every cylindrical boundary form contains axis . (q x dq).
            // A parallel generator makes it zero regardless of its origin.
            Outcome::ProvenCoincident(_) => Ok(Some(std::array::from_fn(|_| Rational::zero()))),
            Outcome::Refused(error) => Err(error),
            _ => Ok(None),
        };
    }
    let Surface::Cone(cone) = surface else {
        unreachable!()
    };
    let dot = dir.dot(&cone.axis);
    let equation =
        dir.cross(&cone.axis).norm_squared() - (&cone.slope * &cone.slope) * (&dot * &dot);
    match dec.sign(&equation) {
        Outcome::ProvenCoincident(_) => {}
        Outcome::Proven(_) => return Ok(None),
        Outcome::Refused(e) => return Err(e),
        Outcome::NotExact(n) => return Err(Refusal::from(n)),
    }
    let cross = origin.minus(&cone.apex).cross(&dir);
    match dec.sign(&cross.norm_squared()) {
        Outcome::ProvenCoincident(_) => {}
        Outcome::Proven(_) => return Ok(None),
        Outcome::Refused(e) => return Err(e),
        Outcome::NotExact(n) => return Err(Refusal::from(n)),
    }
    // Along a generator q x dq = 0. Every cone boundary form has that
    // factor, so its integral is exactly zero, including an apex endpoint.
    // Evaluating the removable 1/z coordinate singularity loses this proof.
    Ok(Some(std::array::from_fn(|_| Rational::zero())))
}

#[cfg(test)]
mod refinement_tests {
    use super::*;

    #[test]
    fn a_mixed_band_meets_a_width_below_the_binary64_floor() {
        let poly = |terms: &[([u32; 2], Rational)]| {
            catallax_numbers::RealPoly::from_terms(
                2,
                terms
                    .iter()
                    .map(|(power, value)| (power.to_vec(), Real::from_rational(value.clone())))
                    .collect(),
            )
        };
        let int = Rational::from_i64;
        let mut marginals = crate::rational_patch::Marginals::default();
        let square = poly(&[([0, 0], int(4)), ([1, 0], int(4)), ([2, 0], int(1))]);
        let weight = poly(&[([0, 0], int(2)), ([0, 1], int(1))]);
        assert!(marginals.add_area(&weight, &square, true));
        let square = poly(&[([0, 0], Rational::one().mul_pow2(-36))]);
        let weight = poly(&[([0, 0], int(3)), ([0, 1], int(4))]);
        assert!(marginals.add_area(&weight, &square, false));
        let prepared = marginals
            .finish()
            .into_iter()
            .map(Prepared::RationalPatch)
            .collect();
        let accuracy = Accuracy {
            relative: Rational::zero(),
            absolute: Rational::parse("1e-17").unwrap(),
        };
        let mut traces = TraceCache::new();
        traces.fitted_patches = true;
        let mut dec = Decider::default();
        let max_work = dec.policy().max_work;
        let exact = std::array::from_fn(|_| Rational::zero());
        let (answer, work) = catallax_numbers::with_operation_budget(2_000_000, || {
            refine(
                prepared,
                &RPoint3::origin(),
                &accuracy,
                Property::Area,
                &exact,
                &[0],
                max_work,
                &mut traces,
                &mut dec,
            )
        });
        let answer = answer.unwrap_or_else(|error| panic!("{work:?}: {error:?}"));
        assert!(!work.exhausted, "{work:?}");
        let area = &answer.value[0];
        let expected = Rational::from_ratio(64, 225).unwrap()
            + Rational::from_ratio(3, 25).unwrap().mul_pow2(-18);
        assert!(area.lo <= expected && expected <= area.hi, "{area:?}");
        assert!(accuracy.reached(area), "{area:?}");
    }

    #[test]
    fn the_ball_integrator_starts_no_coarser_than_the_other_faces() {
        let dec = Decider::default();
        let work = Work::new(dec.policy(), 64, 1_000, &dec).unwrap();
        for (general, walls, expected) in [(3, [0, 0], 3), (0, [2, 1], 2), (0, [1, 2], 2)] {
            let (mut depth, mut tensor_depth) = (general, walls);
            let next = next_grouped(&work, 0., true, false, &mut depth, &mut tensor_depth);
            assert_eq!((next, depth, tensor_depth), (Next::Ball, expected, walls));
        }
    }
}
