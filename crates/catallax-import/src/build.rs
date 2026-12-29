//! Topology construction from recognised faces.
//!
//! Every built edge lies exactly on both faces and every vertex on its edges.
//! There is one order for every solid, however its file was opened: built as
//! written; then on its own surfaces, where those already fit together; then with
//! all of them fitted to each other ([`fit`]). An edge or corner that no number
//! gives is placed where its faces meet ([`derived`]). A solid with a spline
//! takes a bounded incidence repair instead.
//! Vertices join by exact coordinate equality and straight edges by their two
//! joined vertices. Nothing joins by proximity.

use std::collections::BTreeMap;
use std::time::Instant;

use catallax_numbers::{Fact, FactKind, FactOrigin, MarkLog, Rational};
use catallax_recipe::{Origin, Role, StepId};
use catallax_shapes::{
    Circle, Cone, Curve as GeomCurve, CurveId, Cylinder, Ellipse, GeomKey, IntersectionCurve, Line,
    Meet, MeetOf, Plane, Point3, PointDef, Position, RPoint3, RVector3, Sphere,
    Surface as GeomSurface, SurfaceId, Torus, TorusSheet, Vector3,
};
use catallax_topology::{
    Body, BodyId, BodyKind, Coedge, Edge, EdgeId, Face, Loop, Lump, LumpId, Model, Sense, Shell,
    Vertex, VertexId,
};

use crate::exact::{cross, dot, is_zero, sub, unit};
use crate::{
    Curve, Face as StepFace, FaceTolerance, ImportRefusal, OrientedEdge, Placement, Solid,
    StepFile, Surface, SurfaceModel, Vec3,
};

pub(crate) mod derived;
pub(crate) mod fit;
mod voids;

pub(crate) use fit::turn as exact_turn;

/// What each way of building a solid that does not build as written may spend.
const FIT_WORK: u64 = 200_000_000;

#[derive(Debug)]
pub(crate) struct BuildRefusal {
    pub error: Box<ImportRefusal>,
    pub face: Option<Box<str>>,
    /// The shell's faces built in the candidate model, but its closure declaration failed.
    pub sheet_boundary: Option<LumpId>,
}

impl From<ImportRefusal> for BuildRefusal {
    fn from(error: ImportRefusal) -> Self {
        Self {
            error: Box::new(error),
            face: None,
            sheet_boundary: None,
        }
    }
}

impl BuildRefusal {
    pub(crate) fn at_face(error: ImportRefusal, face: &StepFace) -> Self {
        Self {
            face: (matches!(error, ImportRefusal::NotSolid { .. })
                || matches!(&error, ImportRefusal::Unsupported { entity, .. } if entity == &face.name))
                .then(|| face.name.as_str().into()),
            error: Box::new(error),
            sheet_boundary: None,
        }
    }
}

fn not_solid(detail: impl Into<String>) -> ImportRefusal {
    ImportRefusal::NotSolid {
        detail: detail.into(),
    }
}

fn unsupported(entity: &str, type_name: &str) -> ImportRefusal {
    ImportRefusal::Unsupported {
        entity: entity.to_string(),
        type_name: type_name.to_string(),
    }
}

fn point(p: &Vec3) -> Point3 {
    RPoint3::new(p[0].clone(), p[1].clone(), p[2].clone()).to_real()
}

fn vector(v: &Vec3) -> Vector3 {
    RVector3::new(v[0].clone(), v[1].clone(), v[2].clone()).to_real()
}

/// Builds each solid and surface model into its own typed body.
/// Faces carry the origin `{step, imported: {key: "#n"}}` when `step` is given.
pub fn build_file(
    model: &mut Model,
    file: &StepFile,
    step: Option<&StepId>,
) -> Result<Vec<BodyId>, ImportRefusal> {
    build_file_with_joined_loops(model, file, step, None, &[])
        .map(|bodies| bodies.into_iter().map(|built| built.body).collect())
        .map_err(|failure| *failure.error)
}

pub(crate) struct BuiltBody {
    pub body: BodyId,
    /// The faces it was built from, where they are not the file's own.
    pub faces: Option<Vec<StepFace>>,
    /// How far the fit moved each face.
    pub moved: Vec<FaceTolerance>,
}

impl From<BodyId> for BuiltBody {
    fn from(body: BodyId) -> Self {
        Self {
            body,
            faces: None,
            moved: Vec::new(),
        }
    }
}

pub(crate) fn build_file_with_joined_loops(
    model: &mut Model,
    file: &StepFile,
    step: Option<&StepId>,
    deadline: Option<Instant>,
    joined_faces: &[&str],
) -> Result<Vec<BuiltBody>, BuildRefusal> {
    build_file_labelled(model, file, step, deadline, joined_faces, &BTreeMap::new())
}

/// [`build_file_with_joined_loops`] that gives each body the marks its name
/// is mapped to, such as a derived body's record of what moved. A body that is
/// not named keeps an empty log.
pub(crate) fn build_file_labelled(
    model: &mut Model,
    file: &StepFile,
    step: Option<&StepId>,
    deadline: Option<Instant>,
    joined_faces: &[&str],
    labels: &BTreeMap<String, MarkLog>,
) -> Result<Vec<BuiltBody>, BuildRefusal> {
    let none = MarkLog::new();
    let label = |name: &str| labels.get(name).unwrap_or(&none);
    let mut bodies = file
        .solids
        .iter()
        .map(|solid| {
            build_solid_with_repair(
                model,
                solid,
                step,
                deadline,
                joined_faces,
                label(&solid.name),
            )
        })
        .collect::<Result<Vec<_>, _>>()?;
    for surface in &file.surface_models {
        bodies.push(
            build_surface_model_with_deadline(
                model,
                surface,
                step,
                deadline,
                label(&surface.name),
            )?
            .into(),
        );
    }
    Ok(bodies)
}

/// Builds surface shells without asserting an enclosed material region.
pub fn build_surface_model(
    model: &mut Model,
    source: &SurfaceModel,
    step: Option<&StepId>,
) -> Result<BodyId, ImportRefusal> {
    build_surface_model_with_deadline(model, source, step, None, &MarkLog::new())
        .map_err(|failure| *failure.error)
}

fn build_surface_model_with_deadline(
    model: &mut Model,
    source: &SurfaceModel,
    step: Option<&StepId>,
    deadline: Option<Instant>,
    marks: &MarkLog,
) -> Result<BodyId, BuildRefusal> {
    let mut lumps = Vec::new();
    for shell in &source.shells {
        let faces = build_source_faces(model, &shell.name, &shell.faces, step, deadline)?;
        let shell_id = model.add_shell(Shell { faces });
        let lump = model.add_lump(Lump {
            shells: vec![shell_id],
        });
        if shell.closed {
            let mut uses = BTreeMap::<EdgeId, usize>::new();
            for face in &model.shell(shell_id).faces {
                for boundary in &model.face(*face).loops {
                    if let Loop::Coedges(coedges) = model.loop_(*boundary) {
                        for coedge in coedges {
                            *uses.entry(model.coedge(*coedge).edge).or_default() += 1;
                        }
                    }
                }
            }
            if uses.values().any(|count| *count != 2) {
                return Err(BuildRefusal {
                    error: Box::new(not_solid(format!(
                        "declared closed surface shell {} has boundary edges",
                        shell.name
                    ))),
                    face: None,
                    sheet_boundary: Some(lump),
                });
            }
        }
        lumps.push(lump);
    }
    finish_surface_model(model, source, lumps, marks)
}

pub(crate) fn finish_surface_model(
    model: &mut Model,
    source: &SurfaceModel,
    lumps: Vec<LumpId>,
    marks: &MarkLog,
) -> Result<BodyId, BuildRefusal> {
    let body = model.add_body(Body {
        kind: BodyKind::Surface,
        lumps,
        wires: Vec::new(),
        marks: marks.clone(),
    });
    if let Some(fault) = model.check(body).first() {
        return Err(not_solid(format!(
            "{} in surface model {}: {}",
            fault.code, source.name, fault.detail
        ))
        .into());
    }
    Ok(body)
}

/// Builds one solid into `model` and checks its topology.
pub fn build_solid(
    model: &mut Model,
    solid: &Solid,
    step: Option<&StepId>,
) -> Result<BodyId, ImportRefusal> {
    build_solid_measured(model, solid, step).map(|built| built.body)
}

/// [`build_solid`] with the faces it was built from and how far they moved.
pub(crate) fn build_solid_measured(
    model: &mut Model,
    solid: &Solid,
    step: Option<&StepId>,
) -> Result<BuiltBody, ImportRefusal> {
    build_solid_with_repair(model, solid, step, None, &[], &MarkLog::new())
        .map_err(|failure| *failure.error)
}

/// [`build_solid`] that stops at `deadline`.
pub(crate) fn build_solid_until(
    model: &mut Model,
    solid: &Solid,
    deadline: Option<Instant>,
) -> Result<BodyId, ImportRefusal> {
    build_solid_with_repair(model, solid, None, deadline, &[], &MarkLog::new())
        .map(|built| built.body)
        .map_err(|failure| *failure.error)
}

fn build_solid_with_repair(
    model: &mut Model,
    solid: &Solid,
    step: Option<&StepId>,
    deadline: Option<Instant>,
    joined_faces: &[&str],
    marks: &MarkLog,
) -> Result<BuiltBody, BuildRefusal> {
    if solid.unsure.is_none() {
        return build_solid_as_marked(model, solid, step, deadline, joined_faces, marks);
    }
    // It has no exact form whatever comes out. A fault that the build meets, such as faces
    // that cross, says more of the file than the doubt that came of it.
    let scratch = &mut model.clone();
    build_solid_as_marked(scratch, solid, step, deadline, joined_faces, marks)?;
    Err(crate::recognize::sure(solid.unsure.as_ref())
        .expect_err("an unsure side refuses")
        .into())
}

fn build_solid_as_marked(
    model: &mut Model,
    solid: &Solid,
    step: Option<&StepId>,
    deadline: Option<Instant>,
    joined_faces: &[&str],
    marks: &MarkLog,
) -> Result<BuiltBody, BuildRefusal> {
    if !has_spline(solid) {
        return build_solid_fitted(model, solid, step, deadline, marks);
    }
    let original = model.clone();
    let result = build_solid_exact(model, solid, step, marks, deadline);
    let failure = match result {
        Ok(body) => return Ok(body.into()),
        Err(failure) => failure,
    };
    if crate::incidence::target(&failure.error).is_none() {
        return Err(failure);
    }
    *model = original.clone();
    let with_face = |error| BuildRefusal {
        error: Box::new(error),
        face: failure.face.clone(),
        sheet_boundary: None,
    };
    let gap = Box::new(
        crate::incidence::measure_solid(solid, &failure.error, deadline).map_err(with_face)?,
    );
    let cap = crate::gap::auto_cap();
    if Rational::parse(&gap.distance_lower_mm).expect("measured decimal") > cap {
        return Err(with_face(ImportRefusal::IncidenceGap {
            gap,
            reason: "the proven source gap exceeds the 10 um import cap".into(),
            next_refusal: None,
        }));
    }
    let prepared = crate::incidence_repair::prepare(solid, &gap, deadline, joined_faces).map_err(
        |reason| {
            if catallax_numbers::current_operation_work().exhausted {
                ImportRefusal::ResourceLimit.into()
            } else {
                with_face(ImportRefusal::IncidenceGap {
                    gap: gap.clone(),
                    reason,
                    next_refusal: None,
                })
            }
        },
    )?;
    let mut combined = marks.clone();
    combined.extend(&prepared.marks);
    match build_solid_exact(model, &prepared.solid, step, &combined, deadline) {
        Ok(body) => Ok(BuiltBody {
            body,
            faces: Some(prepared.solid.faces),
            moved: Vec::new(),
        }),
        Err(next) => {
            *model = original;
            if catallax_numbers::current_operation_work().exhausted {
                return Err(ImportRefusal::ResourceLimit.into());
            }
            Err(with_face(ImportRefusal::IncidenceGap {
                gap,
                reason: "the bounded exact derivative failed its solid certificate".into(),
                next_refusal: Some(next.error),
            }))
        }
    }
}

/// A solid without splines: as it is written, or fitted, or with only its edges
/// and corners placed. A refusal is always the written solid's own.
fn build_solid_fitted(
    model: &mut Model,
    solid: &Solid,
    step: Option<&StepId>,
    deadline: Option<Instant>,
    marks: &MarkLog,
) -> Result<BuiltBody, BuildRefusal> {
    if let Some(refusal) = crate::intersect::refused(solid) {
        return Err(refusal);
    }
    let original = model.clone();
    let written = solid;
    // An edge off its face refuses the solid whatever its face pairs do, and
    // costs little to find. The proofs of near-tangent pairs can cost it all.
    let refusal = match check_incidence(solid)
        .and_then(|()| build_solid_exact(model, solid, step, marks, deadline))
    {
        Ok(body) => return Ok(body.into()),
        Err(refusal) => refusal,
    };
    *model = original.clone();
    if catallax_numbers::current_operation_work().exhausted {
        return Err(refusal);
    }
    let read = read_for_build(solid);
    let solid = read.as_ref().unwrap_or(solid);
    // Surfaces that stand as written in plain numbers are what someone drew, and
    // none of them moves. Rounded ones are fitted first even where they stand: a
    // flat that is 1e-16 off upright becomes upright. Placing alone would keep the
    // trace, and an upright cut would then meet the flat in an ellipse longer than
    // any number can say.
    let stands = fit::stands(&solid.faces);
    let fit_first = !stands || !fit::plain(&solid.faces);
    for fitted in [fit_first, !fit_first] {
        if (fitted || stands)
            && let Some(built) =
                build_fitted(model, &original, solid, fitted, step, deadline, marks)
        {
            return Ok(built);
        }
    }
    crate::intersect::refuse(written, &refusal);
    Err(refusal)
}

/// The solid with its edges and corners placed where its faces meet, once its
/// surfaces are fitted to each other if `fitted`. `None` when it does not build,
/// and then `model` is as it was.
fn build_fitted(
    model: &mut Model,
    original: &Model,
    solid: &Solid,
    fitted: bool,
    step: Option<&StepId>,
    deadline: Option<Instant>,
    marks: &MarkLog,
) -> Option<BuiltBody> {
    let built = catallax_numbers::capped_attempt(|| {
        catallax_numbers::cap_attempt(FIT_WORK);
        let mut dec = catallax_numbers::Decider::default();
        dec.set_deadline(crate::request::or_import(deadline));
        let fit = if fitted {
            fit::fit(solid, &mut dec)?
        } else {
            None
        };
        let moved = fit.map(|fit| {
            let solid = Solid {
                name: solid.name.clone(),
                faces: fit.faces,
                voids: solid.voids.clone(),
                unsure: solid.unsure.clone(),
            };
            (solid, fit.moved)
        });
        let solid = moved.as_ref().map_or(solid, |(solid, _)| solid);
        let _placed = derived::place(&solid.faces, &mut dec)?
            .map(|placed| derived::keep(&solid.faces, placed));
        let body = build_solid_exact(model, solid, step, marks, deadline)
            .map_err(|refusal| not_fitted(&refusal))?;
        dec.check_deadline()?;
        let (faces, moved) = match moved {
            Some((solid, moved)) => (Some(solid.faces), moved),
            None => (None, Vec::new()),
        };
        Ok(BuiltBody { body, faces, moved })
    });
    if built.is_err() {
        *model = original.clone();
    }
    built.ok()
}

fn not_fitted(refusal: &BuildRefusal) -> catallax_numbers::Refusal {
    catallax_numbers::Refusal::new(
        "import.not-fitted",
        format!("the fitted solid does not build: {:?}", refusal.error),
    )
}

/// A solid with each carrier its file spells in another way read the way an
/// exact build takes it, such as a hyperbola or a ring that touches itself.
/// `None` when it has none, or when one has no such reading.
fn read_for_build(solid: &Solid) -> Option<Solid> {
    let dec = &crate::request::decider();
    let mut read = solid.clone();
    let mut changed = false;
    for face in &mut read.faces {
        for edge in face.loops.iter_mut().flat_map(|bound| &mut bound.edges) {
            if let Curve::Retained(source) = &edge.curve {
                edge.curve = source.built_curve(dec).ok()?;
                changed = true;
            }
        }
        if let Surface::Retained(source) = &face.surface {
            let (surface, opposite) = source.built_surface(&face.loops, dec).ok()?;
            face.surface = surface;
            face.same_sense = face.same_sense != opposite;
            changed = true;
        }
    }
    changed.then_some(read)
}

fn has_spline(solid: &Solid) -> bool {
    has_spline_faces(&solid.faces)
}

fn has_spline_faces(faces: &[StepFace]) -> bool {
    faces.iter().any(|face| {
        matches!(face.surface, Surface::BSpline(_))
            || face
                .loops
                .iter()
                .flat_map(|bound| &bound.edges)
                .any(|edge| matches!(edge.curve, Curve::BSpline(_)))
    })
}

fn build_solid_exact(
    model: &mut Model,
    solid: &Solid,
    step: Option<&StepId>,
    marks: &MarkLog,
    deadline: Option<Instant>,
) -> Result<BodyId, BuildRefusal> {
    if !solid.voids.is_empty() {
        voids::check(solid, deadline)?;
    }
    let mut faces =
        build_source_faces(model, &solid.name, &solid.faces, step, deadline)?.into_iter();
    let shells = solid
        .shells()
        .map(|shell| {
            model.add_shell(Shell {
                faces: faces.by_ref().take(shell.len()).collect(),
            })
        })
        .collect();
    let lump = model.add_lump(Lump { shells });
    let body = model.add_body(Body {
        kind: BodyKind::Solid,
        lumps: vec![lump],
        wires: Vec::new(),
        marks: marks.clone(),
    });
    if let Some(fault) = model.check(body).first() {
        return Err(not_solid(format!(
            "{} in {}: {}",
            fault.code, solid.name, fault.detail
        ))
        .into());
    }
    Ok(body)
}

fn build_source_faces(
    model: &mut Model,
    name: &str,
    source: &[StepFace],
    step: Option<&StepId>,
    deadline: Option<Instant>,
) -> Result<Vec<catallax_topology::FaceId>, BuildRefusal> {
    let has_spline = has_spline_faces(source);
    if !has_spline {
        crate::intersect::check_faces_with_deadline(name, source, None, deadline)?;
    }
    let mut b = Builder::for_solid(model, false, source, deadline);
    let mut faces = Vec::new();
    for face in source {
        let origins = step
            .map(|step| {
                vec![Origin {
                    step: step.clone(),
                    role: Role::Imported {
                        key: face.name.clone(),
                    },
                }]
            })
            .unwrap_or_default();
        faces.push(b.face(face, origins)?);
    }
    if has_spline {
        crate::intersect::check_faces_with_deadline(
            name,
            source,
            Some(crate::curved::Scratch {
                model: model.clone(),
                faces: faces.clone(),
            }),
            deadline,
        )?;
    }
    Ok(faces)
}

/// Whether every line and circle of an analytic solid lies on its faces and
/// ends on its vertices: what the builder asks of each edge, asked before the
/// costly face-pair proofs. Seams are left out, as the builder leaves them out.
fn check_incidence(solid: &Solid) -> Result<(), BuildRefusal> {
    for face in &solid.faces {
        for bound in &face.loops {
            // A bound that does not close is the builder's to refuse.
            let Ok(chains) = chains(&face.name, bound.orientation, &bound.edges) else {
                continue;
            };
            for (edge, _) in chains.into_iter().flatten() {
                if !matches!(edge.curve, Curve::Line(..) | Curve::Circle(..)) {
                    continue;
                }
                if let Err(error @ ImportRefusal::NotSolid { .. }) = check_on_surface(face, edge) {
                    return Err(BuildRefusal::at_face(error, face));
                }
                check_on_curve(edge, |_| false)
                    .map_err(|error| BuildRefusal::at_face(error, face))?;
            }
        }
    }
    Ok(())
}

type Joined = (EdgeId, [Option<VertexId>; 2]);

struct Builder<'a> {
    model: &'a mut Model,
    /// Analytic query geometry skips incidence checks. Spline geometry still
    /// needs its support, finite-edge and boundary certificates.
    scratch: bool,
    dec: catallax_numbers::Decider,
    vertices: BTreeMap<Vec3, VertexId>,
    edges: BTreeMap<String, Joined>,
    /// Straight edges by their joined vertex pair, lower id first.
    segments: BTreeMap<(VertexId, VertexId), Joined>,
    /// Corners and edges placed where the faces meet.
    derived: Option<std::rc::Rc<derived::Derived>>,
    /// Faces whose carriers already stand in the model, by name.
    placed: BTreeMap<String, SurfaceId>,
}

/// One use of an edge in a loop, before seams are removed.
struct Use {
    edge: String,
    forward: bool,
}

impl<'a> Builder<'a> {
    fn with_deadline(model: &'a mut Model, scratch: bool, deadline: Option<Instant>) -> Self {
        let mut dec = catallax_numbers::Decider::default();
        dec.set_deadline(crate::request::or_import(deadline));
        Self {
            model,
            scratch,
            dec,
            vertices: BTreeMap::new(),
            edges: BTreeMap::new(),
            segments: BTreeMap::new(),
            derived: None,
            placed: BTreeMap::new(),
        }
    }

    /// A builder for one solid's faces, with any rounded incidence rebuilt.
    fn for_solid(
        model: &'a mut Model,
        scratch: bool,
        faces: &[StepFace],
        deadline: Option<Instant>,
    ) -> Self {
        let mut builder = Self::with_deadline(model, scratch, deadline);
        builder.derived = derived::for_faces(faces);
        builder
    }
}

/// Builds the faces of a solid into a scratch model for geometric queries only.
/// Analytic geometry skips incidence checks. Spline geometry retains its
/// admission and incidence checks. No body is built.
pub(crate) fn scratch_faces(
    model: &mut Model,
    faces: &[StepFace],
    deadline: Option<Instant>,
) -> Result<Vec<catallax_topology::FaceId>, BuildRefusal> {
    let mut b = Builder::for_solid(model, true, faces, deadline);
    faces.iter().map(|f| b.face(f, Vec::new())).collect()
}

impl Builder<'_> {
    fn vertex(&mut self, p: &Vec3) -> VertexId {
        if let Some(v) = self.vertices.get(p) {
            return *v;
        }
        let exact = self
            .derived
            .as_ref()
            .and_then(|derived| derived.points.get(p))
            .cloned()
            .unwrap_or_else(|| point(p));
        let id = self.model.geom_mut().add_point(PointDef::Explicit(exact));
        let v = self.model.add_vertex(Vertex {
            point: id,
            tolerance: None,
        });
        self.vertices.insert(p.clone(), v);
        v
    }

    /// The carrier of a face that a section names, placed once.
    fn carrier(&mut self, face: &str, derived: &derived::Derived) -> SurfaceId {
        if let Some(id) = self.placed.get(face) {
            return *id;
        }
        let carrier = derived.surfaces[face].clone();
        let id = self.model.geom_mut().add_surface(carrier);
        self.placed.insert(face.to_owned(), id);
        id
    }

    fn fact(&mut self, a: GeomKey, b: GeomKey) {
        self.model.geom_mut().record_fact(Fact {
            kind: FactKind::Incident,
            a,
            b,
            at: None,
            origin: FactOrigin::Construction("import.step"),
        });
    }

    fn surface(&mut self, face: &StepFace) -> Result<GeomSurface, ImportRefusal> {
        Ok(match &face.surface {
            Surface::Retained(source) => return Err(source.admission_refusal()),
            Surface::Plane(p) => GeomSurface::Plane(Plane {
                origin: point(&p.origin),
                normal: vector(&p.axis),
                ref_dir: vector(&p.ref_dir),
            }),
            Surface::Cylinder(p, r) => GeomSurface::Cylinder(Cylinder {
                origin: point(&p.origin),
                axis: vector(&p.axis),
                radius_sq: (r * r).into(),
                ref_dir: vector(&p.ref_dir),
            }),
            Surface::Cone45(p, r) => {
                let axis = unit(&p.axis).ok_or_else(|| {
                    unsupported(&face.name, "CONICAL_SURFACE (axis length is not rational)")
                })?;
                let apex: Vec3 = std::array::from_fn(|i| &p.origin[i] - &(&axis[i] * r));
                GeomSurface::Cone(Cone {
                    apex: point(&apex),
                    axis: vector(&axis),
                    slope: Rational::one().into(),
                    ref_dir: vector(&p.ref_dir),
                })
            }
            Surface::Cone(..) => {
                let cone = crate::cone::rim_cone(face)?.expect("conical face");
                let p = match &face.surface {
                    Surface::Cone(p, ..) => p,
                    _ => unreachable!(),
                };
                GeomSurface::Cone(Cone {
                    apex: point(&cone.apex),
                    axis: vector(&cone.axis),
                    slope: cone.physical_slope(),
                    ref_dir: vector(&p.ref_dir),
                })
            }
            Surface::Sphere(p, r) => GeomSurface::Sphere(Sphere {
                center: point(&p.origin),
                radius: r.clone().into(),
                axis: vector(&p.axis),
                ref_dir: vector(&p.ref_dir),
            }),
            Surface::Torus(p, major, minor) => GeomSurface::Torus(Torus {
                center: point(&p.origin),
                axis: vector(&p.axis),
                major: major.clone().into(),
                minor: minor.clone().into(),
                ref_dir: vector(&p.ref_dir),
            }),
            Surface::TorusSheet(p, major, minor) => GeomSurface::TorusSheet(TorusSheet {
                center: point(&p.origin),
                axis: vector(&p.axis),
                major: major.clone().into(),
                minor: minor.clone().into(),
                ref_dir: vector(&p.ref_dir),
            }),
            Surface::BSpline(source) => crate::spline_build::surface(face, source, &mut self.dec)?,
        })
    }

    fn edge(
        &mut self,
        e: &OrientedEdge,
    ) -> Result<(EdgeId, [Option<VertexId>; 2], bool), ImportRefusal> {
        // Returns the edge, its ends, and whether this entity runs against it.
        let (start, end) = (self.vertex(&e.start.point), self.vertex(&e.end.point));
        let ring = start == end;
        let sense = if e.curve_same_sense {
            Sense::Same
        } else {
            Sense::Reversed
        };
        let line = matches!(e.curve, Curve::Line(..));
        if ring && line {
            return Err(not_solid(format!(
                "edge {} is a closed straight line",
                e.edge
            )));
        }
        let closed_form = matches!(e.curve, Curve::Circle(..))
            || (self.scratch && matches!(e.curve, Curve::Ellipse(..)))
            || (matches!(e.curve, Curve::Ellipse(..))
                && self
                    .derived
                    .as_ref()
                    .is_some_and(|derived| derived.replaces(&e.edge)));
        if ring && !closed_form {
            return Err(unsupported(
                &e.edge,
                "EDGE_CURVE (closed edge on a non-circle)",
            ));
        }
        let key = (start.min(end), start.max(end));
        if line {
            if let Some((id, ends)) = self.segments.get(&key) {
                let against = ends[0] != Some(start);
                return Ok((*id, *ends, against));
            }
        } else if let Some((id, ends)) = self.edges.get(&e.edge) {
            return Ok((*id, *ends, false));
        }
        let section = self
            .derived
            .clone()
            .and_then(|derived| Some((derived.sections.get(&e.edge)?.clone(), derived)));
        if let Some((section, derived)) = section {
            let [a, b] = section
                .faces
                .each_ref()
                .map(|face| self.carrier(face, &derived));
            let geom = self.model.geom_mut();
            let witness = geom.add_point(PointDef::Meet(Meet {
                of: MeetOf::Surfaces(vec![a, b]),
                position: Position::Closed(section.witness),
            }));
            let curve = geom.add_curve(GeomCurve::Intersection(IntersectionCurve {
                surfaces: [a, b],
                witness,
            }));
            return Ok(self.placed_edge(e, curve, sense, [start, end], line));
        }
        let curve = match &e.curve {
            Curve::Retained(source) => return Err(source.admission_refusal()),
            Curve::Line(o, d) => GeomCurve::Line(Line {
                origin: point(o),
                dir: vector(d),
            }),
            Curve::Circle(p, r) => GeomCurve::Circle(Circle {
                center: point(&p.origin),
                normal: vector(&p.axis),
                radius_sq: (r * r).into(),
                ref_dir: vector(&p.ref_dir),
            }),
            Curve::Ellipse(p, a, b) if self.scratch => {
                // The longer semi-axis is the major one; a circle is not an ellipse here.
                if a == b {
                    GeomCurve::Circle(Circle {
                        center: point(&p.origin),
                        normal: vector(&p.axis),
                        radius_sq: (a * a).into(),
                        ref_dir: vector(&p.ref_dir),
                    })
                } else {
                    let (major_dir, major, minor) = if a > b {
                        (p.ref_dir.clone(), a, b)
                    } else {
                        (cross(&p.axis, &p.ref_dir), b, a)
                    };
                    GeomCurve::Ellipse(Ellipse {
                        center: point(&p.origin),
                        normal: vector(&p.axis),
                        major_dir: vector(&major_dir),
                        major_sq: (major * major).into(),
                        minor_sq: (minor * minor).into(),
                    })
                }
            }
            // An ellipse rebuilt on its faces' carriers, such as a mitre where
            // two rounds meet, is built; a written one only in scratch.
            Curve::Ellipse(..) => match self
                .derived
                .as_ref()
                .and_then(|derived| derived.curves.get(&e.edge))
            {
                Some(rebuilt) => rebuilt.clone(),
                None => return Err(unsupported(&e.edge, "ELLIPSE")),
            },
            // A cone and a flat meet in a hyperbola that no decimal holds, so a
            // written one is only ever built from its two faces.
            Curve::Hyperbola(..) => return Err(unsupported(&e.edge, "HYPERBOLA")),
            Curve::BSpline(_) => crate::spline_build::curve(e, &mut self.dec)?,
        };
        // A line or ellipse rebuilt on its faces' carriers replaces the
        // rounded one.
        let curve = self
            .derived
            .as_ref()
            .and_then(|derived| derived.curves.get(&e.edge))
            .cloned()
            .unwrap_or(curve);
        let line = matches!(curve, GeomCurve::Line(_));
        if line && let Some((id, ends)) = self.segments.get(&key) {
            return Ok((*id, *ends, ends[0] != Some(start)));
        }
        let curve = self.model.geom_mut().add_curve(curve);
        Ok(self.placed_edge(e, curve, sense, [start, end], line))
    }

    /// Adds an edge on a curve that stands in the model.
    fn placed_edge(
        &mut self,
        e: &OrientedEdge,
        curve: CurveId,
        sense: Sense,
        [start, end]: [VertexId; 2],
        line: bool,
    ) -> (EdgeId, [Option<VertexId>; 2], bool) {
        let ends = if start == end {
            [None, None]
        } else {
            [Some(start), Some(end)]
        };
        let id = self.model.add_edge(Edge {
            curve,
            sense,
            start: ends[0],
            end: ends[1],
            tolerance: None,
        });
        if line {
            self.segments
                .insert((start.min(end), start.max(end)), (id, ends));
        } else {
            self.edges.insert(e.edge.clone(), (id, ends));
        }
        (id, ends, false)
    }

    fn face(
        &mut self,
        face: &StepFace,
        origins: Vec<Origin>,
    ) -> Result<catallax_topology::FaceId, BuildRefusal> {
        let at_face = |error| BuildRefusal::at_face(error, face);
        let rebuilt = self
            .derived
            .clone()
            .filter(|derived| derived.surfaces.contains_key(&face.name));
        let surface = match rebuilt {
            Some(derived) => self.carrier(&face.name, &derived),
            None => {
                let geom = self.surface(face).map_err(at_face)?;
                self.model.geom_mut().add_surface(geom)
            }
        };
        // Spheres and tori are closed. A face on one whose bounds reduce to
        // seams, or to one vertex loop, is the complete surface: no loops.
        let closed = matches!(face.surface, Surface::Sphere(..) | Surface::Torus(..));
        let apex = cone_apex(face).map_err(at_face)?;
        let mut loops = Vec::new();
        let mut points = 0;
        for bound in &face.loops {
            if let Some(v) = &bound.vertex {
                if let Some(apex) = &apex {
                    if v.point != *apex {
                        return Err(at_face(not_solid(format!(
                            "vertex {} of a vertex loop is not the apex of face {}",
                            v.name, face.name
                        ))));
                    }
                    let vertex = self.vertex(&v.point);
                    if !self.scratch {
                        let p = self.model.vertex(vertex).point;
                        self.fact(GeomKey::Point(p), GeomKey::Surface(surface));
                    }
                    loops.push(self.model.add_loop(Loop::Vertex(vertex)));
                    continue;
                }
                if !closed {
                    return Err(at_face(unsupported(
                        &face.name,
                        "VERTEX_LOOP (bound of a face on an open surface)",
                    )));
                }
                if !self.scratch && !on_closed_surface(&face.surface, &v.point) {
                    return Err(at_face(not_solid(format!(
                        "vertex {} of a vertex loop does not lie exactly on face {}",
                        v.name, face.name
                    ))));
                }
                points += 1;
                continue;
            }
            for chain in
                Self::chains(&face.name, bound.orientation, &bound.edges).map_err(at_face)?
            {
                let mut coedges = Vec::new();
                for (e, forward) in chain {
                    let (edge, _, against) = self.edge(e)?;
                    let sense = if forward != against {
                        Sense::Same
                    } else {
                        Sense::Reversed
                    };
                    let data = self.model.edge(edge).clone();
                    let rebuilt_curve = self
                        .derived
                        .as_ref()
                        .is_some_and(|derived| derived.replaces(&e.edge));
                    let spline_surface = matches!(face.surface, Surface::BSpline(_));
                    let spline_edge = matches!(e.curve, Curve::BSpline(_));
                    if !self.scratch || spline_surface || spline_edge {
                        if !spline_surface {
                            let whole_curve = if spline_edge {
                                let incidence = crate::spline_build::on_surface(
                                    self.model.geom().curve(data.curve),
                                    self.model.geom().surface(surface),
                                    e,
                                    &mut self.dec,
                                )
                                .map_err(|error| {
                                    crate::spline_build::refused(
                                        &e.edge,
                                        "EDGE_CURVE",
                                        "curve-surface incidence",
                                        error,
                                    )
                                })?;
                                if incidence == crate::spline_build::Incidence::OffSurface {
                                    return Err(at_face(not_solid(format!(
                                        "spline curve-surface incidence: edge {} does not lie exactly on face {}",
                                        e.edge, face.name
                                    ))));
                                }
                                incidence == crate::spline_build::Incidence::WholeCurve
                            } else {
                                // A rebuilt curve is where this face's carrier
                                // meets its neighbour's, so it lies on both.
                                if !rebuilt_curve {
                                    check_on_surface(face, e).map_err(at_face)?;
                                }
                                true
                            };
                            // Incident facts quantify over the full retained carrier.
                            if whole_curve {
                                self.fact(GeomKey::Curve(data.curve), GeomKey::Surface(surface));
                            }
                        }
                        if !spline_edge && !rebuilt_curve {
                            // A rebuilt end was proved on every curve at it.
                            check_on_curve(e, |p| {
                                self.derived
                                    .as_ref()
                                    .is_some_and(|derived| derived.points.contains_key(p))
                            })?;
                        }
                        for v in [data.start, data.end].into_iter().flatten() {
                            let p = self.model.vertex(v).point;
                            self.fact(GeomKey::Point(p), GeomKey::Curve(data.curve));
                        }
                    }
                    coedges.push(self.model.add_coedge(Coedge { edge, sense }));
                }
                loops.push(self.model.add_loop(Loop::Coedges(coedges)));
            }
        }
        // A pointed cone may close at its apex through a seam instead of a
        // vertex loop: one rim, and a seam ending at the apex.
        if let Some(apex) = &apex
            && loops.len() == 1
            && !face.loops.iter().any(|b| b.vertex.is_some())
            && seam_points(face).contains(apex)
        {
            let vertex = self.vertex(apex);
            if !self.scratch {
                let p = self.model.vertex(vertex).point;
                self.fact(GeomKey::Point(p), GeomKey::Surface(surface));
            }
            loops.push(self.model.add_loop(Loop::Vertex(vertex)));
        }
        if !self.scratch && points > 0 && (points > 1 || !loops.is_empty()) {
            return Err(at_face(unsupported(
                &face.name,
                "VERTEX_LOOP (beside other bounds of the face)",
            )));
        }
        if loops.is_empty() && !self.scratch && !(closed && !face.loops.is_empty()) {
            return Err(at_face(unsupported(
                &face.name,
                "ADVANCED_FACE (no bounds)",
            )));
        }
        if !self.scratch && matches!(face.surface, Surface::TorusSheet(..)) {
            check_off_axis(face).map_err(at_face)?;
        }
        let id = self.model.add_named_face(
            Face {
                surface,
                sense: if face.same_sense {
                    Sense::Same
                } else {
                    Sense::Reversed
                },
                loops,
                tolerance: None,
            },
            origins,
        );
        if matches!(face.surface, Surface::BSpline(_)) {
            let _ = catallax_topology::RationalPatchFace::of_face(self.model, id, &mut self.dec)
                .map_err(|error| {
                    at_face(crate::spline_build::refused(
                        &face.name,
                        "ADVANCED_FACE",
                        "boundary certification",
                        error,
                    ))
                })?;
            let curves: Vec<_> = self
                .model
                .face(id)
                .loops
                .iter()
                .flat_map(|loop_id| match self.model.loop_(*loop_id) {
                    Loop::Coedges(coedges) => coedges
                        .iter()
                        .map(|coedge| self.model.edge(self.model.coedge(*coedge).edge).curve)
                        .collect::<Vec<_>>(),
                    Loop::Vertex(_) => Vec::new(),
                })
                .collect();
            for curve in curves {
                self.fact(GeomKey::Curve(curve), GeomKey::Surface(surface));
            }
        }
        Ok(id)
    }

    /// Splits a bound into closed chains after removing seams, edges used once
    /// each way in the same bound. The orientation flag reverses the bound.
    /// A chain follows its edges' end points, not their places in the bound.
    fn chains<'e>(
        face: &str,
        orientation: bool,
        edges: &'e [OrientedEdge],
    ) -> Result<Vec<Vec<(&'e OrientedEdge, bool)>>, ImportRefusal> {
        let uses: Vec<Use> = edges
            .iter()
            .map(|e| Use {
                edge: e.edge.clone(),
                forward: e.forward,
            })
            .collect();
        let mut kept: Vec<(&OrientedEdge, bool)> = Vec::new();
        for (i, e) in edges.iter().enumerate() {
            let seam = uses
                .iter()
                .enumerate()
                .any(|(j, u)| j != i && u.edge == uses[i].edge && u.forward != uses[i].forward);
            if !seam {
                kept.push((e, e.forward));
            }
        }
        if !orientation {
            kept.reverse();
            for k in &mut kept {
                k.1 = !k.1;
            }
        }
        fn start((e, forward): (&OrientedEdge, bool)) -> &Vec3 {
            if forward {
                &e.start.point
            } else {
                &e.end.point
            }
        }
        fn end((e, forward): (&OrientedEdge, bool)) -> &Vec3 {
            if forward {
                &e.end.point
            } else {
                &e.start.point
            }
        }
        // Without its seams a bound's chains need not be contiguous. A cylinder
        // bound that walks a seam, crosses a hole the seam passes through, walks
        // the seam back and goes round a rim keeps that hole's pieces on both
        // sides of the rim. When the whole bound, seams included, is one cycle in
        // order, each chain follows its own end points. Where several kept edges
        // start at one point, the next one in bound order continues the chain, so
        // contiguous chains come out as before. A bound out of order is left to
        // the contiguous rule, which refuses it for a recorded wire repair.
        let in_order = edges
            .iter()
            .zip(edges.iter().cycle().skip(1))
            .all(|(e, next)| end((e, e.forward)) == start((next, next.forward)));
        if !in_order {
            let mut chains: Vec<Vec<(&OrientedEdge, bool)>> = Vec::new();
            let mut current: Vec<(&OrientedEdge, bool)> = Vec::new();
            for e in kept {
                if let Some(&last) = current.last()
                    && end(last) != start(e)
                {
                    return Err(not_solid(format!(
                        "boundary of face {face} is not a connected cycle at {}",
                        e.0.edge
                    )));
                }
                current.push(e);
                if start(current[0]) == end(e) {
                    chains.push(std::mem::take(&mut current));
                }
            }
            if !current.is_empty() {
                return Err(not_solid(format!("boundary of face {face} does not close")));
            }
            return Ok(chains);
        }
        let mut starting: BTreeMap<&Vec3, Vec<usize>> = BTreeMap::new();
        for (i, &e) in kept.iter().enumerate() {
            starting.entry(start(e)).or_default().push(i);
        }
        let mut used = vec![false; kept.len()];
        let mut chains: Vec<Vec<(&OrientedEdge, bool)>> = Vec::new();
        for first in 0..kept.len() {
            if used[first] {
                continue;
            }
            used[first] = true;
            let mut chain = vec![kept[first]];
            let mut at = first;
            while end(kept[at]) != start(kept[first]) {
                let next = starting.get(end(kept[at])).and_then(|candidates| {
                    let free = || candidates.iter().copied().filter(|&j| !used[j]);
                    free().find(|&j| j > at).or_else(|| free().next())
                });
                let Some(next) = next else {
                    return Err(not_solid(format!(
                        "boundary of face {face} is not a connected cycle at {}",
                        kept[at].0.edge
                    )));
                };
                used[next] = true;
                chain.push(kept[next]);
                at = next;
            }
            chains.push(chain);
        }
        Ok(chains)
    }
}

/// Seam-free closed chains of one bound, for callers outside the builder.
pub(crate) fn chains<'e>(
    face: &str,
    orientation: bool,
    edges: &'e [OrientedEdge],
) -> Result<Vec<Vec<(&'e OrientedEdge, bool)>>, ImportRefusal> {
    Builder::chains(face, orientation, edges)
}

/// End points of the seams of a face: edges used once each way in one bound.
pub(crate) fn seam_points(face: &StepFace) -> Vec<Vec3> {
    let mut out: Vec<Vec3> = Vec::new();
    for bound in &face.loops {
        for (i, e) in bound.edges.iter().enumerate() {
            let seam = bound
                .edges
                .iter()
                .enumerate()
                .any(|(j, u)| j != i && u.edge == e.edge && u.forward != e.forward);
            if seam {
                for p in [&e.start.point, &e.end.point] {
                    if !out.contains(p) {
                        out.push(p.clone());
                    }
                }
            }
        }
    }
    out
}

/// The apex of a conical face, where a vertex loop may bound it.
fn cone_apex(face: &StepFace) -> Result<Option<Vec3>, ImportRefusal> {
    Ok(match &face.surface {
        Surface::Cone45(p, r) => {
            let axis = unit(&p.axis).ok_or_else(|| {
                unsupported(&face.name, "CONICAL_SURFACE (axis length is not rational)")
            })?;
            Some(std::array::from_fn(|i| &p.origin[i] - &(&axis[i] * r)))
        }
        Surface::Cone(..) => crate::cone::rim_cone(face)?.map(|cone| cone.apex),
        _ => None,
    })
}

fn on_plane(origin: &Vec3, normal: &Vec3, p: &Vec3) -> bool {
    dot(&sub(p, origin), normal).is_zero()
}

fn on_axis(placement: &Placement, p: &Vec3) -> bool {
    is_zero(&cross(&sub(p, &placement.origin), &placement.axis))
}

/// Squared axial height of `p` above a torus or sphere placement, and its
/// squared distance from the centre.
fn height_and_distance(placement: &Placement, p: &Vec3) -> (Rational, Rational) {
    let d = sub(p, &placement.origin);
    let along = dot(&d, &placement.axis);
    (
        &(&along * &along) / &dot(&placement.axis, &placement.axis),
        dot(&d, &d),
    )
}

/// Exact test that a point lies on a toroidal surface with major radius `major`
/// and minor radius `minor`: (rho - major)^2 + h^2 = minor^2, squared out.
fn on_torus(placement: &Placement, major: &Rational, minor: &Rational, p: &Vec3) -> bool {
    let (h2, d2) = height_and_distance(placement, p);
    let rho2 = &d2 - &h2;
    let k = &(&(&rho2 + &(major * major)) + &h2) - &(minor * minor);
    k.sign() != catallax_numbers::Sign::Negative
        && &(&Rational::from_i64(4) * &(major * major)) * &rho2 == &k * &k
}

/// Exact test that a point lies on a spherical or toroidal surface.
fn on_closed_surface(surface: &Surface, p: &Vec3) -> bool {
    match surface {
        Surface::Sphere(c, r) => {
            let d = sub(p, &c.origin);
            dot(&d, &d) == r * r
        }
        Surface::Torus(c, major, minor) => on_torus(c, major, minor, p),
        _ => false,
    }
}

/// A self-touching ring's outer part has no smooth surface on the ring's axis,
/// so its face must stay clear of it. The only edges it takes are circles about
/// that axis, and between circles it is clear of the axis only as the band from
/// one to another. With any other number of rims, or with two turned to keep
/// what lies outside them, the face reaches the axis, where the volume would
/// come out wrong.
fn check_off_axis(face: &StepFace) -> Result<(), ImportRefusal> {
    let refused = || {
        unsupported(
            &face.name,
            "ADVANCED_FACE (a ring that touches itself, on a face that reaches its axis)",
        )
    };
    let Surface::TorusSheet(ring, major, _) = &face.surface else {
        return Ok(());
    };
    // Each rim's height along the axis, its radius past the major radius, and
    // whether it runs counterclockwise about the axis.
    let mut rims = Vec::new();
    for bound in &face.loops {
        for chain in Builder::chains(&face.name, bound.orientation, &bound.edges)? {
            let mut rim: Option<(Rational, Rational, bool)> = None;
            for (edge, forward) in chain {
                let Curve::Circle(circle, radius) = &edge.curve else {
                    return Err(refused());
                };
                let turns = dot(&circle.axis, &ring.axis).sign();
                let next = (
                    dot(&sub(&circle.origin, &ring.origin), &ring.axis),
                    radius - major,
                    (turns == catallax_numbers::Sign::Positive)
                        == (forward == edge.curve_same_sense),
                );
                if rim.as_ref().is_some_and(|(.., ccw)| *ccw != next.2) {
                    return Err(refused());
                }
                rim = Some(next);
            }
            rims.extend(rim);
        }
    }
    let [a, b] = &rims[..] else {
        return Err(refused());
    };
    // Lower and upper by the angle round the tube, which runs from below the
    // ring's middle plane, over its outer equator, to above it.
    let side = |rim: &(Rational, Rational, bool)| rim.0.cmp(&Rational::zero());
    let order = side(a).cmp(&side(b)).then_with(|| match side(a) {
        std::cmp::Ordering::Greater => b.1.cmp(&a.1),
        std::cmp::Ordering::Less => a.1.cmp(&b.1),
        std::cmp::Ordering::Equal => std::cmp::Ordering::Equal,
    });
    let (low, high) = match order {
        std::cmp::Ordering::Less => (a, b),
        std::cmp::Ordering::Greater => (b, a),
        std::cmp::Ordering::Equal => return Err(refused()),
    };
    // A face lies to the left of its rim, seen from outside: above a
    // counterclockwise one when it looks away from the tube's centre.
    if low.2 != face.same_sense || high.2 == face.same_sense {
        return Err(refused());
    }
    Ok(())
}

/// Exact test that the edge's curve lies on the face's surface.
fn check_on_surface(face: &StepFace, e: &OrientedEdge) -> Result<(), ImportRefusal> {
    let ok = match (&face.surface, &e.curve) {
        (Surface::Plane(p), Curve::Line(o, d)) => {
            on_plane(&p.origin, &p.axis, o) && dot(d, &p.axis).is_zero()
        }
        (Surface::Plane(p), Curve::Circle(c, _)) => {
            on_plane(&p.origin, &p.axis, &c.origin) && is_zero(&cross(&c.axis, &p.axis))
        }
        (Surface::Cylinder(p, r), Curve::Line(o, d)) => {
            let rel = cross(&sub(o, &p.origin), &p.axis);
            is_zero(&cross(d, &p.axis)) && dot(&rel, &rel) == r * r * dot(&p.axis, &p.axis)
        }
        (Surface::Cylinder(p, r), Curve::Circle(c, cr)) => {
            cr == r && is_zero(&cross(&c.axis, &p.axis)) && on_axis(p, &c.origin)
        }
        (Surface::Cone45(p, r), Curve::Circle(c, cr)) => {
            // Radius equals the signed axial distance from the apex.
            let Some(axis) = unit(&p.axis) else {
                return Err(unsupported(&face.name, "CONICAL_SURFACE"));
            };
            let t = dot(&sub(&c.origin, &p.origin), &axis);
            is_zero(&cross(&c.axis, &p.axis)) && on_axis(p, &c.origin) && *cr == r + &t
        }
        (Surface::Cone(..), Curve::Circle(c, cr)) => {
            // The built cone passes through the face's rims; check exactly.
            let cone = crate::cone::rim_cone(face)?.expect("conical face");
            let h = cone.height(&c.origin);
            is_zero(&cross(&c.axis, &cone.axis))
                && is_zero(&cross(&sub(&c.origin, &cone.apex), &cone.axis))
                && h.sign() == catallax_numbers::Sign::Positive
                && *cr == &cone.slope * &h
        }
        (Surface::Cone(..), Curve::Line(origin, direction)) => {
            let cone = crate::cone::rim_cone(face)?.expect("conical face");
            cone.contains_line(origin, direction)
                && [&e.start.point, &e.end.point]
                    .iter()
                    .all(|p| cone.height(p).sign() != catallax_numbers::Sign::Negative)
        }
        (Surface::Sphere(p, r), Curve::Circle(c, cr)) => {
            // The circle's plane cuts the sphere in a circle about the foot of
            // the centre; its radius closes the right triangle.
            let d = sub(&c.origin, &p.origin);
            is_zero(&cross(&d, &c.axis)) && &dot(&d, &d) + &(cr * cr) == r * r
        }
        (
            Surface::Torus(p, major, minor) | Surface::TorusSheet(p, major, minor),
            Curve::Circle(c, cr),
        ) if is_zero(&cross(&c.axis, &p.axis)) => {
            // A parallel: centred on the axis, at height h, radius major +- sqrt(minor^2 - h^2).
            let (h2, _) = height_and_distance(p, &c.origin);
            let offset = cr - major;
            on_axis(p, &c.origin) && &(&offset * &offset) + &h2 == minor * minor
        }
        (Surface::Torus(p, major, minor), Curve::Circle(c, cr)) => {
            // Besides the parallels a ring holds two kinds of circle. A meridian
            // is centred on the spine circle, in a plane through the axis. A
            // Villarceau circle has the major radius. Its plane goes through
            // the ring's centre and leans by the angle whose sine is
            // minor / major. Its own centre is the minor radius away, where
            // that plane cuts the ring's middle plane.
            let (h2, d2) = height_and_distance(p, &c.origin);
            let lean = dot(&c.axis, &p.axis);
            let norms = &dot(&c.axis, &c.axis) * &dot(&p.axis, &p.axis);
            let level = h2.is_zero() && dot(&c.axis, &sub(&c.origin, &p.origin)).is_zero();
            let meridian = lean.is_zero() && d2 == major * major && cr == minor;
            let villarceau = d2 == minor * minor
                && cr == major
                && &(&lean * &lean) * &(major * major)
                    == &norms * &(&(major * major) - &(minor * minor));
            level && (meridian || villarceau)
        }
        (Surface::TorusSheet(..), Curve::Circle(..)) => false,
        _ => {
            return Err(unsupported(
                &e.edge,
                "EDGE_CURVE (curve and surface pair outside the supported set)",
            ));
        }
    };
    if ok {
        Ok(())
    } else {
        Err(not_solid(format!(
            "edge {} does not lie exactly on face {}",
            e.edge, face.name
        )))
    }
}

/// Exact test that a written point lies on a written line or circle.
fn on_written_curve(curve: &Curve, p: &Vec3) -> bool {
    match curve {
        Curve::Line(o, d) => is_zero(&cross(&sub(p, o), d)),
        Curve::Circle(c, r) => {
            let rel = sub(p, &c.origin);
            dot(&rel, &c.axis).is_zero() && dot(&rel, &rel) == r * r
        }
        Curve::Ellipse(..) | Curve::Hyperbola(..) | Curve::BSpline(_) | Curve::Retained(_) => false,
    }
}

/// Exact test that both ends of the edge lie on its curve, except ends that
/// were rebuilt on their carriers.
fn check_on_curve(e: &OrientedEdge, rebuilt: impl Fn(&Vec3) -> bool) -> Result<(), ImportRefusal> {
    if let Curve::Retained(source) = &e.curve {
        return Err(source.admission_refusal());
    }
    let on = |p: &Vec3| rebuilt(p) || on_written_curve(&e.curve, p);
    if on(&e.start.point) && on(&e.end.point) {
        Ok(())
    } else {
        Err(not_solid(format!(
            "a vertex of edge {} does not lie exactly on its curve",
            e.edge
        )))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A cylinder bound as Catallax's exporter writes it when a recess crosses
    /// the seam: the seam's lower and upper pieces each walked both ways, the
    /// recess split between the two passes and a rim between them.
    #[test]
    fn a_hole_the_seam_crosses_closes_into_its_own_chain() {
        let point = |name: &str, c: [&str; 3]| crate::Vertex {
            name: name.into(),
            point: v(c),
        };
        let [bottom, low, high, top] = [
            point("bottom", ["10", "0", "0"]),
            point("low", ["10", "0", "10"]),
            point("high", ["10", "0", "30"]),
            point("top", ["10", "0", "40"]),
        ];
        let [ll, hl, lr, hr] = [
            point("ll", ["6", "8", "10"]),
            point("hl", ["6", "8", "30"]),
            point("lr", ["6", "-8", "10"]),
            point("hr", ["6", "-8", "30"]),
        ];
        let edge =
            |name: &str, start: &crate::Vertex, end: &crate::Vertex, forward: bool| OrientedEdge {
                edge: name.into(),
                start: start.clone(),
                end: end.clone(),
                curve_same_sense: true,
                curve: Curve::Line(start.point.clone(), sub(&end.point, &start.point)),
                forward,
            };
        let bound = [
            edge("top-rim", &top, &top, false),
            edge("upper-seam", &high, &top, false),
            edge("high-left", &hl, &high, false),
            edge("left", &ll, &hl, false),
            edge("low-left", &ll, &low, true),
            edge("lower-seam", &bottom, &low, false),
            edge("bottom-rim", &bottom, &bottom, true),
            edge("lower-seam", &bottom, &low, true),
            edge("low-right", &low, &lr, true),
            edge("right", &hr, &lr, false),
            edge("high-right", &high, &hr, false),
            edge("upper-seam", &high, &top, true),
        ];
        let names = |chains: Vec<Vec<(&OrientedEdge, bool)>>| {
            chains
                .into_iter()
                .map(|chain| {
                    chain
                        .into_iter()
                        .map(|(e, _)| e.edge.clone())
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>()
        };
        assert_eq!(
            names(chains("cylinder", true, &bound).unwrap()),
            [
                vec!["top-rim"],
                vec![
                    "high-left",
                    "left",
                    "low-left",
                    "low-right",
                    "right",
                    "high-right"
                ],
                vec!["bottom-rim"],
            ]
        );
        // A bound whose kept edges cannot close still refuses.
        let open = [bound[2].clone(), bound[3].clone(), bound[4].clone()];
        assert!(chains("cylinder", true, &open).is_err());
    }

    #[test]
    fn finite_spline_incidence_does_not_certify_the_off_trim_span() {
        use catallax_intersect::{CurveSurface, intersect_curve_surface};
        use catallax_numbers::{Decider, Outcome, Real};
        use catallax_shapes::spline_tools::RationalSplineCurve;

        let mut dec = Decider::default();
        let controls = [v(["0", "0", "0"]), v(["1", "0", "0"]), v(["2", "1", "0"])];
        let geometry = RationalSplineCurve::new(
            1,
            ["0", "0", "1", "2", "2"].map(q).to_vec(),
            controls.to_vec(),
            vec![Rational::one(); 3],
            &dec,
        )
        .unwrap();
        let corners = [
            controls[0].clone(),
            controls[1].clone(),
            v(["1", "0", "1"]),
            v(["0", "0", "1"]),
        ];
        let edges = (0..4)
            .map(|i| {
                let start = corners[i].clone();
                let end = corners[(i + 1) % 4].clone();
                OrientedEdge {
                    edge: format!("edge-{i}"),
                    start: crate::Vertex {
                        name: format!("v-{i}"),
                        point: start.clone(),
                    },
                    end: crate::Vertex {
                        name: format!("v-{}", (i + 1) % 4),
                        point: end.clone(),
                    },
                    curve_same_sense: true,
                    forward: true,
                    curve: if i == 0 {
                        Curve::BSpline(crate::StepSplineCurve {
                            geometry: geometry.clone(),
                            closed: Some(false),
                            self_intersect: Some(false),
                        })
                    } else {
                        Curve::Line(start.clone(), sub(&end, &start))
                    },
                }
            })
            .collect();
        let face = StepFace {
            name: "finite-trim".into(),
            surface: Surface::Plane(placement(
                ["0", "0", "0"],
                ["0", "-1", "0"],
                ["1", "0", "0"],
            )),
            same_sense: true,
            loops: vec![crate::FaceLoop {
                outer: true,
                orientation: true,
                vertex: None,
                edges,
            }],
        };
        let mut model = Model::new();
        let face_id = Builder::with_deadline(&mut model, false, None)
            .face(&face, Vec::new())
            .unwrap();
        let surface = model.face(face_id).surface;
        let Loop::Coedges(coedges) = model.loop_(model.face(face_id).loops[0]) else {
            panic!("edge loop")
        };
        let curve = model.edge(model.coedge(coedges[0]).edge).curve;
        let GeomCurve::BSpline(retained) = model.geom().curve(curve) else {
            panic!("retained spline")
        };
        let off_trim = retained
            .point_at(&Real::from_rational(q("1.5")), &mut dec)
            .unwrap();
        let point = model.geom_mut().add_point(PointDef::Explicit(off_trim));
        assert!(matches!(
            model.geom().side(surface, point, &mut dec),
            Outcome::Proven(_)
        ));
        let query = intersect_curve_surface(model.geom_mut(), curve, surface, &mut dec);
        assert!(
            !matches!(&query, Ok(answer) if answer.is_exact() && matches!(&answer.value, CurveSurface::Contained)),
            "the full retained curve leaves the plane: {query:?}"
        );
        assert!(!model.geom().facts().holds(
            FactKind::Incident,
            GeomKey::Curve(curve),
            GeomKey::Surface(surface)
        ));
        assert!(
            query.is_err(),
            "unsupported full-curve query must refuse: {query:?}"
        );
    }

    fn q(s: &str) -> Rational {
        Rational::parse(s).unwrap()
    }
    fn v(c: [&str; 3]) -> Vec3 {
        c.map(q)
    }
    fn placement(origin: [&str; 3], axis: [&str; 3], ref_dir: [&str; 3]) -> Placement {
        Placement {
            origin: v(origin),
            axis: v(axis),
            ref_dir: v(ref_dir),
        }
    }
    fn circle(
        origin: [&str; 3],
        axis: [&str; 3],
        ref_dir: [&str; 3],
        radius: &str,
    ) -> OrientedEdge {
        let p = placement(origin, axis, ref_dir);
        let start: Vec3 = std::array::from_fn(|i| &p.origin[i] + &(&p.ref_dir[i] * &q(radius)));
        let vertex = crate::Vertex {
            name: "#v".into(),
            point: start,
        };
        OrientedEdge {
            edge: "#e".into(),
            start: vertex.clone(),
            end: vertex,
            curve_same_sense: true,
            curve: Curve::Circle(p, q(radius)),
            forward: true,
        }
    }
    fn on(surface: Surface, edge: &OrientedEdge) -> Option<bool> {
        let face = StepFace {
            name: "#f".into(),
            surface,
            same_sense: true,
            loops: Vec::new(),
        };
        match check_on_surface(&face, edge) {
            Ok(()) => Some(true),
            Err(ImportRefusal::NotSolid { .. }) => Some(false),
            Err(_) => None,
        }
    }

    #[test]
    fn circles_on_spheres_close_the_right_triangle_exactly() {
        // Axis (0,0,2) is not unit; the circle at height 3 has radius 4 on a sphere of 5.
        let sphere = || {
            Surface::Sphere(
                placement(["1", "1", "1"], ["0", "0", "2"], ["1", "0", "0"]),
                q("5"),
            )
        };
        assert_eq!(
            on(
                sphere(),
                &circle(["1", "1", "4"], ["0", "0", "1"], ["1", "0", "0"], "4")
            ),
            Some(true)
        );
        assert_eq!(
            on(
                sphere(),
                &circle(["1", "1", "4"], ["0", "0", "1"], ["1", "0", "0"], "4.001")
            ),
            Some(false)
        );
        // Tilted circle planes through an off-centre foot are off the sphere.
        assert_eq!(
            on(
                sphere(),
                &circle(["1", "4", "1"], ["0", "0", "1"], ["1", "0", "0"], "4")
            ),
            Some(false)
        );
        assert_eq!(
            on(
                sphere(),
                &circle(["1", "4", "1"], ["0", "3", "0"], ["1", "0", "0"], "4")
            ),
            Some(true)
        );
    }

    #[test]
    fn torus_parallels_and_meridians_are_checked_exactly() {
        let torus = || {
            Surface::Torus(
                placement(["0", "0", "0"], ["0", "0", "3"], ["1", "0", "0"]),
                q("5"),
                q("5/2"),
            )
        };
        // Parallels at height 3/2: radius 5 +- 2.
        for (h, radius, ok) in [
            ("3/2", "7", true),
            ("3/2", "3", true),
            ("-3/2", "7", true),
            ("3/2", "7.001", false),
            ("0", "15/2", true),
            ("0", "5/2", true),
        ] {
            assert_eq!(
                on(
                    torus(),
                    &circle(["0", "0", h], ["0", "0", "1"], ["1", "0", "0"], radius)
                ),
                Some(ok),
                "{h} {radius}"
            );
        }
        // A parallel-oriented circle off the axis is not on the torus.
        assert_eq!(
            on(
                torus(),
                &circle(["1", "0", "0"], ["0", "0", "1"], ["1", "0", "0"], "7")
            ),
            Some(false)
        );
        // Meridians: on the spine circle, in a plane through the axis.
        assert_eq!(
            on(
                torus(),
                &circle(["3", "4", "0"], ["-4", "3", "0"], ["3", "4", "0"], "5/2")
            ),
            Some(true)
        );
        assert_eq!(
            on(
                torus(),
                &circle(["3", "4", "0"], ["-4", "3", "0"], ["3", "4", "0"], "2")
            ),
            Some(false)
        );
        assert_eq!(
            on(
                torus(),
                &circle(["3", "4", "1"], ["-4", "3", "0"], ["3", "4", "0"], "5/2")
            ),
            Some(false)
        );
        // Neither a parallel, a meridian nor a slanted circle of the ring.
        assert_eq!(
            on(
                torus(),
                &circle(["3", "4", "0"], ["1", "0", "1"], ["0", "1", "0"], "5/2")
            ),
            Some(false)
        );
        // A flat that touches a 5 by 3 ring at two points meets it in two
        // circles of radius 5, whose centres are 3 either side of its own.
        // The circle of that size and lean about the ring's centre is off it.
        for (y, radius, ok) in [("3", "5", true), ("3", "4", false), ("0", "5", false)] {
            assert_eq!(
                on(
                    Surface::Torus(
                        placement(["0", "0", "0"], ["0", "0", "3"], ["1", "0", "0"]),
                        q("5"),
                        q("3"),
                    ),
                    &circle(["0", y, "0"], ["-3", "0", "4"], ["0", "1", "0"], radius)
                ),
                Some(ok),
                "{y} {radius}"
            );
        }
    }

    #[test]
    fn points_on_closed_surfaces_are_exact() {
        let torus = Surface::Torus(
            placement(["0", "0", "0"], ["0", "0", "1"], ["1", "0", "0"]),
            q("5"),
            q("5/2"),
        );
        assert!(on_closed_surface(&torus, &v(["7", "0", "3/2"])));
        assert!(on_closed_surface(&torus, &v(["0", "-15/2", "0"])));
        assert!(!on_closed_surface(&torus, &v(["0", "0", "0"])));
        assert!(!on_closed_surface(&torus, &v(["5", "0", "0"])));
        let sphere = Surface::Sphere(
            placement(["0", "0", "0"], ["0", "0", "1"], ["1", "0", "0"]),
            q("5"),
        );
        assert!(on_closed_surface(&sphere, &v(["3", "0", "-4"])));
        assert!(!on_closed_surface(&sphere, &v(["3", "0", "4.001"])));
    }
}
