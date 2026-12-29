//! Recognition of supported B-rep geometry as exact source data.
//!
//! Decimal text becomes an exact rational. Lengths are converted to millimetres
//! exactly, directions and angles are not scaled. Anything outside the subset is
//! refused with its entity name and STEP type.

use std::collections::BTreeSet;

use catallax_numbers::{Decider, Rational};
use catallax_shapes::spline_tools::{RationalSplineCurve, RationalSplineSurface};
use catallax_topology::numerical::joined_by_edges;

use crate::geometry_source::rules;
use crate::part21::{Entity, Graph, Param, parse};
use crate::{ImportRefusal, SourceFormat};

#[path = "spline.rs"]
mod spline;
pub(crate) use spline::source_error;
#[path = "swept.rs"]
mod swept;
pub(crate) use swept::{AxialEllipse, Revolution, revolved};

/// Source spline curve. STEP logical flags are declarations, not proof.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct StepSplineCurve {
    /// Exact Euclidean control data and separate positive weights.
    pub geometry: RationalSplineCurve,
    /// Declared closure; `None` is STEP `.U.`.
    pub closed: Option<bool>,
    /// Declared self-intersection; never accepted as a validity certificate.
    pub self_intersect: Option<bool>,
}

/// Source spline surface. Reading it does not certify an imported solid.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct StepSplineSurface {
    /// Exchange format that supplied the carrier.
    pub source_format: SourceFormat,
    /// Exact u-major, v-minor data.
    pub geometry: RationalSplineSurface,
    /// Declared U and V closure, not certified periodic transitions.
    pub closed: [Option<bool>; 2],
    /// Declared self-intersection.
    pub self_intersect: Option<bool>,
}

/// An exact point or vector, in millimetres for points.
pub type Vec3 = [Rational; 3];

/// An exact right-handed placement with its reference direction projected.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct Placement {
    /// Origin.
    pub origin: Vec3,
    /// Axis direction, not normalised.
    pub axis: Vec3,
    /// Projected x direction, perpendicular to the axis and not normalised.
    pub ref_dir: Vec3,
}

/// A supported surface.
#[derive(Clone, PartialEq, Eq, Debug)]
pub enum Surface {
    /// Complete source carrier awaiting an explicit native or numerical mapping.
    Retained(crate::geometry_source::RetainedGeometry),
    /// `PLANE`; the normal is the placement axis.
    Plane(Placement),
    /// `CYLINDRICAL_SURFACE`.
    Cylinder(Placement, Rational),
    /// `CONICAL_SURFACE` with semi-angle exactly 45 degrees (slope 1).
    Cone45(Placement, Rational),
    /// `CONICAL_SURFACE` at any other semi-angle, with its radius at the
    /// placement. The importer builds it through the face's rims; see
    /// [`SemiAngle`].
    Cone(Placement, Rational, SemiAngle),
    /// `SPHERICAL_SURFACE`.
    Sphere(Placement, Rational),
    /// `TOROIDAL_SURFACE` with major and minor radius.
    Torus(Placement, Rational, Rational),
    /// The outer part of a ring that touches or crosses itself: a
    /// `DEGENERATE_TOROIDAL_SURFACE` whose major radius is at most its minor.
    TorusSheet(Placement, Rational, Rational),
    /// Exact finite B-spline source data, without a solid certificate.
    BSpline(StepSplineSurface),
}

/// A cone semi-angle exactly as the file writes it.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct SemiAngle {
    /// The written value.
    pub value: Rational,
    /// Degrees when the representation context of the body's geometry assigns a
    /// degree unit, otherwise radians.
    pub degrees: bool,
    /// The exact radius the cone gains along each length of its axis, where
    /// the fit of its solid has settled it. A file only writes the angle.
    pub slope: Option<Rational>,
}

/// A supported curve.
#[derive(Clone, PartialEq, Eq, Debug)]
pub enum Curve {
    /// Complete source carrier awaiting an explicit native or numerical mapping.
    Retained(crate::geometry_source::RetainedGeometry),
    /// `LINE` through a point along a direction.
    Line(Vec3, Vec3),
    /// `CIRCLE`.
    Circle(Placement, Rational),
    /// `ELLIPSE` with semi-axes along the reference direction and perpendicular to it.
    Ellipse(Placement, Rational, Rational),
    /// `HYPERBOLA`: the branch that opens along the reference direction, with
    /// its semi-axes along that direction and perpendicular to it.
    Hyperbola(Placement, Rational, Rational),
    /// Exact finite B-spline source data.
    BSpline(StepSplineCurve),
}

/// A `VERTEX_POINT`.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct Vertex {
    /// Entity name, such as `"#7"`.
    pub name: String,
    /// Position in millimetres.
    pub point: Vec3,
}

/// An `ORIENTED_EDGE` over an `EDGE_CURVE`.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct OrientedEdge {
    /// Name of the `EDGE_CURVE`.
    pub edge: String,
    /// Start of the `EDGE_CURVE` along its own direction.
    pub start: Vertex,
    /// End of the `EDGE_CURVE` along its own direction.
    pub end: Vertex,
    /// Edge direction against the curve's natural direction.
    pub curve_same_sense: bool,
    /// The curve.
    pub curve: Curve,
    /// Direction of travel in the loop against the `EDGE_CURVE` direction.
    pub forward: bool,
}

/// A face boundary.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct FaceLoop {
    /// True for `FACE_OUTER_BOUND`. A file need not mark the outer bound; see
    /// [`Face::outer_bound`].
    pub outer: bool,
    /// The bound's orientation against its loop.
    pub orientation: bool,
    /// The loop's oriented edges in order. Empty for a `VERTEX_LOOP`.
    pub edges: Vec<OrientedEdge>,
    /// The single vertex of a `VERTEX_LOOP`, which has no edges.
    pub vertex: Option<Vertex>,
}

/// An `ADVANCED_FACE` or `FACE_SURFACE`.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct Face {
    /// Entity name, the recipe face key.
    pub name: String,
    /// The surface.
    pub surface: Surface,
    /// Face normal against the surface normal.
    pub same_sense: bool,
    /// Boundaries in file order.
    pub loops: Vec<FaceLoop>,
}

impl Curve {
    /// The same line or conic run the other way.
    fn reversed(self) -> Self {
        let turned = |mut p: Placement| {
            p.axis = p.axis.map(|c| -c);
            p
        };
        match self {
            Self::Line(origin, direction) => Self::Line(origin, direction.map(|c| -c)),
            Self::Circle(p, r) => Self::Circle(turned(p), r),
            Self::Ellipse(p, a, b) => Self::Ellipse(turned(p), a, b),
            Self::Hyperbola(p, a, b) => Self::Hyperbola(turned(p), a, b),
            kept @ (Self::BSpline(_) | Self::Retained(_)) => kept,
        }
    }
}

impl Face {
    /// Turns the face to look the other way.
    pub(crate) fn reverse(&mut self) {
        self.same_sense = !self.same_sense;
        for bound in &mut self.loops {
            bound.orientation = !bound.orientation;
        }
    }

    /// The index of the face's outer bound. STEP's `FACE_OUTER_BOUND` is
    /// optional, and Catallax's own exporter writes every bound as `FACE_BOUND`.
    /// A face that declares no outer bound and has only one takes that one, as
    /// the exact reader does. On a plane with several undeclared bounds, all
    /// of them closed polygons of lines, the outer bound encloses the largest
    /// area, since every other bound lies inside it. Any other face without a
    /// declaration has no outer bound by this rule.
    pub fn outer_bound(&self) -> Option<usize> {
        if let Some(declared) = self.loops.iter().position(|bound| bound.outer) {
            return Some(declared);
        }
        if self.loops.len() == 1 {
            return Some(0);
        }
        let Surface::Plane(plane) = &self.surface else {
            return None;
        };
        let mut largest: Option<(usize, Rational)> = None;
        let mut tied = false;
        for (index, bound) in self.loops.iter().enumerate() {
            if bound.vertex.is_some()
                || bound.edges.len() < 3
                || !bound
                    .edges
                    .iter()
                    .all(|e| matches!(e.curve, Curve::Line(..)))
            {
                return None;
            }
            let mut twice = [Rational::zero(), Rational::zero(), Rational::zero()];
            for e in &bound.edges {
                let (from, to) = if e.forward {
                    (&e.start.point, &e.end.point)
                } else {
                    (&e.end.point, &e.start.point)
                };
                let step = crate::exact::cross(from, to);
                twice = std::array::from_fn(|i| &twice[i] + &step[i]);
            }
            let area = crate::exact::dot(&twice, &plane.axis).abs();
            match &largest {
                Some((_, most)) if &area == most => tied = true,
                Some((_, most)) if &area < most => {}
                _ => {
                    largest = Some((index, area));
                    tied = false;
                }
            }
        }
        largest.filter(|_| !tied).map(|(index, _)| index)
    }

    /// The bounds with the outer one first and the rest in file order. Every
    /// declared `FACE_OUTER_BOUND` comes first; without one,
    /// [`Face::outer_bound`] chooses.
    pub(crate) fn outer_first(&self) -> Vec<&FaceLoop> {
        let mut bounds: Vec<_> = self.loops.iter().enumerate().collect();
        if self.loops.iter().any(|bound| bound.outer) {
            bounds.sort_by_key(|(_, bound)| !bound.outer);
        } else if let Some(outer) = self.outer_bound() {
            bounds.sort_by_key(|&(index, _)| index != outer);
        }
        bounds.into_iter().map(|(_, bound)| bound).collect()
    }
}

/// How far a shell reaches, as the three sides of the box round its corners, its
/// whole rims and the carriers that no edge bounds.
fn reach(faces: &[Face]) -> f64 {
    let mut bounds = [[f64::INFINITY, f64::NEG_INFINITY]; 3];
    let mut take = |point: &Vec3, by: f64| {
        for (bound, at) in bounds.iter_mut().zip(point) {
            let at = at.to_f64_nearest();
            *bound = [bound[0].min(at - by), bound[1].max(at + by)];
        }
    };
    for face in faces {
        // A whole ball or ring has no rim to say how far it reaches.
        if face.loops.iter().all(|bound| bound.edges.is_empty()) {
            match &face.surface {
                Surface::Sphere(placement, radius) => {
                    take(&placement.origin, radius.to_f64_nearest());
                }
                Surface::Torus(placement, major, minor)
                | Surface::TorusSheet(placement, major, minor) => {
                    take(&placement.origin, (major + minor).to_f64_nearest());
                }
                _ => {}
            }
        }
        for bound in &face.loops {
            bound
                .vertex
                .iter()
                .for_each(|vertex| take(&vertex.point, 0.0));
            for edge in &bound.edges {
                take(&edge.start.point, 0.0);
                take(&edge.end.point, 0.0);
                match &edge.curve {
                    Curve::Circle(placement, radius) if edge.start.name == edge.end.name => {
                        take(&placement.origin, radius.to_f64_nearest());
                    }
                    Curve::Ellipse(placement, major, _) if edge.start.name == edge.end.name => {
                        take(&placement.origin, major.to_f64_nearest());
                    }
                    Curve::BSpline(spline) => {
                        let controls = spline.geometry.controls().iter();
                        controls.for_each(|point| take(point, 0.0));
                    }
                    _ => {}
                }
            }
        }
    }
    bounds.iter().map(|[low, high]| (high - low).max(0.0)).sum()
}

/// One `MANIFOLD_SOLID_BREP` with its closed shell, or a `BREP_WITH_VOIDS`
/// with its outer shell and the shells of its hollows.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct Solid {
    /// Entity name of the solid.
    pub name: String,
    /// Faces of the outer shell in file order, then of each hollow's shell.
    /// Every face looks out of the material.
    pub faces: Vec<Face>,
    /// Where in `faces` each hollow's shell starts. Empty for a solid with one
    /// shell.
    pub voids: Vec<usize>,
    /// A face whose material side nothing tells for sure, if it has one. The solid can be
    /// looked at, and no exact body is built of it.
    pub unsure: Option<crate::geometry_source::UnsureSide>,
}

impl Solid {
    /// Refuses a solid whose faces could bound another one as well, and whose file does not
    /// say which. There is no exact form of it, and nothing to ask about its gaps. Faces
    /// that cross are a reason why nobody can say, so they are named first.
    pub(crate) fn sure(&self, deadline: Option<std::time::Instant>) -> Result<(), ImportRefusal> {
        let Some(side) = &self.unsure else {
            return Ok(());
        };
        let checked =
            crate::intersect::check_faces_with_deadline(&self.name, &self.faces, None, deadline);
        let found = checked.err().map(|failure| *failure.error);
        let first = found.filter(|error| {
            matches!(
                error,
                ImportRefusal::SelfIntersecting { .. } | ImportRefusal::ResourceLimit
            )
        });
        Err(first.unwrap_or_else(|| ImportRefusal::NotSolid {
            detail: format!("face {}: {}", side.face, side.reason),
        }))
    }

    /// A solid of its shells' faces, in any order. The one that reaches farthest
    /// is taken for the outer one and comes first: no hollow can reach farther.
    pub fn of_shells(name: String, shells: impl IntoIterator<Item = Vec<Face>>) -> Self {
        let mut shells: Vec<Vec<Face>> = shells.into_iter().collect();
        if shells.len() > 1 {
            let reach: Vec<f64> = shells.iter().map(|faces| reach(faces)).collect();
            // The first of those that reach as far keeps its place.
            let outer = (0..reach.len()).fold(0, |outer, index| {
                if reach[index] > reach[outer] {
                    index
                } else {
                    outer
                }
            });
            shells[..=outer].rotate_right(1);
        }
        let mut solid = Self {
            name,
            faces: Vec::new(),
            voids: Vec::new(),
            unsure: None,
        };
        for shell in shells {
            if !solid.faces.is_empty() {
                solid.voids.push(solid.faces.len());
            }
            solid.faces.extend(shell);
        }
        solid
    }

    /// A solid of the shells its faces' shared edges join, the outer one first
    /// and the rest in the order of each one's first face.
    pub fn of_faces(name: String, faces: Vec<Face>) -> Self {
        let shells = joined_by_edges(faces.len(), |index| {
            faces[index]
                .loops
                .iter()
                .flat_map(|bound| &bound.edges)
                .map(|edge| edge.edge.as_str())
        });
        let mut faces: Vec<Option<Face>> = faces.into_iter().map(Some).collect();
        Self::of_shells(
            name,
            shells.into_iter().map(|shell| {
                shell
                    .into_iter()
                    .map(|index| faces[index].take().expect("a face is in one shell"))
                    .collect()
            }),
        )
    }

    /// The faces of each shell, the outer one first.
    pub fn shells(&self) -> impl Iterator<Item = &[Face]> {
        let starts = std::iter::once(0).chain(self.voids.iter().copied());
        let ends = self
            .voids
            .iter()
            .copied()
            .chain(std::iter::once(self.faces.len()));
        starts.zip(ends).map(|(start, end)| &self.faces[start..end])
    }
}

/// A shell in a surface model. Closure is a source declaration, not material.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct SurfaceShell {
    /// Entity name of the shell.
    pub name: String,
    /// Whether the source spells this shell as `CLOSED_SHELL`.
    pub closed: bool,
    /// Faces in source order.
    pub faces: Vec<Face>,
}

/// A shell-based surface model, including any closed shells declared as surfaces.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct SurfaceModel {
    /// Entity name of the model.
    pub name: String,
    /// Its open or closed shells, without solid outer/void semantics.
    pub shells: Vec<SurfaceShell>,
}

/// What a file contains, in millimetres.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct StepFile {
    /// Exact millimetres per file length unit.
    pub mm_per_unit: Rational,
    /// The solids in file order.
    pub solids: Vec<Solid>,
    /// Surface models, kept separate from material solids.
    pub surface_models: Vec<SurfaceModel>,
}

impl StepFile {
    /// Every face with its source model key, including surface-only models.
    pub fn named_faces(&self) -> impl Iterator<Item = (&str, &Face)> {
        self.solids
            .iter()
            .flat_map(|solid| {
                solid
                    .faces
                    .iter()
                    .map(move |face| (solid.name.as_str(), face))
            })
            .chain(self.surface_models.iter().flat_map(|surface| {
                surface.shells.iter().flat_map(move |shell| {
                    shell
                        .faces
                        .iter()
                        .map(move |face| (surface.name.as_str(), face))
                })
            }))
    }
}

/// Reads and recognizes a Part 21 file.
pub fn read_step(bytes: &[u8]) -> Result<StepFile, ImportRefusal> {
    read_step_with_decider(bytes, &crate::request::decider())
}

/// Reads exact source geometry using caller-owned cancellation and work policy.
/// Spline data do not acquire incidence or solid proofs through recognition.
pub fn read_step_with_decider(bytes: &[u8], dec: &Decider) -> Result<StepFile, ImportRefusal> {
    let mut meter = Decider::new(*dec.policy());
    meter.set_deadline(dec.deadline());
    let source = crate::geometry_source::ParsedStep::from_graph(parse(bytes)?);
    let source = source.in_place(&mut meter)?.settled(None, &mut meter)?;
    let file = Reader::new(source.source_graph(), dec)?.file()?;
    Ok(source.noted(file))
}

/// Reads one solid or surface model of a Part 21 file, by its name, as
/// [`read_step`] reads it. What else is in the file is not read.
pub(crate) fn read_step_solid(
    bytes: &[u8],
    name: &str,
    dec: &Decider,
) -> Result<StepFile, ImportRefusal> {
    let mut meter = Decider::new(*dec.policy());
    meter.set_deadline(dec.deadline());
    let source = crate::geometry_source::ParsedStep::from_graph(parse(bytes)?);
    let id = name.strip_prefix('#').and_then(|id| id.parse().ok());
    let id: u64 = id.ok_or_else(|| malformed(format!("{name} is not an entity")))?;
    let source = source.in_place(&mut meter)?.settled(Some(id), &mut meter)?;
    let reader = Reader::new(source.source_graph(), dec)?;
    let entity = reader.entity(id)?;
    let reader = reader.for_body(id);
    let mut file = StepFile {
        mm_per_unit: reader.scale.clone(),
        solids: Vec::new(),
        surface_models: Vec::new(),
    };
    match entity.type_name() {
        "MANIFOLD_SOLID_BREP" => file.solids.push(reader.solid(id)?),
        "BREP_WITH_VOIDS" => file.solids.push(reader.hollow_solid(id)?),
        "SHELL_BASED_SURFACE_MODEL" => file.surface_models.push(reader.surface_model(id)?),
        _ => return Err(unsupported(id, entity)),
    }
    Ok(source.noted(file))
}

/// Reads only what the checked and numerical admissions take.
pub(crate) fn read_graph(graph: &Graph, dec: &Decider) -> Result<StepFile, ImportRefusal> {
    let reader = Reader {
        built: false,
        ..Reader::new(graph, dec)?
    };
    reader.file()
}

/// One curve as an exact build takes it.
pub(crate) fn built_curve(
    graph: &Graph,
    id: u64,
    scale: &Rational,
    dec: &Decider,
) -> Result<Curve, ImportRefusal> {
    Reader {
        g: graph,
        scale: scale.clone(),
        dec,
        body: None,
        built: true,
    }
    .curve(id)
}

/// One face's surface as an exact build takes it, and whether its normal is
/// opposite to the written surface's.
pub(crate) fn built_surface(
    graph: &Graph,
    id: u64,
    loops: &[FaceLoop],
    scale: &Rational,
    body: Option<u64>,
    dec: &Decider,
) -> Result<(Surface, bool), ImportRefusal> {
    Reader {
        g: graph,
        scale: scale.clone(),
        dec,
        body,
        built: true,
    }
    .face_surface(id, loops)
}

pub(crate) fn source_length_scale(graph: &Graph, dec: &Decider) -> Result<Rational, ImportRefusal> {
    length_scale(graph, dec)
}
pub(crate) fn source_curve(
    graph: &Graph,
    id: u64,
    scale: &Rational,
    dec: &Decider,
) -> Result<Curve, ImportRefusal> {
    Reader {
        g: graph,
        scale: scale.clone(),
        dec,
        body: None,
        built: false,
    }
    .curve(id)
}
pub(crate) fn source_placement(
    graph: &Graph,
    id: u64,
    scale: &Rational,
    dec: &Decider,
) -> Result<Placement, ImportRefusal> {
    Reader {
        g: graph,
        scale: scale.clone(),
        dec,
        body: None,
        built: false,
    }
    .placement(id)
}

pub(crate) fn source_revolution(
    graph: &Graph,
    id: u64,
    scale: &Rational,
    dec: &Decider,
) -> Result<Revolution, ImportRefusal> {
    Reader {
        g: graph,
        scale: scale.clone(),
        dec,
        body: None,
        built: false,
    }
    .revolution_source(id)
}

pub(crate) fn source_axial_ellipse(
    graph: &Graph,
    id: u64,
    scale: &Rational,
    dec: &Decider,
) -> Result<Option<AxialEllipse>, ImportRefusal> {
    Reader {
        g: graph,
        scale: scale.clone(),
        dec,
        body: None,
        built: false,
    }
    .axial_ellipse(id)
}

/// Reads one surface of `body`, the model whose representation context sets the
/// plane-angle unit; `None` reads it as a body no representation holds.
pub(crate) fn source_surface(
    graph: &Graph,
    id: u64,
    loops: &[FaceLoop],
    scale: &Rational,
    body: Option<u64>,
    dec: &Decider,
) -> Result<Surface, ImportRefusal> {
    let reader = Reader {
        g: graph,
        scale: scale.clone(),
        dec,
        body,
        built: false,
    };
    if reader
        .entity(id)?
        .part("SURFACE_OF_LINEAR_EXTRUSION")
        .is_some()
    {
        reader.linear_extrusion(id, loops)
    } else {
        reader.surface(id)
    }
}

fn unsupported(id: u64, e: &Entity) -> ImportRefusal {
    ImportRefusal::Unsupported {
        entity: format!("#{id}"),
        type_name: e.type_name().to_string(),
    }
}

fn malformed(detail: impl Into<String>) -> ImportRefusal {
    ImportRefusal::Malformed {
        detail: detail.into(),
    }
}

struct Reader<'a> {
    g: &'a Graph,
    scale: Rational,
    dec: &'a Decider,
    /// The model being read. Its representation context sets the plane-angle unit.
    body: Option<u64>,
    /// Whether geometry that only an exact build can place is read too. The
    /// checked and numerical admissions keep it as its source carrier.
    built: bool,
}

impl<'a> Reader<'a> {
    fn new(g: &'a Graph, dec: &'a Decider) -> Result<Self, ImportRefusal> {
        Ok(Self {
            g,
            scale: length_scale(g, dec)?,
            dec,
            body: None,
            built: true,
        })
    }

    /// A reader for the geometry of one model.
    fn for_body(&self, body: u64) -> Self {
        Self {
            g: self.g,
            scale: self.scale.clone(),
            dec: self.dec,
            body: Some(body),
            built: self.built,
        }
    }

    fn entity(&self, id: u64) -> Result<&'a Entity, ImportRefusal> {
        self.dec.check_deadline().map_err(spline::source_error)?;
        self.g
            .get(&id)
            .ok_or_else(|| malformed(format!("reference to missing entity #{id}")))
    }

    /// Arguments of a simple entity of the given type, or an unsupported refusal.
    fn args(&self, id: u64, ty: &str) -> Result<&'a [Param], ImportRefusal> {
        let e = self.entity(id)?;
        match e.parts.as_slice() {
            [(n, args)] if n == ty => Ok(args),
            _ => Err(unsupported(id, e)),
        }
    }

    fn file(&self) -> Result<StepFile, ImportRefusal> {
        let mut solids = Vec::new();
        let mut surface_models = Vec::new();
        for (&id, e) in self.g {
            match e.type_name() {
                "MANIFOLD_SOLID_BREP" => solids.push(self.for_body(id).solid(id)?),
                "BREP_WITH_VOIDS" if self.built => {
                    solids.push(self.for_body(id).hollow_solid(id)?);
                }
                "SHELL_BASED_SURFACE_MODEL" => {
                    surface_models.push(self.for_body(id).surface_model(id)?);
                }
                "BREP_WITH_VOIDS"
                | "BREP_WITH_VOIDS_AND_BOUNDS"
                | "FACETED_BREP"
                | "FACE_BASED_SURFACE_MODEL" => return Err(unsupported(id, e)),
                _ => {}
            }
        }
        if solids.len() > 1 || !surface_models.is_empty() {
            for (&id, entity) in self.g {
                if entity.parts.iter().any(|(name, _)| {
                    name == "FACE_BASED_SURFACE_MODEL"
                        || (unsupported_solid_model(name)
                            && !(self.built && name == "BREP_WITH_VOIDS"))
                }) {
                    return Err(unsupported(id, entity));
                }
            }
        }
        if solids.is_empty() && surface_models.is_empty() {
            return Err(malformed("no supported solid or surface model in the file"));
        }
        Ok(StepFile {
            mm_per_unit: self.scale.clone(),
            solids,
            surface_models,
        })
    }

    fn surface_model(&self, id: u64) -> Result<SurfaceModel, ImportRefusal> {
        let args = self.args(id, "SHELL_BASED_SURFACE_MODEL")?;
        let mut shells = Vec::new();
        for shell in ref_list(args, 1)? {
            let e = self.entity(shell)?;
            let closed = match e.type_name() {
                "CLOSED_SHELL" => true,
                "OPEN_SHELL" => false,
                _ => return Err(unsupported(shell, e)),
            };
            let args = self.args(shell, e.type_name())?;
            let mut faces = Vec::new();
            for face in ref_list(args, 1)? {
                faces.push(self.face(face)?);
            }
            shells.push(SurfaceShell {
                name: format!("#{shell}"),
                closed,
                faces,
            });
        }
        Ok(SurfaceModel {
            name: format!("#{id}"),
            shells,
        })
    }

    fn solid(&self, id: u64) -> Result<Solid, ImportRefusal> {
        let args = self.args(id, "MANIFOLD_SOLID_BREP")?;
        Ok(Solid {
            name: format!("#{id}"),
            faces: self.closed_shell(reference(args, 1)?)?,
            voids: Vec::new(),
            unsure: None,
        })
    }

    fn closed_shell(&self, id: u64) -> Result<Vec<Face>, ImportRefusal> {
        ref_list(self.args(id, "CLOSED_SHELL")?, 1)?
            .into_iter()
            .map(|face| self.face(face))
            .collect()
    }

    /// A solid with hollows. The file turns each hollow's shell with an
    /// `ORIENTED_CLOSED_SHELL`, so its faces look out of the material too.
    fn hollow_solid(&self, id: u64) -> Result<Solid, ImportRefusal> {
        let args = self.args(id, "BREP_WITH_VOIDS")?;
        let mut faces = self.closed_shell(reference(args, 1)?)?;
        let mut voids = Vec::new();
        for shell in ref_list(args, 2)? {
            voids.push(faces.len());
            let e = self.entity(shell)?;
            if e.type_name() == "CLOSED_SHELL" {
                faces.extend(self.closed_shell(shell)?);
                continue;
            }
            let oriented = self.args(shell, "ORIENTED_CLOSED_SHELL")?;
            let mut inner = self.closed_shell(reference(oriented, 2)?)?;
            if !boolean(oriented, 3)? {
                inner.iter_mut().for_each(Face::reverse);
            }
            faces.extend(inner);
        }
        Ok(Solid {
            name: format!("#{id}"),
            faces,
            voids,
            unsure: None,
        })
    }

    fn face(&self, id: u64) -> Result<Face, ImportRefusal> {
        let entity = self.entity(id)?;
        let kind = entity.type_name();
        if !matches!(kind, "ADVANCED_FACE" | "FACE_SURFACE") {
            return Err(unsupported(id, entity));
        }
        let a = self.args(id, kind)?;
        let mut loops = Vec::new();
        for b in ref_list(a, 1)? {
            let e = self.entity(b)?;
            let outer = match e.type_name() {
                "FACE_OUTER_BOUND" => true,
                "FACE_BOUND" => false,
                _ => return Err(unsupported(b, e)),
            };
            let ba = e.parts[0].1.as_slice();
            let lp = reference(ba, 1)?;
            let orientation = boolean(ba, 2)?;
            let loop_entity = self.entity(lp)?;
            if loop_entity.type_name() == "VERTEX_LOOP" {
                loops.push(FaceLoop {
                    outer,
                    orientation,
                    edges: Vec::new(),
                    vertex: Some(self.vertex(reference(self.args(lp, "VERTEX_LOOP")?, 1)?)?),
                });
                continue;
            }
            let edges = ref_list(self.args(lp, "EDGE_LOOP")?, 1)?;
            loops.push(FaceLoop {
                outer,
                orientation,
                edges: edges
                    .into_iter()
                    .map(|o| self.oriented_edge(o))
                    .collect::<Result<_, _>>()?,
                vertex: None,
            });
        }
        let (surface, opposite) = self.face_surface(reference(a, 2)?, &loops)?;
        Ok(Face {
            name: format!("#{id}"),
            surface,
            same_sense: boolean(a, 3)? != opposite,
            loops,
        })
    }

    /// A face's surface, and whether its normal is opposite to the written
    /// surface's.
    fn face_surface(&self, id: u64, loops: &[FaceLoop]) -> Result<(Surface, bool), ImportRefusal> {
        Ok(match self.entity(id)?.type_name() {
            "SURFACE_OF_LINEAR_EXTRUSION" => (self.linear_extrusion(id, loops)?, false),
            "SURFACE_OF_REVOLUTION" if self.built => match self.revolved_arc(id)? {
                Some(surface) => surface,
                None => (self.surface(id)?, false),
            },
            _ => (self.surface(id)?, false),
        })
    }

    fn oriented_edge(&self, id: u64) -> Result<OrientedEdge, ImportRefusal> {
        let a = self.args(id, "ORIENTED_EDGE")?;
        let ec = reference(a, 3)?;
        let c = self.args(ec, "EDGE_CURVE")?;
        Ok(OrientedEdge {
            edge: format!("#{ec}"),
            start: self.vertex(reference(c, 1)?)?,
            end: self.vertex(reference(c, 2)?)?,
            curve_same_sense: boolean(c, 4)?,
            curve: self.curve(reference(c, 3)?)?,
            forward: boolean(a, 4)?,
        })
    }

    fn vertex(&self, id: u64) -> Result<Vertex, ImportRefusal> {
        let a = self.args(id, "VERTEX_POINT")?;
        Ok(Vertex {
            name: format!("#{id}"),
            point: self.point(reference(a, 1)?)?,
        })
    }

    fn point(&self, id: u64) -> Result<Vec3, ImportRefusal> {
        let a = self.args(id, "CARTESIAN_POINT")?;
        Ok(self.triple(a)?.map(|c| c * self.scale.clone()))
    }

    fn direction(&self, id: u64) -> Result<Vec3, ImportRefusal> {
        let a = self.args(id, "DIRECTION")?;
        let v = self.triple(a)?;
        if v.iter().all(Rational::is_zero) {
            return Err(malformed(format!("zero DIRECTION #{id}")));
        }
        Ok(v)
    }

    fn triple(&self, a: &[Param]) -> Result<Vec3, ImportRefusal> {
        match a.get(1) {
            Some(Param::List(v)) if v.len() == 3 => {
                let n = |p: &Param| number(p);
                Ok([n(&v[0])?, n(&v[1])?, n(&v[2])?])
            }
            _ => Err(malformed("coordinates must be a list of three numbers")),
        }
    }

    fn length(&self, a: &[Param], i: usize) -> Result<Rational, ImportRefusal> {
        let v = number(a.get(i).ok_or_else(|| malformed("missing length"))?)?;
        Ok(&v * &self.scale)
    }

    fn positive(&self, a: &[Param], i: usize) -> Result<Rational, ImportRefusal> {
        let v = self.length(a, i)?;
        if v.sign() != catallax_numbers::Sign::Positive {
            return Err(malformed("radius must be positive"));
        }
        Ok(v)
    }

    fn placement(&self, id: u64) -> Result<Placement, ImportRefusal> {
        let a = self.args(id, "AXIS2_PLACEMENT_3D")?;
        let origin = self.point(reference(a, 1)?)?;
        let axis = match optional_ref(a, 2)? {
            Some(ax) => self.direction(ax)?,
            None => [Rational::zero(), Rational::zero(), Rational::one()],
        };
        let reference = optional_ref(a, 3)?
            .map(|rf| self.direction(rf))
            .transpose()?;
        let ref_dir = placement_reference(&axis, reference)
            .ok_or_else(|| malformed(format!("placement #{id} has a zero axis direction")))?;
        Ok(Placement {
            origin,
            axis,
            ref_dir,
        })
    }

    fn surface(&self, id: u64) -> Result<Surface, ImportRefusal> {
        let e = self.entity(id)?;
        if let Some(surface) = self.spline_surface(id, e)? {
            return Ok(Surface::BSpline(surface));
        }
        let [(ty, a)] = e.parts.as_slice() else {
            return Err(unsupported(id, e));
        };
        let pl = || self.placement(reference(a, 1)?);
        Ok(match ty.as_str() {
            "PLANE" => Surface::Plane(pl()?),
            "SURFACE_OF_REVOLUTION" => self.revolution(id)?,
            "CYLINDRICAL_SURFACE" => Surface::Cylinder(pl()?, self.positive(a, 2)?),
            "SPHERICAL_SURFACE" => Surface::Sphere(pl()?, self.positive(a, 2)?),
            "TOROIDAL_SURFACE" => {
                let (major, minor) = (self.positive(a, 2)?, self.positive(a, 3)?);
                // Equal radii leave one sheet. A larger tube leaves two, and
                // only the degenerate surface says which. Radii written equal
                // can come back apart by a rounding, whose inner sheet is one too.
                let rounding = Rational::from_ratio(1, 1_000_000_000_000).expect("nonzero");
                if self.built && minor >= major && &minor - &major <= rounding {
                    return Ok(Surface::TorusSheet(pl()?, major, minor));
                }
                if minor >= major {
                    return Err(unsupported(id, e));
                }
                Surface::Torus(pl()?, major, minor)
            }
            "DEGENERATE_TOROIDAL_SURFACE" if self.built => {
                let (major, minor) = (self.positive(a, 2)?, self.positive(a, 3)?);
                if minor < major || !boolean(a, 4)? {
                    return Err(unsupported(id, e));
                }
                Surface::TorusSheet(pl()?, major, minor)
            }
            "CONICAL_SURFACE" => {
                let degrees = degree_context(self.g, self.body)?;
                if is_45_degrees(a.get(3), degrees) {
                    Surface::Cone45(pl()?, self.length(a, 2)?)
                } else {
                    let radius = self.length(a, 2)?;
                    let value = number(a.get(3).ok_or_else(|| malformed("missing semi-angle"))?)?;
                    if radius.sign() == catallax_numbers::Sign::Negative {
                        return Err(malformed("cone radius must not be negative"));
                    }
                    Surface::Cone(
                        pl()?,
                        radius,
                        SemiAngle {
                            value,
                            degrees,
                            slope: None,
                        },
                    )
                }
            }
            _ => return Err(unsupported(id, e)),
        })
    }

    fn curve(&self, id: u64) -> Result<Curve, ImportRefusal> {
        self.curve_inside(id, 0)
    }
    fn curve_inside(&self, id: u64, depth: usize) -> Result<Curve, ImportRefusal> {
        if depth > rules::NESTED {
            return Err(rules::too_deep(id));
        }
        let e = self.entity(id)?;
        if let Some(curve) = self.spline_curve(id, e)? {
            return Ok(Curve::BSpline(curve));
        }
        let [(ty, a)] = e.parts.as_slice() else {
            return Err(unsupported(id, e));
        };
        Ok(match ty.as_str() {
            // The 3D curve decides; the parameter-space curves are not read.
            "SURFACE_CURVE" | "SEAM_CURVE" => self.curve_inside(reference(a, 1)?, depth + 1)?,
            // A curve trimmed by parameter to exactly the domain of its
            // B-spline basis is that basis. The numerical writer bounds every
            // native spline edge this way. Any other trim stays unread.
            "TRIMMED_CURVE" => {
                let basis = reference(a, 1)?;
                let Some(spline) = self.spline_curve(basis, self.entity(basis)?)? else {
                    // An edge's own vertices bound a line or conic, so only the
                    // way the trim runs is left to read.
                    if !self.built {
                        return Err(unsupported(id, e));
                    }
                    let whole = self.curve_inside(basis, depth + 1)?;
                    return Ok(if boolean(a, 4)? {
                        whole
                    } else {
                        whole.reversed()
                    });
                };
                let bound = |i: usize| -> Result<Option<Rational>, ImportRefusal> {
                    let Some(Param::List(items)) = a.get(i) else {
                        return Ok(None);
                    };
                    match items.as_slice() {
                        [Param::Typed(name, value)] if name == "PARAMETER_VALUE" => {
                            value.first().map(number).transpose()
                        }
                        _ => Ok(None),
                    }
                };
                let domain = spline.geometry.domain();
                let whole = boolean(a, 4)?
                    && bound(2)?.as_ref() == Some(domain[0])
                    && bound(3)?.as_ref() == Some(domain[1]);
                if !whole {
                    return Err(unsupported(id, e));
                }
                Curve::BSpline(spline)
            }
            "LINE" => {
                let origin = self.point(reference(a, 1)?)?;
                let v = self.args(reference(a, 2)?, "VECTOR")?;
                Curve::Line(origin, self.direction(reference(v, 1)?)?)
            }
            "CIRCLE" => Curve::Circle(self.placement(reference(a, 1)?)?, self.positive(a, 2)?),
            "ELLIPSE" => Curve::Ellipse(
                self.placement(reference(a, 1)?)?,
                self.positive(a, 2)?,
                self.positive(a, 3)?,
            ),
            "HYPERBOLA" if self.built => Curve::Hyperbola(
                self.placement(reference(a, 1)?)?,
                self.positive(a, 2)?,
                self.positive(a, 3)?,
            ),
            _ => return Err(unsupported(id, e)),
        })
    }
}

fn reference(a: &[Param], i: usize) -> Result<u64, ImportRefusal> {
    match a.get(i) {
        Some(Param::Ref(r)) => Ok(*r),
        _ => Err(malformed(format!(
            "expected an entity reference at argument {i}"
        ))),
    }
}

fn optional_ref(a: &[Param], i: usize) -> Result<Option<u64>, ImportRefusal> {
    match a.get(i) {
        Some(Param::Unset) => Ok(None),
        _ => reference(a, i).map(Some),
    }
}

fn ref_list(a: &[Param], i: usize) -> Result<Vec<u64>, ImportRefusal> {
    match a.get(i) {
        Some(Param::List(l)) => l
            .iter()
            .map(|p| match p {
                Param::Ref(r) => Ok(*r),
                _ => Err(malformed("expected a list of entity references")),
            })
            .collect(),
        _ => Err(malformed(format!(
            "expected a reference list at argument {i}"
        ))),
    }
}

fn boolean(a: &[Param], i: usize) -> Result<bool, ImportRefusal> {
    match a.get(i) {
        Some(Param::Enum(e)) if e == "T" => Ok(true),
        Some(Param::Enum(e)) if e == "F" => Ok(false),
        _ => Err(malformed(format!("expected .T. or .F. at argument {i}"))),
    }
}

/// The sine of an angle to the axis at which a reference direction says
/// nothing: OpenCASCADE's `Precision::Angular`.
pub(crate) const PARALLEL: f64 = 1e-12;

fn product(a: &Vec3, b: &Vec3) -> Rational {
    (0..3).fold(Rational::zero(), |sum, i| sum + &a[i] * &b[i])
}

/// Whether a reference direction is not along the axis.
pub(crate) fn leaves(axis: &Vec3, reference: &Vec3) -> bool {
    // The squared sine of the angle, times both squared lengths.
    let dot = product(axis, reference);
    let lengths = &product(axis, axis) * &product(reference, reference);
    let limit = Rational::from_f64_exact(PARALLEL * PARALLEL).expect("finite");
    &lengths - &(&dot * &dot) > &lengths * &limit
}

/// The x direction of a placement, square to its axis and not normalised. The
/// written reference counts where it is not along the axis; then x does, and
/// then y, as `StepToGeom::MakeAxis2Placement3d` falls back. `None` where the
/// axis is zero.
pub(crate) fn placement_reference(axis: &Vec3, reference: Option<Vec3>) -> Option<Vec3> {
    let norm_sq = product(axis, axis);
    if norm_sq.is_zero() {
        return None;
    }
    let unit = |i: usize| -> Vec3 {
        std::array::from_fn(|axis| {
            if axis == i {
                Rational::one()
            } else {
                Rational::zero()
            }
        })
    };
    let ref_dir = reference
        .into_iter()
        .chain([unit(0)])
        .find(|reference| leaves(axis, reference))
        .unwrap_or_else(|| unit(1));
    let dot = product(axis, &ref_dir);
    let along = &dot / &norm_sq;
    let reference: Vec3 = std::array::from_fn(|i| &ref_dir[i] - &(&along * &axis[i]));
    (!reference.iter().all(Rational::is_zero)).then_some(reference)
}

pub(crate) fn length_measure(value: &Param) -> Option<(&str, Rational)> {
    let Param::Typed(kind, fields) = value else {
        return None;
    };
    let [scalar] = fields.as_slice() else {
        return None;
    };
    let value = number(scalar).ok()?;
    let valid = match kind.as_str() {
        "LENGTH_MEASURE" => true,
        "POSITIVE_LENGTH_MEASURE" => value > Rational::zero(),
        "NON_NEGATIVE_LENGTH_MEASURE" => value >= Rational::zero(),
        _ => false,
    };
    valid.then_some((kind.as_str(), value))
}

/// The number of a length given with its unit. Some writers leave its type out,
/// and the unit beside it says it is a length.
fn length_factor(value: &Param) -> Option<Rational> {
    match length_measure(value) {
        Some((_, value)) => Some(value),
        None => number(value).ok(),
    }
}

/// An exact decimal. `1.` and `.5`-free STEP reals are normalised first.
pub(crate) fn number(p: &Param) -> Result<Rational, ImportRefusal> {
    let Param::Number(text) = p else {
        return Err(malformed("expected a number"));
    };
    let fixed = text.replace(".E", ".0E").replace(".e", ".0e");
    let fixed = if fixed.ends_with('.') {
        format!("{fixed}0")
    } else {
        fixed
    };
    Rational::parse(&fixed).map_err(|_| malformed(format!("unreadable number `{text}`")))
}

/// Longest chain of conversion-based units followed before the file is refused. It
/// also stops a conversion that names itself, directly or through other units.
const MAX_CONVERSION_DEPTH: u32 = 8;

/// Millimetres per file length unit, from the one length unit the file declares.
fn length_scale(g: &Graph, dec: &Decider) -> Result<Rational, ImportRefusal> {
    let mut meter = Decider::new(*dec.policy());
    meter.set_deadline(dec.deadline());
    meter
        .charge_work(g.len() as u64)
        .map_err(spline::source_error)?;
    let mut scales = BTreeSet::new();
    // Only units a representation context assigns count; a conversion's base unit does not.
    let mut assigned = BTreeSet::new();
    for entity in g.values() {
        if let Some(args) = entity.part("GLOBAL_UNIT_ASSIGNED_CONTEXT")
            && let Some(Param::List(units)) = args.first()
        {
            meter
                .charge_work(units.len() as u64)
                .map_err(spline::source_error)?;
            for unit in units {
                if let Param::Ref(id) = unit {
                    assigned.insert(*id);
                }
            }
        }
    }
    for (id, e) in assigned.iter().filter_map(|id| Some((id, g.get(id)?))) {
        meter.charge_work(1).map_err(spline::source_error)?;
        if e.part("LENGTH_UNIT").is_some() {
            scales.insert(unit_millimetres(g, *id, 0)?);
        }
    }
    let mut it = scales.into_iter();
    match (it.next(), it.next()) {
        (Some(s), None) => Ok(s),
        (None, _) => Err(unknown_unit("")),
        _ => Err(unknown_unit("conflicting length units")),
    }
}

fn unknown_unit(found: &str) -> ImportRefusal {
    ImportRefusal::UnknownUnit {
        found: found.to_string(),
    }
}

const SI_LENGTH_PREFIXES: &[(&str, &str, i32)] = &[
    ("EXA", "Em", 18),
    ("PETA", "Pm", 15),
    ("TERA", "Tm", 12),
    ("GIGA", "Gm", 9),
    ("MEGA", "Mm", 6),
    ("KILO", "km", 3),
    ("HECTO", "hm", 2),
    ("DECA", "dam", 1),
    ("", "m", 0),
    ("DECI", "dm", -1),
    ("CENTI", "cm", -2),
    ("MILLI", "mm", -3),
    ("MICRO", "µm", -6),
    ("NANO", "nm", -9),
    ("PICO", "pm", -12),
    ("FEMTO", "fm", -15),
    ("ATTO", "am", -18),
];

fn si_length_scale(exponent: i32) -> Option<Rational> {
    Rational::from_i64(10).pow(exponent + 3)
}

pub(crate) fn si_length_scales() -> impl Iterator<Item = Rational> {
    SI_LENGTH_PREFIXES
        .iter()
        .filter_map(|&(_, _, exponent)| si_length_scale(exponent))
}

pub(crate) fn si_millimetres(unit: &str, symbol: bool) -> Option<Rational> {
    let named_prefix = symbol
        .then(|| {
            let lower = unit.to_ascii_lowercase();
            ["metres", "meters", "metre", "meter"]
                .iter()
                .find_map(|suffix| lower.strip_suffix(suffix))
                .map(str::to_ascii_uppercase)
        })
        .flatten();
    let (_, _, exponent) = SI_LENGTH_PREFIXES.iter().find(|(prefix, metres, _)| {
        if symbol {
            *metres == unit || named_prefix.as_deref() == Some(*prefix)
        } else {
            *prefix == unit
        }
    })?;
    si_length_scale(*exponent)
}

/// Millimetres in one of the length unit `id`: an SI metre with any prefix, or a
/// conversion-based unit worth its length measure of its own base unit. The
/// factors stay exact; a chain deeper than `MAX_CONVERSION_DEPTH`, which includes a
/// cycle, is refused.
pub(crate) fn unit_millimetres(g: &Graph, id: u64, depth: u32) -> Result<Rational, ImportRefusal> {
    let Some(e) = g.get(&id) else {
        return Err(unknown_unit("length unit"));
    };
    if let Some(si) = e.part("SI_UNIT") {
        let prefix = match si.first() {
            Some(Param::Enum(p)) if !p.is_empty() => p.as_str(),
            Some(Param::Unset) => "",
            _ => return Err(unknown_unit("invalid SI prefix")),
        };
        let unit = match si.get(1) {
            Some(Param::Enum(u)) => u.as_str(),
            _ => "",
        };
        if unit != "METRE" || e.part("LENGTH_UNIT").is_none() {
            return Err(unknown_unit(unit));
        }
        return si_millimetres(prefix, false).ok_or_else(|| unknown_unit(prefix));
    }
    let Some(c) = e.part("CONVERSION_BASED_UNIT") else {
        return Err(unknown_unit("length unit"));
    };
    let name = match c.first() {
        Some(Param::Str(s)) => s.to_ascii_uppercase(),
        _ => String::new(),
    };
    if depth >= MAX_CONVERSION_DEPTH || e.part("LENGTH_UNIT").is_none() {
        return Err(unknown_unit(&name));
    }
    let measure = match c.get(1) {
        Some(Param::Ref(r)) => g.get(r).and_then(|e| {
            e.part("MEASURE_WITH_UNIT")
                .or_else(|| e.part("LENGTH_MEASURE_WITH_UNIT"))
        }),
        _ => None,
    }
    .ok_or_else(|| unknown_unit(&name))?;
    let [select, Param::Ref(base)] = measure else {
        return Err(unknown_unit(&name));
    };
    let value = length_factor(select)
        .filter(|value| *value > Rational::zero())
        .ok_or_else(|| unknown_unit(&name))?;
    Ok(&value * &unit_millimetres(g, *base, depth + 1)?)
}

/// True when a semi-angle parameter is exactly 45 in a degree context, or pi/4 is
/// never written exactly, so only degree contexts qualify.
fn is_45_degrees(p: Option<&Param>, degrees: bool) -> bool {
    degrees && p.and_then(|p| number(p).ok()) == Some(Rational::from_i64(45))
}

/// Whether `body` writes plane angles in degrees. The unit is the one assigned by
/// the context of each representation that holds the body. A body that no
/// representation holds reads the units of the 3D geometric contexts instead. A
/// degree unit that only a measure uses, such as a PMI angle, does not count.
pub(crate) fn degree_context(g: &Graph, body: Option<u64>) -> Result<bool, ImportRefusal> {
    let mut contexts = BTreeSet::new();
    if let Some(body) = body {
        for e in g.values() {
            for (kind, args) in &e.parts {
                if kind.ends_with("REPRESENTATION")
                    && let (Some(Param::List(items)), Some(Param::Ref(context))) =
                        (args.get(1), args.get(2))
                    && items.contains(&Param::Ref(body))
                {
                    contexts.insert(*context);
                }
            }
        }
    }
    if contexts.is_empty() {
        contexts = g
            .iter()
            .filter(|(_, e)| {
                e.part("GEOMETRIC_REPRESENTATION_CONTEXT")
                    .and_then(|a| a.last())
                    .and_then(|p| number(p).ok())
                    == Some(Rational::from_i64(3))
            })
            .map(|(id, _)| *id)
            .collect();
    }
    let mut degrees = BTreeSet::new();
    for context in contexts {
        let Some(Param::List(units)) = g
            .get(&context)
            .and_then(|e| e.part("GLOBAL_UNIT_ASSIGNED_CONTEXT"))
            .and_then(|a| a.last())
        else {
            continue;
        };
        for unit in units.iter().filter_map(|unit| match unit {
            Param::Ref(id) => g.get(id),
            _ => None,
        }) {
            if unit.part("PLANE_ANGLE_UNIT").is_some() {
                degrees.insert(unit.part("CONVERSION_BASED_UNIT").is_some_and(
                    |c| matches!(c.first(), Some(Param::Str(s)) if s.eq_ignore_ascii_case("DEGREE")),
                ));
            }
        }
    }
    match degrees.len() {
        0 | 1 => Ok(degrees.contains(&true)),
        _ => Err(unknown_unit("conflicting plane-angle units")),
    }
}

// Unsupported solid_model branches from the merged AP schema, including concrete
// subtypes (simple Part 21 entities do not spell out their supertypes). Check all
// parts of complex entities too. MANIFOLD_SOLID_BREP is the sole admitted branch.
// Schema audit: https://www.steptools.com/stds/stp_aim/html/t_solid_model.html
pub(crate) fn unsupported_solid_model(name: &str) -> bool {
    matches!(
        name,
        "SOLID_MODEL"
            | "BREP_WITH_VOIDS"
            | "BREP_WITH_VOIDS_AND_BOUNDS"
            | "FACETED_BREP"
            | "COMPLEX_SHELLED_SOLID"
            | "CSG_PRIMITIVE_SOLID_2D"
            | "CSG_SOLID"
            | "CSG_SOLID_2D"
            | "DOUBLE_OFFSET_SHELLED_SOLID"
            | "EDGE_BLENDED_SOLID"
            | "EXTRUDED_AREA_SOLID"
            | "EXTRUDED_FACE_SOLID"
            | "EXTRUDED_FACE_SOLID_WITH_DRAFT_ANGLE"
            | "EXTRUDED_FACE_SOLID_WITH_MULTIPLE_DRAFT_ANGLES"
            | "EXTRUDED_FACE_SOLID_WITH_TRIM_CONDITIONS"
            | "MODIFIED_SOLID"
            | "MODIFIED_SOLID_WITH_PLACED_CONFIGURATION"
            | "REVOLVED_AREA_SOLID"
            | "REVOLVED_FACE_SOLID"
            | "REVOLVED_FACE_SOLID_WITH_TRIM_CONDITIONS"
            | "RULED_SURFACE_SWEPT_AREA_SOLID"
            | "SCULPTURED_SOLID"
            | "SHELLED_SOLID"
            | "SOLID_REPLICA"
            | "SOLID_WITH_ANGLE_BASED_CHAMFER"
            | "SOLID_WITH_CHAMFERED_EDGES"
            | "SOLID_WITH_CIRCULAR_PATTERN"
            | "SOLID_WITH_CIRCULAR_POCKET"
            | "SOLID_WITH_CIRCULAR_PROTRUSION"
            | "SOLID_WITH_CONICAL_BOTTOM_ROUND_HOLE"
            | "SOLID_WITH_CONSTANT_RADIUS_EDGE_BLEND"
            | "SOLID_WITH_CURVED_SLOT"
            | "SOLID_WITH_DEPRESSION"
            | "SOLID_WITH_DOUBLE_OFFSET_CHAMFER"
            | "SOLID_WITH_FLAT_BOTTOM_ROUND_HOLE"
            | "SOLID_WITH_GENERAL_POCKET"
            | "SOLID_WITH_GENERAL_PROTRUSION"
            | "SOLID_WITH_GROOVE"
            | "SOLID_WITH_HOLE"
            | "SOLID_WITH_INCOMPLETE_CIRCULAR_PATTERN"
            | "SOLID_WITH_INCOMPLETE_RECTANGULAR_PATTERN"
            | "SOLID_WITH_POCKET"
            | "SOLID_WITH_PROTRUSION"
            | "SOLID_WITH_RECTANGULAR_PATTERN"
            | "SOLID_WITH_RECTANGULAR_POCKET"
            | "SOLID_WITH_RECTANGULAR_PROTRUSION"
            | "SOLID_WITH_SHAPE_ELEMENT_PATTERN"
            | "SOLID_WITH_SINGLE_OFFSET_CHAMFER"
            | "SOLID_WITH_SLOT"
            | "SOLID_WITH_SPHERICAL_BOTTOM_ROUND_HOLE"
            | "SOLID_WITH_STEPPED_ROUND_HOLE"
            | "SOLID_WITH_STEPPED_ROUND_HOLE_AND_CONICAL_TRANSITIONS"
            | "SOLID_WITH_STRAIGHT_SLOT"
            | "SOLID_WITH_TEE_SECTION_SLOT"
            | "SOLID_WITH_THROUGH_DEPRESSION"
            | "SOLID_WITH_TRAPEZOIDAL_SECTION_SLOT"
            | "SOLID_WITH_VARIABLE_RADIUS_EDGE_BLEND"
            | "SURFACE_CURVE_SWEPT_AREA_SOLID"
            | "SWEPT_AREA_SOLID"
            | "SWEPT_DISK_SOLID"
            | "SWEPT_FACE_SOLID"
            | "THICKENED_FACE_SOLID"
            | "TRACK_BLENDED_SOLID"
            | "TRACK_BLENDED_SOLID_WITH_END_CONDITIONS"
    )
}

#[cfg(test)]
mod source_adapter_tests {
    use super::*;
    use catallax_numbers::with_operation_budget;

    #[test]
    fn source_entities_reuse_one_charged_unit_scan() {
        let graph = parse(
            b"DATA;
#1=CARTESIAN_POINT('',(1.,2.,3.));
#2=DIRECTION('',(1.,0.,0.));
#3=DIRECTION('',(0.,0.,1.));
#4=AXIS2_PLACEMENT_3D('',#1,#3,#2);
#5=VECTOR('',#2,1.);
#6=LINE('',#1,#5);
#7=PLANE('',#4);
#8=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT($,.METRE.));
#9=(GLOBAL_UNIT_ASSIGNED_CONTEXT((#8)) REPRESENTATION_CONTEXT('',''));
ENDSEC;",
        )
        .unwrap();
        let dec = Decider::default();
        let (refused, work) =
            with_operation_budget(graph.len() as u64 - 1, || source_length_scale(&graph, &dec));
        assert!(matches!(refused, Err(ImportRefusal::ResourceLimit)));
        assert!(work.exhausted);
        let (scale, work) = with_operation_budget(10_000, || source_length_scale(&graph, &dec));
        let scale = scale.unwrap();
        assert_eq!(scale, Rational::from_i64(1000));
        assert!(work.used >= graph.len() as u64);
        // Geometry mapping consumes the validated scale even without contexts
        // in the geometry subgraph. Repeating unit discovery would refuse here.
        let mut geometry = graph;
        geometry.remove(&8);
        geometry.remove(&9);
        let origin = [1000, 2000, 3000].map(Rational::from_i64);
        let Curve::Line(point, _) = source_curve(&geometry, 6, &scale, &dec).unwrap() else {
            panic!("line")
        };
        assert_eq!(point, origin);
        assert_eq!(
            source_placement(&geometry, 4, &scale, &dec).unwrap().origin,
            origin
        );
        let Surface::Plane(placement) =
            source_surface(&geometry, 7, &[], &scale, None, &dec).unwrap()
        else {
            panic!("plane")
        };
        assert_eq!(placement.origin, origin);
    }

    #[test]
    fn each_body_reads_the_plane_angle_unit_of_its_own_context() {
        let graph = parse(
            b"DATA;
#1=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
#2=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(0.017453292519943295),#1);
#3=(CONVERSION_BASED_UNIT('DEGREE',#2)NAMED_UNIT(*)PLANE_ANGLE_UNIT());
#4=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#1))REPRESENTATION_CONTEXT('',''));
#5=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#3))REPRESENTATION_CONTEXT('',''));
#6=MANIFOLD_SOLID_BREP('radians',#20);
#7=MANIFOLD_SOLID_BREP('degrees',#20);
#8=MANIFOLD_SOLID_BREP('both',#20);
#9=MANIFOLD_SOLID_BREP('unbound',#20);
#10=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#6,#8),#4);
#11=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#7,#8),#5);
#12=(MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(90.),#3)PLANE_ANGLE_MEASURE_WITH_UNIT()REPRESENTATION_ITEM('included angle'));
#13=REPRESENTATION('',(#12),#4);
ENDSEC;",
        )
        .unwrap();
        assert_eq!(degree_context(&graph, Some(6)), Ok(false));
        assert_eq!(degree_context(&graph, Some(7)), Ok(true));
        let conflict = Err(unknown_unit("conflicting plane-angle units"));
        assert_eq!(degree_context(&graph, Some(8)), conflict);
        assert_eq!(degree_context(&graph, Some(9)), conflict);
        assert_eq!(degree_context(&graph, None), conflict);
        // One 3D context decides for a body that no representation holds.
        let mut single = graph.clone();
        single.remove(&5);
        assert_eq!(degree_context(&single, Some(9)), Ok(false));
        single.remove(&4);
        assert_eq!(degree_context(&single, None), Ok(false));
    }

    #[test]
    fn a_spline_trimmed_to_its_whole_domain_reads_as_the_spline() {
        let graph = parse(
            b"DATA;
#1=CARTESIAN_POINT('',(0.,0.,0.));
#2=CARTESIAN_POINT('',(1.,1.,0.));
#3=CARTESIAN_POINT('',(2.,0.,0.));
#4=B_SPLINE_CURVE_WITH_KNOTS('',2,(#1,#2,#3),.UNSPECIFIED.,.U.,.U.,(3,3),(0.,1.),.UNSPECIFIED.);
#5=TRIMMED_CURVE('',#4,(PARAMETER_VALUE(0.)),(PARAMETER_VALUE(1.)),.T.,.PARAMETER.);
#6=TRIMMED_CURVE('',#4,(PARAMETER_VALUE(0.)),(PARAMETER_VALUE(0.5)),.T.,.PARAMETER.);
#7=TRIMMED_CURVE('',#4,(PARAMETER_VALUE(0.)),(PARAMETER_VALUE(1.)),.F.,.PARAMETER.);
#8=TRIMMED_CURVE('',#4,(#1),(#3),.T.,.CARTESIAN.);
ENDSEC;",
        )
        .unwrap();
        let dec = Decider::default();
        let scale = Rational::one();
        // The numerical writer bounds every native spline edge by its whole
        // domain, and the reader has to take its own files back.
        assert!(matches!(
            source_curve(&graph, 5, &scale, &dec),
            Ok(Curve::BSpline(_))
        ));
        // A real trim, a reversed one and one by points select part of the
        // basis or its other direction; dropping them would change the edge.
        for other in [6, 7, 8] {
            assert!(
                matches!(
                    source_curve(&graph, other, &scale, &dec),
                    Err(ImportRefusal::Unsupported { .. })
                ),
                "#{other}"
            );
        }
    }
}

#[cfg(test)]
mod outer_bound_tests {
    use super::*;

    fn r(s: &str) -> Rational {
        Rational::parse(s).unwrap()
    }

    fn ring(points: &[[&str; 2]], outer: bool) -> FaceLoop {
        let vertices: Vec<Vertex> = points
            .iter()
            .map(|p| Vertex {
                name: format!("{}_{}", p[0], p[1]),
                point: [r(p[0]), r(p[1]), Rational::zero()],
            })
            .collect();
        let edges = (0..vertices.len())
            .map(|i| {
                let (a, b) = (&vertices[i], &vertices[(i + 1) % vertices.len()]);
                OrientedEdge {
                    edge: format!("{}-{}", a.name, b.name),
                    start: a.clone(),
                    end: b.clone(),
                    curve_same_sense: true,
                    curve: Curve::Line(a.point.clone(), crate::exact::sub(&b.point, &a.point)),
                    forward: true,
                }
            })
            .collect();
        FaceLoop {
            outer,
            orientation: true,
            edges,
            vertex: None,
        }
    }

    fn face(surface: Surface, loops: Vec<FaceLoop>) -> Face {
        Face {
            name: "face".into(),
            surface,
            same_sense: true,
            loops,
        }
    }

    fn placement() -> Placement {
        Placement {
            origin: [r("0"), r("0"), r("0")],
            axis: [r("0"), r("0"), r("1")],
            ref_dir: [r("1"), r("0"), r("0")],
        }
    }

    #[test]
    fn a_face_without_a_declared_outer_bound_takes_its_only_or_enclosing_bound() {
        let plane = |loops| face(Surface::Plane(placement()), loops);
        let square = [["0", "0"], ["10", "0"], ["10", "10"], ["0", "10"]];
        let hole = [["2", "2"], ["2", "4"], ["4", "4"], ["4", "2"]];
        let other = [["6", "6"], ["6", "8"], ["8", "8"], ["8", "6"]];
        // A declared outer bound wins, whatever it encloses.
        let declared = plane(vec![ring(&square, false), ring(&hole, true)]);
        assert_eq!(declared.outer_bound(), Some(1));
        // A face's only bound is its outer bound.
        assert_eq!(plane(vec![ring(&hole, false)]).outer_bound(), Some(0));
        // Among polygons the outer bound encloses the largest area, in either order.
        let late = plane(vec![
            ring(&hole, false),
            ring(&square, false),
            ring(&other, false),
        ]);
        assert_eq!(late.outer_bound(), Some(1));
        let first: Vec<_> = late
            .outer_first()
            .iter()
            .map(|b| b.edges[0].edge.clone())
            .collect();
        assert_eq!(first, ["0_0-10_0", "2_2-2_4", "6_6-6_8"]);
        assert_eq!(
            plane(vec![ring(&square, false), ring(&hole, false)]).outer_bound(),
            Some(0)
        );
        // Equal areas, or a curved face, decide nothing.
        assert_eq!(
            plane(vec![ring(&hole, false), ring(&other, false)]).outer_bound(),
            None
        );
        let cylinder = face(
            Surface::Cylinder(placement(), r("5")),
            vec![ring(&square, false), ring(&hole, false)],
        );
        assert_eq!(cylinder.outer_bound(), None);
        assert_eq!(cylinder.outer_first().len(), 2);
    }
}
