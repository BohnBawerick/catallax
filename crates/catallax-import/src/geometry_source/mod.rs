//! Retained STEP geometry for certified and tolerant import views.
//!
//! Source numbers keep their written units. Reading a declaration does not
//! establish incidence, a material region or an approximation tolerance.

pub(crate) mod adapter;
mod assembled;
mod decode;
mod definitions;
mod expression;
mod fitting;
mod followers;
mod mapping;
mod parametric;
mod placed;
pub(crate) mod rules;
mod sided;
mod tolerant_step;
mod topology;
mod units;
pub use definitions::*;
pub use fitting::{FitOptions, FittedCurve, FittedSurface};
pub use mapping::{Frame, MappingError};
pub(crate) use mapping::{KnotReading, readable_knots};
pub use parametric::{AngleUnit, CoordinateSpace, ParameterChart};
pub use sided::{TurnedFace, UnsureSide};
pub(crate) use tolerant_step::{
    StepGraphKind, product_representations, step_extend_reachable, step_reachable, write_instance,
};
pub use units::ContextUnits;

use crate::ImportRefusal;
use crate::part21::{Entity, Graph, Param};
use catallax_numbers::Decider;
use std::sync::Arc;

/// One immutable Part 21 graph shared by geometry readers and the certified view.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct ParsedStep {
    graph: Arc<Graph>,
    source: Arc<SourceIdentity>,
}

#[derive(Clone, PartialEq, Eq, Debug)]
struct SourceIdentity {
    sha256: String,
    byte_len: u64,
    schemas: Vec<String>,
    schema_error: Option<String>,
    written_tolerance: Option<crate::recorded::WrittenTolerance>,
    /// The pose the graph was moved by, when it was.
    pose: Option<catallax_recipe::Pose>,
    /// Whether the file places parts in an assembly.
    assembly: bool,
    /// What the places of the faces say of their marks.
    marks: sided::Marks,
}

impl ParsedStep {
    /// Read the Part 21 graph and put every body where the file's assembly puts
    /// it, charging a unit for four source bytes before parsing.
    ///
    /// A unit stands for about 75 ns in the passes that follow, and parsing
    /// takes about 20 ns a byte.
    pub fn read(bytes: &[u8], dec: &mut Decider) -> Result<Self, ImportRefusal> {
        dec.charge_work((bytes.len() as u64).div_ceil(4))
            .map_err(|_| ImportRefusal::ResourceLimit)?;
        dec.check_deadline()
            .map_err(|_| ImportRefusal::ResourceLimit)?;
        let document = crate::part21::parse_document(bytes)?;
        dec.check_deadline()
            .map_err(|_| ImportRefusal::ResourceLimit)?;
        Self::from_document(
            document,
            crate::sha256_hex(bytes),
            bytes.len() as u64,
            crate::recorded::written_tolerance(bytes),
            dec,
        )
    }

    /// The file with every body where its assembly puts it, and with every face marked
    /// as it lies. All that reads a file starts here, so nothing reads a body at its
    /// part's own origin or trusts a flag.
    pub(crate) fn from_document(
        document: crate::part21::Document,
        source_sha256: String,
        byte_len: u64,
        written_tolerance: Option<crate::recorded::WrittenTolerance>,
        dec: &mut Decider,
    ) -> Result<Self, ImportRefusal> {
        Self::as_written(document, source_sha256, byte_len, written_tolerance).in_place(dec)
    }

    /// A graph as it is written with every body where its assembly puts it, and every face
    /// marked as it lies. Every reader of a body takes its graph from here.
    pub(crate) fn in_place(self, dec: &mut Decider) -> Result<Self, ImportRefusal> {
        // A part that is placed many times is looked at once, before it is placed. What
        // could not be told of it there, or not read in the units of its own file, is
        // asked again of each body.
        let (written, clean) = self.sided(dec)?;
        let placed = written.assembled(None, false, dec)?;
        if clean || !placed.is_assembly() {
            return Ok(placed);
        }
        Ok(placed.sided(dec)?.0)
    }

    fn as_written(
        document: crate::part21::Document,
        source_sha256: String,
        byte_len: u64,
        written_tolerance: Option<crate::recorded::WrittenTolerance>,
    ) -> Self {
        Self {
            graph: Arc::new(document.graph),
            source: Arc::new(SourceIdentity {
                sha256: source_sha256,
                byte_len,
                schemas: document.schemas,
                schema_error: document.schema_error,
                written_tolerance,
                pose: None,
                assembly: false,
                marks: sided::Marks::default(),
            }),
        }
    }

    /// A graph alone as it is written, its parts at their own origins, for the
    /// readers of the assembly itself.
    pub(crate) fn from_graph(graph: Graph) -> Self {
        let document = crate::part21::Document {
            graph,
            schemas: Vec::new(),
            schema_error: None,
        };
        Self::as_written(document, String::new(), 0, None)
    }

    pub(crate) fn into_graph(self) -> Graph {
        Arc::unwrap_or_clone(self.graph)
    }

    /// Whether the file places parts in an assembly, so that its bodies are
    /// separate parts.
    pub(crate) fn is_assembly(&self) -> bool {
        self.source.assembly
    }

    /// Immutable input identity shared by native and certified source views.
    pub fn source_sha256(&self) -> &str {
        &self.source.sha256
    }

    pub(crate) fn byte_len(&self) -> u64 {
        self.source.byte_len
    }

    pub(crate) fn recorded_tolerance(
        &self,
        scale: &catallax_numbers::Rational,
    ) -> Option<crate::recorded::RecordedTolerance> {
        self.source
            .written_tolerance
            .as_ref()?
            .in_millimetres(scale)
    }

    pub(crate) fn recorded_tolerance_for_recognition(
        &self,
    ) -> Option<crate::recorded::RecordedTolerance> {
        crate::recorded::in_graph(self.source.written_tolerance.as_ref()?, &self.graph)
    }

    pub(crate) fn schemas(&self) -> Result<&[String], ImportRefusal> {
        match &self.source.schema_error {
            Some(detail) => Err(ImportRefusal::Malformed {
                detail: detail.clone(),
            }),
            None => Ok(&self.source.schemas),
        }
    }

    /// Original entity numbers in ascending order.
    pub fn entities(&self) -> impl Iterator<Item = EntityId> + '_ {
        self.graph.keys().copied()
    }

    /// Source inheritance components, retaining complex instances.
    pub fn entity_types(&self, id: EntityId) -> Result<Vec<&str>, ImportRefusal> {
        Ok(self
            .entity(id)?
            .parts
            .iter()
            .map(|(name, _)| name.as_str())
            .collect())
    }

    /// Read one geometry declaration without replacing its wrappers or units.
    pub fn geometry(&self, id: EntityId, dec: &mut Decider) -> Result<Geometry, ImportRefusal> {
        dec.charge_work(1)
            .map_err(|_| ImportRefusal::ResourceLimit)?;
        decode::geometry(self, id, dec)
    }

    /// The coordinates of a point or the ratios of a direction as doubles,
    /// with zeros for those the file leaves out. The text is read once, so it
    /// costs a unit a number and one for the lookup.
    pub(crate) fn coordinates64(
        &self,
        id: EntityId,
        dec: &mut Decider,
    ) -> Result<[f64; 3], ImportRefusal> {
        dec.charge_work(4)
            .map_err(|_| ImportRefusal::ResourceLimit)?;
        let entity = self.entity(id)?;
        let written = entity
            .part("CARTESIAN_POINT")
            .or_else(|| entity.part("DIRECTION"))
            .and_then(<[crate::part21::Param]>::last);
        let Some(crate::part21::Param::List(written)) = written else {
            return Err(malformed(id, "expected Cartesian coordinates"));
        };
        let mut values = [0.0; 3];
        if written.len() > 3 {
            return Err(malformed(id, "invalid Cartesian coordinate dimension"));
        }
        for (value, written) in values.iter_mut().zip(written) {
            *value = match written {
                crate::part21::Param::Number(text) => text.parse().ok().or_else(|| {
                    // A coordinate a pose moved off the decimals.
                    let exact = catallax_numbers::Rational::parse(text).ok()?;
                    Some(exact.to_f64_nearest())
                }),
                _ => None,
            }
            .filter(|value: &f64| value.is_finite())
            .ok_or_else(|| malformed(id, "expected a finite coordinate"))?;
        }
        Ok(values)
    }

    /// Read topology declarations without inferring a material region.
    pub fn topology(&self, id: EntityId, dec: &mut Decider) -> Result<Topology, ImportRefusal> {
        let e = self.entity(id)?;
        decode::charge(e, dec)?;
        topology::read(e, id)
    }

    /// Whether the file gives the edge a u/v curve on the face's surface: a
    /// `PCURVE` on that surface in the edge's `SURFACE_CURVE` or
    /// `SEAM_CURVE`. Both are named as the recognised definition names them.
    pub(crate) fn gives_uv_curve(
        &self,
        face: &str,
        edge: &str,
        dec: &mut Decider,
    ) -> Result<bool, ImportRefusal> {
        let id = |name: &str| name.strip_prefix('#')?.parse::<EntityId>().ok();
        let (Some(face), Some(edge)) = (id(face), id(edge)) else {
            return Ok(false);
        };
        let Topology::Face {
            surface: Some(surface),
            ..
        } = self.topology(face, dec)?
        else {
            return Ok(false);
        };
        let Topology::Edge {
            curve: Some(mut curve),
            ..
        } = self.topology(edge, dec)?
        else {
            return Ok(false);
        };
        for _ in 0..32 {
            let Geometry::Curve(Curve::SurfaceCurve(parent, associated, ..)) =
                self.geometry(curve, dec)?
            else {
                return Ok(false);
            };
            for entity in associated {
                if let Geometry::Curve(Curve::Pcurve(basis, _)) = self.geometry(entity, dec)?
                    && basis == surface
                {
                    return Ok(true);
                }
            }
            curve = parent;
        }
        Ok(false)
    }

    /// Read representation maps and transformation relationships.
    pub fn placement_link(
        &self,
        id: EntityId,
        dec: &mut Decider,
    ) -> Result<PlacementLink, ImportRefusal> {
        let e = self.entity(id)?;
        decode::charge(e, dec)?;
        topology::placement_link(e, id)
    }

    /// Model declarations in entity order: one for every body the file places,
    /// those of a part placed again after the file's own.
    pub fn model_declarations(
        &self,
        dec: &mut Decider,
    ) -> Result<Vec<ModelDeclaration>, ImportRefusal> {
        Ok(self.models_and_representations(dec)?.0)
    }

    /// [`Self::model_declarations`], and every entity that may be a
    /// representation, from one walk over the file.
    pub(crate) fn models_and_representations(
        &self,
        dec: &mut Decider,
    ) -> Result<(Vec<ModelDeclaration>, Vec<EntityId>), ImportRefusal> {
        let mut out = Vec::new();
        let mut representations = Vec::new();
        for (&id, e) in self.graph.iter() {
            dec.charge_work(1)
                .map_err(|_| ImportRefusal::ResourceLimit)?;
            if let Some(kind) = declared(e) {
                out.push(ModelDeclaration { entity: id, kind });
            }
            if e.parts
                .iter()
                .any(|(kind, _)| kind.ends_with("REPRESENTATION"))
            {
                representations.push(id);
            }
        }
        Ok((out, representations))
    }

    /// Existing exact-source recognition over the same parsed graph.
    pub fn certified_view(&self, dec: &Decider) -> Result<crate::StepFile, ImportRefusal> {
        crate::recognize::read_graph(&self.graph, dec)
    }

    /// Source representation items and their context reference.
    pub fn representation(&self, id: EntityId) -> Result<Representation, ImportRefusal> {
        let e = self.entity(id)?;
        let args = e
            .part("REPRESENTATION")
            .or_else(|| {
                let [(kind, args)] = e.parts.as_slice() else {
                    return None;
                };
                (kind.ends_with("REPRESENTATION")).then_some(args.as_slice())
            })
            .ok_or_else(|| malformed(id, "expected a representation"))?;
        Ok(Representation {
            items: decode::references(args, 1, id)?,
            context: decode::reference(args, 2, id)?,
        })
    }

    /// Context dimensions, units and uncertainties without a global-unit guess.
    pub fn representation_context(
        &self,
        id: EntityId,
    ) -> Result<RepresentationContext, ImportRefusal> {
        let e = self.entity(id)?;
        if !e.parts.iter().any(|(kind, _)| {
            matches!(
                kind.as_str(),
                "REPRESENTATION_CONTEXT"
                    | "PARAMETRIC_REPRESENTATION_CONTEXT"
                    | "GEOMETRIC_REPRESENTATION_CONTEXT"
                    | "GLOBAL_UNIT_ASSIGNED_CONTEXT"
                    | "GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT"
            )
        }) {
            return Err(malformed(id, "expected a representation context"));
        }
        let dimension = e
            .part("GEOMETRIC_REPRESENTATION_CONTEXT")
            .map(|a| decode::integer(a, context_field(a.len(), id)?, id))
            .transpose()?;
        let units = e
            .part("GLOBAL_UNIT_ASSIGNED_CONTEXT")
            .map(|a| decode::references(a, context_field(a.len(), id)?, id))
            .transpose()?
            .unwrap_or_default();
        let uncertainties = e
            .part("GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT")
            .map(|a| decode::references(a, context_field(a.len(), id)?, id))
            .transpose()?
            .unwrap_or_default();
        Ok(RepresentationContext {
            dimension,
            units,
            uncertainties,
        })
    }

    fn entity(&self, id: EntityId) -> Result<&Entity, ImportRefusal> {
        self.graph
            .get(&id)
            .ok_or_else(|| malformed(id, "missing referenced entity"))
    }
}

/// The family of the model an entity declares, if it declares one.
fn declared(e: &Entity) -> Option<ModelDeclarationKind> {
    if e.part("MANIFOLD_SOLID_BREP").is_some()
        || e.part("FACETED_BREP").is_some()
        || e.part("BREP_WITH_VOIDS").is_some()
        || e.parts
            .iter()
            .any(|(kind, _)| crate::recognize::unsupported_solid_model(kind))
    {
        Some(ModelDeclarationKind::Solid)
    } else if e.part("SHELL_BASED_SURFACE_MODEL").is_some() {
        Some(ModelDeclarationKind::Shells)
    } else if e.part("FACE_BASED_SURFACE_MODEL").is_some() {
        Some(ModelDeclarationKind::Faces)
    } else if e.part("GEOMETRIC_SET").is_some() || e.part("GEOMETRIC_CURVE_SET").is_some() {
        Some(ModelDeclarationKind::Geometry)
    } else {
        None
    }
}

fn malformed(id: EntityId, detail: impl std::fmt::Display) -> ImportRefusal {
    ImportRefusal::Malformed {
        detail: format!("#{id}: {detail}"),
    }
}

fn context_field(count: usize, id: EntityId) -> Result<usize, ImportRefusal> {
    match count {
        1 => Ok(0),
        3 => Ok(2),
        _ => Err(malformed(
            id,
            "unrecognized representation context field layout",
        )),
    }
}

pub(crate) enum OffsetBasis {
    Spline {
        geometry: catallax_shapes::spline_tools::RationalSplineSurface,
        entity: EntityId,
    },
    Revolution(Box<crate::recognize::Revolution>),
    Other,
}

/// An unmapped or unresolved source reference, retaining its graph and length units.
/// It supplies no native incidence or material certificate.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct RetainedGeometry {
    source: ParsedStep,
    entity: EntityId,
    length_mm: catallax_numbers::Rational,
    /// The model this geometry belongs to; its context sets the plane-angle unit.
    body: Option<EntityId>,
}

impl RetainedGeometry {
    pub(crate) fn identity(&self) -> String {
        let mut identity = format!(
            "{} #{} {}",
            self.source.source_sha256(),
            self.entity,
            self.length_mm
        );
        if let Some(pose) = self.source.pose() {
            let pose = serde_json::to_string(pose).expect("a pose always serialises");
            identity.push_str(&format!(" at {pose}"));
        }
        identity
    }
    /// Immutable original declarations, including wrappers and associated geometry.
    pub fn source(&self) -> &ParsedStep {
        &self.source
    }
    /// Source instance number within this graph.
    pub fn entity(&self) -> EntityId {
        self.entity
    }
    /// Millimetres per written Cartesian length unit.
    pub fn length_mm(&self) -> &catallax_numbers::Rational {
        &self.length_mm
    }
    /// This surface with its own parameters, in the angle unit of its model.
    pub fn native_surface(
        &self,
        dec: &mut Decider,
    ) -> Result<crate::tolerant::native::NativeSurface, crate::tolerant::Error> {
        crate::tolerant::native::NativeSurface::from_source(
            &self.source,
            self.entity,
            &self.length_mm,
            self.angles()?,
            dec,
        )
    }
    /// The angle unit of its model.
    pub(crate) fn angles(&self) -> Result<AngleUnit, ImportRefusal> {
        let degrees = crate::recognize::degree_context(&self.source.graph, self.body)?;
        Ok(if degrees {
            AngleUnit::Degrees
        } else {
            AngleUnit::Radians
        })
    }
    pub(crate) fn recognized_curve(&self, dec: &Decider) -> Result<crate::Curve, ImportRefusal> {
        crate::recognize::source_curve(&self.source.graph, self.entity, &self.length_mm, dec)
    }

    /// The curve an exact build takes, where this reader has one.
    pub(crate) fn built_curve(&self, dec: &Decider) -> Result<crate::Curve, ImportRefusal> {
        crate::recognize::built_curve(&self.source.graph, self.entity, &self.length_mm, dec)
    }

    /// The surface an exact build takes, and whether its normal is opposite to
    /// the written one's.
    pub(crate) fn built_surface(
        &self,
        loops: &[crate::FaceLoop],
        dec: &Decider,
    ) -> Result<(crate::Surface, bool), ImportRefusal> {
        crate::recognize::built_surface(
            &self.source.graph,
            self.entity,
            loops,
            &self.length_mm,
            self.body,
            dec,
        )
    }

    /// This surface as one of the kinds with a formula of their own or a
    /// spline, in millimetres, and whether its normal is opposite to the
    /// written one's. `None` where only the file's own form will do.
    pub fn plain_surface(&self, dec: &Decider) -> Option<(crate::Surface, bool)> {
        if self.source.pose().is_some() {
            return None;
        }
        let (surface, opposite) = self.built_surface(&[], dec).ok()?;
        (!matches!(surface, crate::Surface::Retained(_))).then_some((surface, opposite))
    }

    /// This curve as a line, circle, ellipse or spline, in millimetres, as
    /// [`Self::plain_surface`] gives a surface.
    pub fn plain_curve(&self, dec: &Decider) -> Option<crate::Curve> {
        if self.source.pose().is_some() {
            return None;
        }
        let curve = self.built_curve(dec).ok()?;
        (!matches!(curve, crate::Curve::Retained(_))).then_some(curve)
    }

    pub(crate) fn recognized_surface(
        &self,
        loops: &[crate::FaceLoop],
        dec: &Decider,
    ) -> Result<crate::Surface, ImportRefusal> {
        crate::recognize::source_surface(
            &self.source.graph,
            self.entity,
            loops,
            &self.length_mm,
            self.body,
            dec,
        )
    }

    pub(crate) fn offset_revolution(
        &self,
        dec: &mut Decider,
    ) -> Result<Option<(crate::recognize::Revolution, catallax_numbers::Rational)>, ImportRefusal>
    {
        let Geometry::Surface(Surface::Offset(basis, distance, _)) =
            self.source.geometry(self.entity, dec)?
        else {
            return Ok(None);
        };
        Ok(self
            .revolution_basis(basis, dec)?
            .map(|source| (source, &distance * &self.length_mm)))
    }

    pub(crate) fn is_revolution_basis(&self, basis: EntityId) -> Result<bool, ImportRefusal> {
        Ok(self
            .source
            .entity(basis)?
            .part("SURFACE_OF_REVOLUTION")
            .is_some())
    }

    fn revolution_basis(
        &self,
        basis: EntityId,
        dec: &mut Decider,
    ) -> Result<Option<crate::recognize::Revolution>, ImportRefusal> {
        if !self.is_revolution_basis(basis)? {
            return Ok(None);
        }
        crate::recognize::source_revolution(&self.source.graph, basis, &self.length_mm, dec)
            .map(Some)
    }

    pub(crate) fn is_ellipse_extrusion(&self) -> bool {
        self.source
            .graph
            .get(&self.entity)
            .and_then(|entity| entity.part("SURFACE_OF_LINEAR_EXTRUSION"))
            .and_then(|args| args.get(1))
            .and_then(|profile| match profile {
                Param::Ref(id) => self.source.graph.get(id),
                _ => None,
            })
            .is_some_and(|profile| profile.part("ELLIPSE").is_some())
    }

    pub(crate) fn elliptic_extrusion(
        &self,
        dec: &Decider,
    ) -> Result<Option<crate::recognize::AxialEllipse>, ImportRefusal> {
        if !self.is_ellipse_extrusion() {
            return Ok(None);
        }
        crate::recognize::source_axial_ellipse(
            &self.source.graph,
            self.entity,
            &self.length_mm,
            dec,
        )
    }

    /// An `OFFSET_SURFACE`'s exact basis and signed distance in millimetres.
    /// A revolution keeps its profile and axis for a meridian certificate.
    pub(crate) fn offset_basis(
        &self,
        loops: &[crate::FaceLoop],
        meridian: bool,
        dec: &mut Decider,
    ) -> Result<Option<(OffsetBasis, catallax_numbers::Rational)>, ImportRefusal> {
        let Geometry::Surface(Surface::Offset(basis, distance, _)) =
            self.source.geometry(self.entity, dec)?
        else {
            return Ok(None);
        };
        if meridian && let Some(source) = self.revolution_basis(basis, dec)? {
            return Ok(Some((
                OffsetBasis::Revolution(Box::new(source)),
                &distance * &self.length_mm,
            )));
        }
        let surface = crate::recognize::source_surface(
            &self.source.graph,
            basis,
            loops,
            &self.length_mm,
            self.body,
            dec,
        )?;
        Ok(Some((
            match surface {
                crate::Surface::BSpline(spline) => OffsetBasis::Spline {
                    geometry: spline.geometry,
                    entity: basis,
                },
                _ => OffsetBasis::Other,
            },
            &distance * &self.length_mm,
        )))
    }
    pub(crate) fn recognized_line(
        &self,
        dec: &mut Decider,
    ) -> Result<Option<crate::Curve>, ImportRefusal> {
        let mut entity = self.entity;
        for _ in 0..128 {
            dec.charge_work(1)
                .map_err(|_| ImportRefusal::ResourceLimit)?;
            let node = self.source.entity(entity)?;
            if node.parts.iter().any(|(kind, _)| kind == "LINE") {
                return crate::recognize::source_curve(
                    &self.source.graph,
                    entity,
                    &self.length_mm,
                    dec,
                )
                .map(Some);
            }
            if !node
                .parts
                .iter()
                .any(|(kind, _)| matches!(kind.as_str(), "SURFACE_CURVE" | "SEAM_CURVE"))
            {
                return Ok(None);
            }
            let Geometry::Curve(Curve::SurfaceCurve(parent, ..)) =
                self.source.geometry(entity, dec)?
            else {
                return Ok(None);
            };
            entity = parent;
        }
        Err(malformed(self.entity, "cyclic source line wrappers"))
    }

    pub(crate) fn recognized_plane(
        &self,
        dec: &Decider,
    ) -> Result<Option<crate::Surface>, ImportRefusal> {
        if self
            .source
            .entity(self.entity)?
            .parts
            .iter()
            .any(|(kind, _)| kind == "PLANE")
        {
            self.recognized_surface(&[], dec).map(Some)
        } else {
            Ok(None)
        }
    }
    pub(crate) fn admission_refusal(&self) -> ImportRefusal {
        ImportRefusal::NotSolid {
            detail: format!(
                "#{}: import.geometry-mapping-required: retained source carrier has no admitted native mapping",
                self.entity
            ),
        }
    }
}
