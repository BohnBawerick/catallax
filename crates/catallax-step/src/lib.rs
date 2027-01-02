//! Piece 7 of catallax: STEP export.
//!
//! Writes bodies as STEP AP242 files and proves the largest distance between
//! the exported and the exact geometry.
//!
//! The contract is `docs/pieces/07-step-export.md`.

use std::collections::BTreeMap;
use std::io::Write;

use catallax_numbers::{Answered, Decider, Rational};

/// STEP delivery with separate proven, rule-bound and refused variants.
/// Existing writers keep `Answered<StepReport>` until they adopt a named rule.
pub type StepResult = catallax_numbers::OperationResult<StepReport>;
use catallax_topology::{BodyId, Model};

pub mod assembly;
mod band;
mod canonical;
mod certified_spline;
mod chart;
mod cut;
mod document;
mod equator;
mod export;
mod fit;
mod frames;
mod graph;
mod joint;
mod junction;
mod measured;
mod number;
mod partial;
mod pcurve;
/// Manufacturing information written as AP242 PMI.
pub mod pmi;
mod poles;
mod rational_atlas;
mod regularize;
mod seams;
mod spline_surfaces;
mod trim;
mod uv;
mod uv_loop;
mod wire;

pub use certified_spline::{CertifiedSplineStepOptions, write_spline_prism_step};
pub use measured::{
    MOVED, MeasuredStepOptions, MeasuredStepReport, RECORD, STAMP, move_measured_step, moved_note,
    takes_first, write_measured_step,
};
pub use seams::seam_start;
pub use spline_surfaces::{SplineSurfaceStepReport, write_spline_surfaces_step};

/// Export options.
#[derive(Clone, PartialEq, Eq, Hash, Debug)]
pub struct StepOptions {
    /// Product name written to the file.
    pub product_name: String,
    /// Requested maximum deviation, in millimetres, including rounding and spline fitting.
    pub curve_tolerance: Rational,
    /// Significant digits of every written number.
    pub significant_digits: u32,
    /// Which exchange contract governs seam curves and pcurves.
    pub seams: Seams,
}

/// The seam-curve rule a file must meet.
///
/// Both settings write the same bytes. `Required` additionally checks the
/// finished file and refuses `step.seam-unsupported` instead of writing one
/// whose curved faces a reader would have to complete itself.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug, Default)]
pub enum Seams {
    /// The original contract: pcurves and seam curves where an encoder writes
    /// them, and otherwise edges with their 3D curve only.
    #[default]
    Legacy,
    /// Every edge of a face that is not planar carries a `PCURVE` on that face
    /// through a `SURFACE_CURVE` or `SEAM_CURVE`, and an edge the face uses
    /// twice is a `SEAM_CURVE` with a pcurve for each use. A `VERTEX_LOOP`
    /// appears only on a sphere.
    Required,
}

impl Default for StepOptions {
    fn default() -> Self {
        Self {
            product_name: "catallax".into(),
            curve_tolerance: Rational::from_ratio(1, 10_000_000).unwrap(),
            significant_digits: 17,
            seams: Seams::Legacy,
        }
    }
}

/// A repair made only in the exported topology.
///
/// The exact body's face count equals `StepReport::faces` plus every record's
/// `removed_faces`, and its explicit edge count, before the writer's seams and
/// rings, equals `StepReport::edges` plus every record's `removed_edges`.
#[derive(Clone, PartialEq, Eq, Hash, Debug)]
pub struct StepRegularization {
    /// Model face holding the ribbon: the face whose two decimal-rounded
    /// boundary wires overlap, the narrow step face removed from the file, or
    /// the face whose wire closes over a narrow wedge or loses a redundant
    /// straight boundary subdivision. A repair that follows
    /// another can name a face or edge of the writer's copy instead.
    pub face: catallax_topology::FaceId,
    /// The two straight edges bounding the collapsed ribbon: outer and
    /// contained inner, or the moved wall's and the kept wall's. For a boundary
    /// subdivision, these are the short edge and its collinear continuation.
    pub edges: [catallax_topology::EdgeId; 2],
    /// Neighbouring faces joined across that ribbon, or the two faces whose
    /// boundary subdivision was removed without joining faces.
    pub merged_faces: [catallax_topology::FaceId; 2],
    /// Proven displacement bound in millimetres, zero for a redundant subdivision.
    pub max_deviation: Rational,
    /// Faces this repair took out of the file.
    pub removed_faces: usize,
    /// Net explicit edges this repair took out of the file.
    pub removed_edges: usize,
}

/// One written face and the model face it covers.
///
/// A file may split one model face into several charts. Each record names a
/// reachable `ADVANCED_FACE`; together they cover the model's faces once.
#[derive(Clone, PartialEq, Eq, Hash, Debug)]
pub struct StepFaceRegion {
    /// Model face this file face belongs to.
    pub face: catallax_topology::FaceId,
    /// The `ADVANCED_FACE` name in the file.
    pub file_region: String,
    /// Exact `[[u_lo, u_hi], [v_lo, v_hi]]` chart of a spline patch.
    pub file_domain: Option<[[Rational; 2]; 2]>,
}

/// What an export wrote and how far it is from the exact model.
#[derive(Clone, PartialEq, Eq, Hash, Debug, Default)]
pub struct StepReport {
    /// Proven upper bound, in millimetres, on the distance between exported and exact geometry.
    /// Approximate parameter-map marks restrict this to the certified components.
    pub max_deviation: Rational,
    /// Proven upper bound, in millimetres, on the distance between the file and
    /// the exact definition: `max_deviation` plus the worst measured fit bound
    /// of the fitted rolling-ball faces written, which `max_deviation` does not
    /// include. It equals `max_deviation` for a file without fitted faces.
    /// [`write_step`] states it; `None` where a writer does not.
    pub definition_deviation: Option<Rational>,
    /// Intersection branches written as fitted splines.
    pub approximated_curves: usize,
    /// Vertices added for ring origins, natural poles, or periodic chart cuts.
    pub added_vertices: usize,
    /// Net explicit edges added by seams and shared-edge splits for periodic charts.
    pub added_edges: usize,
    /// Solids written.
    pub solids: usize,
    /// Faces written.
    pub faces: usize,
    /// Explicit EDGE_CURVE entities written, excluding implicit natural boundaries.
    pub edges: usize,
    /// Explicit VERTEX_POINT entities written.
    pub vertices: usize,
    /// Export-only topology changes, each with its own certified displacement.
    pub regularizations: Vec<StepRegularization>,
    /// Every written face, for writers that map file faces to model regions.
    /// Other writers leave it empty.
    pub face_map: Vec<StepFaceRegion>,
}

/// Checks a finished STEP file against the seam contract of [`Seams::Required`],
/// refusing `step.seam-unsupported` with the count of faces that break it.
/// Writers that take no [`StepOptions`] can be held to the contract this way.
pub fn check_seams(file: &[u8]) -> Result<(), catallax_numbers::Refusal> {
    seams::check(&String::from_utf8_lossy(file))
}

/// Writes `bodies` as one STEP AP242 file to `out`.
///
/// With [`Seams::Required`] the file is checked before any byte leaves; a file
/// that breaks the seam contract is refused with `step.seam-unsupported`.
pub fn write_step<W: Write>(
    model: &Model,
    bodies: &[BodyId],
    options: &StepOptions,
    dec: &mut Decider,
    out: &mut W,
) -> Answered<StepReport> {
    let answer = build_part(model, bodies, options, None, dec)?;
    let report = answer
        .value
        .write(&options.product_name, options.seams, dec, out)?;
    Ok(catallax_numbers::Answer {
        value: report,
        marks: answer.marks,
    })
}

/// [`write_step`] with face colours and layers. Each written face gets a
/// `STYLED_ITEM` with its colour on both sides, and each layer a
/// `PRESENTATION_LAYER_ASSIGNMENT` naming its faces. A face split into
/// several file faces styles each of them. Refuses `step.style-invalid` for
/// a colour channel outside zero to one, and `step.style-unsupported-body`
/// for a body with expanded charts, a drafted cylinder or faces the export
/// regularizes.
pub fn write_step_styled<W: Write>(
    model: &Model,
    bodies: &[BodyId],
    options: &StepOptions,
    styles: &BTreeMap<catallax_topology::FaceId, catallax_topology::FaceStyle>,
    dec: &mut Decider,
    out: &mut W,
) -> Answered<StepReport> {
    let answer = build_part_styled(model, bodies, options, None, styles, dec)?;
    let report = answer
        .value
        .write(&options.product_name, options.seams, dec, out)?;
    Ok(catallax_numbers::Answer {
        value: report,
        marks: answer.marks,
    })
}

/// Writes one body as a STEP AP242 file with its [`pmi::Pmi`].
///
/// Every dimension's nominal value is measured from the exact geometry, so
/// [`pmi::Size::nominal`] and [`pmi::Location::nominal`] are not read. The
/// geometry is the file [`write_step`] writes; the report is the same.
///
/// Refuses `step.pmi-invalid` for information that contradicts itself,
/// `step.pmi-not-measurable` for a dimension that does not fit its faces,
/// `step.pmi-face-not-written` when an item's face is not in the file, and
/// `step.pmi-unsupported-body` for a body whose faces this writer cannot
/// yet name: one with expanded charts or a drafted cylinder.
pub fn write_step_with_pmi<W: Write>(
    model: &Model,
    body: BodyId,
    options: &StepOptions,
    pmi: &pmi::Pmi<catallax_topology::FaceId>,
    dec: &mut Decider,
    out: &mut W,
) -> Answered<StepReport> {
    let answer = build_part(model, &[body], options, Some(pmi), dec)?;
    let report = answer
        .value
        .write(&options.product_name, options.seams, dec, out)?;
    Ok(catallax_numbers::Answer {
        value: report,
        marks: answer.marks,
    })
}

/// The entities a file already has for a product that places others, by number.
#[derive(Clone, Copy, Debug)]
pub struct ProductEntities {
    /// Its `PRODUCT_DEFINITION`.
    pub definition: u64,
    /// The `PRODUCT_DEFINITION_SHAPE` of that definition.
    pub shape: u64,
    /// Its shape representation.
    pub representation: u64,
    /// The representation context, with lengths in millimetres.
    pub context: u64,
    /// The millimetre.
    pub length_unit: u64,
}

/// A face of one of the parts a product places, as the file holds it.
#[derive(Clone, Debug)]
pub struct PlacedFace {
    /// The shape representation that holds the face.
    pub representation: u64,
    /// The outward normal of a flat face, which a datum target on it needs.
    pub normal: Option<[Rational; 3]>,
}

/// The data records of the information of a product that places others, to be added to
/// the file that holds it. Items name faces by their entity number there, each described
/// in `faces`. The records take numbers from `first` on; the number after the last
/// is returned with them.
///
/// Every dimension is written with the nominal it states: nothing is measured, and
/// nothing is checked against the faces' geometry. Refuses `step.pmi-invalid` for
/// information that contradicts itself or a dimension that states no nominal, and
/// `step.pmi-face-not-written` for an item on a face `faces` does not describe.
pub fn product_pmi_data(
    pmi: &pmi::Pmi<u64>,
    product: ProductEntities,
    faces: &BTreeMap<u64, PlacedFace>,
    first: u64,
    dec: &mut Decider,
) -> Result<(String, u64), catallax_numbers::Refusal> {
    pmi.validate()?;
    let mut graph = graph::Graph::default();
    let mut held = BTreeMap::new();
    let mut stand = |graph: &mut graph::Graph, number: u64| {
        let id = graph.add("HELD_ELSEWHERE", Vec::new());
        held.insert(id, number);
        id
    };
    let representation = stand(&mut graph, product.representation);
    let references = document::PartReferences {
        product: document::Product {
            definition: stand(&mut graph, product.definition),
            shape: stand(&mut graph, product.shape),
            representation,
            frame: representation,
        },
        context: stand(&mut graph, product.context),
        length_unit: stand(&mut graph, product.length_unit),
    };
    let mut held_faces = pmi::HeldFaces::default();
    let mut representations = BTreeMap::new();
    for (&number, face) in faces {
        held_faces
            .written
            .insert(number, vec![stand(&mut graph, number)]);
        let holder = *representations
            .entry(face.representation)
            .or_insert_with(|| stand(&mut graph, face.representation));
        held_faces.holders.insert(number, holder);
        if let Some(normal) = &face.normal {
            held_faces.normals.insert(number, normal.clone());
        }
    }
    let digits = StepOptions::default().significant_digits;
    let roots = pmi::emit_stated(&mut graph, &held_faces, references, pmi, digits, dec)?;
    Ok(graph.added_records(&roots, &held, first))
}

/// [`write_step_with_pmi`] which also says the entity numbers each of the body's faces
/// was written as, so that another product of the same file can name them.
pub fn write_step_with_faces<W: Write>(
    model: &Model,
    body: BodyId,
    options: &StepOptions,
    pmi: &pmi::Pmi<catallax_topology::FaceId>,
    dec: &mut Decider,
    out: &mut W,
) -> Answered<(StepReport, BTreeMap<catallax_topology::FaceId, Vec<u64>>)> {
    let answer = guarded(|| {
        catallax_numbers::reuse_operation_enclosures();
        pmi.validate()?;
        let mut answer = build_with_pmi(model, &[body], options, pmi, &BTreeMap::new(), dec)?;
        definition_deviation(model, &[body], &mut answer);
        Ok(answer)
    })?;
    let faces = answer.value.face_numbers();
    let report = answer
        .value
        .write(&options.product_name, options.seams, dec, out)?;
    Ok(catallax_numbers::Answer {
        value: (report, faces),
        marks: answer.marks,
    })
}

// The file's bound against the exact definition: what the writer moved plus
// the worst fitted carrier's measured distance to its definition.
fn definition_deviation(
    model: &Model,
    bodies: &[BodyId],
    answer: &mut catallax_numbers::Answer<document::PartDocument>,
) {
    if answer
        .marks
        .iter()
        .any(|mark| mark.code == "step.approximate-pipe-end")
    {
        return;
    }
    let fit = bodies
        .iter()
        .filter_map(|body| catallax_topology::fitted_face_bound(model, *body))
        .max()
        .unwrap_or_else(Rational::zero);
    answer.value.report.definition_deviation = Some(&answer.value.report.max_deviation + &fit);
}

fn build_part(
    model: &Model,
    bodies: &[BodyId],
    options: &StepOptions,
    pmi: Option<&pmi::Pmi<catallax_topology::FaceId>>,
    dec: &mut Decider,
) -> Answered<document::PartDocument> {
    build_part_styled(model, bodies, options, pmi, &BTreeMap::new(), dec)
}

// A failed check inside the writer refuses the file. Nothing is written yet.
fn guarded<T>(run: impl FnOnce() -> Answered<T>) -> Answered<T> {
    catallax_numbers::guard(run).and_then(|answer| answer)
}

fn build_part_styled(
    model: &Model,
    bodies: &[BodyId],
    options: &StepOptions,
    pmi: Option<&pmi::Pmi<catallax_topology::FaceId>>,
    styles: &BTreeMap<catallax_topology::FaceId, catallax_topology::FaceStyle>,
    dec: &mut Decider,
) -> Answered<document::PartDocument> {
    guarded(|| {
        // Every face, edge and vertex reads the same frames, centres and radii.
        // One export pays for each enclosure once, whether or not the caller's
        // allowance also built the body.
        catallax_numbers::reuse_operation_enclosures();
        let pmi = if let Some(pmi) = pmi {
            pmi.validate()?;
            (!pmi.is_empty()).then_some(pmi)
        } else {
            None
        };
        let mut answer = if let Some(pmi) = pmi {
            build_with_pmi(model, bodies, options, pmi, styles, dec)?
        } else {
            build_geometry(model, bodies, options, styles, dec)?
        };
        definition_deviation(model, bodies, &mut answer);
        Ok(answer)
    })
}

// The one body with information on its faces, whose faces are kept apart.
fn build_with_pmi(
    model: &Model,
    bodies: &[BodyId],
    options: &StepOptions,
    pmi: &pmi::Pmi<catallax_topology::FaceId>,
    styles: &BTreeMap<catallax_topology::FaceId, catallax_topology::FaceStyle>,
    dec: &mut Decider,
) -> Answered<document::PartDocument> {
    let [body] = bodies else {
        unreachable!("PMI is written for one body");
    };
    let charts = model
        .chart_expansion(*body)
        .is_some_and(catallax_topology::ChartExpansion::needs_cells);
    if charts || catallax_topology::DraftedCylinder::of_body(model, *body, dec)?.is_some() {
        return Err(catallax_numbers::Refusal::new(
            "step.pmi-unsupported-body",
            "manufacturing information is not written for a body with expanded charts or a drafted cylinder",
        ));
    }
    build_prepared(model, bodies, options, dec, true, Some(pmi), styles)
}

fn build_geometry(
    model: &Model,
    bodies: &[BodyId],
    options: &StepOptions,
    styles: &BTreeMap<catallax_topology::FaceId, catallax_topology::FaceStyle>,
    dec: &mut Decider,
) -> Answered<document::PartDocument> {
    let unstyled = || {
        if styles.is_empty() {
            Ok(())
        } else {
            Err(catallax_numbers::Refusal::new(
                "step.style-unsupported-body",
                "face colours and layers are not written for a body with expanded charts or a drafted cylinder",
            ))
        }
    };
    if bodies.iter().any(|body| {
        model
            .chart_expansion(*body)
            .is_some_and(catallax_topology::ChartExpansion::needs_cells)
    }) {
        unstyled()?;
        return rational_atlas::build(model, bodies, options, dec);
    }
    if let [body] = bodies
        && catallax_topology::DraftedCylinder::of_body(model, *body, dec)?.is_some()
    {
        unstyled()?;
        let spline_options = CertifiedSplineStepOptions {
            product_name: options.product_name.clone(),
            file_tolerance: options.curve_tolerance.clone(),
            decimal_places: options.significant_digits,
        };
        return certified_spline::oblique::build(model, *body, &spline_options, dec);
    }
    build_prepared(model, bodies, options, dec, false, None, styles)
}

fn build_prepared(
    model: &Model,
    bodies: &[BodyId],
    options: &StepOptions,
    dec: &mut Decider,
    face_regions: bool,
    pmi: Option<&pmi::Pmi<catallax_topology::FaceId>>,
    styles: &BTreeMap<catallax_topology::FaceId, catallax_topology::FaceStyle>,
) -> Answered<document::PartDocument> {
    let prepared = observe("step.regularize", &"export", dec, |dec| {
        regularize::prepare(model, bodies, options, dec)
    })?;
    if let Some(prepared) = prepared {
        if !styles.is_empty() {
            return Err(catallax_numbers::Refusal::new(
                "step.style-unsupported-body",
                "face colours and layers are not written for a body whose faces are regularized",
            ));
        }
        export::Exporter::new(&prepared.model, options, dec)
            .face_regions(face_regions)
            .regularizations(prepared.records, prepared.face_errors, prepared.edge_errors)
            .pmi(pmi.cloned())
            .build(&prepared.bodies)
    } else {
        export::Exporter::new(model, options, dec)
            .face_regions(face_regions)
            .pmi(pmi.cloned())
            .styles(styles.clone())
            .build(bodies)
    }
}

pub(crate) fn observe<T>(
    operation: &str,
    id: &impl ToString,
    dec: &mut Decider,
    run: impl FnOnce(&mut Decider) -> Result<T, catallax_numbers::Refusal>,
) -> Result<T, catallax_numbers::Refusal> {
    let span = catallax_numbers::OperationSpan::begin("brep", id, operation, dec);
    let result = run(dec);
    span.finish(dec, result.as_ref().err(), None);
    result
}

/// Writes a certified body with rolling-envelope faces. `max_deviation` bounds
/// the file against the represented model; compose it with the model's
/// definition certificate. An absent complete-file bound or a bound over the
/// requested tolerance refuses without writing.
pub fn write_rolling_junction_step<W: Write>(
    model: &Model,
    body: BodyId,
    options: &CertifiedSplineStepOptions,
    dec: &mut Decider,
    out: &mut W,
) -> Answered<StepReport> {
    let mut bytes = Vec::new();
    let answer = write_step(
        model,
        &[body],
        &StepOptions {
            product_name: options.product_name.clone(),
            curve_tolerance: options.file_tolerance.clone(),
            significant_digits: options.decimal_places.saturating_add(2),
            seams: Seams::Legacy,
        },
        dec,
        &mut bytes,
    )?;
    if answer.value.definition_deviation.is_none() {
        return Err(catallax_numbers::Refusal::new(
            "step.complete-file-bound-unestablished",
            "the approximate export has only component bounds, not a uniform complete-file bound",
        ));
    }
    if answer.value.max_deviation > options.file_tolerance {
        return Err(catallax_numbers::Refusal::new(
            "step.tolerance-not-reached",
            format!(
                "rounded geometry reaches {} mm, exceeding the requested {} mm file tolerance",
                answer.value.max_deviation, options.file_tolerance
            ),
        ));
    }
    out.write_all(&bytes)
        .map_err(|error| catallax_numbers::Refusal::new("step.io-error", error.to_string()))?;
    Ok(answer)
}

/// Writes a massless surface envelope and separately selected unit-density
/// surrogate solids. This opt-in representation contains no material metadata.
/// Ordinary [`write_step`] preserves each input's solid or surface body kind.
pub fn write_stand_in_step<W: Write>(
    model: &Model,
    envelope: BodyId,
    bodies: &[BodyId],
    options: &StepOptions,
    dec: &mut Decider,
    out: &mut W,
) -> Answered<StepReport> {
    catallax_numbers::reuse_operation_enclosures();
    let answer =
        guarded(|| export::Exporter::new(model, options, dec).build_stand_in(envelope, bodies))?;
    let report = answer
        .value
        .write(&options.product_name, options.seams, dec, out)?;
    Ok(catallax_numbers::Answer {
        value: report,
        marks: answer.marks,
    })
}

#[cfg(test)]
mod tests;
