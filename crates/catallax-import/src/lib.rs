//! STEP and IGES import with bounded, recorded gap repair.
//!
//! The contract is `docs/pieces/08-step-import-repair.md`. This module holds the
//! wire types that cross the application boundary: the proposals an import
//! returns, the decisions an application passes back, the persisted change
//! record and the typed refusals. Numbers are decimal strings in millimetres.

mod wire;

pub use wire::*;
/// AP242 product definitions, occurrence placements, colour and semantic PMI.
pub mod assembly;
/// Solids from the arrays of a USD `BrepArray` prim.
pub mod brep_array;
mod build;
mod clean;
mod cone;
mod consume;
/// Verified entity correspondence between two completed imports.
pub mod correspondence;
mod curved;
mod cylinder_radius;
mod deviation;
/// Transactional direct edits with retained imported source and numerical results.
pub mod direct;
mod exact;
mod gap;
/// Retained STEP geometry declarations for tolerant import.
pub mod geometry_source;
mod hull;
mod hyperbola;
mod iges;
/// The explicit IGES repair route: a caller's policy, the record and the derived bodies.
pub mod iges_repair;
mod iges_revolution;
mod iges_sew;
mod iges_source;
mod incidence;
mod incidence_arithmetic;
mod incidence_circle;
mod incidence_curved;
mod incidence_features;
mod incidence_repair;
mod incidence_straight;
mod intersect;
/// Closed triangle mesh import with exact validity and winding queries.
pub mod mesh;
/// Numerical STEP admission with separate source repair and numerical evidence.
pub mod numerical;
mod part21;
mod planar_arithmetic;
mod planar_deviation;
mod planar_incidence;
/// Read and edit AP242 manufacturing information.
pub mod pmi;
mod prism;
mod recognize;
/// The tolerance a Catallax numerical export records in its file.
pub mod recorded;
mod repair;
mod request;
/// Open scans as reference data, never solids.
pub mod scan;
mod sheet;
mod spline_build;
mod spline_embedding;
mod step_text;
/// Source topology with individual, capped vertex and edge tolerances.
pub mod tolerant;

pub use assembly::read_step_styles;
pub use build::{build_file, build_solid, build_surface_model};
pub use consume::{import_iges_bodies, import_step_bodies, sha256_hex};
pub use gap::{ImportOptions, propose, propose_source};
pub use iges::{
    SourceFormat, read_iges, read_iges_assembly, read_iges_names, read_iges_styles,
    read_iges_with_decider,
};
pub use iges_repair::{
    IGES_REPAIR_FORMAT, IgesRepairOperation, IgesRepairPolicy, IgesRepairRecord, OpenedIges,
    apply_iges_repair, import_iges_repaired, open_iges, reopen_iges,
};
pub use incidence::measure_incidence;
pub use intersect::check_self_intersection;
pub use pmi::{
    GraphicCallout, GraphicPlane, PmiEdit, SkippedPmi, StepPmi, patch_step_pmi, read_step_pmi,
};
pub use recognize::*;
pub use repair::{Imported, apply, apply_source, canonical_bytes, rebuild, rebuild_source};
pub use request::with_deadline;

catallax_numbers::transfer_json!(RepairRecord);
