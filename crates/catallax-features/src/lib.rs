//! Recipe-based B-rep features with retained exact definitions.
//!
//! [`evaluate`] builds stock solids, sketches, extrusions, straight-path sweeps,
//! revolutions, rational lofts, elementary fillets and chamfers, booleans, exact
//! body patterns, mirrors and analytic distance features.
//! Every returned face has canonical recipe origins, including faces split or merged
//! by a boolean. The model remains compatible with `catallax-measure` and
//! `catallax-step`; the legacy CLI protocol is not extended.
//!
//! Body-copy placements may be algebraic.
//! [`evaluate_certified`] additionally builds the checked inward elliptic-offset
//! prism family with genuine spline geometry and a complete geometry-bound record.
//! Its retained exact definition remains the target for later offsets and properties.
//! Unsupported legal geometry keeps an explicit coverage refusal; a surface enum
//! variant is not general feature or boolean coverage. `docs/RECIPE.md` sections
//! 7.14 and 7.15 record the remaining legal-input coverage gaps.
//!
//! ```
//! use catallax_features::evaluate;
//! use catallax_numbers::Decider;
//! use catallax_recipe::Recipe;
//!
//! let recipe = Recipe::parse(r#"{
//!   "format":"catallax-recipe/3", "name":"tube",
//!   "steps":[
//!     {"id":"section","op":"sketch",
//!      "plane":{"rotation":["1","0","0","0"],"translation":["0","0","0"]},
//!      "loops":[[{"kind":"circle","id":"wall","centre":["0","0"],"radius":"2"}]]},
//!     {"id":"tube","op":"extrude","profile":"section","distance":"3"}
//!   ], "result":"tube"
//! }"#)?;
//! let built = evaluate(&recipe, &mut Decider::default())?;
//! for face in built.model.faces_of_body(built.result) {
//!     println!("{:?}", built.model.face_origins(face));
//! }
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod angle_plan;
mod boolean_tolerant;
mod certified;
/// Exact setback definitions retained beside their topology.
pub mod chamfer;
mod chamfer_build;
mod circular_build;
/// Convex coaxial cells with complete circular plane, cylinder and sphere joins.
pub mod circular_skin;
mod cone_build;
mod cone_rounded;
/// Exact complete conical cells and analytic meeting sections.
pub mod cone_skin;
/// Finite rotational normal sweeps of conical bands and circular caps.
pub mod cone_sweep;
/// Complete capped-cylinder distance and normal-sweep definitions.
pub mod cylinder_skin;
mod deform;
mod distance_build;
/// Exact neutral-curve definitions for analytic draft supports.
pub mod draft;
mod draft_build;
mod edge_blend;
/// Definition-native first-hit limits and their exact boundary assembly.
pub mod end_condition;
mod evaluate;
mod extrude;
mod fill;
/// Exact elementary rolling-ball definitions retained beside their topology.
pub mod fillet;
mod fillet_build;
/// Exact spherical corners where three perpendicular convex strips meet.
pub mod fillet_corner;
/// A smooth closed body from a cage of flat faces.
pub mod form;
/// Editable numerical sweeps with guides, twist and helical paths.
pub mod general_sweep;
pub mod grade;
/// Shared exact plane definitions for source-sampled graded walls.
pub mod graded_wall;
/// Definition-based hole meridians, shared with independent field compilation.
pub mod hole;
/// Explicit transactional STEP replacement and bounded multiple-solid admission.
pub mod import_edit;
/// Verified, atomic replacement of every STEP import using one immutable file.
pub mod import_replace;
/// Lattice cell templates and parameter checks, shared with the field kernel.
pub mod lattice;
mod loft;
pub mod loft_proposal;
mod mesh_import;
mod mesh_ops;
/// Separate checked numerical edit definitions and replay.
pub mod numerical;
/// Approximate embedding of retained topology and carriers for numerical admission.
pub mod numerical_embedding;
mod offset_fit;
mod offset_path;
mod placement;
mod planar_distance;
mod planar_face;
/// Exact face, edge and vertex distance-neighbourhood definitions.
pub mod polyhedral_offset;
/// Exact bounded convex plane arrangements shared by the independent kernels.
pub mod polyhedron;
/// Exact or fitted for one operation: the quick look and the cap tiers.
pub mod predictor;
mod profile;
/// Closed-skin radial distance and normal-sweep definitions.
pub mod radial;
mod refusal_limit;
mod revolution_body;
mod revolve;
mod rounded_polyhedron;
/// Selected convex planar sheets and their bounded analytic projection sectors.
pub mod sharp_planar;
/// Sharp selected-face normal images and their exact projection sectors.
pub mod sharp_thicken;
/// Envelope stand-in bodies for field-only features (PRD section 7).
pub mod stand_in;
mod stock;
mod surface_tools;
mod sweep;
mod tapered_extrude;
mod tapered_fit;
mod wrap;

pub use angle_plan::{AnglePlan, BuiltAngle};
/// How [`TolerantEvaluation::bodies`] gives each body.
pub use catallax_import::tolerant::opened::BodyView;
pub use certified::{
    BodyCertificate, CertificateKey, CertifiedBuilt, EnvelopeRegion, JunctionCertificate,
    PrismTarget, SaddleRegion, SphereBandRegion, certify_junction,
};
pub use deform::DeformBounds;
pub use distance_build::spline_prism::OffsetBounds;
pub use draft_build::ConsumedFace;
pub use evaluate::{
    BuildError, Built, EvaluationCheckpoint, EvaluationOutcome, HoleEvaluation, HoleRetryEnd,
    ImportFiles, NumericalFilletEvaluation, NumericalHoleBuilt, OpenedFiles, StandIn,
    TolerantEvaluation, evaluate, evaluate_certified, evaluate_incremental,
    evaluate_incremental_outcome, evaluate_incremental_with_files, evaluate_numerical,
    evaluate_numerical_hole, evaluate_outcome_with_opened, evaluate_part_with_files,
    evaluate_with_files, evaluate_with_numerical_hole, fitted_verdict, numerical_hole_eligible,
    replay_numerical, result_ancestry, retry_numerical_hole,
};
pub use extrude::extrude;
pub use offset_fit::{EllipticOffsetFit, OffsetSpanBound, fit_elliptic_offset};
pub use offset_path::{
    OffsetChecks, OffsetPath, default_tolerance as default_offset_tolerance, offset_recipe_path,
};
pub use placement::{
    check_face_profile, copy_origin, face_placement, mirror_placement, pattern_placement,
};
pub use profile::Profile;
pub use revolve::revolve;
pub use stock::evaluate_canonical_stock;
pub use surface_tools::spline_sheet;
pub use tapered_extrude::extrude_tapered;
