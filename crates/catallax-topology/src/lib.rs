//! Piece 3 of catallax: faces and edges.
//!
//! The boundary representation over exact curved geometry: bodies, lumps,
//! shells, faces, loops, coedges, edges and vertices; primitive solids; and
//! topology checks.
//!
//! The contract is `docs/pieces/03-topology.md`.

// The tests inside this crate share fixtures with the tests under `tests/`,
// which name the crate from outside.
#[cfg(test)]
extern crate self as catallax_topology;
/// A body as plain tables, for the tests here and under `tests/`.
#[cfg(test)]
#[path = "../tests/common/parts.rs"]
mod parts;

mod bezier_extrusion;
mod build;
mod check;
mod crossing;
mod edit;
mod entity;
mod fit;
mod follow;
mod linear_fillet;
mod lines;
mod model;
/// Numerical bodies with explicit finite trims and recorded checks.
pub mod numerical;
mod oblique_draft;
mod pieces;
mod placement;
mod rational_atlas;
mod rational_patch;
mod region;
mod rolling_junction;
mod rolling_mitre;
mod spline_prism;
mod style;
mod told;
mod trace;
mod transform;
mod validity;
mod wire;

pub use bezier_extrusion::{BezierExtrusionBand, BezierExtrusionWall, WallStep};
pub use build::{block, block_in_frame, cone, cylinder, empty, sphere, torus};
pub use edit::{BodyEdit, EdgeUse, Shells, UseCopy, UseEnds};
pub use entity::{
    Body, BodyId, BodyKind, Coedge, CoedgeId, Edge, EdgeId, Face, FaceId, Loop, LoopId, Lump,
    LumpId, Sense, Shell, ShellId, Tolerance, ToleranceBasis, Vertex, VertexId, Wire,
};
pub use fit::{FIT_MARK, fitted_bound, fitted_face_bound, with_fit_mark, without_fit_mark};
pub use follow::{Followed, LoopEdge, face_region, follow_loop, widest_gap};
pub use linear_fillet::LinearFilletBand;
pub use lines::{Crossings, Hit, Lines, Skin};
pub use model::{
    BodyIncidence, EntityCounts, Journal, Model, Reads, Relocate, Remap, TopologyFault,
};
pub use oblique_draft::DraftedCylinder;
pub use placement::{CommonFrame, Placement, common_frame, made_from};
pub use rational_atlas::{AtlasFaceGroup, ChartExpansion, coalesce_rational_charts};
pub use rational_patch::{EMBEDDED_PATCH_ROWS, RationalPatchFace};
pub use rolling_junction::{
    band_cap, envelope_retains_chart, envelope_rows, partial_pipe_rows, pipe_outward, pipe_rows,
    saddle_added, saddle_rows,
};
pub use rolling_mitre::RollingMitreBand;
pub use spline_prism::SplinePrism;
pub use style::FaceStyle;
pub use told::BodyFacts;
pub use trace::{BodyCheck, Trace, TraceForm, TracePath};
pub use transform::{counterparts, rejoined_body, substituted_body, transformed_body};
pub use validity::{ShellMeasure, ShellPlace, ToleranceCheck};
pub use wire::spline_wire;
