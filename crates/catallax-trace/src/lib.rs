//! Spline-intersection tracing adapted from NVIDIA USD BRep SMLib.
//!
//! Everything this crate returns is an unproved floating-point candidate.
//! Nothing here decides a Catallax answer: a traced point or curve becomes
//! part of a result only after Catallax's own exact proofs accept it, and a
//! candidate those proofs reject is a typed refusal, never a near-enough
//! answer. SMLib's tolerances steer the search here; they are never a
//! Catallax acceptance rule.
//!
//! The port follows the unit order of the M25 scope study. Each module names
//! its SMLib source and, where one exists, the rust-brep unit it adapts. Each
//! unit is gated against the pinned C++ SMLib through saved oracle fixtures
//! under `tests/fixtures`; Cargo never builds or links C++.
//!
//! The switches of [`surface_intersector::TraceFixes`] turn on tracer fixes
//! adapted from solidcore's port of the SolidCraft SMLib fork. The pinned
//! SMLib has none of them, so they have no oracle fixture. They are off by
//! default, and `tests/tangent_traces.rs` states the candidates each gives.
//!
//! Arithmetic is IEEE binary64 without fused multiply-add, and the inverse
//! trigonometric functions come from `libm`, so a candidate is the same on
//! every machine and at every thread count.

// Ported comparisons reproduce SMLib's exact floating-point tests, including
// equality against sentinels and against 0.0 and 1.0.
#![allow(clippy::float_cmp)]

mod analytic_curve;
mod circle;
#[cfg(test)]
extern crate self as catallax_trace;

pub mod conic;
pub mod curve;
pub mod curve_arc;
pub mod curve_build;
pub mod curve_cache;
pub mod curve_compat;
pub mod curve_curve;
pub mod curve_degen;
pub mod curve_edit;
pub mod curve_fit;
pub mod curve_global;
pub mod curve_nlib;
pub mod curve_on_surface;
pub mod curve_solve;
pub mod curve_surface;
pub mod curve_surface_global;
pub mod extent;
pub mod fillet_intersector;
pub mod geometry;
pub mod global_solver;
pub mod hermite;
pub mod iges_curve;
pub mod line;
pub mod line_surface;
pub mod local_solve;
pub mod matrix;
pub mod plane;
pub mod polar_box;
pub mod polynomial;
pub mod pseudo_box;
pub mod rolling_ball;
pub mod scalar;
mod search_math;
mod singular_splits;
pub mod solution;
pub mod spline;
pub mod surface_build;
pub mod surface_cache;
pub mod surface_curves;
pub mod surface_drop;
pub mod surface_drop_curve;
pub mod surface_drop_general;
pub mod surface_eval;
pub mod surface_extend;
pub mod surface_global;
pub mod surface_intersector;
pub mod surface_offset;
pub mod surface_solve;
pub mod surface_surface;
pub mod surface_trace;
pub mod surface_work;
mod tangent_contacts;
mod tangent_curves;
mod tangent_tracer;
pub mod vector;

/// Why a ported routine produced no value.
///
/// The two kinds mirror SMLib's `SM_ERR` and `SM_ERR_INVALID_INPUT`, which
/// the differential gate compares exactly.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Fault {
    /// A degenerate or unsupported configuration (`SM_ERR`).
    Degenerate,
    /// Input outside the routine's domain (`SM_ERR_INVALID_INPUT`).
    InvalidInput,
}
