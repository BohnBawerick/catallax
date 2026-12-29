//! Every integration test of this crate in one program: each file is a module.
//! `python3 tools/checks/suites.py --write` writes the list.

// Several files share a helper by its path, and one is named like the file that uses it.
#![allow(clippy::duplicate_mod, clippy::module_inception)]

#[path = "affine_spline_hits.rs"]
mod affine_spline_hits;
#[path = "algebraic.rs"]
mod algebraic;
#[path = "analytic.rs"]
mod analytic;
#[path = "atlas_axis_sections.rs"]
mod atlas_axis_sections;
#[path = "atlas_pair.rs"]
mod atlas_pair;
#[path = "atlas_piecewise_carrier.rs"]
mod atlas_piecewise_carrier;
#[path = "atlas_polynomial_bounds.rs"]
mod atlas_polynomial_bounds;
#[path = "bezier_extrusion.rs"]
mod bezier_extrusion;
#[path = "binary64.rs"]
mod binary64;
#[path = "bspline.rs"]
mod bspline;
#[path = "curve_offset.rs"]
mod curve_offset;
#[path = "decisions.rs"]
mod decisions;
#[path = "generated.rs"]
mod generated;
#[path = "handover.rs"]
mod handover;
#[path = "m11_offset_engine.rs"]
mod m11_offset_engine;
#[path = "m11_offset_spine.rs"]
mod m11_offset_spine;
#[path = "m27_spline_fillet.rs"]
mod m27_spline_fillet;
#[path = "m8_carrier_input.rs"]
mod m8_carrier_input;
#[path = "numerical_rolling_ball.rs"]
mod numerical_rolling_ball;
#[path = "nurbs_work.rs"]
mod nurbs_work;
#[path = "oblique_draft.rs"]
mod oblique_draft;
#[path = "offset_definition.rs"]
mod offset_definition;
#[path = "offset_pair.rs"]
mod offset_pair;
#[path = "oracle.rs"]
mod oracle;
#[path = "parallel.rs"]
mod parallel;
#[path = "parameters.rs"]
mod parameters;
#[path = "patch_pair.rs"]
mod patch_pair;
#[path = "patches_apart.rs"]
mod patches_apart;
#[path = "poses.rs"]
mod poses;
#[path = "rational_patches.rs"]
mod rational_patches;
#[path = "rolling_cone_pipe.rs"]
mod rolling_cone_pipe;
#[path = "rolling_envelope.rs"]
mod rolling_envelope;
#[path = "rolling_mitre.rs"]
mod rolling_mitre;
#[path = "rolling_pipe.rs"]
mod rolling_pipe;
#[path = "rolling_saddle.rs"]
mod rolling_saddle;
#[path = "rolling_sphere.rs"]
mod rolling_sphere;
#[path = "rolling_torus.rs"]
mod rolling_torus;
#[path = "spline_fillet.rs"]
mod spline_fillet;
#[path = "spline_revolution.rs"]
mod spline_revolution;
#[path = "store.rs"]
mod store;
#[path = "turned_patch.rs"]
mod turned_patch;
#[path = "uncertainty.rs"]
mod uncertainty;
