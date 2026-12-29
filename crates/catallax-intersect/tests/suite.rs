//! Every integration test of this crate in one program: each file is a module.
//! `python3 tools/checks/suites.py --write` writes the list.

// Several files share a helper by its path, and one is named like the file that uses it.
#![allow(clippy::duplicate_mod, clippy::module_inception)]

#[path = "bezier_curve_queries.rs"]
mod bezier_curve_queries;
#[path = "bezier_pairs.rs"]
mod bezier_pairs;
#[path = "bezier_sections.rs"]
mod bezier_sections;
#[path = "circle_patch.rs"]
mod circle_patch;
#[path = "cone_torus.rs"]
mod cone_torus;
#[path = "conic_sections.rs"]
mod conic_sections;
#[path = "curve_questions.rs"]
mod curve_questions;
#[path = "curve_surface.rs"]
mod curve_surface;
#[path = "cylinder_patches.rs"]
mod cylinder_patches;
#[path = "cylinder_torus.rs"]
mod cylinder_torus;
#[path = "finite_spline_equivalence.rs"]
mod finite_spline_equivalence;
#[path = "finite_straight_splines.rs"]
mod finite_straight_splines;
#[path = "math_oracle.rs"]
mod math_oracle;
#[path = "pair_trace.rs"]
mod pair_trace;
#[path = "parallel_cones.rs"]
mod parallel_cones;
#[path = "patch_atlas.rs"]
mod patch_atlas;
#[path = "patch_cone_torus.rs"]
mod patch_cone_torus;
#[path = "patch_plane.rs"]
mod patch_plane;
#[path = "patch_quadric.rs"]
mod patch_quadric;
#[path = "patches_apart.rs"]
mod patches_apart;
#[path = "query_properties.rs"]
mod query_properties;
#[path = "rolling_pipe_lines.rs"]
mod rolling_pipe_lines;
#[path = "spline_curves.rs"]
mod spline_curves;
#[path = "spline_end_meetings.rs"]
mod spline_end_meetings;
#[path = "surface_pairs.rs"]
mod surface_pairs;
#[path = "traces.rs"]
mod traces;
#[path = "translation_meetings.rs"]
mod translation_meetings;
