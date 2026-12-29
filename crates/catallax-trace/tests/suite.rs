//! Every integration test of this crate in one program: each file is a module.
//! `python3 tools/checks/suites.py --write` writes the list.

// Several files share a helper by its path, and one is named like the file that uses it.
#![allow(clippy::duplicate_mod, clippy::module_inception)]

#[path = "b02_seam.rs"]
mod b02_seam;
#[path = "conic.rs"]
mod conic;
#[path = "curve_arc.rs"]
mod curve_arc;
#[path = "curve_build.rs"]
mod curve_build;
#[path = "curve_cache.rs"]
mod curve_cache;
#[path = "curve_compat.rs"]
mod curve_compat;
#[path = "curve_curve.rs"]
mod curve_curve;
#[path = "curve_fit.rs"]
mod curve_fit;
#[path = "curve_global.rs"]
mod curve_global;
#[path = "curve_on_surface.rs"]
mod curve_on_surface;
#[path = "curve_polar.rs"]
mod curve_polar;
#[path = "curve_solve.rs"]
mod curve_solve;
#[path = "curve_surface.rs"]
mod curve_surface;
#[path = "drop_curve.rs"]
mod drop_curve;
#[path = "fillet_intersector.rs"]
mod fillet_intersector;
#[path = "fillet_trace.rs"]
mod fillet_trace;
#[path = "foundation.rs"]
mod foundation;
#[path = "intersector.rs"]
mod intersector;
#[path = "line_clip.rs"]
mod line_clip;
#[path = "local_solve.rs"]
mod local_solve;
#[path = "offset_curve_surface.rs"]
mod offset_curve_surface;
#[path = "offset_extend.rs"]
mod offset_extend;
#[path = "output_curves.rs"]
mod output_curves;
#[path = "plane.rs"]
mod plane;
#[path = "rolling_ball.rs"]
mod rolling_ball;
#[path = "search.rs"]
mod search;
#[path = "solver_behaviour.rs"]
mod solver_behaviour;
#[path = "spline.rs"]
mod spline;
#[path = "spline_storage.rs"]
mod spline_storage;
#[path = "surface_build.rs"]
mod surface_build;
#[path = "surface_cache.rs"]
mod surface_cache;
#[path = "surface_drop.rs"]
mod surface_drop;
#[path = "surface_eval.rs"]
mod surface_eval;
#[path = "surface_extend.rs"]
mod surface_extend;
#[path = "surface_offset.rs"]
mod surface_offset;
#[path = "surface_solve.rs"]
mod surface_solve;
#[path = "surface_surface.rs"]
mod surface_surface;
#[path = "tangent_traces.rs"]
mod tangent_traces;
