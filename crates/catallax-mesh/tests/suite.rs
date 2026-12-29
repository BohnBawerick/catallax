//! Every integration test of this crate in one program: each file is a module.
//! `python3 tools/checks/suites.py --write` writes the list.

// Several files share a helper by its path, and one is named like the file that uses it.
#![allow(clippy::duplicate_mod, clippy::module_inception)]

#[path = "imported_splines.rs"]
mod imported_splines;
#[path = "native_boundaries.rs"]
mod native_boundaries;
#[path = "native_trim_reconstruction.rs"]
mod native_trim_reconstruction;
#[path = "periodic_seam.rs"]
mod periodic_seam;
#[path = "pole_caps.rs"]
mod pole_caps;
#[path = "preview_boundary.rs"]
mod preview_boundary;
#[path = "step_ways.rs"]
mod step_ways;
