//! Every integration test of this crate in one program: each file is a module.
//! `python3 tools/checks/suites.py --write` writes the list.

// Several files share a helper by its path.
#![allow(clippy::duplicate_mod)]

#[path = "face_threads.rs"]
mod face_threads;
#[path = "fixtures.rs"]
mod fixtures;
#[path = "measurement.rs"]
mod measurement;
#[path = "solid_gap.rs"]
mod solid_gap;
#[path = "spline_bounds.rs"]
mod spline_bounds;
