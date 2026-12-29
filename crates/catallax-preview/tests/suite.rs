//! Every integration test of this crate in one program: each file is a module.
//! `python3 tools/checks/suites.py --write` writes the list.

// Several files share a helper by its path, and one is named like the file that uses it.
#![allow(clippy::duplicate_mod, clippy::module_inception)]

#[path = "eval_analytic.rs"]
mod eval_analytic;
#[path = "eval_spline.rs"]
mod eval_spline;
#[path = "gpu_mesher.rs"]
mod gpu_mesher;
