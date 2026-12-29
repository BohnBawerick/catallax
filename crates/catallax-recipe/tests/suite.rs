//! Every integration test of this crate in one program: each file is a module.
//! `python3 tools/checks/suites.py --write` writes the list.

// Several files share a helper by its path, and one is named like the file that uses it.
#![allow(clippy::duplicate_mod, clippy::module_inception)]

#[path = "all_faces.rs"]
mod all_faces;
#[path = "fillet_overflow.rs"]
mod fillet_overflow;
#[path = "loft_migration.rs"]
mod loft_migration;
#[path = "p5_migration.rs"]
mod p5_migration;
#[path = "primitives.rs"]
mod primitives;
#[path = "recipe.rs"]
mod recipe;
#[path = "scan_import.rs"]
mod scan_import;
#[path = "screw_sweeps.rs"]
mod screw_sweeps;
#[path = "spline_paths.rs"]
mod spline_paths;
#[path = "variable_fillets.rs"]
mod variable_fillets;
