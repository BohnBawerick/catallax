//! Every integration test of this crate in one program: each file is a module.
//! `python3 tools/checks/suites.py --write` writes the list.

// Several files share a helper by its path, and one is named like the file that uses it.
#![allow(clippy::duplicate_mod, clippy::module_inception)]

#[path = "bodies.rs"]
mod bodies;
#[path = "builders.rs"]
mod builders;
#[path = "faults.rs"]
mod faults;
#[path = "geometry.rs"]
mod geometry;
#[path = "numerical_analytic.rs"]
mod numerical_analytic;
#[path = "numerical_cones.rs"]
mod numerical_cones;
#[path = "numerical_copy_tags.rs"]
mod numerical_copy_tags;
#[path = "numerical_import_gap.rs"]
mod numerical_import_gap;
#[path = "numerical_pair_search.rs"]
mod numerical_pair_search;
#[path = "numerical_periodic.rs"]
mod numerical_periodic;
#[path = "numerical_recorded.rs"]
mod numerical_recorded;
#[path = "numerical_shells.rs"]
mod numerical_shells;
#[path = "numerical_tolerance_rules.rs"]
mod numerical_tolerance_rules;
#[path = "numerical_trim.rs"]
mod numerical_trim;
#[path = "offset_generated_set.rs"]
mod offset_generated_set;
#[path = "skin_moves.rs"]
mod skin_moves;
#[path = "surface_extension.rs"]
mod surface_extension;
#[path = "surface_fans.rs"]
mod surface_fans;
#[path = "surface_thickening.rs"]
mod surface_thickening;
#[path = "wires.rs"]
mod wires;
