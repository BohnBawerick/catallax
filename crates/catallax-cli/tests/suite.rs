//! Every integration test of this crate in one program: each file is a module.
//! `python3 tools/checks/suites.py --write` writes the list.

// Several files share a helper by its path, and one is named like the file that uses it.
#![allow(clippy::duplicate_mod, clippy::module_inception)]

#[path = "bounded.rs"]
mod bounded;
#[path = "conic_booleans.rs"]
mod conic_booleans;
#[path = "exchange.rs"]
mod exchange;
#[path = "fitted_compare.rs"]
mod fitted_compare;
#[path = "graded_fields.rs"]
mod graded_fields;
#[path = "graded_walls.rs"]
mod graded_walls;
#[path = "iges.rs"]
mod iges;
#[path = "m19_print_verdict.rs"]
mod m19_print_verdict;
#[path = "measurement.rs"]
mod measurement;
#[path = "name_edit.rs"]
mod name_edit;
#[path = "numerical.rs"]
mod numerical;
#[path = "numerical_loft_routing.rs"]
mod numerical_loft_routing;
#[path = "numerical_loft_source.rs"]
mod numerical_loft_source;
#[path = "numerical_step.rs"]
mod numerical_step;
#[path = "operation_trace.rs"]
mod operation_trace;
#[path = "p4_work.rs"]
mod p4_work;
#[path = "printing.rs"]
mod printing;
#[path = "threads.rs"]
mod threads;
#[path = "verification.rs"]
mod verification;
