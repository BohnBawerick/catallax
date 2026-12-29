//! Every integration test of this crate in one program: each file is a module.
//! `python3 tools/checks/suites.py --write` writes the list.

// Several files share a helper by its path, and one is named like the file that uses it.
#![allow(clippy::duplicate_mod, clippy::module_inception)]

#[path = "algebraic_definitions.rs"]
mod algebraic_definitions;
#[path = "algebraic_gcd.rs"]
mod algebraic_gcd;
#[path = "arithmetic_count.rs"]
mod arithmetic_count;
#[path = "bounded.rs"]
mod bounded;
#[path = "certificates.rs"]
mod certificates;
#[path = "certified_equations.rs"]
mod certified_equations;
#[path = "coordinate_reconstruction.rs"]
mod coordinate_reconstruction;
#[path = "decisions.rs"]
mod decisions;
#[path = "enclosures.rs"]
mod enclosures;
#[path = "exact.rs"]
mod exact;
#[path = "local_certificates.rs"]
mod local_certificates;
#[path = "pi_reuse.rs"]
mod pi_reuse;
#[path = "polynomials.rs"]
mod polynomials;
#[path = "records.rs"]
mod records;
#[path = "root_isolation.rs"]
mod root_isolation;
#[path = "run_ahead.rs"]
mod run_ahead;
#[path = "uncharged_memo.rs"]
mod uncharged_memo;
