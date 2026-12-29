//! Every integration test of this crate in one program: each file is a module.
//! `python3 tools/checks/suites.py --write` writes the list.

// Several files share a helper by its path, and one is named like the file that uses it.
#![allow(clippy::duplicate_mod, clippy::module_inception)]

#[path = "contract.rs"]
mod contract;
#[path = "imprint.rs"]
mod imprint;
#[path = "imprint_workers.rs"]
mod imprint_workers;
#[path = "maximal.rs"]
mod maximal;
#[path = "oracles.rs"]
mod oracles;
#[path = "properties.rs"]
mod properties;
#[path = "provenance.rs"]
mod provenance;
#[path = "shared_state.rs"]
mod shared_state;
#[path = "stages.rs"]
mod stages;
#[path = "sub_tolerance_gap.rs"]
mod sub_tolerance_gap;
#[path = "surface_witness.rs"]
mod surface_witness;
#[path = "torus_charts.rs"]
mod torus_charts;
