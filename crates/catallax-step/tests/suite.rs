//! Every integration test of this crate in one program: each file is a module.
//! `python3 tools/checks/suites.py --write` writes the list.

// Several files share a helper by its path, and one is named like the file that uses it.
#![allow(clippy::duplicate_mod, clippy::module_inception)]

#[path = "algebraic.rs"]
mod algebraic;
#[path = "contract.rs"]
mod contract;
#[path = "deviation.rs"]
mod deviation;
#[path = "fillet_export_budget.rs"]
mod fillet_export_budget;
#[path = "intersections.rs"]
mod intersections;
#[path = "numerical_analytic.rs"]
mod numerical_analytic;
#[path = "numerical_atlas_component.rs"]
mod numerical_atlas_component;
#[path = "numerical_check_once.rs"]
mod numerical_check_once;
#[path = "numerical_cones.rs"]
mod numerical_cones;
#[path = "numerical_curved.rs"]
mod numerical_curved;
#[path = "numerical_cylinder_chart.rs"]
mod numerical_cylinder_chart;
#[path = "numerical_cylinder_incidence.rs"]
mod numerical_cylinder_incidence;
#[path = "numerical_native.rs"]
mod numerical_native;
#[path = "numerical_native_joins.rs"]
mod numerical_native_joins;
#[path = "numerical_oblique.rs"]
mod numerical_oblique;
#[path = "numerical_periodic.rs"]
mod numerical_periodic;
#[path = "numerical_receiver.rs"]
mod numerical_receiver;
#[path = "numerical_step.rs"]
mod numerical_step;
#[path = "numerical_toroids.rs"]
mod numerical_toroids;
#[path = "oracles.rs"]
mod oracles;
#[path = "partial.rs"]
mod partial;
#[path = "pmi.rs"]
mod pmi;
#[path = "ribbon.rs"]
mod ribbon;
#[path = "seam_contract.rs"]
mod seam_contract;
#[path = "sphere_ring.rs"]
mod sphere_ring;
#[path = "spline_surfaces.rs"]
mod spline_surfaces;
#[path = "sub_tolerance.rs"]
mod sub_tolerance;
#[path = "toothed_prism_work.rs"]
mod toothed_prism_work;
#[path = "torus_angle_lift.rs"]
mod torus_angle_lift;
#[path = "wedge.rs"]
mod wedge;
