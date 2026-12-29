//! Every integration test of this crate in one program: each file is a module.
//! `python3 tools/checks/suites.py --write` writes the list.

// Several files share a helper by its path, and one is named like the file that uses it.
#![allow(clippy::duplicate_mod, clippy::module_inception)]

#[path = "assembled.rs"]
mod assembled;
#[path = "assembly_step.rs"]
mod assembly_step;
#[path = "build.rs"]
mod build;
#[path = "check_once.rs"]
mod check_once;
#[path = "correspondence.rs"]
mod correspondence;
#[path = "curved_self_intersection.rs"]
mod curved_self_intersection;
#[path = "cylinder_radius.rs"]
mod cylinder_radius;
#[path = "direct.rs"]
mod direct;
#[path = "exporter_round_trip.rs"]
mod exporter_round_trip;
#[path = "extruded_walls.rs"]
mod extruded_walls;
#[path = "face_styles.rs"]
mod face_styles;
#[path = "gaps.rs"]
mod gaps;
#[path = "geometry_fitting.rs"]
mod geometry_fitting;
#[path = "geometry_source.rs"]
mod geometry_source;
#[path = "hollow_solids.rs"]
mod hollow_solids;
#[path = "iges.rs"]
mod iges;
#[path = "iges_exchange.rs"]
mod iges_exchange;
#[path = "iges_repair.rs"]
mod iges_repair;
#[path = "iges_repair_exchange.rs"]
mod iges_repair_exchange;
#[path = "iges_revolution.rs"]
mod iges_revolution;
#[path = "mesh.rs"]
mod mesh;
#[path = "native_tolerant.rs"]
mod native_tolerant;
#[path = "noise.rs"]
mod noise;
#[path = "numerical_analytic.rs"]
mod numerical_analytic;
#[path = "numerical_import.rs"]
mod numerical_import;
#[path = "numerical_periodic.rs"]
mod numerical_periodic;
#[path = "numerical_spline_family.rs"]
mod numerical_spline_family;
#[path = "opened_step.rs"]
mod opened_step;
#[path = "planar_incidence.rs"]
mod planar_incidence;
#[path = "pmi_patch.rs"]
mod pmi_patch;
#[path = "reader.rs"]
mod reader;
#[path = "rebuild.rs"]
mod rebuild;
#[path = "repair.rs"]
mod repair;
#[path = "repeated_placements.rs"]
mod repeated_placements;
#[path = "revolutions.rs"]
mod revolutions;
#[path = "rounded_parts.rs"]
mod rounded_parts;
#[path = "scan.rs"]
mod scan;
#[path = "self_intersection.rs"]
mod self_intersection;
#[path = "source_adapter.rs"]
mod source_adapter;
#[path = "source_repairs.rs"]
mod source_repairs;
#[path = "spline_certification.rs"]
mod spline_certification;
#[path = "spline_embedding.rs"]
mod spline_embedding;
#[path = "spline_hulls.rs"]
mod spline_hulls;
#[path = "splines.rs"]
mod splines;
#[path = "step_curves.rs"]
mod step_curves;
#[path = "step_damage.rs"]
mod step_damage;
#[path = "step_kinds.rs"]
mod step_kinds;
#[path = "surfaces.rs"]
mod surfaces;
#[path = "swept.rs"]
mod swept;
#[path = "tolerant_healing.rs"]
mod tolerant_healing;
#[path = "tolerant_topology.rs"]
mod tolerant_topology;
#[path = "trims_on_any_turn.rs"]
mod trims_on_any_turn;
#[path = "wire.rs"]
mod wire;
