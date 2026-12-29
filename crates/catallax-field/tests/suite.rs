//! Every integration test of this crate in one program: each file is a module.
//! `python3 tools/checks/suites.py --write` writes the list.

// Several files share a helper by its path, and one is named like the file that uses it.
#![allow(clippy::duplicate_mod, clippy::module_inception)]

#[path = "adaptive_print.rs"]
mod adaptive_print;
#[path = "algebraic_extrusions.rs"]
mod algebraic_extrusions;
#[path = "assembly.rs"]
mod assembly;
#[path = "bored_shell.rs"]
mod bored_shell;
#[path = "box_classifier.rs"]
mod box_classifier;
#[path = "chamfer_display.rs"]
mod chamfer_display;
#[path = "chamfers.rs"]
mod chamfers;
#[path = "contact.rs"]
mod contact;
#[path = "cubic_moments.rs"]
mod cubic_moments;
#[path = "curved_end_conditions.rs"]
mod curved_end_conditions;
#[path = "display.rs"]
mod display;
#[path = "display_p3.rs"]
mod display_p3;
#[path = "display_preview.rs"]
mod display_preview;
#[path = "distance.rs"]
mod distance;
#[path = "distance_grades.rs"]
mod distance_grades;
#[path = "draft_annular.rs"]
mod draft_annular;
#[path = "drafts.rs"]
mod drafts;
#[path = "end_conditions.rs"]
mod end_conditions;
#[path = "features.rs"]
mod features;
#[path = "field.rs"]
mod field;
#[path = "fillets.rs"]
mod fillets;
#[path = "graded_fields.rs"]
mod graded_fields;
#[path = "holes.rs"]
mod holes;
#[path = "import_mesh.rs"]
mod import_mesh;
#[path = "import_trimmed_step.rs"]
mod import_trimmed_step;
#[path = "inactive_print_classifier.rs"]
mod inactive_print_classifier;
#[path = "lattice.rs"]
mod lattice;
#[path = "lattice_imports.rs"]
mod lattice_imports;
#[path = "lattice_stage.rs"]
mod lattice_stage;
#[path = "m18_clearance.rs"]
mod m18_clearance;
#[path = "m18_native.rs"]
mod m18_native;
#[path = "m18_p5_verdict.rs"]
mod m18_p5_verdict;
#[path = "mass.rs"]
mod mass;
#[path = "measurement.rs"]
mod measurement;
#[path = "nearest_face.rs"]
mod nearest_face;
#[path = "nonconvex_shell.rs"]
mod nonconvex_shell;
#[path = "ownership.rs"]
mod ownership;
#[path = "parallel.rs"]
mod parallel;
#[path = "patch_distance.rs"]
mod patch_distance;
#[path = "patch_shell.rs"]
mod patch_shell;
#[path = "patterns.rs"]
mod patterns;
#[path = "planar_distance.rs"]
mod planar_distance;
#[path = "printing.rs"]
mod printing;
#[path = "prismatic_mass.rs"]
mod prismatic_mass;
#[path = "r7_bits.rs"]
mod r7_bits;
#[path = "reconstruction.rs"]
mod reconstruction;
#[path = "revolved_mass.rs"]
mod revolved_mass;
#[path = "rolling_conics.rs"]
mod rolling_conics;
#[path = "rolling_ends.rs"]
mod rolling_ends;
#[path = "rolling_over.rs"]
mod rolling_over;
#[path = "rolling_paths.rs"]
mod rolling_paths;
#[path = "rolling_quadrics.rs"]
mod rolling_quadrics;
#[path = "rolling_region.rs"]
mod rolling_region;
#[path = "rolling_sectors.rs"]
mod rolling_sectors;
#[path = "rolling_tori.rs"]
mod rolling_tori;
#[path = "scan_fit.rs"]
mod scan_fit;
#[path = "scan_import.rs"]
mod scan_import;
#[path = "scan_p3_round_trip.rs"]
mod scan_p3_round_trip;
#[path = "scan_sphere_real.rs"]
mod scan_sphere_real;
#[path = "solver_queries.rs"]
mod solver_queries;
#[path = "spline_spine.rs"]
mod spline_spine;
#[path = "stock_names.rs"]
mod stock_names;
#[path = "toroidal_end_conditions.rs"]
mod toroidal_end_conditions;
#[path = "unproved_preview.rs"]
mod unproved_preview;
