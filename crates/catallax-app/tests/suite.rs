//! Every integration test of this crate in one program: each file is a module.
//! `python3 tools/checks/suites.py --write` writes the list.

// Several files share a helper by its path, and one is named like the file that uses it.
#![allow(clippy::duplicate_mod, clippy::module_inception)]

#[path = "algebraic_extrusions.rs"]
mod algebraic_extrusions;
#[path = "any_arrangement.rs"]
mod any_arrangement;
#[path = "app_written_step.rs"]
mod app_written_step;
#[path = "application.rs"]
mod application;
#[path = "assembly_queries.rs"]
mod assembly_queries;
#[path = "assembly_views.rs"]
mod assembly_views;
#[path = "bezier_profiles.rs"]
mod bezier_profiles;
#[path = "circular_sphere_limits.rs"]
mod circular_sphere_limits;
#[path = "clash_assembly.rs"]
mod clash_assembly;
#[path = "clash_clearance.rs"]
mod clash_clearance;
#[path = "coaxial_fillet_display.rs"]
mod coaxial_fillet_display;
#[path = "coil_display.rs"]
mod coil_display;
#[path = "construction_slot_work.rs"]
mod construction_slot_work;
#[path = "contact_tolerance.rs"]
mod contact_tolerance;
#[path = "coplanar_start_cap.rs"]
mod coplanar_start_cap;
#[path = "curved_end_conditions.rs"]
mod curved_end_conditions;
#[path = "display_bounds.rs"]
mod display_bounds;
#[path = "display_description.rs"]
mod display_description;
#[path = "drafted_views.rs"]
mod drafted_views;
#[path = "drawing_curves.rs"]
mod drawing_curves;
#[path = "drawing_views.rs"]
mod drawing_views;
#[path = "edge_proof.rs"]
mod edge_proof;
#[path = "ellipse_profiles.rs"]
mod ellipse_profiles;
#[path = "exact_face_sketch.rs"]
mod exact_face_sketch;
#[path = "face_consumers.rs"]
mod face_consumers;
#[path = "face_sketch.rs"]
mod face_sketch;
#[path = "fillet_display.rs"]
mod fillet_display;
#[path = "fillet_over_fillet_display.rs"]
mod fillet_over_fillet_display;
#[path = "fine_mesh.rs"]
mod fine_mesh;
#[path = "generator_fillet_display.rs"]
mod generator_fillet_display;
#[path = "guided_lofts.rs"]
mod guided_lofts;
#[path = "handover.rs"]
mod handover;
#[path = "hidden_line_views.rs"]
mod hidden_line_views;
#[path = "hollow_oblique_draft.rs"]
mod hollow_oblique_draft;
#[path = "import_roundtrip.rs"]
mod import_roundtrip;
#[path = "import_step.rs"]
mod import_step;
#[path = "inclined_sections.rs"]
mod inclined_sections;
#[path = "like_walls.rs"]
mod like_walls;
#[path = "line_arc_sweeps.rs"]
mod line_arc_sweeps;
#[path = "loft_fillet_areas.rs"]
mod loft_fillet_areas;
#[path = "m17_mass_gate.rs"]
mod m17_mass_gate;
#[path = "m17_mass_selection.rs"]
mod m17_mass_selection;
#[path = "m17_p1_mass.rs"]
mod m17_p1_mass;
#[path = "m17_p4_mass.rs"]
mod m17_p4_mass;
#[path = "m17_revolved_mass.rs"]
mod m17_revolved_mass;
#[path = "mixed_profiles.rs"]
mod mixed_profiles;
#[path = "moved_bounds.rs"]
mod moved_bounds;
#[path = "near_boundaries.rs"]
mod near_boundaries;
#[path = "numerical.rs"]
mod numerical;
#[path = "numerical_outcome.rs"]
mod numerical_outcome;
#[path = "oblique_offset_section.rs"]
mod oblique_offset_section;
#[path = "on_face_slot.rs"]
mod on_face_slot;
#[path = "open_spherical_cap.rs"]
mod open_spherical_cap;
#[path = "opposite_faces.rs"]
mod opposite_faces;
#[path = "p1_allowance.rs"]
mod p1_allowance;
#[path = "p2_display.rs"]
mod p2_display;
#[path = "p5_display.rs"]
mod p5_display;
#[path = "p8_threaded_boss.rs"]
mod p8_threaded_boss;
#[path = "p9_lofted_duct.rs"]
mod p9_lofted_duct;
#[path = "pattern.rs"]
mod pattern;
#[path = "pattern_edit_sequence.rs"]
mod pattern_edit_sequence;
#[path = "planar_incidence.rs"]
mod planar_incidence;
#[path = "preview_lifecycle.rs"]
mod preview_lifecycle;
#[path = "preview_mesh.rs"]
mod preview_mesh;
#[path = "rational_lofts.rs"]
mod rational_lofts;
#[path = "rational_patches.rs"]
mod rational_patches;
#[path = "rebuild_work.rs"]
mod rebuild_work;
#[path = "recognition.rs"]
mod recognition;
#[path = "recognition_holes.rs"]
mod recognition_holes;
#[path = "recognition_import.rs"]
mod recognition_import;
#[path = "removed_face.rs"]
mod removed_face;
#[path = "resource_limits.rs"]
mod resource_limits;
#[path = "rolling_fillets.rs"]
mod rolling_fillets;
#[path = "rounded_step_incidence.rs"]
mod rounded_step_incidence;
#[path = "scene_solids.rs"]
mod scene_solids;
#[path = "section_and_clash.rs"]
mod section_and_clash;
#[path = "spherical_corner_mesh.rs"]
mod spherical_corner_mesh;
#[path = "spline_display.rs"]
mod spline_display;
#[path = "spline_path_schema.rs"]
mod spline_path_schema;
#[path = "spline_sweeps.rs"]
mod spline_sweeps;
#[path = "spline_wall_pairs.rs"]
mod spline_wall_pairs;
#[path = "spring_properties.rs"]
mod spring_properties;
#[path = "step_assembly.rs"]
mod step_assembly;
#[path = "straight_sweep_display.rs"]
mod straight_sweep_display;
#[path = "straight_sweeps.rs"]
mod straight_sweeps;
#[path = "surface_import.rs"]
mod surface_import;
#[path = "tapered_splines.rs"]
mod tapered_splines;
#[path = "target_pattern_edits.rs"]
mod target_pattern_edits;
#[path = "torus_column_display.rs"]
mod torus_column_display;
#[path = "touching_contacts.rs"]
mod touching_contacts;
#[path = "wrap.rs"]
mod wrap;
