//! Every integration test of this crate in one program: each file is a module.
//! `python3 tools/checks/suites.py --write` writes the list.

// Several files share a helper by its path, and one is named like the file that uses it.
#![allow(clippy::duplicate_mod, clippy::module_inception)]

#[path = "algebraic_extrusions.rs"]
mod algebraic_extrusions;
#[path = "algebraic_revolutions.rs"]
mod algebraic_revolutions;
#[path = "app_steps.rs"]
mod app_steps;
#[path = "bend_twist.rs"]
mod bend_twist;
#[path = "bezier_profiles.rs"]
mod bezier_profiles;
#[path = "bezier_revolution.rs"]
mod bezier_revolution;
#[path = "boolean_after_numerical_fillet.rs"]
mod boolean_after_numerical_fillet;
#[path = "boolean_face_ownership.rs"]
mod boolean_face_ownership;
#[path = "boolean_face_thicken.rs"]
mod boolean_face_thicken;
#[path = "bored_shell.rs"]
mod bored_shell;
#[path = "certified_prism.rs"]
mod certified_prism;
#[path = "chamfer_after_fillet.rs"]
mod chamfer_after_fillet;
#[path = "chamfers.rs"]
mod chamfers;
#[path = "circular_sphere_end_conditions.rs"]
mod circular_sphere_end_conditions;
#[path = "coaxial_fillets.rs"]
mod coaxial_fillets;
#[path = "component_provenance.rs"]
mod component_provenance;
#[path = "concave_draft.rs"]
mod concave_draft;
#[path = "cone_distance.rs"]
mod cone_distance;
#[path = "coplanar_start_cap.rs"]
mod coplanar_start_cap;
#[path = "crossings_left_out.rs"]
mod crossings_left_out;
#[path = "curved_end_conditions.rs"]
mod curved_end_conditions;
#[path = "curved_line_arc_sweeps.rs"]
mod curved_line_arc_sweeps;
#[path = "cylinder_distance.rs"]
mod cylinder_distance;
#[path = "cylinder_wall_section.rs"]
mod cylinder_wall_section;
#[path = "disjoint_bezier.rs"]
mod disjoint_bezier;
#[path = "distance_features.rs"]
mod distance_features;
#[path = "draft_annular.rs"]
mod draft_annular;
#[path = "draft_annular_clearance.rs"]
mod draft_annular_clearance;
#[path = "draft_annular_near.rs"]
mod draft_annular_near;
#[path = "draft_annular_oblique.rs"]
mod draft_annular_oblique;
#[path = "draft_mixed_openings.rs"]
mod draft_mixed_openings;
#[path = "draft_oblique.rs"]
mod draft_oblique;
#[path = "draft_preserved_bore.rs"]
mod draft_preserved_bore;
#[path = "draft_preserved_boss.rs"]
mod draft_preserved_boss;
#[path = "drawing_basic_shapes.rs"]
mod drawing_basic_shapes;
#[path = "edge_edits_after_numerical_fillet.rs"]
mod edge_edits_after_numerical_fillet;
#[path = "edges_of_files.rs"]
mod edges_of_files;
#[path = "edit_chain_curved_housing.rs"]
mod edit_chain_curved_housing;
#[path = "end_condition_baseline.rs"]
mod end_condition_baseline;
#[path = "end_conditions.rs"]
mod end_conditions;
#[path = "equal_crossing_fillets.rs"]
mod equal_crossing_fillets;
#[path = "extrusion_options.rs"]
mod extrusion_options;
#[path = "face_bounded_extrusion.rs"]
mod face_bounded_extrusion;
#[path = "fill.rs"]
mod fill;
#[path = "fillet_collapse.rs"]
mod fillet_collapse;
#[path = "fillet_face_limit.rs"]
mod fillet_face_limit;
#[path = "fillet_mixed_mass.rs"]
mod fillet_mixed_mass;
#[path = "fillet_mixed_vertices.rs"]
mod fillet_mixed_vertices;
#[path = "fillet_over_fillet.rs"]
mod fillet_over_fillet;
#[path = "fillet_setbacks.rs"]
mod fillet_setbacks;
#[path = "fillet_sphere_ring.rs"]
mod fillet_sphere_ring;
#[path = "fillets.rs"]
mod fillets;
#[path = "form_edits.rs"]
mod form_edits;
#[path = "forms.rs"]
mod forms;
#[path = "g2_fillets.rs"]
mod g2_fillets;
#[path = "generator_fillets.rs"]
mod generator_fillets;
#[path = "hole_after_numerical_fillet.rs"]
mod hole_after_numerical_fillet;
#[path = "hole_caps.rs"]
mod hole_caps;
#[path = "hole_neighbours.rs"]
mod hole_neighbours;
#[path = "hole_ring_fillets.rs"]
mod hole_ring_fillets;
#[path = "hole_starts.rs"]
mod hole_starts;
#[path = "holes.rs"]
mod holes;
#[path = "import_edit.rs"]
mod import_edit;
#[path = "import_iges.rs"]
mod import_iges;
#[path = "import_mesh.rs"]
mod import_mesh;
#[path = "import_replace.rs"]
mod import_replace;
#[path = "import_selector.rs"]
mod import_selector;
#[path = "imprint_split.rs"]
mod imprint_split;
#[path = "incremental.rs"]
mod incremental;
#[path = "inscribed_fillets.rs"]
mod inscribed_fillets;
#[path = "later_cuts.rs"]
mod later_cuts;
#[path = "line_arc_sweeps.rs"]
mod line_arc_sweeps;
#[path = "loft_curve_contact.rs"]
mod loft_curve_contact;
#[path = "m10_box_loft.rs"]
mod m10_box_loft;
#[path = "m10_box_loft_workers.rs"]
mod m10_box_loft_workers;
#[path = "m11_spline_fillet.rs"]
mod m11_spline_fillet;
#[path = "mesh_boolean_decimate.rs"]
mod mesh_boolean_decimate;
#[path = "mesh_boolean_general.rs"]
mod mesh_boolean_general;
#[path = "no_growth.rs"]
mod no_growth;
#[path = "nonconvex_shell.rs"]
mod nonconvex_shell;
#[path = "nonconvex_thicken.rs"]
mod nonconvex_thicken;
#[path = "numerical_edits.rs"]
mod numerical_edits;
#[path = "numerical_fillet_admission.rs"]
mod numerical_fillet_admission;
#[path = "numerical_loft_cut.rs"]
mod numerical_loft_cut;
#[path = "numerical_owner_source.rs"]
mod numerical_owner_source;
#[path = "oblique_cone_fillets.rs"]
mod oblique_cone_fillets;
#[path = "oblique_cylinder_shell.rs"]
mod oblique_cylinder_shell;
#[path = "oblique_fillets.rs"]
mod oblique_fillets;
#[path = "offset_curves.rs"]
mod offset_curves;
#[path = "offset_fit.rs"]
mod offset_fit;
#[path = "offset_mass.rs"]
mod offset_mass;
#[path = "open_spherical_cap.rs"]
mod open_spherical_cap;
#[path = "p1_boolean_routes.rs"]
mod p1_boolean_routes;
#[path = "p3_material.rs"]
mod p3_material;
#[path = "partial_oblique.rs"]
mod partial_oblique;
#[path = "patterns.rs"]
mod patterns;
#[path = "polygon_end_conditions.rs"]
mod polygon_end_conditions;
#[path = "predictor.rs"]
mod predictor;
#[path = "profiles.rs"]
mod profiles;
#[path = "radius_limits.rs"]
mod radius_limits;
#[path = "recipes.rs"]
mod recipes;
#[path = "refusal_limits.rs"]
mod refusal_limits;
#[path = "revolutions.rs"]
mod revolutions;
#[path = "revolved_shell.rs"]
mod revolved_shell;
#[path = "revolved_vase_shell.rs"]
mod revolved_vase_shell;
#[path = "rim_contact_fillets.rs"]
mod rim_contact_fillets;
#[path = "round_on_spline_wall.rs"]
mod round_on_spline_wall;
#[path = "ruled_edge_rows.rs"]
mod ruled_edge_rows;
#[path = "saddle_fillets.rs"]
mod saddle_fillets;
#[path = "seamed_step_import.rs"]
mod seamed_step_import;
#[path = "sharp_thicken.rs"]
mod sharp_thicken;
#[path = "shell_mixed_openings.rs"]
mod shell_mixed_openings;
#[path = "sloped_walls.rs"]
mod sloped_walls;
#[path = "slot_fillets.rs"]
mod slot_fillets;
#[path = "smooth_rim_rounds.rs"]
mod smooth_rim_rounds;
#[path = "sphere_sector.rs"]
mod sphere_sector;
#[path = "spline_cap_shell.rs"]
mod spline_cap_shell;
#[path = "spline_end_conditions.rs"]
mod spline_end_conditions;
#[path = "spline_offset_refusal.rs"]
mod spline_offset_refusal;
#[path = "spline_prism_shell.rs"]
mod spline_prism_shell;
#[path = "straight_sweeps.rs"]
mod straight_sweeps;
#[path = "strip_ends.rs"]
mod strip_ends;
#[path = "sub_tolerance_merge.rs"]
mod sub_tolerance_merge;
#[path = "surface_operations.rs"]
mod surface_operations;
#[path = "surface_tools.rs"]
mod surface_tools;
#[path = "tapered_outlines.rs"]
mod tapered_outlines;
#[path = "tolerant_parts.rs"]
mod tolerant_parts;
#[path = "toroidal_end_conditions.rs"]
mod toroidal_end_conditions;
#[path = "torus_limits.rs"]
mod torus_limits;
#[path = "torus_sections.rs"]
mod torus_sections;
#[path = "trihedral_corner.rs"]
mod trihedral_corner;
#[path = "trimmed_fillet_clearance.rs"]
mod trimmed_fillet_clearance;
#[path = "trimmed_planar_offsets.rs"]
mod trimmed_planar_offsets;
#[path = "turned_walls.rs"]
mod turned_walls;
#[path = "unsupported.rs"]
mod unsupported;
#[path = "variable_fillets.rs"]
mod variable_fillets;
#[path = "vertex_corners.rs"]
mod vertex_corners;
#[path = "walls.rs"]
mod walls;
#[path = "walls_in_parts.rs"]
mod walls_in_parts;
