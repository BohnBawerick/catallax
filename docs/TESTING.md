# Tests

Tests protect what must never break: files open, shapes are right, volumes are true, what is written reads elsewhere, what a user can do still works. Few tests that catch real faults are worth more than many.

## What runs when

| When | What | Where |
| --- | --- | --- |
| Every merge | Lint, every quick test and the listed ones below, the [public parts](PART-CHECK.md), the written files OpenCASCADE reads in under a minute, the fast [capability jobs](CAPABILITY-SCORECARD.md) | [`check.yml`](../.github/workflows/check.yml), five machines, aim: an answer 30 minutes after the push |
| Every night on `main`, each push to a release branch, or by hand | The merge test, and every other test: all written files, the target parts and their edits, exports at one, two and four workers, the deep capability jobs, both processor kinds, macOS, USD, and the speed against the last good night | [`full.yml`](../.github/workflows/full.yml) |
| Every Sunday, before a release, or by hand for a large change | Every public source and every made part, against an earlier main | [`guard-full.yml`](../.github/workflows/guard-full.yml) |

The heavy Linux jobs run on [Boat](https://docs.boat.dev/ci.md), a paid runner, while the repository variable `USE_BOAT` is `true`: four starts for a merge, eleven for a full test. Only runs that the owner started on a branch of this repository ask for it, and `ci/test_boat.py` holds every workflow to that. Nothing moves a job back by itself: when Boat does not answer, run `gh variable set USE_BOAT --body false`, cancel the run and start it again.

A test is quick when it takes two seconds or less. `ci/slow-tests.json` names the others. A new test counts as quick until it is there, so keep it quick or record it. To record the times again, download the `junit-*` files of a full run and run `python3 ci/merge-tests.py times junit-*/junit.xml`.

Quick tests run on every merge although many repeat each other: they cost four minutes and see mistakes nobody thought of. Tests picked by hand see the faults their author had in mind.

When the full test fails on `main`, [`nightly-report.yml`](../.github/workflows/nightly-report.yml) opens an issue, or adds to the open one. It names the failed tests and the merges since the last night without them. The next green night closes it. Mending `main` comes before new work.

## What must never break

Each line is an item in `ci/merge-tests.json`, with the tests that guard it. Those tests may not go missing: lint fails when one is renamed or removed. An expected value comes from a formula, another program or a public part. A number our own code once printed is not an expected value.

Only the present version counts. No test opens a file or expects an answer of an earlier version. A part saved and reopened by the version under test must be right.

<!-- merge-tests -->
| What must never break | How it is proved | Expected value from | Tests |
| --- | --- | --- | --- |
| A file opens as the solid it is, once, where it stands | Every listed public and made part opened, and files in every way of writing a surface, a placement, a unit and a hollow | OpenCASCADE and formulas (parts list); places worked out by hand | `step_kinds::every_surface_kind_opens`<br>`step_kinds::every_way_of_writing_a_form_is_its_true_shape`<br>`assembled::a_body_opens_where_the_file_puts_it_however_it_says_so`<br>`assembled::parts_in_two_units_open_together_and_a_place_that_cannot_be_read_is_refused`<br>`repeated_placements::every_instance_of_a_part_opens_and_is_exported_in_its_place`<br>`hollow_solids::the_order_a_file_lists_its_shells_in_says_nothing`<br>`iges_exchange::subfigure_instances_are_placed_solids_and_occurrences` |
| Joining, cutting and common parts have the right shape | Primitives in random places, solids made of cubes, meshes, conics and spline walls; tools that touch, lie flush or stand out | Counting of cells, exact volumes and the identity of the volumes of two bodies | `properties::case_55_random_rational_primitive_poses_near_and_far`<br>`properties::cases_55_56_generated_material_identities_and_commutativity`<br>`conic_booleans::closed_form_conic_booleans_preserve_shells_and_pose_covariance`<br>`tolerant_parts::a_boolean_is_one_of_intervals_along_every_line`<br>`tolerant_parts::a_small_tool_on_a_large_wall_is_cut`<br>`tolerant_parts::walls_may_touch_where_they_also_cross`<br>`mesh_boolean_general::generated_box_pairs_match_a_count_of_cells` |
| Holes start, end and widen as asked | Blind, through, drill point, countersink and counterbore on flat, sloped and round faces, and holes from far away | Formulas | `holes::blind_flat_and_drill_point_keep_their_distinct_floors`<br>`holes::a_through_counterbore_keeps_its_ledge_but_has_no_blind_floor_or_tip`<br>`tolerant_parts::a_through_hole_may_start_far_away`<br>`tolerant_parts::a_hole_goes_where_a_person_puts_it`<br>`hole_neighbours::countersinks_of_one_angle_with_overlapping_mouths_build`<br>`recognition::a_hole_wall_split_into_two_faces_that_meet_is_one_hole` |
| Rounds, bevels, slopes and walls lie where they should | Each way faces meet; two distances; corners of three; hollows of flat, round and freeform parts | Formulas, and a ball that touches both faces | `chamfers::unequal_setbacks_follow_reference_order_and_have_exact_volume`<br>`chamfers::unequal_setbacks_on_round_rims_follow_the_faces_named`<br>`tolerant_parts::a_round_changes_nothing_outside_its_wedge`<br>`tolerant_parts::a_bevel_of_two_distances_goes_round_a_rim_either_way_round`<br>`tolerant_parts::a_run_between_two_references_has_one_bevel_or_none`<br>`walls::a_wall_is_what_lies_within_its_thickness`<br>`draft_mixed_openings::side_draft_preserves_circular_and_polygonal_through_openings`<br>`concave_draft::full_mass_properties_and_boxes_match_the_hand_derivation`<br>`strip_ends::ring_rounds_point_their_torus_from_the_ball_to_the_plane_contact` |
| A moved face takes its neighbours along, and nothing else | A flat face moved out and in beside roundings, a side turned from a curve, bosses, holes and ground | Formulas, at points along random lines | `tolerant_parts::roundings_go_along_with_a_moved_face`<br>`tolerant_parts::a_turned_side_goes_on_along_its_curve`<br>`tolerant_parts::a_moved_face_takes_in_what_ends_on_the_way`<br>`tolerant_parts::a_boss_does_not_take_its_ground_with_it` |
| Turned, swept, bent and copied bodies have their volume and place | Full and part turns, sweeps, bends and twists, rows, rings and mirror images | Pappus, and formulas | `revolutions::full_and_partial_annular_revolutions`<br>`pattern::every_operation_of_a_group_is_copied_as_its_true_image`<br>`straight_sweeps::oblique_signed_sweep_uses_displacement_not_path_position_or_unit_direction`<br>`bend_twist::a_twisted_bar_builds_saves_reopens_edits_and_exports`<br>`patterns::circular_uses_incremental_angle_and_a_non_origin_nonunit_axis`<br>`patterns::mirror_oblique_plane_preserves_outward_normals_and_reverses_loops`<br>`guided_lofts::a_half_nose_along_two_rails_keeps_its_flat_sides` |
| Volume, area, centre and their stated errors are true | Primitives, placed and scaled; accuracy asked for and not reached; approximate parts | Formulas; the true value lies within the stated error | `measurement::cases_1_to_14_primitives_hand_bodies_and_every_face`<br>`measurement::cases_18_19_scaled_placed_and_threaded_math_enclosures`<br>`measurement::budget_marks_use_actual_width_and_centroid_maximum_in_property_order`<br>`loose_tips::a_tip_a_hair_off_its_axis_closes_and_weighs`<br>`crossing_cylinder_weight::a_rounded_crossing_of_two_cylinders_weighs`<br>`oblique_rim_weight::an_oblique_rim_fillet_weighs_at_one_and_a_half` |
| The picture is closed and near the shape | Faces at poles, across seams and in mixed bodies | The mesh against the true surface; no open edge | `p5_display::the_tangent_junction_displays_one_closed_mesh`<br>`p5_display::the_ordinary_application_build_displays_the_same_faces`<br>`display_bounds::field_sphere_and_torus_charts_stay_within_display_bounds`<br>`pole_caps::a_rim_close_by_a_pole_or_a_point_is_drawn_round_it`<br>`pole_caps::a_corner_a_hair_off_its_pole_is_drawn_as_the_pole`<br>`touching::a_hole_that_touches_the_edge_of_its_face_is_drawn`<br>`touching::a_drawing_without_one_of_its_faces_is_not_closed`<br>`step_ways::arcs_and_rims_of_circles_written_any_way_are_drawn_as_their_true_solid` |
| A view shows every edge once, and hidden ones as hidden | Cylinders, cones, balls and rings; parts of an assembly in front of each other | A judge that casts its own rays | `hidden_line_views::a_cylinder_seen_from_above_hides_the_back_of_its_bottom_circle_exactly`<br>`hidden_line_views::cones_and_spheres_show_their_outline_and_hide_what_lies_behind`<br>`hidden_line_views::torus_outlines_agree_with_an_independent_ray_march`<br>`assembly_views::a_viewer_gets_each_parts_edges_once`<br>`assembly_views::rings_hide_and_show_exactly_what_the_judge_sees`<br>`assembly_views::scattered_parts_that_run_into_each_other_agree_with_the_judge`<br>`inclined_sections::section_outside_body_reports_only_retained_topology` |
| Gaps, clashes and contacts are told right | Parts apart, touching, seated and overlapping by a little, in any pose | Formulas, and counting of cells | `touching_contacts::every_kind_of_contact_in_every_pose`<br>`touching_contacts::random_prisms_on_a_lattice_agree_with_counting`<br>`touching_contacts::a_square_peg_that_fills_its_hole_touches_it`<br>`contact_tolerance::the_tolerance_is_where_a_touch_ends`<br>`any_arrangement::prisms_on_round_numbers_have_the_gap_of_their_outlines`<br>`solid_gap::turned_parallel_faces_answer_from_their_edges`<br>`entity::tests::straight_edges_answer_exact_oblique_angles_and_clamped_gaps` |
| What is written reads elsewhere as the same part | STEP and IGES of rounds, drafts, walls, assemblies and spline sides; every step on the public parts saved and opened again | OpenCASCADE reads it valid with the right volume (`tools/step-regressions`, parts list) | `step_assembly::a_nested_assembly_round_trips_with_one_definition_per_part`<br>`mixed_profiles::a_leaning_spline_part_and_its_mirror_image_are_exchanged`<br>`mixed_profiles::a_part_with_several_closed_hollows_is_written_whole`<br>`iges_exchange::exchange_cases_keep_structure_and_geometry_through_iges_export`<br>`contract::numbers_stay_readable_on_any_plane`<br>`cuts_along_an_axis::halves_of_round_parts_are_drawn_saved_and_opened_whole`<br>`saved_again::a_ring_of_one_face_is_saved` |
| A part keeps its names after an edit and when opened again | Copies removed and put back, a split face, a saved body adopted by another process | The same recipe built from the start | `pattern_edit_sequence::deleted_and_reinserted_copies_keep_origins_and_match_fresh_replay`<br>`pattern_edit_sequence::later_cut_splits_and_merges_hole_origins_like_fresh_replay`<br>`handover::worker_build_and_mesh_can_be_adopted_with_warm_geometry_caches`<br>`handover::fitted_admission_tolerance_and_checks_survive` |
| Any number of threads gives the same answer | Clashes, gaps and Booleans at one, two and four threads | Each other | `clash_clearance::answers_and_work_are_the_same_at_every_thread_count`<br>`solid_gap::proven_stationary_pairs_answer_the_same_at_every_thread_count`<br>`r7_bits::fixed_processor_bits_and_refusals` |
| It answers or refuses in its time, and never crashes | Damaged files, forms that hold themselves, sizes at the ends of the number range | It ends, within the allowance given | `step_damage::damaged_files_of_every_form_are_answered`<br>`step_kinds::a_form_that_holds_itself_is_left_out`<br>`geometry_source::parameter_charts_evaluate_conics_sweeps_offsets_replicas_and_spindle_sheet`<br>`resource_limits::huge_circle_finishes_under_process_caps`<br>`resource_limits::fine_chord_drawings_finish_under_process_caps` |
<!-- /merge-tests -->

## Planted faults

A test that cannot fail proves nothing. `ci/faults.json` holds small faults of the kinds that reached `main` or a review: a wrong volume stated as sure, a hollow lost on opening, a search without an end. `ci/plant-faults.py` puts them all in the code at once, each asleep until `CATALLAX_FAULT` names it, so one build serves every fault. `ci/run-faults.py` runs the merge test under each and says what saw it. A step that is red without a fault does not count. [`faults.yml`](../.github/workflows/faults.yml) does both once a month and by hand.

```sh
python3 ci/plant-faults.py           # is every fault still in its place?
python3 ci/plant-faults.py --write   # plant them, in a checkout to throw away
```

Our own faults only show what we thought of. Now and then, let someone who has seen neither the tests nor the list write some twenty new ones, and count how many the merge test sees. That share is the honest measure of the tests. Add those faults to the list, and for each one missed, a test of its whole kind.

Measured on 29 December 2026 with 24 such faults: the merge test saw 20. Ten of them were seen by a single test or written file, so those are not spare. The four it missed were a mirrored part turn, a bevel with its two distances swapped on a round rim, a second hollow not written to STEP, and an opened arc drawn the long way round. Each kind has its test now.

**A fault that reached `main` adds its kind here first.** Plant it, see that no merge test notices, then add the test that does.

## Adding a test

1. Name the item it protects. If it protects none, either the item is missing here or the test is not needed.
2. Take the expected value from outside the code, and say where from in the test.
3. Try the choices, not only the usual one: each direction, mirrored, turned to no round angle, far from the origin, the first and the last, one left out.
4. Use parts that are not symmetrical, so a wrong sign shows.
5. Plant the fault and watch the test fail.

A part that shows a fault belongs in the [parts list](PART-CHECK.md), with an outside volume, before it becomes a Rust test.

A test must not pin:

- how much work was done to the digit, or how long it took. A bound with room is fine, and so is "the same at one and four threads";
- digests or bytes of an answer. Compare volumes, faces and distances within a tolerance you can justify;
- that something is refused because the engine cannot do it yet. Test that nothing is written and that the message says why.

## Removing a test

A test goes when it repeats another, only holds an old number, or cannot fail. First plant the fault it was there for and see which remaining test catches it. Name both in the commit message. The only guard of a right shape or a true number never goes.
