# P17: extrusion up to a curved face, and tapers of profiles with holes

Phase 6 addition P17, kernel half, step 6.9. This page checks the agreed 6.9
list in [p2-case-lists.md](p2-case-lists.md) against Catallax after this
change. The SolidDraft half is a later task.

## What changed

- `extrude_to` in `catallax-recipe/6` takes a selected cylinder, cone,
  sphere, torus or elliptic cylinder face of any evaluated body: a Boolean
  result, a fillet round, a revolved part. Before, only stock solids and
  normal circle extrusions had a curved first-hit proof. RECIPE section
  4.1.2 states the rule.
- A profile line that cannot meet the selected trimmed face reports
  `features.limit-missed` instead of `features.unsupported-curved-limit`.
- `extrude_tapered` builds profiles with holes whose bore the draft
  arrangement refused. RECIPE section 4.1.3 states the rule.

Neither path runs where the old path built, so no exact answer, refusal or
charged work changes on a case that built before.

## The 43 agreed tests with no note

Status in Catallax after this change. Rational points stand in for the
SolidCraft angles, such as sector and wedge ends on the rays through
`(5, -12)`. "New" means the case refused on main.
The tests are in
[extrusion_options.rs](../../crates/catallax-features/tests/extrusion_options.rs).

| SolidCraft test | Catallax | Build work |
| --- | --- | --- |
| `extrude_to_a_cylinder_follows_it` | builds on main, stock cylinder | 319,051 |
| `extrude_to_a_sphere_follows_it` | builds on main, coaxial disk | 56 |
| `shell_outside_and_both_on_a_cylinder` | a shell test; belongs to 6.3 | not run |
| `extrude_to_a_cylinder_beside_another_body` | new: builds on the post of a joined plate | 470,433 |
| `cut_to_the_far_side_of_a_curved_wall` | new: both windows build; the cut takes the wall | 1,092,459 and 616,674 |
| `a_cut_to_a_tube_s_outside_behind_its_bore_ends_on_the_outside` | new: builds | 519,865 |
| `a_cut_to_a_ball_s_outside_behind_its_bore_ends_on_the_outside` | new: builds | 799,300 |
| `a_cut_to_a_frustum_s_outside_behind_its_bore_ends_on_the_outside` | new: builds on a stock frustum; a 5 degree tapered frustum runs out of work, see below | 866,081 |
| `a_cut_to_a_face_its_profile_never_meets_is_refused` | new: `features.limit-missed` | 11,026 |
| `cut_to_a_curved_face_from_inside_the_material_takes_the_material_between` | new: builds | 747,328 |
| `join_up_to_a_curved_face_adds_the_material_between` | builds on main, and the join builds | 1,524,149 with the join |
| `join_up_to_a_cone_that_narrows_or_widens_adds_the_material_between` | a stock cone builds; 5 degree tapered frustums run out of work, see below | 732,805 |
| `cut_to_a_curved_face_the_profile_partly_misses_is_refused` | new: `features.limit-missed` | 423 |
| `extrude_to_a_round_along_a_curved_edge_ends_on_it_shelled_or_not` | new: the outer round builds; the shelled cavity round is not run | 669,570 |
| `join_up_to_a_cylinder_from_a_face_it_cuts_adds_the_sliver_between` | its profile is projected edges, a SolidDraft sketch tool | not run |
| `extrude_with_a_taper_of_zero_on_a_profile_with_a_hole_is_straight` | builds on main; new: nonzero tapers of the same profile build | 85,927 at 45 degrees |
| `through_all_cut_with_a_start_offset_goes_all_the_way` | through-all, not an up-to case | not run |
| `far_end_through_all_cut_of_a_box` | through-all, not an up-to case | not run |
| `two_sided_extrude_to_a_curved_face_builds_side_two` | the recipe has no two-sided up-to | not run |
| `two_sided_extrude_to_a_cone_the_profile_partly_misses_is_refused` | the recipe has no two-sided up-to | not run |
| `two_sided_new_body_extrude_to_a_curved_face_is_one_body` | the recipe has no two-sided up-to | not run |
| `extend_the_to_face_refuses_where_the_surface_never_meets_the_profile` | the recipe does not extend a face | not run |
| `extend_the_to_face_refuses_a_profile_wider_than_the_cylinder_across_it` | same profile as the partly-missing bar: `features.limit-missed` | 423 |
| `a_cut_to_a_cylinder_on_both_sides_of_the_profile_ends_on_the_side_picked` | builds on main, the side set by `direction` | 307,820 and 310,568 |
| `a_pattern_of_a_cut_that_splits_its_to_face_ends_each_copy_on_it` | pattern of a cut, not run | not run |
| `extend_to_face_on_the_edge_of_a_wall_along_the_extrusion_takes_the_face_that_ends_the_cut` | new: builds with the cone selected | 806,037 |
| `extend_to_face_on_a_rods_end_edge_ends_on_the_end_face` | a planar end face, not run | not run |
| `to_on_the_edge_of_a_wall_along_the_extrusion_ends_on_the_face_that_ends_the_cut` | new: builds with the cone selected | 806,037 |
| `a_plain_to_on_an_edge_whose_face_the_profile_never_reaches_is_refused` | not run | not run |
| Wedge cuts to the exit cone, 3 single cuts | new: build; each cut removes 3 times the wedge area | 287,359 to 634,308 |
| Sector cuts to the exit cone, 2 single cuts | new: the extrusions build; the cuts refuse, see below | 186,524 and 280,571 |
| Sector and wedge cuts patterned, 8 tests | pattern of a cut, not run | not run |
| `a_pattern_builds_for_a_to_pick_anywhere_on_the_split_face` | pattern of a cut, not run | not run |

Picks are not recipe data: each Catallax case names its face and, where the
SolidCraft test relies on the pick side, its direction.

## The 57 agreed tests with a note

- 30 cover SolidDraft behaviour and wait for the SolidDraft half.
- 6 use a To offset, which the recipe does not have.
- 6 rely on SolidCraft's model-wide join extent.
- 13 cap a profile past the selected trimmed face, on an extended support.
  RECIPE section 4.1.2 rules this out. The round from the far side is one
  of them: its profile from 1 below the plate refuses with
  `features.limit-missed`, and from 1 above it builds (373,461).
- `revolve_to_a_cylinder_follows_it` is a revolve.
- `two_sided_extrude_to_a_curved_face_with_a_second_distance_too_thin_is_refused_by_name`
  conflicts with RECIPE section 4.1, which allows any positive second distance.

## Known limits

- A 5 degree tapered frustum: a plain through cut of a 4 by 4 window on it
  spends the whole 100,000,000 work allowance on main too. The draft angle's
  exact tangent is of high degree. The same up-to cases on a stock cone with
  rational radii build.
- Both sector extrusions build exactly, but subtracting either from the
  revolved wall refuses with `boolean.imprint-ambiguous`. That is a Boolean
  case with coaxial cylinder walls on the cones, not an up-to case. The
  three wedge cuts, with one arc each, build.
- A first hit that jumps across the selected face's trim inside the profile
  needs a curtain. This path refuses it with
  `features.unsupported-curved-limit`.
- Spline faces keep the existing Bezier extrusion wall path. The agreed 6.9
  list has no spline example.
- Taper corner styles beyond sharp corners, such as rounded or chamfered
  corners, would need a new recipe option. No agreed case asks for one.
