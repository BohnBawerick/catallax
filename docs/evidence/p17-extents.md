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

A second change, for the rest of 6.9:

- `extrude_to` also takes a selected spline face: a rational patch of a
  loft, a revolved or swept spline, a fillet round on a spline carrier. The
  roots along each sweep line come from the support's exact line
  intersection instead of an equation. A Bézier extrusion wall outside the
  chord chart path takes it too. Where this path refuses as well, the older
  refusal stands, except a missed limit.
- Subtracting a sector extrusion from the revolved wall no longer refuses
  `boolean.imprint-ambiguous`. A cell probe at a cone's apex, whose normal
  is zero, now probes with planes through the cone's axis.
- The decider has a field method for values with one algebraic leaf of
  degree three or more, such as the cosine of 5 degrees: exact arithmetic in
  `Q(g)` and quadratic extensions over it, with zero decided by a gcd with
  the defining polynomial (pieces/01-numbers-and-decisions.md). It runs only
  after the existing exact methods decline, before the separation bound. The
  window cut on the 5 degree tapered frustum, which spent the whole 100M on
  main, now builds.

None of these runs where the old path built or refused with another code:
the spline path and the apex probe start only where the old path refused,
and the field method only where the existing exact methods declined before
the separation bound. The full workspace test suite passes unchanged.

A third change, for the agreed spline examples:

- A Bézier extrusion wall that the chord chart path declines is met in its
  exact rational patch form: the same points at the same parameters.
- A circle with a rational frame meets a rational patch or joined face
  through its exact rational quadratic spline. A point where the circle runs
  along the patch is refused, not called a crossing
  (pieces/04-intersections.md).
- A Boolean probe path clears a patch-section edge when the path meets no
  span surface of its patches. A joined face of one chart winds through that
  chart's embedding projection, as a single patch does
  (pieces/05-boolean-engine.md).

Each starts only where the old code refused, so no answer, refusal or charged
work changes on a case that built or refused with another code before.

## The agreed spline examples

The P2 list holds no spline example. **The owner agreed this list as
proposed on 17 December 2026.** Exact volume integrals do not cover a trimmed
piece of a spline face yet, so the two new tests check a mesh whose triangles
are proved within 0.0001 mm of their faces. The body's volume and the mesh's
volume then differ by at most that distance times the meshed area.

| Example | Test | Expected | Result | Work |
| --- | --- | --- | --- | ---: |
| Bézier extrusion walls in the chord chart path | `a_bezier_extrusion_wall_can_be_both_cap_types` | exact volumes | builds | 803 and 1,176 |
| Round post down to a Bézier extrusion wall | `a_round_post_ends_on_a_bezier_extrusion_wall` | 9π/8 = 3.5342917 | mesh 3.5343275, bound 0.00041 | 222,811 |
| Post to the side of a twisted ruled loft | `a_post_ends_on_a_twisted_loft_side` | 346.3497718 (Simpson) | mesh 346.3497559, bound 0.0017 | 266,226 |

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
| `a_cut_to_a_frustum_s_outside_behind_its_bore_ends_on_the_outside` | new: builds on a stock frustum; on a 5 degree tapered frustum it still runs out of work, see below | 866,081 |
| `a_cut_to_a_face_its_profile_never_meets_is_refused` | new: `features.limit-missed` | 11,026 |
| `cut_to_a_curved_face_from_inside_the_material_takes_the_material_between` | new: builds | 747,328 |
| `join_up_to_a_curved_face_adds_the_material_between` | builds on main, and the join builds | 1,524,149 with the join |
| `join_up_to_a_cone_that_narrows_or_widens_adds_the_material_between` | a stock cone builds; 5 degree tapered frustums still run out of work, see below | 732,805 |
| `cut_to_a_curved_face_the_profile_partly_misses_is_refused` | new: `features.limit-missed` | 423 |
| `extrude_to_a_round_along_a_curved_edge_ends_on_it_shelled_or_not` | new: the outer round builds; the shelled cavity round is not run | 669,570 |
| `join_up_to_a_cylinder_from_a_face_it_cuts_adds_the_sliver_between` | its profile is projected edges, a SolidDraft sketch tool | not run |
| `extrude_with_a_taper_of_zero_on_a_profile_with_a_hole_is_straight` | builds on main; new: nonzero tapers of the same profile build | 85,927 at 45 degrees |
| `through_all_cut_with_a_start_offset_goes_all_the_way` | through-all, not an up-to case | not run |
| `far_end_through_all_cut_of_a_box` | through-all, not an up-to case | not run |
| `two_sided_extrude_to_a_curved_face_builds_side_two` | the recipe has no two-sided up-to | not run |
| `two_sided_extrude_to_a_cone_the_profile_partly_misses_is_refused` | the recipe has no two-sided up-to | not run |
| `two_sided_new_body_extrude_to_a_curved_face_is_one_body` | the recipe has no two-sided up-to | not run |
| `extend_the_to_face_refuses_where_the_surface_never_meets_the_profile` | the recipe does not extend a face; the profile partly over the cone's hole refuses with `features.limit-missed` | tested |
| `extend_the_to_face_refuses_a_profile_wider_than_the_cylinder_across_it` | same profile as the partly-missing bar: `features.limit-missed` | 423 |
| `a_cut_to_a_cylinder_on_both_sides_of_the_profile_ends_on_the_side_picked` | builds on main, the side set by `direction` | 307,820 and 310,568 |
| `a_pattern_of_a_cut_that_splits_its_to_face_ends_each_copy_on_it` | new: the tool patterned four times and subtracted once; each copy removes 3 times the sector area | 26,928,525 |
| `extend_to_face_on_the_edge_of_a_wall_along_the_extrusion_takes_the_face_that_ends_the_cut` | new: builds with the cone selected | 806,037 |
| `extend_to_face_on_a_rods_end_edge_ends_on_the_end_face` | builds on the rod's planar end face | 3,126 |
| `to_on_the_edge_of_a_wall_along_the_extrusion_ends_on_the_face_that_ends_the_cut` | new: builds with the cone selected | 806,037 |
| `a_plain_to_on_an_edge_whose_face_the_profile_never_reaches_is_refused` | `features.limit-missed` with the bore selected | tested |
| Wedge cuts to the exit cone, 3 single cuts | new: build; each cut removes 3 times the wedge area, now tested | 9,205,918 to 14,021,320, the same on main; the 287,359 to 634,308 listed before were the extrusions alone |
| Sector cuts to the exit cone, 2 single cuts | new: build; each cut removes 3 times the sector area | 5,239,183 and 6,398,696 |
| Sector and wedge cuts patterned, 8 tests | new: each tool patterned four times and subtracted once builds, each copy removing 3 times its area; the 5 windows are tested single and patterned | 26,928,525 to 98,727,604 |
| `a_pattern_builds_for_a_to_pick_anywhere_on_the_split_face` | new: picks at radii 6, 10 and 12.9 on the cone name the same face; each pattern builds | 26,928,525 each |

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

- A 5 degree tapered frustum. The window cut through it now builds
  (10,846,510 work; main spent the whole 100,000,000 on one sign). The up-to
  cases on it still run out of work. Their arrangement compares the points
  where the post's or slot's edges meet the cone. Those coordinates hold
  about 40 products over `Q(cos 5°)` and three square roots, and the field
  method's exact coefficients grow past any budget on them. A probe that
  certified one root of the three surface equations in a box around both
  points proved 20 such equalities, then ran out on the next decision, the
  contact sign of a line and the cone. It was not kept. The two tests,
  `a_slot_past_a_bore_ends_on_a_five_degree_frustum` and
  `posts_join_up_to_five_degree_frustums_that_widen_or_narrow`, are
  ignored with this reason. A modular zero test with a height bound is the
  general way past it.
- The patterned wedge cuts come within 1.3 % of the 100,000,000 allowance
  (98,727,604 for the wedge short of the outer rim, four copies). The four
  disjoint tools are subtracted as one body, as RECIPE section 4.13 asks.
- A first hit that jumps across the selected face's trim inside the profile
  needs a curtain. This path refuses it with
  `features.unsupported-curved-limit`.
- Taper corner styles beyond sharp corners, such as rounded or chamfered
  corners, would need a new recipe option. No agreed case asks for one.
