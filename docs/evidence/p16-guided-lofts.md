# P16: guided lofts and a section matching proposal

Phase 6 addition P16, kernel half, step 6.8. The SolidDraft half is a later
task. RECIPE [section 4.12.1](../RECIPE.md#4121-guide-rails) defines loft
rails, and [section 4.12.2](../RECIPE.md#4122-section-matching-proposal) the
matching proposal.

## What changed

- A loft step takes `rails`: one or two path steps, each a line, a spline or
  an arc of less than a half turn. Such a loft builds as a numerical body
  through `catallax_app::numerical_sweeps::build`. Each station between the
  sections is the plain loft moved so each rail's guided point lands on its
  rail.
- Every span between stations carries an exact rational bound between each
  rail and the edge it guides. A span splits at its middle until each bound
  meets the tolerance. `SweepChecks::rail_bounds_mm` reports the bounds.
- `catallax_features::loft_proposal::propose` proposes start segments for a
  list of sections and lists loops that wind the wrong way.

A loft without rails runs the same exact path as before. The new
`loft::correspond` is the first half of `loft::build` moved into its own
function, in the same order, so no exact answer, refusal or charged work
changes on a case that built before.

## The case list

The agreed P2 lists ([p2-case-lists.md](p2-case-lists.md)) hold no loft
list. solidcore's rail tests stand in for one: `solidcore/tests/loft_rails.rs`
at `tangency-labs/solidcraft` `5c447c9e`, 17 tests. Catallax lofts are solids,
so open sections fall outside the recipe. The tests are in
[guided_lofts.rs](../../crates/catallax-app/tests/guided_lofts.rs). Each one
checks the same recipe without its rails against the exact loft.

| solidcore test | Catallax |
| --- | --- |
| `a_straight_rail_tapering_similar_sections_gives_the_frustum` | builds, closed into squares: plain loft exactly 280/3, guided loft one span |
| `perpendicular_sections_with_a_guide_can_have_nonplanar_interior_wires` | not run: sections on perpendicular planes |
| `a_hull_side_follows_its_stem_and_transom_within_the_tolerance` | open sections, outside the solid loft |
| `a_rail_loft_past_its_wires_names_the_bound_reached` | `loft.rail-station-cap` at 4096 spans names the bound; not run |
| `malformed_rail_lofts_are_refused` | each refusal has a typed code; `loft.rail-off-section` is tested |
| `four_rails_bulge_the_sides_of_a_square_loft_through_their_bulges` | four rails: `loft.rails-unsupported`. One arched rail builds: `an_arched_rail_bulges_the_sides_of_a_square_loft` |
| `a_fuselage_of_one_curve_ellipses_follows_a_rail_beside_its_seam` | elliptic sections are outside the loft charts; four rails |
| `six_rails_round_a_circle_to_circle_frustum_stay_on_the_skin` | six rails: `loft.rails-unsupported`. One arc rail between circles builds: `an_arc_rail_bulges_a_loft_between_circles` |
| `eleven_rails_on_quarter_arcs_with_one_bulging_stay_on_the_skin` | open sections, eleven rails |
| `sixteen_rails_on_single_span_arcs_with_one_bulging_stay_on_the_skin` | open sections, sixteen rails |
| `a_line_section_takes_an_arc_sections_weights_under_three_rails` | three rails: `loft.rails-unsupported` |
| `a_bent_curve_against_an_arc_does_not_pair_under_three_rails` | three rails: `loft.rails-unsupported` |
| `a_column_whose_curves_pair_within_the_tolerance_builds_under_three_rails` | three rails: `loft.rails-unsupported` |
| `a_straight_column_with_a_line_within_the_tolerance_builds_under_three_rails` | three rails: `loft.rails-unsupported` |
| `a_half_nose_along_two_rails_keeps_its_symmetry_plane_and_its_flat_bottom` | not run: closed sections and two rails, but solidcore's kept planes are not built, so the inner side may tilt off its plane |
| `a_half_frustum_along_two_straight_rails_is_exact` | not run: closed half discs under two straight rails, where every station map is the identity |
| `a_rail_with_no_nurbs_form_is_refused_as_a_rail_not_a_section_curve` | Catallax rails are recipe paths; a helix rail reports `loft.rail-kind` |

Two more tests cover the two-rail map and the proposal:
`two_rails_turn_and_size_a_twisted_loft` and
`the_matching_proposal_starts_each_loop_at_its_corresponding_corner`.

## Measurements

Debug test build on the build station, default 0.01 mm tolerance. Work is
the numerical build's charged work, fit and admission together.

| Case | Spans | Rail bound (mm) | Largest sampled fit error (mm) | Build work |
| --- | ---: | --- | --- | ---: |
| Straight rail, similar squares | 1 | 1.6e-15 | 1.5e-15 | 102,413 |
| Arched spline rail | 4 | 3.1e-3 | 1.5e-3 | 772,828 |
| Two arched rails, twisted loft | 1 | 2.7e-16 and 8.2e-16 | 1.3e-15 | 300,324 |
| Arc rail between circles | 4 | 7.6e-3 | 2.2e-3 | 724,524 |

Carrying a spline rail's parameter by the cubic through the four stations,
composed exactly with the rail, cut the arched case from 21 spans and 4.1M
work, with a linear parameter, to 4 spans and 0.77M.

Enclosing the fitted volume, area and centroid of the arc case runs past a
100M allowance even at 0.05 mm accuracy. The square cases take about 50,000.
That is the rational-patch area follow-up in
[LOFT-CASES.md](../LOFT-CASES.md), so the arc case checks a preview mesh's
volume instead.

## Left for later

- Three to sixteen rails, which need solidcore's warped station map.
- Helix rails, arcs of a half turn or more, and rails of several segments.
- solidcore's kept side planes, so a half body's flat side stays flat.
- Sheet lofts through open sections.
- The SolidDraft Loft command: rails, and the proposal as its default
  correspondence.
