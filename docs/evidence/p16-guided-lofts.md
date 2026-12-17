# P16: guided lofts and a section matching proposal

Phase 6 addition P16, kernel half, step 6.8. The SolidDraft half is a later
task. RECIPE [section 4.12.1](../RECIPE.md#4121-guide-rails) defines loft
rails, and [section 4.12.2](../RECIPE.md#4122-section-matching-proposal) the
matching proposal.

## What changed

- A loft step takes `rails`: one to sixteen path steps, each a line, a
  spline or an arc of less than a half turn. Such a loft builds as a
  numerical body through `catallax_app::numerical_sweeps::build`. Each
  station between the sections is the plain loft moved so each rail's guided
  point lands on its rail.
- One rail turns and sizes the station about its middle, and two rails move
  it by a similarity. Two rails each lying in a plane that the plain loft
  keeps, such as a half body's flat side and its flat bottom, size the
  station along both planes instead, so both stay flat.
- Three to sixteen rails warp the station: the affine move across the
  station's plane that fits the rails best, then a field of inverse
  multiquadrics about the guided points for what is left, solved through the
  curves so charts that meet still meet. This adapts solidcore's
  `warp_station`. Every chart is first split exactly into equal pieces, so
  the station has controls between its guided points.
- Every span between stations carries an exact rational bound between each
  rail and the edge it guides. A span splits at its middle until each bound
  meets the tolerance. `SweepChecks::rail_bounds_mm` reports the bounds.
- Where the exact plain loft has no certificate
  (`loft.admissibility-unproven`), the numerical entry fits it the same way
  with no rails and no station map. Sections on planes at right angles are
  the case in the list.
- Ellipses and elliptic arcs are loft sections: each takes the chart of the
  circle or arc it is in the profile's affine reduction, mapped back with the
  same weights.
- `catallax_features::loft_proposal::propose` proposes start segments for a
  list of sections and lists loops that wind the wrong way.

A loft without rails runs the same exact path as before, so no exact answer,
refusal or charged work changes on a case that built before. Elliptic
sections and the numerical plain loft only run where the old path refused.

## The case list

The agreed P2 lists ([p2-case-lists.md](p2-case-lists.md)) hold no loft
list. The proposed list takes solidcore's 17 rail tests
(`solidcore/tests/loft_rails.rs` at `tangency-labs/solidcraft`
`5c447c9e`) and Catallax's own guided cases. Catallax lofts are solids, so
open sections are closed by their radii or chords. The tests are in
[guided_lofts.rs](../../crates/catallax-app/tests/guided_lofts.rs). Each
built case also builds without its rails, through the exact entry or, for
case 7, the numerical one.

| # | Case | Source | Rails | Catallax |
| --- | --- | --- | ---: | --- |
| 1 | Frustum of similar squares, straight rail | solidcore `a_straight_rail_tapering_similar_sections_gives_the_frustum` | 1 | builds both ways; plain loft exactly 280/3 |
| 2 | Equal squares, arched spline rail | Catallax `an_arched_rail_bulges_the_sides_of_a_square_loft` | 1 | builds both ways; guided volume 72 |
| 3 | Twisted loft, quarter-turn correspondence | Catallax `two_rails_turn_and_size_a_twisted_loft` | 2 | builds both ways; plain 80/3, guided 128/3 |
| 4 | Circles, one arc rail | Catallax `an_arc_rail_bulges_a_loft_between_circles` | 1 | builds both ways; guided mesh volume within 0.5 of `pi (1130/3 - 100 pi)` |
| 5 | Half frustum between half discs | solidcore `a_half_frustum_along_two_straight_rails_is_exact` | 2 | new: builds both ways; plain exactly `875 pi`, guided mesh within 0.3 % |
| 6 | Half nose, six sections, flat inner side and bottom | solidcore `a_half_nose_along_two_rails_keeps_its_symmetry_plane_and_its_flat_bottom` | 2 | new: builds both ways; the kept planes hold no point of the guided loft past `x = 0` or `z = 10` |
| 7 | Rectangle to trapezoid on planes at right angles | solidcore `perpendicular_sections_with_a_guide_can_have_nonplanar_interior_wires` | 1 | new: the exact entry refuses `loft.admissibility-unproven`; the numerical entry builds both ways, each 700 |
| 8 | Square loft, four bulging corner rails | solidcore `four_rails_bulge_the_sides_of_a_square_loft_through_their_bulges` | 4 | new: builds both ways; plain 40, guided 72 |
| 9 | Circle-to-circle frustum, six straight rails | solidcore `six_rails_round_a_circle_to_circle_frustum_stay_on_the_skin` | 6 | new: builds both ways; guided mesh within 2 of `1750 pi / 3` |
| 10 | Three squares, rails up three corners | solidcore `a_straight_column_with_a_line_within_the_tolerance_builds_under_three_rails` | 3 | new: builds both ways, each 16000 |
| 11 | Three triangles, three rails | solidcore `a_column_whose_curves_pair_within_the_tolerance_builds_under_three_rails` | 3 | new: builds both ways, each 4000 |
| 12 | Chord to quarter arc, three rails | solidcore `a_line_section_takes_an_arc_sections_weights_under_three_rails` | 3 | new: builds both ways; guided mesh within 0.5 of the integral of the section area |
| 13 | Quarter discs, eleven rails, one bulging | solidcore `eleven_rails_on_quarter_arcs_with_one_bulging_stay_on_the_skin` | 11 | new: builds both ways at 0.001 mm; plain `70 A / 3`, guided larger |
| 14 | Quarter discs, sixteen rails, one bulging | solidcore `sixteen_rails_on_single_span_arcs_with_one_bulging_stay_on_the_skin` | 16 | new: builds both ways at 0.001 mm; plain `70 A / 3`, guided larger |
| 15 | Fuselage of three ellipses, four rails | solidcore `a_fuselage_of_one_curve_ellipses_follows_a_rail_beside_its_seam` | 4 | new: builds both ways at 0.05 mm; plain exactly `276200 pi` |

Typed refusals:

| Case | Source | Catallax |
| --- | --- | --- |
| Seventeen rails; two rails from one point | solidcore `malformed_rail_lofts_are_refused` | `loft.rails-unsupported` and `loft.rails-meet`, tested |
| A rail off the corresponding point; the exact entry | Catallax `rails_off_the_correspondence_and_exact_builds_refuse`, solidcore `a_bent_curve_against_an_arc_does_not_pair_under_three_rails` | `loft.rail-off-section`; `loft.requires-numerical-evaluation`, tested |
| Rail loft past its station cap | solidcore `a_rail_loft_past_its_wires_names_the_bound_reached` | `loft.rail-station-cap` at 4096 spans names the bound; not run |
| Helix rail | solidcore `a_rail_with_no_nurbs_form_is_refused_as_a_rail_not_a_section_curve` | `loft.rail-kind`; not run |

Left out: solidcore `a_hull_side_follows_its_stem_and_transom_within_the_tolerance`.
Both its sections are open curves on planes at right angles, a sheet with no
closed form, and Catallax lofts are solids.

Catallax rails pass through corresponding points, so where solidcore's rails
are natural cubics through extra fit points, the Catallax rails interpolate
the section points only: a quadratic or quintic Bezier through them. The
cubic quarter arcs of cases 13 and 14 keep solidcore's `k = 0.5522847498`.

## Measurements

Release test build on the build station. Work is the numerical build's
charged work, fit and admission together, at each case's stated tolerance.

| Case | Rails | Tolerance (mm) | Spans | Largest rail bound (mm) | Build work |
| --- | ---: | --- | ---: | --- | ---: |
| 1 Frustum, straight rail | 1 | 0.01 | 1 | 1.6e-15 | 102,415 |
| 2 Arched spline rail | 1 | 0.01 | 4 | 3.1e-3 | 772,916 |
| 3 Twisted loft | 2 | 0.01 | 1 | 8.2e-16 | 300,412 |
| 4 Arc rail between circles | 1 | 0.01 | 4 | 7.6e-3 | 724,526 |
| 5 Half frustum | 2 | 0.01 | 1 | 2.5e-15 | 123,147 |
| 6 Half nose, kept planes | 2 | 0.001 | 14 | 2.9e-4 | 4,079,769 |
| 7 Sections at right angles, no rail | 0 | 0.01 | 1 | - | 130,678 |
| 7 Sections at right angles, one rail | 1 | 0.01 | 1 | 1.9e-15 | 138,630 |
| 8 Four bulging rails | 4 | 0.01 | 1 | 2.8e-16 | 4,006,880 |
| 9 Six rails, circle frustum | 6 | 0.01 | 1 | 8.9e-15 | 9,249,583 |
| 10 Three squares, three rails | 3 | 0.01 | 2 | 4.0e-15 | 4,405,129 |
| 11 Three triangles, three rails | 3 | 0.01 | 2 | 4.0e-15 | 2,949,971 |
| 12 Chord to quarter arc, three rails | 3 | 0.01 | 1 | 2.2e-15 | 6,322,809 |
| 13 Eleven rails on quarter arcs | 11 | 0.001 | 4 | 1.1e-14 | 20,815,506 |
| 14 Sixteen rails on quarter arcs | 16 | 0.001 | 3 | 1.1e-14 | 36,181,398 |
| 15 Fuselage of ellipses, four rails | 4 | 0.05 | 2 | 1.7e-14 | 6,257,251 |

Enclosing the fitted volume of rational fits, such as the arc, half disc and
ellipse cases, runs past a 100M allowance even at 0.05 mm accuracy. That is
the rational-patch area follow-up in [LOFT-CASES.md](../LOFT-CASES.md), so
those cases check the volume of a 0.0001 mm preview mesh instead, against a
closed form or an integral.

## Display of the plain chord-to-arc loft

Lofts with algebraic sections take the ball-net chart cover since #896. The
plain chord-to-arc loft of case 12 is one: its weight `sqrt(1/2)` is
algebraic. Its display at the default 0.01 mm chord then needed 147,717,496
work, over the app's 100M allowance; it was 85,008,355 before. Atlas faces
now take the retry that rational patch faces already had (see
[P15](p15-spring-junction.md#display-of-the-thread-and-the-threaded-boss)).
When the first mesh spends the allowance, its charges go back, and each
chart's spans are bounded on 4 by 4 exact sub-patches. This loft then meshes
in 39,710,714 work with 7,564 triangles. A display that fits its allowance
is the same mesh as before, with the same work.

## Left for later

- Helix rails, arcs of a half turn or more, and rails of several segments.
- Sheet lofts through open sections.
- The SolidDraft Loft command: rails, and the proposal as its default
  correspondence.
