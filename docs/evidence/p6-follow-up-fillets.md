# Phase 6 follow-up: edge edits and Booleans

## Tolerant edge edits

Origin: [P3 slice 2](https://github.com/BohnBawerick/catallax/pull/804). Cases below are in `edge_edits_after_numerical_fillet` unless noted.

- Round end plane: `a_round_reaches_an_oblique_end_beyond_ten_radii` cuts a radius-2 strip at y = −45 − 12.48z. The second rail ends at (40, −69.96, 2), 12.48 radii from the old end. The old bracket reached only ten radii.
- Bevel closure: `a_chamfer_reaches_an_oblique_end_plane` requires the exact ordinate −1749/25, not its nearest binary64 value. Each rail is solved independently. If the projected setback or a source plane is irrational, the numerical body keeps the fitted proposal subject to its ordinary admission checks. It makes no exact incidence claim.
- Junction: `a_nearby_parallel_wall_does_not_prove_a_tangent_junction` distinguishes a unit cylinder's tangent plane from a parallel one 10⁻¹⁰ mm away. A shared section needs oriented tangency of the original planes or cylinders. Without proof `fillet.tolerant-end` identifies the corner and third edge.
- Strip refusals: `an_edge_with_no_construction_refuses_by_name` distinguishes an unsupported cylindrical bevel from a ball that collapses the offset cylinder (`fillet.tolerant-clearance`). A missing source name or undefined cylinder normal reports a source error.

## Tolerant Booleans

- [P3 slice 1](https://github.com/BohnBawerick/catallax/pull/802): `a_cut_along_a_cylinder_chart_ruling_builds` now requires identical retained UV curves, not equality up to a whole turn. Original face, edge and use direction distinguish the two copies of a seam. A shortened use keeps its original parameterization. A new section or an arc needing fresh planar inversion goes through embedding.

`a_second_cut_crosses_fitted_slot_edges` checks the projected case too. With no native trim on a plane, a shortened conic or spline takes its new UV end from the spatial curve at the cut parameter. Linear interpolation of the old ends put the second slot's edge above its whole-edge cap.

Raw STEP read-back: `small-closed-circular-section` exposed a tilted UV line on a 0.0001 mm cylinder. Independent vertex rounding changed the end angle even though the written generator remained parallel to the axis. The angular coordinate now comes from the written line on the retained turn. `oblique-bevel-end` and `oblique-round-end` use distinct export paths so the two edits cannot overwrite each other.

## Chamfer crossings

- [Planar corners](https://github.com/BohnBawerick/catallax/pull/803): `crossing_a_convex_bevel_with_a_reflex_one_extends_one_cap` checks a stepped wedge. Its shared crease runs from (9/8, 1/6, 8) to (5/8, 0, 15/2). One end cap continues and the other shortens. A cap that would reverse is rejected at its collapse scale.
- `two_crossings_share_one_trimmed_end_cap` checks the one remaining cap between two creases on a widening wedge. `a_curved_neighbour_reports_a_proved_clear_setback` checks a bevel beside a bore. The clearance is a lower bound proved over the swept boxes between events, not a claim that the support is touched at that size.

## Open: a slot through a rounded loft seam

The [tolerant Boolean](https://github.com/BohnBawerick/catallax/pull/802) still reports `boolean.tolerant-fitted-face` in `cut_across_rounded_smooth_loft_names_the_fitted_face`. A trial retained both signed support offsets and the rolling centre curve. It solved the offsets together with the normal plane of their intersection, using the fitted skin only for chart coordinates. The crossing search could not establish a regular normal projection at `[1.525, -0.6, 0.75]` on the tool edge. Damping the chart steps and seeding the ball station independently of the skin projection did not resolve it. Neither trial ships.

Next, bound each finite strip segment from its source contact intervals before projecting. Discard a tool-edge interval only when those bounds prove separation. On the remaining intervals, bracket the generating station along the spine and subdivide until the two-offset solve has a regular local chart or must refuse. This avoids requiring a global nearest point on the extended tube.

### Which face stops the slot?

`slot_across_rounded_loft_seam_identifies_the_two_chart_side_before_the_blend` places the tool between z = 0.75 and 1.25 across the station at z = 1. The first refusal is **not the rolling band**. At 64,559,549 of 100M units the edge search cannot exclude original loft side `#10` (two charts) by its box. Overlapping boxes do not establish a crossing. The diagnostic now reports which atlas needs the signed-distance test.

The independently admitted round has four two-chart sides and a separate `round/blend/#20` with 581 charts. Its 3,405 checked positions give a maximum sampled residual of 4.523e-8 mm. That is not a whole-band bound. The numerical Boolean receives the admitted body, not the two support offsets and spine. Treating its regular atlas as the rolling definition would change P3's acceptance rule. The slot remains refused. A definition-based solve needs both finite side-chart intersection and a certified bound on the original offset strip before classifying the tool intervals.

## Plane pruning

- [Spring junction](https://github.com/BohnBawerick/catallax/pull/834): on `a3db2ebf6b`, `graph::box_excludes` and `imprinting::clear_of_singular` already call `carrier_bounds::edge_enclosure`. The remaining duplicate was the straight path on a plane in `probe_path::bezier`. Both now take the hull of the same two hardware intervals per coordinate, with the same strict comparison and early exit. No refinement or work charge.
