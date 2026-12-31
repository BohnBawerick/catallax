# Phase 6 follow-up: edge edits and Booleans

## Tolerant edge edits

A fillet or a chamfer after a fitted fillet is made as on every body with a tolerance, since [one cut and one hole](../interface-changes/2026-12-31-one-cut-and-one-hole.md). The first construction of [P3 slice 2](https://github.com/BohnBawerick/catallax/pull/804) is gone; its cases stay in `edge_edits_after_numerical_fillet`, held to closed forms of the volume:

- `a_round_and_a_bevel_reach_an_oblique_end`: the end cap lies on y = -45 - 8z, so the strip ends on a plane far from square.
- `a_round_takes_the_end_of_a_bevel` and `edits_follow_one_another`: a strip that ends on an earlier one, and a cut after both.
- `a_round_and_a_bevel_run_round_a_boss`: closed strips at the foot and at the end of a boss.
- `an_edge_with_no_construction_refuses_by_name`: the edges that no strip fits.

## Tolerant Booleans

`boolean_after_numerical_fillet` cuts the owner's pocket with its rim rounded at 1 mm. Each result is compared with its two bodies along lines, where a Boolean is one of intervals and no other kernel is needed. The cases of [P3 slice 1](https://github.com/BohnBawerick/catallax/pull/802) are among them: a tool along a chart's ruling, a second cut across the edges of the first, tools flush with a flat or just off it.

A slot through the seam of a rounded loft, which the first construction refused, is cut and published in `a_slot_across_the_rounded_loft_seam_is_cut_and_published` (`m11_spline_fillet`).

## Chamfer crossings

- [Planar corners](https://github.com/BohnBawerick/catallax/pull/803): `crossing_a_convex_bevel_with_a_reflex_one_extends_one_cap` checks a stepped wedge. Its shared crease runs from (9/8, 1/6, 8) to (5/8, 0, 15/2). One end cap continues and the other shortens. A cap that would reverse is rejected at its collapse scale.
- `two_crossings_share_one_trimmed_end_cap` checks the one remaining cap between two creases on a widening wedge. `a_curved_neighbour_reports_a_proved_clear_setback` checks a bevel beside a bore. The clearance is a lower bound proved over the swept boxes between events, not a claim that the support is touched at that size.

## Plane pruning

- [Spring junction](https://github.com/BohnBawerick/catallax/pull/834): on `a3db2ebf6b`, `graph::box_excludes` and `imprinting::clear_of_singular` already call `carrier_bounds::edge_enclosure`. The remaining duplicate was the straight path on a plane in `probe_path::bezier`. Both now take the hull of the same two hardware intervals per coordinate, with the same strict comparison and early exit. No refinement or work charge.
