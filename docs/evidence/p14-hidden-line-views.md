# P14 evidence: hidden-line views that do not refuse

Roadmap step 6.12, item P14. Kernel half only. Measured on 10 Dec 2026 at the PR head, release build, one thread unless stated, `DEFAULT_BUILD_WORK` allowance (100,000,000 units).

## The refusal

Each target part that builds was viewed from the front (0, -1, 0), top (0, 0, 1), right (1, 0, 0) and iso (1, -1, 1). On main, the P5 flanged housing refused all four views:

| View | Refusal on main | Work |
| --- | --- | --- |
| front | `app.contour-trim`: contour generators of a fitted rolling-envelope band | 2,089,378 |
| top, right, iso | `intersect.spline-plane`: the junction torus's generators, trimmed by band edges | 582 to 20,355 |

`p5_housing_views_come_out_with_undecided_pieces_marked` in `crates/catallax-app/tests/hidden_line_views.rs` reproduces this and fails on main.

## After the change

| View | Strokes | Uncertain strokes | Unsupported faces | Work |
| --- | --- | --- | --- | --- |
| front | 72 | 44 | 4 bands | 9,851,188 |
| top | 88 | 46 | 4 bands and the junction torus | 30,533,313 |
| right | 88 | 46 | 4 bands and the junction torus | 36,034,996 |
| iso | 90 | 61 | 4 bands and the junction torus | 12,541,892 |

Strokes and work are the same at 1 and 4 threads. Each answer carries `app.view-uncertain`. Uncertain strokes lie where a band or the torus may cover them; the rest are decided exactly as before.

## No changed answer elsewhere

- The other parts that build (P0 block-sphere, crossing pipes, equal cylinder-sphere, line-tangent, near-miss and seam; P1 and the drafted P1; P2; P3; P4; the P1 bolt holes and P5 countersinks) give the same stroke counts and marks as main in all four views, with no uncertain stroke and no unsupported face. Work is one unit lower in every view, from one fewer deadline check.
- `tools/checks/compare_hidden_line_views.py` finds the 31 hidden-line view records of `hidden_line_views` and `drawing_curves` identical byte for byte between main and the head. The baseline recorder printed `visible` as `Visible` or `Hidden` to match the new field.

## Decided pieces against a mesh

Each decided P5 stroke was checked once, outside the tests, by a ray from a point on it toward the viewer against a 0.001 mm chord mesh of the housing, counting only crossings strictly inside a triangle. 132 of 141 decided strokes agree. The 9 that differ all run along a face: a hole or bore wall seen along its axis, or the flange's top plane seen edge on. The kernel leaves a grazing ray visible and hides a ray inside the solid, and each of the 9 answers is right by the part's dimensions; a faceted mesh cannot decide such rays.

The test also checks each decided line and circle stroke of the iso view against a ray march through the housing built from the recipe's dimensions. It skips strokes whose ray meets the fillet region, which that judge does not model. It judges 27 of the 29 decided strokes, 18 of them hidden.

## Still refused

This change does not fix one agreed part. The P0 crossing pipes' top and right views still refuse the whole view, as on main. They stop with `numbers.operation-budget` at the 100,000,000-unit allowance. With no limit they finish: top at 10,976,086,196 units (about 11e9), right at 203,730,829 (about 2.0e8). Almost all of the work is in classifying pieces.

The follow-up is a cheaper piece classifier, or a budgeted fallback that marks the remaining pieces uncertain instead of refusing. It is recorded under roadmap step 6.12.

Follow-up: `crossing_pipes_keep_the_unclassified_remainder` exercises both views at 100M. The first ray to exhaust the request returns its work to the ledger as refunded. The view keeps earlier labels, marks the rest `Uncertain` and emits later strokes whole. No second ray uses the refund. This does not cap an unlimited drawing query or turn cancellation into a view.

Second pass: `crossing_pipes_top_and_right_decide_every_piece_within_build_work` checks both views at 100M. On a cylinder cut by conics or another cylinder, count transverse trim crossings from the ray hit along an axial generator. A vertex or tangent meeting leaves the decision to the general winding query. This changes the cost of locating a hit, not the accuracy of a fitted drawing curve.

Top returned 29 strokes, 27 uncertain (96,781,147 used, 3,218,831 refunded). Right returned 29 strokes, 19 uncertain (99,726,701 used, 273,287 refunded).

## Plane cuts

The housing neck at y = 15 and `loft-ruled-fillet-r1_10` at z = 1 both refused `measure.unsupported-surface` before subtraction. The section cutter needs only an enclosure, not the trimmed extrema. At the neck the plane separates the rims of two concentric cylinders and misses every other face. The kernel keeps the fitted faces, trims the walls and adds an annular cap (radii 8 and 12, 7,562,373 work). `fitted_sections_keep_the_cap_and_original_faces` checks the cap and its drawing.

The rounded loft still has no solid cut at z = 1. After sizing the cutter, subtraction refuses `intersect.unsupported-pair`. The native fillet solver gives the narrower reason `fillet.spline-cut`: the plane does not meet both rails at fit nodes. The existing trim, mesh and curve readers use rational node parameters. Refitting with new rail borders would move retained geometry, so the query does not do that.

`a_section_between_loft_rail_nodes_names_the_missing_proof` pins the refusal. A cut on the original carrier needs algebraic ends in `FilletCut` (now two rationals), a `rail_curve` trim inside a knot span, point membership in `catallax-boolean/src/spline_fillet.rs`, and mesh endpoints independent of the node indices in `catallax-mesh/src/junction/spline_fillet.rs`.
