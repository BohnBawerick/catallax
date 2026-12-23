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

## Crossing pipes: from refusal to complete views

This change does not fix one agreed part. The P0 crossing pipes' top and right views still refuse the whole view, as on main. They stop with `numbers.operation-budget` at the 100,000,000-unit allowance. With no limit they finish: top at 10,976,086,196 units (about 11e9), right at 203,730,829 (about 2.0e8). Almost all of the work is in classifying pieces.

The follow-up is a cheaper piece classifier, or a budgeted fallback that marks the remaining pieces uncertain instead of refusing. It is recorded under roadmap step 6.12.

Follow-up: `crossing_pipes_keep_the_unclassified_remainder` exercises both views at 100M. The first ray to exhaust the request returns its work to the ledger as refunded. The view keeps earlier labels, marks the rest `Uncertain` and emits later strokes whole. No second ray uses the refund. This does not cap an unlimited drawing query or turn cancellation into a view.

With that fallback, top returned 29 strokes, 27 uncertain (96,781,147 used, 3,218,831 refunded). Right returned 29 strokes, 19 uncertain (99,726,701 used, 273,287 refunded).

Second pass: `crossing_pipes_top_and_right_decide_every_piece_within_build_work` checks both views at 100M. On a cylinder cut by conics or another cylinder, count transverse trim crossings from the ray hit along an axial generator. A vertex or tangent meeting leaves the decision to the general winding query. Top used 55,200,754 units and right 70,677,530. Each returned 28 strokes after merging adjacent equal labels, none uncertain. This changes the cost of locating a hit, not the accuracy of a fitted drawing curve.

## Plane cuts

The housing neck at y = 15 and `loft-ruled-fillet-r1_10` at z = 1 both refused `measure.unsupported-surface` before subtraction. The section cutter needs only an enclosure, not the trimmed extrema. At the neck the plane separates the rims of two concentric cylinders and misses every other face. The kernel keeps the fitted faces, trims the walls and adds an annular cap (radii 8 and 12, 7,562,373 work). `fitted_sections_keep_the_cap_and_original_faces` checks the cap and its drawing.

At the rounded loft the earlier subtraction refused `intersect.unsupported-pair`. The native fillet solver gave the narrower reason `fillet.spline-cut`: the plane did not meet both rails at fit nodes. Refitting with new rail borders would move retained geometry.

### Parallel section through a ruled fillet

`ruled_loft_section_meets_both_original_rails_between_nodes` clips the same part at z = 1. Strict Bernstein differences prove one crossing per rail. Isolating the root in its span gives an exact parameter, not a new fit node. The section keeps the old rail curves, shortens their topological intervals and replaces the discarded end with a five-edge cap. The test checks both endpoint plane identities without a separation bound and verifies the shared rail IDs.

The section took 248,181 units. Implicit differentiation of the plane equation supplies tangents for the drawing fit. The regression also checks that all five cap edges appear in the axial view within 100M. Trimmed sides without whole-patch rows keep their unsupported-face covers. This result is a section and drawing, not a new mesh guarantee: the ordinary mesh exhausted 100M on this solid.

## Lost crossings of ring outlines (23 Dec 2026)

A drawing of a ring could show a hidden stretch as visible, or a visible one as hidden, without a mark. The binary64 crossing search (`crates/catallax-app/src/views/hidden/cross.rs`) lost real crossings in three ways, so a stroke was not cut where its visibility changed:

- **Turning back.** A curve seen edge on runs out along a line and back. The flatness test measured control points against that line, not against the chord, so the piece round the turn passed as its chord and crossings beyond the chord's end were lost.
- **Crossing itself.** A chain of crossings that run together keeps only its ends. The test for running together compared the stroke with itself and always passed, so a ring outline's own crossings between its cusps were dropped.
- **Touching itself.** Where an outline only touches itself the two sides run parallel. Newton's method then left the crossing for the outline's own start point, or gave two cuts a few micrometres apart with a stray visible dash between them.

A touch is now one cut, and crossings right beside a cusp, which is a cut already, are left out. A closed outline is read round its loop, so a touch at its start point is one cut too.

An independent judge (rays against signed distances of the exact solids, 41 points on every stroke) looked at random scenes of two or three parts, at least one of them a ring, both as one body and as placed parts. One seed of 6,000 was left out because the union of its parts did not finish in 60 seconds, before and after alike.

| | Before | After |
| --- | ---: | ---: |
| Views | 10,318 | 10,318 |
| Wrong strokes | 234 | 1 |
| Work of the single-body views | 11,473M | 10,027M |

The stroke still counted wrong is the same before and after: one judged point of an edge between two balls, 0.0045 mm deep, next to a cut.

Two strokes that were rightly hidden are now partly uncertain, and marked so. They are cut at a crossing that was missing before, and the ray of one new piece spends the allowance.

Every view the test suites compute gives the same strokes, marks and cuts as before. `rings_hide_and_show_exactly_what_the_judge_sees` holds four of the scenes, and `a_touch_at_the_start_of_a_closed_outline_is_one_cut` five rings that touch there.
