# Extruded circles as bores of a fitted corner

SolidDraft cuts a sketched circle through a part as an `extrude` and a
`boolean` subtraction. On a body with a fitted curvature corner that cut and
the cut with a stock `cylinder` are the same step: both tools are cut from the
body by the Boolean of bodies with stored tolerances
([RECIPE section 4.18.3](../RECIPE.md#4183-steps-after-a-part-that-is-not-exact)),
and the result states a tolerance.

## The rolling-corner bar

The case is `rolling_bar_cut_outside_the_setback` in
[g2_fillets.rs](../../crates/catallax-features/tests/g2_fillets.rs): the peg
bar with a curvature corner of radius 2, drilled by a radius 2 bore through
`(20, 8)`. `an_extruded_circle_bores_the_rolling_bar_as_its_cylinder_does`
drills it with two extrusions of the same circle: up from `z = -1`, and down
from `z = 11` by a negative distance.

Each bored body is held to the bar with the tool set beside it, less the bore
by its formula, along 300 lines in any direction through the bore and the
body round it. A bore of another depth, place or side differs along some of
them. The bore's wall carries the cylinder's `wall` origin or the extrusion's
`side` origin `rim`. The raw OpenCASCADE check of `rolling-bar-cut.step`
([test_g2_fillets.py](../../tools/step-regressions/test_g2_fillets.py)) holds
its volume to the bar's less 40 pi.

## What it replaced

Until 24 December 2026 a through-bore of a fitted corner had a construction
of its own (`boolean.fitted-corner-bore`), which took only a stock cylinder
and then, read as one, an extruded circle. It gave a numerical body with a
gap proved over each whole edge. The Boolean above takes every tool, depth
and head, and the gap it states is measured
([the trade-off](../interface-changes/2026-12-24-holes-in-every-tolerant-body.md)).

| Tool | Path then | Build work then |
| --- | --- | ---: |
| stock `cylinder` | `boolean.fitted-corner-bore` | 45,557,220 |
| `extrude` of the circle, before it was read as a cylinder | `boolean.tolerant`, refused `numbers.operation-budget` | 100,000,000 |
| `extrude` of the circle, read as a cylinder | `boolean.fitted-corner-bore` | 45,557,221 |
