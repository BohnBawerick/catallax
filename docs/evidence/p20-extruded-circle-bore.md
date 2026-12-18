# Extruded circles as fitted-corner bores

SolidDraft cuts a sketched circle through a part as an `extrude` and a
`boolean` subtraction. On a body with a fitted curvature corner, Catallax's
certified through-bore (RECIPE section 4.4) took only a stock `cylinder` tool.
The app's cut therefore took the general tolerant Boolean.

An extrusion of one circle along its sketch normal is the stock cylinder
(RECIPE section 4.0). The bore now reads it as that cylinder: on the axis at
the extrusion's lower end, whichever way it runs. A stock cylinder keeps its
own wall as the frame, so its path and work do not change.

## The rolling-corner bar

The case is `rolling_bar_cut_outside_the_setback` in
[g2_fillets.rs](../../crates/catallax-features/tests/g2_fillets.rs): the peg
bar with a curvature corner of radius 2, drilled by a radius 2 bore through
`(20, 8)`. The new test
`an_extruded_circle_bores_the_rolling_bar_as_its_cylinder_does` drills it with
three extrusions of the same circle: up from `z = -1`, down from `z = 11` by a
negative distance, and down from `z = 11` along a reversed direction.

| Tool | Path | Build work |
| --- | --- | ---: |
| stock `cylinder` | `boolean.fitted-corner-bore` | 45,557,220 |
| `extrude` of the circle, before | `boolean.tolerant`, refused `numbers.operation-budget` | 100,000,000 |
| `extrude` of the circle, after, each of the three | `boolean.fitted-corner-bore` | 45,557,221 |

Each extruded bore writes the same numerical STEP file as the stock cylinder,
byte for byte, so the cylinder's build is the independent witness of the
result. The bore's walls carry the extrusion's `side` origin `rim` instead
of the cylinder's `wall`. The extruded tools cost one unit more, all of it in
reading the extrusion's placement, the only new computation on this path.

An extrusion whose direction leaves the circle's normal makes an elliptic
cross-section. It is not a bore, and it keeps the general Boolean.
