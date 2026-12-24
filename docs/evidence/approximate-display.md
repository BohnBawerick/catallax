# Drawing faces that turn round on themselves

How `preview_tolerant_body`, `preview_numerical_body` and `preview_step` open a face on a surface that closes on itself, and what is still written by hand. The code is `crates/catallax-mesh/src/preview/region.rs`.

## Method

A chart of a cylinder, ball or ring repeats every turn, and draws a pole as a line. A face is drawn from one closed outline in that chart, so its boundary has to be opened first.

- **A boundary that passes a pole** runs along the pole's line, the way that keeps the face on its left (`through_poles`). The nearest turn does not say which way that is: the edges of half a ball are half a turn apart either way.
- **A boundary that goes once round** is a rim. A pole is a rim too, all in one point, and so is a line drawn round a ring whose boundaries are all holes.
- **Two rims make a band**, which is cut open once (`cut_band`, `way_across`). The band and its holes are triangulated over three turns, and a walk between triangles that crosses no boundary leads from rim to rim. A band in one piece always has such a walk, however its holes lie. Cutting a surface along a path until it is a disc is the usual step before a flat parameterisation; Erickson and Har-Peled, "Optimally cutting a surface into a disk" (2004), treat the shortest cuts. This one is not the shortest.
- **A flag that alone tells a face from the rest of its surface** is checked against the shell (`misread`). A cap with the wrong flag has the boundary of the rest of the ball.

## Open work: seam cases still written by hand

Root cause: a face reaches the drawing with its periods, its poles and its turns found separately, by whichever code read it. Each source of surfaces answers in its own way, so each rule below repeats part of one question: what does this chart's edge join to?

| Case | Where | What it assumes |
| --- | --- | --- |
| A spline that closes without saying so | `tolerant.rs`, `seams` | Nine points along the two ends agree within an eighth of the chord target. |
| The pole that closes a lone rim | `region.rs`, `cut_to_pole`, then `close_at_vertex` | A chart limit, or where two meridians meet; failing that, a search for the vertex the face names. |
| A face with no boundary at all | `region.rs`, `domain_loop` | Four straight sides, joined where their points agree. |
| A ring whose holes block every straight line round it both ways | `region.rs`, `around_holes` | One such line exists. Without it the face is left out with its reason. |
| Two rims written as one boundary | `numerical.rs`, `pass` | Every edge of the boundary is closed. |
| Which turn a trim runs on | `tolerant.rs`, `build_once`; `numerical.rs`, `boundary` | Neighbouring samples lie less than half a turn apart. |
| The preview read straight from the file | `imported.rs`, `face_mesh` | Its charts name their periods but not their poles, so a ball face with one rim or with holes alone is refused. |

The general method is one rule that takes any periodic domain and its poles to a common chart, once, where the surface is read:

1. Describe each side of the domain as open, joined to the opposite side, or shrunk to a point. Prove it from the control points or the closed form, not from samples.
2. Lift each boundary to the unrolled chart from its edges' own parameters. Its net turn along each axis then says whether it is a hole, a rim or a pole passage.
3. Cut whatever is not yet a disc with the walk `way_across` already does. A face without a boundary and a ring with holes need the same walk, from a triangle to its own copy one turn on.

That replaces every row above. It reaches into how `tolerant::native` and `float::describe_numerical_body` hand surfaces over, which is why it is not part of this change.

A wrong flag can also stand where the shell still encloses a positive volume, such as a small dome on a large block. The flag then describes a valid part, a block with a round cavity. Telling the two apart where the cavity would break through the block takes a check of the shell against itself, which the display does not make.
