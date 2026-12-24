# Drawing faces that turn round on themselves

How `preview_tolerant_body`, `preview_numerical_body` and `preview_step` open a face on a surface that closes on itself, and what is still written by hand. The code is `crates/catallax-mesh/src/preview/region.rs`.

## Method

A chart of a cylinder, ball or ring repeats every turn, and draws a pole as a line. A face is drawn from one closed outline in that chart, so its boundary has to be opened first.

- **A boundary that passes a pole** runs along the pole's line, the way that keeps the face on its left (`through_poles`). The nearest turn does not say which way that is: the edges of half a ball are half a turn apart either way.
- **A boundary that goes once round** is a rim. A pole is a rim too, all in one point, and so is a line drawn round a ring whose boundaries are all holes.
- **Two rims make a band**, which is cut open once (`cut_band`, `way_across`). The band and its holes are triangulated over three turns, and a walk between triangles that crosses no boundary leads from rim to rim. A band in one piece always has such a walk, however its holes lie. Cutting a surface along a path until it is a disc is the usual step before a flat parameterisation; Erickson and Har-Peled, "Optimally cutting a surface into a disk" (2004), treat the shortest cuts. This one is not the shortest.
- **A flag that alone tells a face from the rest of its surface** is checked against the shell (`misread`). A cap with the wrong flag has the boundary of the rest of the ball.

- **How finely it is drawn** is one rule for every route: edges within an eighth of the chord target, faces within the target. A cell is cut into as many pieces as its bend asks for, not halved until it fits. Each triangle is judged once, and a side by the height of the surface over it, since uneven parameters slide a sample along the surface and that is no gap.

## Result

The 422 public files of 24 December 2026, chord target 0.01 mm, 100M work a body. "Before" is fm/cx-tolerant-first at `6a63da4aa`, so both sides open the same 703 bodies. Times are the least of two runs a file on the shared Oracle station.

| | Before | Now |
| --- | ---: | ---: |
| Bodies refused | 1 | 0 |
| Bodies not closed | 104 | 0 |
| Triangles | 24.9 M | 6.0 M |
| Time to draw them all | 619 s | 76 s |
| Bodies that take over a tenth longer than before | | 33 of 702 |
| Files more than 1% off OpenCASCADE's volume | 40 of 332 | 2 of 375 |
| Files more than 0.1% off | 130 of 332 | 31 of 375 |
| Median volume error | 0.029% | 0.006% |
| Files the preview straight from the file draws, of 415 | 84 | 348 |

No body drawn before is lost, and the 187 exact bodies did not change. The two files over 1% are assemblies, `pok-002` and `aut-001`: OpenCASCADE counts every placed copy and this counts each part once.

Most of the bodies that take longer were drawn more coarsely before. Of 13 files that hold one, 12 are nearer OpenCASCADE's volume now, 11 of them by ten times or more. Two causes of slow drawing were in the reading of a file's own surfaces: a parameter on another turn was reduced in exact fractions, and a spline's formula was worked out for every patch, with its repeated steps, whether a face lay on it or not. Both are gone.

Body 23 of `aut-001` keeps 39 neighbouring pairs of triangles that turn back on each other by a little more than the chord target, on three faces of a ring that nearly touches its own axis. The check compares a triangle with the surface and passes them.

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
| The preview read straight from the file | `imported.rs`, `chart_limits` | Only a ball has poles. A ring that reaches its own axis has them too. |

The general method is one rule that takes any periodic domain and its poles to a common chart, once, where the surface is read:

1. Describe each side of the domain as open, joined to the opposite side, or shrunk to a point. Prove it from the control points or the closed form, not from samples.
2. Lift each boundary to the unrolled chart from its edges' own parameters. Its net turn along each axis then says whether it is a hole, a rim or a pole passage.
3. Cut whatever is not yet a disc with the walk `way_across` already does. A face without a boundary and a ring with holes need the same walk, from a triangle to its own copy one turn on.

That replaces every row above. It reaches into how `tolerant::native` and `float::describe_numerical_body` hand surfaces over, which is why it is not part of this change.

A wrong flag can also stand where the shell still encloses a positive volume, such as a small dome on a large block. The flag then describes a valid part, a block with a round cavity. Telling the two apart where the cavity would break through the block takes a check of the shell against itself, which the display does not make.

The display samples a file's surface through a formula made from its definition. The reader of `tolerant::plain` has its own binary64 surfaces, with the textbook forms. One of the two is enough, and the edge-gap checker uses the first, so that is a change to both.
