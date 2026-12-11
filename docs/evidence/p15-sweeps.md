# P15: line-and-arc sweeps join without a Boolean

Phase 6 item P15, kernel half, step 6.5, first batch. The SolidDraft half
is a later task. RECIPE section 4.11.1 states the rules.

## What changed

- A rotation-minimising sweep along lines and arcs builds each span and
  stationary turn as before, then joins the pieces across their shared
  sections without a Boolean when an exact separation test passes. The
  test and the exact boundary match are in
  [sweep/glue.rs](../../crates/catallax-features/src/sweep/glue.rs) and
  [glue.rs](../../crates/catallax-boolean/src/glue.rs). When either fails,
  the same pieces unite by the Boolean path as before, and the refused
  attempt's work goes back to the allowance.
- A circle profile along a line and a quarter arc (a pipe bend) builds. On
  main its Boolean union refused `intersect.traced-pair-required`.
- A circular span may turn through any angle. The rotation is rational
  whenever the arc's end points are, so a 3-4-5 arc builds. On main only
  quarter, half and three-quarter turns built.
- A stationary turn between non-perpendicular tangents builds when the
  product of the tangent lengths is rational.
- An ellipse or Bezier profile sweeps along a single line, and along lines
  that need no turn. On main any sweep of these profiles refused.
- STEP export writes a torus face bounded only by whole tube circles, such
  as the bend of a pipe, with the existing toroidal encoding. On main the
  chart search refused `step.budget-exhausted` on any such face, including
  a plain 90 degree revolve of a circle.

## Tests

[curved_line_arc_sweeps.rs](../../crates/catallax-features/tests/curved_line_arc_sweeps.rs)
checks exact volumes for the pipe bend, the 3-4-5 arc, the rational
stationary turn and the straight ellipse and Bezier sweeps.
[line_arc_sweeps.rs](../../crates/catallax-app/tests/line_arc_sweeps.rs)
takes the pipe bend through display, mass properties and STEP. OpenCASCADE
8.0.1.1 reads that STEP file as one valid solid with five faces, no free
edges and the exact volume `8 pi + 5 pi^2 / 2`.

## Work on the existing cases

Build work under one operation allowance, main against this change. The
rectangle cases are the existing tests in
[line_arc_sweeps.rs](../../crates/catallax-features/tests/line_arc_sweeps.rs).
Face counts are the same on both sides.

| Case | Main | This change | Faces |
| --- | ---: | ---: | ---: |
| Round turn, rectangle | 204,269 | 1,085 | 10 |
| Tangent line, arc, line, rectangle | 529,455 | 1,085 | 10 |
| Reversing turn, rectangle | 253,733 | 1,085 | 10 |
| Collinear retrace, fixed (falls back) | 25,188 | 25,188 | 6 |
| Single arc, 90, 180 or 270 degrees | 407 | 407 | 6 |
| Straight sweep fixture | 355 | 355 | 6 |
| Circle pipe bend | refused at 2,077 | 33 | 5 |

## What P15 still needs

- Ellipse and Bezier profiles along arcs and turns: an exact revolution
  net for each such segment, and joins of bodies whose faces are rational
  charts.
- Fixed-orientation arcs: the translated profile's exact net
  `P(u) + C(v) - C(0)`.
- Curved profiles along spline paths and chains with a spline.
- The screw sweep for the P8 spring and threaded boss, with spans of at
  most an eighth of a turn as exact arcs and a proved bound on the axial
  lift.
