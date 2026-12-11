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
  that need no turn. On main any sweep of these profiles refused. A Bezier
  wall has no strict STEP form yet, so a request that writes STEP still
  refuses `step.unsupported-geometry`, as a plain Bezier extrusion does.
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

## Live check through catallax-verify

Release builds of `catallax-verify` at main (`f9b61a1a9`) and at this
change ran the same eleven recipes through the verify driver with
`--source recipe` and the default 100M allowance. Each answered request
builds the B-rep and writes strict STEP. OpenCASCADE 8.0.1.1 read every
STEP file this change wrote as one valid solid with no free edges, and its
volume matched the exact value to 1e-15.

| Recipe | Main | This change | Work, main / this change |
| --- | --- | --- | ---: |
| Circle along line, quarter arc, line | `intersect.traced-pair-required` | answered, 5 faces, volume `8 pi + 5 pi^2/2` | 2,077 / 1,002 |
| Circle along a 3-4-5 arc | `features.unsupported-path` | answered, 4 faces | 1 / 1,002 |
| Rectangle with a turn of cosine 4/5 | `features.unsupported-path` | answered, 10 faces, volume `18 + 6 atan(1/3)` | 355 / 9,409 |
| Ellipse along one line | `sweep.ellipse-profile` | answered, 3 faces, volume `2 pi` | 1 / 413 |
| Bezier arch along two fixed lines | `features.bezier-profile` | B-rep builds; STEP refuses `step.unsupported-geometry` | 19 / 2,589 |
| 90 degree revolve of a circle | `step.budget-exhausted` | answered, 3 faces | 3,897 / 442 |
| Rectangle round turn (existing) | answered | same manifest and STEP bytes | 212,321 / 9,256 |
| Rectangle line, arc, line (existing) | answered | same manifest and STEP bytes | 537,824 / 9,677 |
| Ellipse along an arc | `sweep.ellipse-profile` | same refusal | 1 / 1 |
| Bezier arch through a turn | `features.bezier-profile` | same refusal | 19 / 35 |
| Turn whose tangent lengths multiply to an irrational | `features.unsupported-path` | same refusal | 355 / 355 |

Work is each request's total charged work from a release build of catallax-verify, and is the same at 1, 4 and 12 threads.

The Bezier STEP refusal is not new: a Bezier arch swept along one line,
which is a plain extrusion, refuses `step.unsupported-geometry` the same
way, because strict STEP has no form for a Bezier extrusion wall yet.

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
