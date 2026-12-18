# P6 6.9: taper of outlines made of lines and arcs

Roadmap item 6.9 asks for a taper of any outline. The agreed example list
(17 Dec 2026, proposal for phase 6 examples) is T1 to T6 with a true draft
angle: lines taper to planes and circular arcs to exact cones of the same
angle, with sharp corners. This change builds T1 to T4 exactly. T5 (a full
ellipse) and T6 (a Bezier arch and a line) need fitted walls within the app's
tolerance and are not part of this change.

## Construction

`extrude_tapered` first tries the draft arrangement, as before. Where that
refuses `draft.unsupported-arrangement` for an outline made only of lines and
circular arcs, the prism is built face by face
([tapered_arcs.rs](../../crates/catallax-features/src/tapered_arcs.rs)):

- each line wall is the drafted plane through its line, and each arc wall the
  cone of the draft angle through its arc, both from the draft definition's
  supports;
- the top outline moves each line into the material by the depth times the
  angle's tangent and changes each arc's radius by the same amount, so a hole
  widens as the outside narrows;
- neighbours that meet tangentially share a straight generator, which is the
  seam;
- at a sharp corner the seam is the two supports' exact intersection curve: a
  parabola for a line wall and an arc wall, a planar conic for two arc walls.

The top corners are exact algebraic points: a tangent corner moves along the
common normal, and a sharp corner is the meeting of the two moved curves,
taking the root nearest the unmoved corner.

The build refuses `draft.unsupported-arrangement` with a named reason when the
taper closes a line, an arc or a full circle, turns an arc round, or makes the
moved top outline meet itself. The last check is in binary64 on the top
outline with a margin of one part in 10^9 of the profile size.

Every outline the draft arrangement answers keeps that answer: the new path
runs only after that refusal. The draft, profile, recipe and extrusion-option
suites pass unchanged.

## Cases

All builds pass the Boolean body checker with no faults and no marks. Each
volume is compared with a closed form or a 4000-panel Simpson rule of the
exact cross-section area, worked out from the dimensions in the test
([tapered_outlines.rs](../../crates/catallax-features/tests/tapered_outlines.rs)).
Work is the build's charged work in the 100M allowance on the build station.

| Case | Faces | Build work | Volume | Expected |
| --- | --- | --- | --- | --- |
| T1 slot 10 x 4, 5 degrees, depth 10 | 2 planes, 2 cones, 2 caps | 1,940,180 | 266.2152883755 | 266.2152883755 |
| T1 edit: 3 degrees | same | 6,167,534 | 304.1664666556 | 304.1664666556 |
| T1 edit: depth 6 | same | 1,940,622 | 182.4425571326 | 182.4425571326 |
| T1 edit: depth -10 | same | 1,940,180 | 266.2152883755 | 266.2152883755 |
| T2 D shape, radius 5, 5 degrees, sharp corners | 1 plane, 1 cone, 2 caps | 1,934,987 | 289.4824034471 | 289.4824034471 |
| T2 at -5 degrees | same | 1,935,089 | 514.1692625688 | 514.1692625688 |
| T3 rounded rectangle 20 x 12, radius 3, 6 mm hole, 5 degrees | 4 planes, 5 cones, 2 caps | 2,924,136 | 1700.1104273849 | 1700.1104273849 |
| T3 at -5 degrees | same | 2,924,539 | 2379.8895726151 | 2379.8895726151 |
| T4 slot outward, -5 degrees | 2 planes, 2 cones, 2 caps | 1,940,322 | 481.1431816488 | 481.1431816488 |

The measured volumes are certified enclosures narrower than 1e-9 around the
expected values; their work is 0.77M to 1.23M. The T1 edits cover the agreed
edits: angle 5 to 3 degrees, depth 10 to 6, and the sign flipped (depth -10;
T4 flips the angle). Every face carries one origin of the step: `start`,
`end`, and each wall the `side` of its segment.

A slot of width 4 tapered over 30 by 5 degrees would close its half circles
and refuses `draft.unsupported-arrangement`.

## Status against the done-when line

6.9 is done when both operations build on the agreed analytic and spline
examples. For the taper, the analytic examples T1 to T4 build. T5 and T6 do
not yet: an ellipse or a Bezier curve has no exact tapered wall, and fitted
walls are the next change.
