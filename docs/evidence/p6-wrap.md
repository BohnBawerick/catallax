# P6 6.10: wrap

Roadmap item 6.10 asks for wrap and fill that build and edit the agreed
examples. The wrap examples (agreed 17 Dec 2026) are W1 to W4, with the
edits height 1 to 2, moving the sketch round the axis and changing the rod's
diameter. Fill is in docs/evidence/p6-fill.md.

## Why a cylinder wrap is numerical

A wrap maps arc length to angle: a sketch point at distance u across the
axis goes to the angle u / R round a cylinder of radius R. The angle is in
radians, so at any rational u other than zero its sine and cosine are not
rational, and neither is the wrapped point. A rational-length wrap onto a
cylinder therefore cannot be exact. The agreed list first marked W1 and W4
exact; on 18 Dec 2026 they were changed to numerical within the tolerance,
like every other cylinder case. A wrap onto a plane is exact, and stays in
the exact evaluator.

## Construction

[wrap.rs](../../crates/catallax-features/src/wrap.rs). Every wrapped curve
lies exactly on its cylinder, at points
O + w a + R ((1 - t^2) r + 2 t b) / (1 + t^2), with t the tangent of the half
angle in a rational frame r, b centred on the outline. Only t is
approximated:

- a sketch line along the axis wraps to a line, and one square to the axis
  to an arc of a circle; each corner's t and height are rounded once to a
  multiple of 2^-32, and the two corners of such a line share the value that
  must agree;
- any other curve is fitted piece by piece: t is a cubic of the curve's
  parameter, from rounded values and slopes shared at each node, and the
  weighted height is a sextic over the same weight 1 + t^2, exact at the
  nodes and through the true height at the quarters;
- each piece is checked at 17 points against the true wrapped point, at the
  larger of the two radii, and halved until every checked point lies within
  a quarter of the tolerance;
- an emboss or deboss wall is the ruled rational patch from the curve to
  its copy at the cap's radius, whose one-to-one projection
  `RationalPatch::new` proves; a wall that turns too far is split;
- the face's band is cut along two meridians clear of the outline, so that
  each piece spans less than a turn, and its rings are split there.

The checked errors below are sampled, as for fitted sweeps and lofts; the
admission of the fitted body then works under the same tolerance.

## Cases

Default tolerance 0.01 mm; work is the build's charged work on the build
station ([wrap.rs test](../../crates/catallax-app/tests/wrap.rs)). The ideal
volume is the true wrapped solid's: a region of area A raised by h on a
cylinder of radius R adds A h (1 + h / 2R), and sunk by h takes
A h (1 - h / 2R), or A h (1 + h / 2R) when it sinks outward from a bore.

| Case | Pieces | Largest checked error | Build work | Volume | Ideal |
| --- | --- | --- | --- | --- | --- |
| W1 rectangle 10 x 6 on a 40 mm rod, scribe | 4 | 1.5e-9 mm | 114,676 | 50265.482457 | 50265.482457 |
| W1 emboss 1 | 4 | 1.6e-9 mm | 193,853 | 50326.982457 | 50326.982457 |
| W1 deboss 1 | 4 | 1.5e-9 mm | 223,859 | 50206.982457 | 50206.982457 |
| W1 edit: emboss 2 | 4 | 1.7e-9 mm | 164,379 | 50391.482457 | 50391.482457 |
| W1 edit: moved 7 round the axis | 4 | 3.7e-9 mm | 222,843 | 50326.982457 | 50326.982457 |
| W1 edit: 50 mm rod | 4 | 3.1e-9 mm | 168,360 | 78601.016340 | 78601.016340 |
| W2 slot 12 x 4, emboss 1 | 12 | 5.5e-5 mm | 1,296,249 | 50311.162812 | 50311.162987 |
| W3 parallelogram with helical sides, scribe | 4 | 7.6e-8 mm | 161,718 | 50265.482457 | 50265.482457 |
| W3 emboss 1 | 4 | 8.0e-8 mm | 316,061 | 50314.682457 | 50314.682457 |
| W4 rectangle in a 30 mm bore, deboss 1 | 4 | 6.9e-10 mm | 285,693 | 50203.482457 | 50203.482457 |
| W1 on a rod extruded from a sketch circle, emboss 1 | 4 | 1.6e-9 mm | 193,854 | 50326.982457 | 50326.982457 |
| W4 in a bore cut through a block by an extruded circle, deboss 1 | 4 | 6.9e-10 mm | 222,812 | 115663.666118 | 115663.666118 |

The last two rows are SolidDraft's own constructions: a cylinder made by extruding a sketch circle keeps a seam direction as long as its radius, and a cut bore sits among block faces that run along the axis.

Every volume is within 2e-4 mm^3 of the ideal; the test allows the tolerance
times the area of the walls and cap. On the rectangle cases the largest
error is the rounding of the corners; on W2 and W3 it is the fit.

A wrap onto a plane builds in the exact evaluator: an emboss of the
rectangle by 1 adds exactly 60 and a deboss by 2 takes exactly 120.

## Status against the done-when line

6.10 is done when wrap and fill build and edit the agreed examples. W1 to W4
and the three agreed edits build within the tolerance; fill is in
docs/evidence/p6-fill.md.
