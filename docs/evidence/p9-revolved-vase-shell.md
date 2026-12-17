# P9 evidence: the shell of a turned Bezier vase

Roadmap step 6.3, item P9, the vase of "the agreed shell cases with a spline
face and an oblique cylinder build as checked solids". The owner agreed the
case list on 17 Dec 2026. Its first case is the P2 case
`4567-shell-spline-revolved-vase`, shelled 2 mm and open at its flat top. The
other cases are the Bezier arch prism ([evidence](p9-spline-prism-shells.md))
and the oblique cylinder ([evidence](p9-oblique-cylinder-shells.md)).

## The vase

[vase-shell.json](../../crates/catallax-features/tests/fixtures/bezier-revolution/vase-shell.json)
draws the P2 record's profile: six cubic Bezier spans from the axis at (0, 0)
through (14, 3), (22, 14), (22, 26), (14, 36) and (6, 40) to (6, 46), closed by
a flat top and the axis. It turns the profile about the y axis and shells it
2 mm with the top opened. The record's binary64 controls meet their neighbours
tangentially only to rounding. The fixture keeps each joint and its incoming
control and puts the outgoing control on their line, at a length ratio rounded
to 15 digits, so the spans meet exactly tangentially; no control moved more
than 7.4e-15 mm. Both the vase's bottom and its cavity's bottom are cone
points on the axis.

## The construction

The turn is exact (RECIPE [section 4.2](../RECIPE.md#42-revolve)): each span
is a `SplineRevolution` face, the rational turn of its meridian, and the span
from the axis keeps its pole as an apex vertex. The exact shell refuses with
`distance.unsupported-envelope`, and the numerical outcome builds it (RECIPE
[section 7.15](../RECIPE.md#715-distance-feature-coverage)). The nearest point
of a turned face lies in the point's own half plane through the axis, so the
cavity is the turn of the meridian region 2 mm inside the six spans, cut by
the axis and by the top plane. Each span's offset is the certified offset net
of the span extruded across the meridian plane, proved free of folds and fitted
to nine tenths of rule T2's 1e-6 mm target. The offsets meet at the offsets of
the tangent joints. The first leaves the axis at height 2.003349 and the last
reaches the top plane at radius 3.969530, as the P2 record states (2.00335 and
3.96953). The meridian chain of the result, six kept spans, the rim and six
cavity spans, is proved simple, then turned into a numerical body with 13 faces.
The two faces that meet the axis close their parameter loops along their pole
rows ([piece 7](../pieces/07-step-export.md#numerical-curved-body-export)).

## Witnesses

[slow_revolved_vase_shell.py](../../tools/step-regressions/slow_revolved_vase_shell.py)
builds the recipe through the verifier at the 100M application allowance and
reads `answer.step` with OpenCASCADE's normal translator. The answer is one
valid solid with one shell and 13 faces. The reference volume integrates pi x^2
dy along the exact spans and along their exact offset, in binary64 inside the
test, sharing nothing with Catallax. It runs in the slow step regressions. On a
grid of every face, the test's own
distance to the spans is 0 for the six kept faces and 2 within 1e-5 mm for the
six cavity faces; the largest error, 2.5e-7 mm, is under every stated bound.
Ten points classify inside or outside as expected.

| Quantity | Value |
| --- | --- |
| OpenCASCADE volume (normal read) | 11609.122970250 mm³ |
| Reference volume | 11609.122926056 mm³ (P2 record: 11609.12293) |
| Largest cavity distance error | 2.54e-7 mm |
| Stated bounds of the six cavity faces | 6.45e-7 to 9.00e-7 mm |
| Work used | 74,365,456 |

The volumes agree within 4.5e-5 mm³. The stated bounds allow up to 5e-3 mm³
over the cavity's area of about 5,000 mm².

[revolved_vase_shell.rs](../../crates/catallax-features/tests/revolved_vase_shell.rs)
builds the same recipe through `evaluate_incremental_outcome` at the 100M
allowance (69.0M used). It checks the face count, the names and the bounds. On
65 points of each cavity face it finds the distance to the spans, computed
independently of the kernel, 2 within the bound (largest error 3.5e-7 mm). It
writes and rereads the numerical STEP. It pins two refusals: a closed shell
leaves a void, and a shell of 14 passes the profile's tightest radius of
curvature towards the material, about 13, so its offset is not proved free of
folds (`surface-body.offset-may-fold`).

The turn alone is checked too. [bezier_revolution.rs](../../crates/catallax-features/tests/bezier_revolution.rs)
evaluates each wall's carrier at 9 by 16 binary parameters and finds every
point on its span turned about the axis. Written as a numerical body (the
`revolution_body` unit test, with `CATALLAX_REVOLVED_VASE_STEP` set to keep the
file), the turned vase read through OpenCASCADE's normal translator on the
station as one valid solid of 46402.29333104651 mm³; the integral of pi r^2 dh
along the spans gives 46402.29333104644 mm³ (P2 record: 46402.29333). That read
is a measurement, not part of the suite.

## The raw read

STEP has no degenerate edge. A face that closes at a pole is written as its
seam and its ring, as OpenCASCADE writes a cone's apex. OpenCASCADE's raw
translator makes no degenerate edge there, so the face comes back with an open
parameter loop. Read raw, the shell's file fails BRepCheck at the outer cone
point, where the gap falls at the loop's wrap, and its volume is wrong: 16201.0
mm³. OpenCASCADE's own export of a cone of radius 5 and height 10 also fails
BRepCheck when read raw. As agreed on 17 Dec 2026, the evidence for the vase is
Catallax's admission, the independent volume and OpenCASCADE's normal read, and
the raw read is recorded here.

## Limits

The family is solids of revolution whose faces are turned spline spans and
disks or annuli across the axis, opened in one plane at one end of the
meridian. A closed shell, an offset that may fold, a reflex corner of the
meridian and other openings refuse. Booleans, strict STEP export and mass
properties of a turned body with a pole refuse with their own codes. The P2
case's own route, which reads the vase from its recorded body rather than from
this recipe, is unchanged.
