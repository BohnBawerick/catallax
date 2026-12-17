# P6 evidence: the ball corner of three equal block rounds

Roadmap step 6.3, item P6, the ball corner. The done-when line names four
corner cases: three equal rounds at a block corner, a mixed-convexity chamfer
triple, a four-chamfer facet and crossing chamfer ends. The chamfer cases are
in [chamfer-corners.json](../../crates/catallax-features/tests/fixtures/chamfer-corners.json)
and were checked against raw OpenCASCADE import when they landed. This page
adds the ball corner case and repeats the chamfer check on the same build.

## The case

[trihedral-corner.json](../../crates/catallax-features/tests/fixtures/trihedral-corner.json)
rounds the three edges that meet at the corner (10, 10, 10) of a 10 mm cube
with one radius. The ball that touches the three faces closes the corner. Its
corner face is one face on that ball's exact sphere, a rational quadric
surface, and STEP writes it as one `SPHERICAL_SURFACE`. The face has one loop
of three quarter circles of the ball's radius. Each quarter circle is shared
with one of the three cylindrical strips. The corner needs no split pieces and
no fitted patch. RECIPE [section 4.5.1](../RECIPE.md#451-ends-corners-and-overflow)
defines the sector.

## Raw OpenCASCADE import

[test_ball_corner.py](../../tools/step-regressions/test_ball_corner.py) builds
each recipe through the verifier at the 20M application allowance. It reads
`answer.step` with OpenCASCADE's raw STEP translator, without healing or
sewing, at a precision of 1e-7 mm. Each answer is exact, carries no marks and
writes no approximated curve. OpenCASCADE finds one solid, and
`BRepCheck_Analyzer` passes the solid and each face. The test also checks
these facts:

- Every sphere face has the ball's radius and three circular edges of that
  radius, each a quarter turn. On a single corner, the sphere centre is at
  `(10 - r, 10 - r, 10 - r)`, moved with the block when it is placed.
- The volume, integrated by OpenCASCADE at 1e-10, 1e-12 and 1e-14, matches
  the closed form within 1e-7 mm³. For `k` rounded edges of strip length
  `L` and `c` ball corners the closed form is
  `1000 - k L r² (1 - π/4) - c r³ (1 - π/6)`.
- Points on the diagonal just inside and just outside the ball, and either
  side of the strip between two rounds, classify as expected.

The run used OCP 8.0.1.1.0 and a release build of this branch at `a82cb6f23`
plus the test.

| Case | Faces (plane, cylinder, sphere) | OpenCASCADE volume (mm³) | Closed form (mm³) | Work used |
| --- | --- | --- | --- | --- |
| radius 2 | 6, 3, 1 | 975.5870138909336 | 975.5870138909414 | 43,611 |
| radius 3/2, an edit of the same recipe | 6, 3, 1 | 986.0793654925677 | 986.0793654925728 | 48,874 |
| radius 2, block turned by the quaternion (1, 2, 3, 4) and moved by (7, 11, -13) | 6, 3, 1 | 975.5870138909285 | 975.5870138909414 | 420,058 |
| every edge at radius 1, eight ball corners | 6, 12, 8 | 975.5870138909166 | 975.5870138909414 | 292,417 |

The radius 2 corner and the block with every edge rounded at radius 1 have the
same closed form: 3 × 8 × 2² equals 12 × 8 × 1², and 2³ equals 8 × 1³.

## The chamfer corner cases on the same build

[test_chamfer_corner.py](../../tools/step-regressions/test_chamfer_corner.py)
ran on the same build. Every case imports raw as one valid solid and matches
its oracle volume.

| Case | OpenCASCADE volume (mm³) | Oracle (mm³) | Work used |
| --- | --- | --- | --- |
| unequal-pair-mitre | 938.8333333333331 | 938.8333333333334 | 3,998 |
| mixed-triple-mitre | 2499.083333333332 | 2499.0833333333335 | 35,380 |
| four-chamfer-facet | 1304.5580782047243 | 1304.5580782047248 | 17,625,739 |
| crossing-ends | 922.7083333333331 | 922.7083333333334 | 7,648 |
| concave-crossing-ends | 7077.291666666665 | 7077.291666666667 | 17,535 |

## What this page does not cover

This page covers the four named corner cases. The other two parts of the
done-when line, a size in each remaining corner refusal and SolidDraft chamfer
corners that stop refusing, are not checked here.
