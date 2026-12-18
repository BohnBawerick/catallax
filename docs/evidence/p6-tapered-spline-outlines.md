# P6 6.9: taper of outlines with ellipses and Bezier curves

Roadmap item 6.9 asks for a taper of any outline. The agreed example list
(17 Dec 2026) has T5, a full ellipse 8 x 4, and T6, a Bezier arch and a line,
both "numerical within tolerance": an ellipse or a spline has no exact
tapered wall, because its offset is not a rational curve. T1 to T4, the exact
cases, are in docs/evidence/p6-tapered-outlines.md.

## Construction

The exact evaluator refuses these outlines as before. `requires_numerical`
now reports a tapered extrusion of a sketch with an ellipse, an elliptic arc
or a Bezier segment, so the app builds the recipe in its numerical
evaluator, as for helical sweeps and guided lofts
([tapered_fit.rs](../../crates/catallax-features/src/tapered_fit.rs)):

- each wall is the true draft surface of its segment, the segment moved into
  the material by the height times the angle's tangent, fitted as a bicubic
  patch over the wall's own face in binary64 and rounded to rational
  controls;
- a wall's side rows are its seams with the neighbouring walls: a shared
  straight generator at a tangent junction, and at a sharp corner the curve
  where the two drafted walls meet, solved by Newton's method at each height;
- neighbours share these rows exactly, and the caps share the bottom and top
  rows, so the walls close; node values and derivatives are rounded once and
  every control is built from them exactly, so the cells inside a patch join
  with exactly matching tangents;
- a curved wall is split so that each piece turns through at most an eighth
  of a turn, and into bands up the wall where the offset nears a centre of
  curvature, so that each patch keeps a proved one-to-one projection
  (`RationalPatch::new`);
- each fit is checked at 32 points per cell (a 4 by 4 grid and 4 points along
  each side) against the true draft surface, and refined until every checked
  point lies within a quarter of the tolerance.

The fitted body is then admitted by the numerical embedding under the same
tolerance.

## Cases

Default tolerance 0.01 mm; work is the build's charged work on the build
station ([tapered_splines.rs](../../crates/catallax-app/tests/tapered_splines.rs)).
The ideal volume is the true drafted solid's: for T5 Steiner's formula
A - P d + pi d^2 for the inward offset of a convex curve, integrated over the
height; for T6 the intersection of the region's supporting half-planes moved
by d (4000 along the arch), integrated by Simpson's rule. The fitted volume
may differ from the ideal by at most the tolerance times the wall area.

| Case | Walls | Largest checked error | Build work | Fitted volume | Ideal volume |
| --- | --- | --- | --- | --- | --- |
| T5 ellipse 8 x 4, 5 degrees, depth 10 | 8 in 2 bands | 0.00030 mm | 3,397,267 | 174.5788 | 174.5800 |
| T5 edit: 3 degrees | 8 | 0.0023 mm | 6,593,811 | 203.4129 | 203.4286 |
| T5 edit: depth 6 | 8 | 0.0023 mm | 2,310,644 | 122.0037 | 122.0131 |
| T5 edit: -5 degrees | 8 | 0.00032 mm | 2,648,597 | 344.1040 | 344.1059 |
| T6 Bezier arch and line, 5 degrees, depth 10 | 5 | 0.0011 mm | 2,250,059 | 52.7407 | 52.7323 |
| T6 at -5 degrees | 5 | 0.00037 mm | 2,293,913 | 157.5239 | 157.6038 |

At 5 degrees and depth 10 the ellipse's inward offset, 0.875 mm, comes within
an eighth of its least radius of curvature, 1 mm, at the ends of the major
axis. There the top of each wall is eight times shorter than its bottom, and
a full-height patch has no one-to-one projection; two bands per wall do.

## Status against the done-when line

6.9 is done when both operations build on the agreed analytic and spline
examples. With this change and the exact taper of line and arc outlines
(T1 to T4), all six agreed taper examples build, with the agreed edits.
