# STEP write work per face

Writing a toothed pulley or belt as STEP spent 100,000 to 300,000 units of work
a face. A 72-tooth pulley or a 150-tooth belt went past the application's
100,000,000 request allowance. The bodies are plain: planes and cylinders along
one direction, each cylinder with its own irrational radius. The files are the
same before and after this change, byte for byte.

## Root cause

A profile of a 20-tooth pulley (163 faces, 21.5M units) found two causes.

1. **The kernel proved by calculation what the plane already decides.** To cut a
   cylinder's chart, the writer meets each boundary circle with a plane through
   the axis. For every hit, `intersect_curve_surface` located the point on the
   circle's quarter charts, then read the contact from a derivative there, then
   located the points again to order them. With an irrational radius each of
   those steps is a zero proof on nested square roots. They were 7,806 of the
   decisions and 85% of the work.
2. **The writer reused enclosures only for bodies with fillets.** Building a body
   turns reuse on for the rest of the operation. An export in its own allowance
   had it off, so each face paid again for values another face had enclosed.
   This is why opening and saving together cost less than saving alone.

## Method

A plane that does not hold a circle or an ellipse meets the conic's own plane in
one line. By Bezout's theorem the line and the conic share at most two points,
counted with multiplicity. One hit is therefore a tangency. Two hits are both
crossings, one climbing through the plane and one falling through it. A walk from
the curve's parameter origin first meets the hit that leaves the side the origin
lies on. Two signs settle every contact and the order: the climb at one hit, and
the side of the origin. `conic_crossings` in `crates/catallax-intersect/src/hits.rs`
decides them.

This holds for every circle and ellipse cut by a plane, however the curve is
defined, and it serves every caller: Booleans, extrusion limits, views and the
writer. The chart comparison stays for other surfaces and curves, where none of
this holds.

Every export now turns enclosure reuse on, and the fillet condition is gone. A
reused enclosure still counts at its full price against its own decision's
limit, so no decision changes.

## Toothed bodies

Work of one export in its own allowance, and its time on the Oracle station.
Each tooth has six arcs and two lines. "Full" rows use coordinates with all 53
bits of a double; the others are whole nanometres.

| Body | Faces | Work before | Work after | Time before | Time after |
| --- | --- | --- | --- | --- | --- |
| Pulley, 20 teeth | 163 | 21,549,938 | 2,269,076 | 1.3 s | 0.6 s |
| Pulley, 43 teeth | 347 | 46,428,043 | 4,883,424 | 2.8 s | 1.3 s |
| Pulley, 72 teeth | 579 | 77,722,060 | 8,174,895 | 4.9 s | 2.3 s |
| Pulley, 72 teeth, full | 579 | 122,272,936 | 11,928,259 | 5.8 s | 2.5 s |
| Belt, 50 teeth | 406 | 52,795,167 | 5,578,414 | 3.2 s | 1.5 s |
| Belt, 150 teeth | 1,206 | 158,006,167 | 16,679,122 | 10.7 s | 5.2 s |
| Belt, 150 teeth, full | 1,206 | 237,618,770 | 23,419,246 | 12.6 s | 5.5 s |
| Pulley, 20 teeth, turned off every axis | 163 | 32,688,084 | 5,876,976 | 3.4 s | 2.8 s |
| Pulley, 20 teeth, with two flanges | 167 | 17,493,864 | 1,801,657 | 1.2 s | 0.6 s |
| Plate with 300 round holes | 306 | 276,756 | 153,606 | 0.07 s | 0.08 s |

Building the 20-tooth pulley and writing it in one allowance costs 2,670,174. That is the
401,819 of the build and the 2,269,076 of the write alone, less 721.

## Other parts

Each body was written on main and on this change, with a 100M allowance each.

| Set | Exports | Files that differ | Exports that cost more | Work before | Work after |
| --- | --- | --- | --- | --- | --- |
| Repository recipes and STEP fixtures | 602 | 0 | 0 | 191,563,830 | 135,205,907 |
| FreeCAD-library, 2,911 STEP files, checked bodies | 3,278 | 0 | 0 | 102,049,791 | 74,943,433 |
| The same files, bodies written from numerical definitions | 3,084 | 0 | 0 | 47,427,954 | 47,427,954 |

The checked bodies count twice, once for each seam setting. Refusals count as
files and are the same. Among the largest falls are the four-edge vertex fillet
(6,171,082 to 1,868,617) and the lofted duct (17,563,612 to 4,827,323). On an
idle station the repository set took 125 s before and 108 s after. The public
set's bodies are small, and its time did not move beyond the station's load.

The public set is `FreeCAD/FreeCAD-library` on GitHub, read on 26 December 2026.

## Pinned values that moved

Build work fell on 17 rows of `end-condition-baseline.txt`, on two ring fillet
rows, on one refused fillet and on five clash rows. Every topology and STEP hash
is unchanged. One clash answer moved: the turned boss and the bracket's pin,
which stop at a work limit, now prove a gap of at least 42.3379 mm where they
proved 41.5752 mm. The gap is `sqrt(2925) - 7/2`, about 50.58 mm.

## Tests

- `a_plane_alone_orders_a_conics_hits_as_its_charts_do` compares the new rule with
  the chart comparison on five curves and 24 planes each, including tangent
  planes and planes through the curve's origin.
- `a_toothed_prism_writes_at_a_small_cost_for_each_face` bounds the work a face and
  checks that a write alone costs no more than a build and a write together.
