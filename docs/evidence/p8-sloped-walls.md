# Sloped walls at any angle

ROADMAP 8.4, first task: walls sloped by any angle, with rounded corners, that
join, cut, measure and export inside the work limit. The agreed moulded housing
(100 x 60 x 25, wall 2, corners R6, four bosses with holes, one rib) builds at
every slope tried, and so do shapes that did not lead to the change.

## Root cause

A wall's angle is a number somebody typed in degrees. The kernel kept its sine
and cosine as exact algebraic numbers, and the degree of those numbers grows
with the angle: 16 at 3 degrees, 48 at 1 and 96 at 1/2. Profiles of the
refusals showed three costs, in this order:

1. **Writing the angle down.** At 1 degree, finding the cosine isolated all 48
   conjugate roots and spent 48 million units of the 100 million allowance, for
   each tapered step again. Half a degree needs more than the whole allowance.
   The rib that built at 1 and 3 degrees and refused at 0.5 never got as far as
   its geometry.
2. **Lines solved as if they were general curves.** A line whose coordinates
   are not plain rationals met a plane by eliminating world coordinates, at
   about 12,000 units, where its own parameter needs one division. The tapered
   builder fed this by leaving `sqrt(36)` unevaluated.
3. **Joins on a shared plane.** Once two overlapping faces shared a support, as
   a rib standing on a floor does, every crossing curve of the two bodies was
   treated as live, however far away.

The second and third costs do not depend on the angle.

## Class covered

- Every wall whose steepness is asked in degrees: tapered extrusions, drafts,
  drill tips and countersinks, in both evaluators.
- Every line with an irrational definition that meets a surface.
- Every join of two bodies with overlapping faces on one support.

## Method

**Slope.** The points `((1 - t²)/(1 + t²), 2t/(1 + t²))` with rational `t` are
dense on the unit circle. A wall is built at the simplest such point from the
asked angle up to one part in 2^56 above it in `t`
([RECIPE.md section 1.3.2](../RECIPE.md#132-wall-slopes)). Everything after that
is exact. Rational rotations near a wanted angle are an established way to keep
exact geometry cheap: Canny, Donald and Ressler, "A rational rotation method for
robust geometric algorithms", 1992, which CGAL's rational rotation follows. The
angles kept as asked are those whose tangent has degree one or two (Niven,
"Irrational Numbers", 1956). Both are cited from memory.

**Weighed against it.** Keeping the exact angle and paying for its degree only
when a sign is in doubt is what the kernel's filters already do. It does not
help here, because the costly decisions are exact zeros, such as a corner that
lies on its cone, and no filter settles a zero. As a trial, the angle's root was
written down directly instead of isolating its conjugates. That removed the
first cost at 1 degree and still built only 10 of 49 parts, against 8 before.

**Lines.** A line that is not rational is substituted into the surface's
equation, giving one polynomial in the line's own parameter. This route already
served surfaces that are not rational. A line along one model axis is first
restated from a plain start at unit rate, so its meeting points carry no hidden
irrational terms.

**Joins.** Two overlapping faces on one support split along each other's edges,
which their own pair supplies. So every edge the result needs lies on a curve of
a face pair that can meet, and the others stay out.

## What it replaces

- The exact cyclotomic angle in drafts, tapers and hole cones. Turns keep it,
  because the copies of a pattern must close after a whole turn.
- Elimination of world coordinates for lines that are not rational.
- The rule that made every curve live once two faces overlapped on a support.
- A private copy of the simplest-rational search in the fillet builder.

## Results

Work to build the part and write its STEP file, against 100,000,000. "Refused"
is `numbers.operation-budget`.

| Shape | 0.25° before | after | 1° before | after | 3° before | after |
| --- | --- | --- | --- | --- | --- | --- |
| Rounded housing outside | refused | 58,850 | refused | 60,324 | 6,869,324 | 62,416 |
| Outside less rounded cavity | refused | 6,362,533 | refused | 6,018,260 | refused | 6,078,101 |
| Whole housing | refused | 40,699,913 | refused | 36,213,975 | - | - |
| Housing with sharp corners | refused | 2,645,869 | refused | 2,539,228 | - | - |
| Rib on a plate | refused | 53,421 | 63,502,898 | 53,702 | 8,480,471 | 55,869 |
| Round post with a slot pocket | refused | 1,435,559 | refused | 1,211,391 | refused | 957,225 |
| Rib through a round boss, tilted plane | refused | 1,287,214 | refused | 1,258,104 | refused | 1,244,704 |
| Skew four-sided boss, three-sided pocket | refused | 4,700,328 | refused | 4,443,043 | refused | 4,443,102 |
| Rounded boss and pocket, turned | refused | 18,995,389 | refused | 16,389,481 | refused | 16,071,193 |

| Hole | Before | After |
| --- | --- | --- |
| 118° drill tip | 8,751,659 | 50,193 |
| 135° drill tip | 135,583 | 55,696 |
| 82° countersink | 8,847,580 | 52,747 |
| 100° countersink | 369,346 | 53,230 |
| 90° countersink | 13,654 | 13,672 |
| 2° boss, 118° tip and 82° sink | 25,984,849 | 565,574 |

The housing's five slopes from 0.25 to 2 degrees took 36 to 41 million units
for the whole part and its file. Its dearest single step, the wall-to-wall rib,
took 7.5 to 8.9 million. The dearest step of all 66 cases took 18.4 million,
against the application's 20 million for one step. Before, 17 of the 66 cases
built. The housing has no 3 degree column because its 1.2 rib would close before
its full height of 12.

Parts of the repository that did not lead to the change, built and exported:

| Part | Before | After |
| --- | --- | --- |
| P1 drafted bracket | 11,965,386 | 9,199,294 |
| P4 shelled tray | 935,948 | 432,956 |
| P5 flanged housing | 1,553,094 | 1,437,095 |

Volumes at the agreed slopes:

| Case | Agreed | Closed form | OpenCASCADE, from the STEP file |
| --- | --- | --- | --- |
| Base, 1° | 25,578.93 | 25,578.934098 | 25,578.934098 |
| Whole housing, 1° | 27,591.71 | 27,591.712543 | 27,591.712543 |
| Whole housing, 2° | 27,029.56 | 27,029.560488 | 27,029.560488 |

OpenCASCADE 8.0.1 read all 66 files as one valid solid each. For the 54 with a
closed form of the true angle, its volume agreed within 7 parts in 10^15. The
kernel's own certified volumes are checked in
[sloped_walls.rs](../../crates/catallax-features/tests/sloped_walls.rs).

## What changes

- **Better.** Sloped and drilled parts that refused now build, and those that
  built take less work. Drafted parts with only flat faces now export to IGES,
  where irrational definitions refused. Drafted cones still refuse there.
- **Neutral.** Coordinates and volumes of walls at such angles change in about
  the 17th digit. `built_slopes` says which angles and by how much. At 1 degree
  the wall is steeper by less than 6e-18 degrees.
- **Better, in clash reports.** Two solids whose upright boxes meet are now
  compared in the frames of their planar face normals before any Boolean. This
  came up because the P4 tray against a turned boss answered "at least
  0.000001" instead of "at least 3.53864": its cheaper Boolean and searches
  finished, and only the search after them compared turned boxes. The pair now
  answers 3.53864 for 5.3 million units. All 78 pairs of the clash test keep
  their answers.
- **Slightly dearer.** Two turned parts that do clash pay for that comparison:
  2.94 instead of 2.39 million units for the two turned bosses.
- **Trade-off.** A wall tapered by an angle such as 20 degrees and a plane
  turned by 20 degrees in a circular pattern or a partial revolve were exactly
  parallel and now differ by less than one part in 2^55. Two such faces that
  should lie on one plane no longer merge exactly. Walls at the same slope angle still match each other exactly.
