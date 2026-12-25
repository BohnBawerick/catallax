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

- Every angle asked for in degrees: tapered extrusions, drafts, drill tips,
  countersinks, revolves, circular patterns and turned edits, in both evaluators.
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

**One angle, one construction.** A wall and a turn by the same angle must meet
on one plane. The recipe's steps are read first, and every angle gets its turn
from that plan: rational where nothing ties it, exact where a ring closes with
it, and the exact sum where the recipe adds others up to it. Both sides take the
same turn, so nothing depends on the order of steps or on threads. A step whose
angle a later edit ties differently is built again.

**Near misses.** Any two constructions of one plane can differ in the last digit,
whatever made them. A join that leaves several pieces is therefore looked at
again. Where a face of one body runs along a face of the other within 1 nm
without lying on it, one body is moved across by 2 nm, either way, and the join is
run again. Fewer pieces prove that only the hair kept them apart, and the join
refuses `boolean.near-miss`. It reads planes, cylinders, cones, spheres and tori.

**Turned copies.** A turn wrote `0·x + 0·y + 1·z` in full, and an algebraic
number times zero is a zero only a proof can see. So every copied axis carried
hidden zeros. Those products are now left out. A ring whose seed fits one
sector of the circle needs no join between its copies.

**Lines.** A line that is not rational is substituted into the surface's
equation, giving one polynomial in the line's own parameter. This route already
served surfaces that are not rational. A line along one model axis is first
restated from a plain start at unit rate, so its meeting points carry no hidden
irrational terms.

**Joins.** Two overlapping faces on one support split along each other's edges,
which their own pair supplies. So every edge the result needs lies on a curve of
a face pair that can meet, and the others stay out.

## What it replaces

- The exact cyclotomic angle in drafts, tapers, hole cones, revolves and patterns,
  except where a circle closes.
- Elimination of world coordinates for lines that are not rational.
- The rule that made every curve live once two faces overlapped on a support.
- A private copy of the simplest-rational search in the fillet builder.

## Results

Work to build the part and write its STEP file, against 100,000,000. "Refused"
is `numbers.operation-budget`.

| Shape | 0.25° before | after | 1° before | after | 3° before | after |
| --- | --- | --- | --- | --- | --- | --- |
| Rounded housing outside | refused | 43,715 | refused | 44,483 | 6,869,324 | 45,875 |
| Outside less rounded cavity | refused | 5,441,826 | refused | 5,085,991 | refused | 5,148,542 |
| Whole housing | refused | 39,514,937 | refused | 35,003,714 | - | - |
| Housing with sharp corners | refused | 2,463,832 | refused | 2,348,719 | - | - |
| Rib on a plate | refused | 53,454 | 63,502,898 | 53,735 | 8,480,471 | 55,902 |
| Round post with a slot pocket | refused | 1,358,646 | refused | 1,137,763 | refused | 881,651 |
| Rib through a round boss, tilted plane | refused | 1,256,902 | refused | 1,226,380 | refused | 1,211,580 |
| Skew four-sided boss, three-sided pocket | refused | 4,670,016 | refused | 4,411,319 | refused | 4,409,978 |
| Rounded boss and pocket, turned | refused | 18,936,023 | refused | 16,327,245 | refused | 16,006,037 |

| Hole | Before | After |
| --- | --- | --- |
| 118° drill tip | 8,751,659 | 50,224 |
| 135° drill tip | 135,583 | 55,678 |
| 82° countersink | 8,847,580 | 52,778 |
| 100° countersink | 369,346 | 53,261 |
| 90° countersink | 13,654 | 13,654 |
| 2° boss, 118° tip and 82° sink | 25,984,849 | 565,669 |

The housing's five slopes from 0.25 to 2 degrees took 35 to 40 million units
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
  the 17th digit. `built_angles` says which angles and by how much. At 1 degree
  the wall is steeper by less than 6e-18 degrees.
- **Saved recipes.** Partial revolves, and circular patterns that do not close,
  now move too where their angle is not a multiple of 15 or 22.5 degrees. At a
  radius of 1 m that is less than 2e-13 mm. Full turns, closing rings and simple
  angles do not move.
- **Neutral, in files.** An edge can run the other way in a STEP file, because a
  join no longer visits curves of faces that cannot meet. The two flush wedge
  parts keep every point, line and plane, with two half circles reversed.
- **Recorded answers.** 2 of the 24 rebuild cases and 20 of the 477 replay cases
  moved, and `tools/checks/record.py` grades none worse, disputed or wrong. None
  of these parts asks for an angle. The cause in each is lines solved through
  their own parameter, or curves a join no longer visits.
  - Rebuild 12, the shelled tray: the STEP file is the same, byte for byte. Its
    stated deviation goes from 4.613e-15 to 4.606e-15 mm.
  - Rebuild 18, the drilled bracket: three faces list their boundary from another
    starting edge. Volume 180,110.176727 mm³, area, 21 faces and validity in
    OpenCASCADE are the same.
  - Replay 181: two edges run the other way. All points and directions, the
    volume, the area and 11 faces are the same.
  - The other 19 replay cases (9, 21, 63, 117, 129, 130, 188, 190, 252, 253, 255,
    272, 279, 317, 319, 320, 454, 455, 471): the STEP file is the same, byte for
    byte. Bounds on the centroid, area or volume move by less than 1e-36, or the
    stated file deviation moves by less than 1e-16 mm.
  - Work falls on 18 of the 20, by up to 58%. It rises on 455 by 0.3% and on 471
    by 4.6%: a point given by its line's parameter costs less to find and a
    little more to measure and to round for the file.
- **New refusal.** A join, pattern or mirror that used to answer several bodies
  because of a gap below 1 nm now refuses `boolean.near-miss`.
- **Better, in clash reports.** Two solids whose upright boxes meet are now
  compared in the frames of their planar face normals before any Boolean. This
  came up because the P4 tray against a turned boss answered "at least
  0.000001" instead of "at least 3.53864": its cheaper Boolean and searches
  finished, and only the search after them compared turned boxes. The pair now
  answers 3.53864 for 3.8 million units. All 78 pairs of the clash test keep
  their answers.
  Work spent on a comparison that finds no gap is given back.

## Flush faces and rings

A 10 x 10 x 8 block with walls sloped by the angle, and a wedge turned by the
same angle about the foot of one wall, joined and cut. Each gives one checked
solid of the closed-form volume that writes a STEP file.

| Angle | Joined | Cut |
| --- | --- | --- |
| 1° | 91,410 | 94,382 |
| 3° | 92,511 | 95,247 |
| 18° | 95,121 | 96,629 |
| 20° | 95,029 | 96,537 |
| 36° | 198,806 | 98,468 |
| 3° wall, 2° turn and 1° copy | 190,522 | 200,936 |
| 18° wall, 11° turn and 7° copy | 215,502 | 224,326 |
| 20° wall, 13° turn and 7° copy | 216,404 | 225,235 |

With exact angles on both sides the 3 degree join took 65.9 million units, and
both refused for work at 1 degree.

Bosses with 3 degree walls on a ring, joined to the disc they stand on:

| Ring | Work |
| --- | --- |
| 3 rounded bosses, 120° apart | 5,102,676 |
| 10 rounded bosses, 36° apart | 52,536,040 |
| 20 round bosses, 18° apart | 7,478,184 |

The join of ten rounded bosses is one step of 52 million units, over the
application's 20 million for one step. OpenCASCADE 8.0.1 reads all 19 files of
this section as one valid solid each, of the closed-form volume within 7 parts
in 10^15.

Twenty bosses with corners, joined to their disc, refuse for work with straight
walls and with sloped ones alike, after the same 98 million units in the join. The
cost is proving corner points equal at 18 degrees, where a coordinate has degree
eight. It does not depend on the slope and is left for a later task.
