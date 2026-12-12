# P20: variable fillets on curved edges and G2 sections

Phase 6 addition P20, step 6.13. The first batch builds the fitted construction
for `fillet_variable` and `fillet_g2` on one open edge that the exact
constructors refuse on curved or concave supports or at oblique end faces.
See the [second batch](#second-batch-closed-rings) for closed rings and the
[third batch](#third-batch-seams-tangent-ends-and-corners) for seam recovery,
tangent ends and corners.

## Construction

The application's build (`evaluate_incremental_outcome`) already falls back
to the rolling-ball walk when the exact fillet builders refuse. This batch
gives that walk two more strip profiles.

- **Radius law.** Each station's offsets are `r(u)` instead of `r`, where
  `u` is the share of the edge's arc length (RECIPE 4.5.2). The centre stays
  in the edge's normal plane, so each section is the contact circle of
  `r(u)`. Arc length is a Gauss-Legendre sum of the guide's speed. See
  `crates/catallax-shapes/src/spline_fillet/numerical_law.rs`.
- **Curvature-continuous section.** Each station's section is SMLib's
  quintic between the ball's contacts (RECIPE 4.5.3). Its second derivative
  at a contact comes from the support's straight parameter line through it,
  so on a cylinder it carries the cylinder's curvature. See `smooth_packed`
  in `crates/catallax-shapes/src/spline_fillet/numerical_carrier.rs`.

Two fixes in the shared walk were needed on the way, and both apply to every
fitted strip:

- A support on a spline atlas builds each chart's polynomial support at its
  first contact. Cutting a curved strip of about 125 charts with its end face
  used to build all of them first, which spent the whole 100M allowance.
- The walk's first stations are halved wherever the guide turns by more than
  45 degrees between them. A plane through the axis meets a ring's centre
  line twice, and a coarse seed picked the far side.

## Agreed cases

The agreed lists ([p2-case-lists.md](p2-case-lists.md)) send 1 case to
`6.13-variable` and 30 to `6.13-curvature`. Catallax keeps its own
definitions: the contact section for a variable radius, and SMLib's quintic
for G2 (decisions in RECIPE 4.5.2 and 4.5.3). The donors' volumes use the
envelope of balls and Hartmann's equal-area section, so the values below are
Catallax's closed forms, not the donors'.

| Case | Status in this batch |
| --- | --- |
| `cov-fillet-variable-box-edge-1-to-5-on-its-cone` | Exact, as before (straight plane/plane run). Catallax volume 11955.6490 mm³, the donor's envelope 11956.2224 mm³ |
| `862-fillet-curvature-continuous-box-edge`, `cov-fillet-section-curvature-box-edge-r3` | Exact, as before |
| `every-l-bracket-inside-bend-r3-curvature` | Fitted, 9 faces (concave edge) |
| `2708-fillet-curvature-continuous-angled-ends` | Fitted, 7 faces (oblique end faces) |
| `cov-fillet-section-curvature-pipe-on-plate-r2` | Fitted. Test `a_pipe_root_takes_the_pipe_curvature_at_its_contact` |
| `every-hole-top-rim-r1-curvature`, `cov-fillet-section-curvature-boss-root-r2` | Fitted in the second batch, below. Test `rings_take_the_curvature_section_in_every_meridian_plane` |
| `every-block-cylinder-crease-block-top-edge-r2-curvature`, `report-peg-front-curvature-round-r2` | See the [third-batch results](#agreed-cases-1) |
| `every-fillet-after-fillet-curvature-front-then-side-r3-partial-chain` | Refused: the edge continues tangentially into the first round's end section. The agreed answer allows this refusal |
| `every-fillet-after-fillet-curvature-front-then-side-r3` | Refused. `fillet_g2` has no tangent-chain option, and the chain's three edges meet, so they refuse as strips that meet. The agreed answer is a refusal too |
| Corner and setback cases | See the [third-batch results](#agreed-cases-1) |

The variable round on a circular edge has no agreed case: the only variable
case is a straight edge. Test
`a_linear_law_on_a_circular_edge_follows_its_contact_sections` rounds the top
arc of a quarter cylinder from 1 mm to 2 mm instead.

## Checks

The tests sample the fitted carrier against an independent evaluation of the
definition. Every sampled point lies within 1e-6 mm of the expected section,
and every boundary curve lies on its rail or end plane. The fitted bodies were
written as STEP and read with OpenCASCADE through cadquery-ocp 8.0.1.1. Each
reads as a valid solid:

| Body | OpenCASCADE volume (mm³) | Closed form (mm³) | Build work |
| --- | --- | --- | --- |
| Quarter cylinder R10, top arc, law 1 to 2 | 777.814994 | 777.814957 | 37.6M |
| L-bracket bend, G2 3 | 7524.359353 | 7524.359369 | 8.5M |
| Angled-ends prism, G2 5 | 11867.724497 | 11867.724600 | 8.5M |
| L-bracket bend, law 1 to 3 | 7518.598822 | 7518.598826 | 14.3M |

Closed forms: for the law, each meridian or normal plane removes or adds the
square corner less its quarter disc, `(1 - pi/4) r^2`, with first moment
`(5/6 - pi/4) r^3` about a wall, integrated over the edge. For G2, the
quintic section's area and first moment come from Green's theorem on its
controls, times the length between the end faces at each height.

The pipe root (G2 2) builds with 8.2M work. All builds stay under the
application's 100M allowance.

## Work on refusals

In the first batch, the fitted path refused rings and corners before the
walk, with the exact constructor's code. Two untouched refusals cost more
than on `main`, above the sprint's 10% flag line in proportion but under
1 ms each:

| Case | Work on `main` | Work now |
| --- | --- | --- |
| A rod's two rims, `fillet_g2` radius 1 | 1 | 94 |
| Two spellings of one edge with different laws (`fillet.conflicting-radius-laws`) | 0 | 573 |

The two-edge G2 corner fell from 5,791 to 707, and a hole's top rim from
10,450 to 9,374.

## Second batch: closed rings

This batch fits `fillet_g2` round a closed edge, such as a hole's rim or a
boss's root.

- **Start at the seam.** The embedded body gives each circular ring one
  vertex, and a periodic face beside it has its seam there. The ring's fitted
  guide is cut at that vertex and joined where it closed
  (`guide_started_at` in
  `crates/catallax-features/src/numerical_embedding.rs`). The guide of a
  closed edge has one tangent direction at both ends, so the walk's first and
  last stations lie in one section plane.
- **Close exactly.** The fit sets the last section to the first
  (`NumericalSplineFillet::fit_closed_section`). Each rail is then a closed
  curve with equal end points, which OpenCASCADE needs to read a closed
  spline edge with its whole range.
- **Publish.** Each rail replaces the ring on its support as one closed
  edge. A straight support seam is drawn again from the rail's start. The band
  has one loop: the two rails and its first section, used at both ends of the
  strip. See `crates/catallax-features/src/fillet_rolling_ring.rs`.

The second batch added a check for tangential strip ends before the walk.
See the [recipe reference](../RECIPE.md#453-curvature-continuous-fillets)
for the current rule.

### Checks

In every meridian plane the fitted band lies within 1e-6 mm of the section of
the square corner, and its two rails lie on their contact circles. The bodies
were written as STEP and read with OpenCASCADE through cadquery-ocp 8.0.1.1
(`tools/step-regressions/test_g2_fillets.py`). Both read as valid solids
with the standard reader:

| Body | OpenCASCADE volume (mm³) | Closed form (mm³) | Build work | STEP export work |
| --- | --- | --- | --- | --- |
| Hole rim, R5 through a plate, G2 1 | 15210.196792 | 15210.196792 | 33.4M | 10.6M |
| Boss root, R8 on a plate, G2 2 | 26039.057234 | 26039.057234 | 37.7M | 12.1M |

Closed form: each meridian section has area `A` and first moment `M` about
the wall, and sweeps `2 pi (R A + M)` round the axis (Pappus), with `R`
the wall's radius. At contact distance 1, `A = 0.1353298295` and
`M = 0.0244354378`, both from Green's theorem on the quintic's controls. The
volumes are OpenCASCADE's adaptive integration to 1e-10. They differ from the
closed forms by 6e-8 and 4e-7 mm³.

At its rails on the plane, OpenCASCADE reads both principal curvatures of the
band as zero, the plane's. At its rails on the wall it reads 0 and 1/R to
within 6e-5 per mm, the cylinder's. The raw builder at 1e-7 mm reads the boss
root as valid. It drops the hole rim's fitted pcurves, as it does on other
fitted faces whose fit is looser than 1e-7 mm.

### Work

A rod's two rims, `fillet_g2` radius 1, now build in 82M work (one rim in
33M). The first batch refused them in 94. The pipe root, an untouched open
strip, rose from 8,202,016 to 8,202,241 (+0.003%) for the tangential-end
check.

## Third batch: seams, tangent ends and corners

This batch builds the two source bodies the embedding refused and adds
corner patches for plane faces square to each other. It does not finish P20:
the table under "Agreed cases" names each case it covers and each it leaves
for the next batch. The exact builders are unchanged, and so is every exact
answer of `fillet`, `fillet_variable` and `fillet_g2`.

The [recipe reference](../RECIPE.md#453-curvature-continuous-fillets) defines
seam recovery, the tangent-cylinder cut and the supported corner geometry.
The seam tests cover a rim that passes over the seam between vertices and
a vertex on the same meridian beyond the seam's end. With a clear seam,
the walk still reads the source ring vertices first and keeps its refusal
order and work. When recovery moves the seam, the walk reads the final ring
vertices and reruns the fit for the selection if any ring start moved.

### Agreed cases

The agreed curvature list holds the two seam cases and 18 corner and setback
cases. This batch covers nine of the twenty:

| Case | Result in this batch |
| --- | --- |
| `every-block-cylinder-crease-block-top-edge-r2-curvature` | builds |
| `report-peg-front-curvature-round-r2` | builds |
| `report-fillet-curvature-three-edges-at-bar-corner` | builds: the bar corner beside its peg |
| `cov-fillet-g2-pocket-corner` | builds |
| `9-fillet-corner-r5-curvature-default-setback` | builds |
| `every-box-corner-three-edges-r3-curvature-setback-3-5` | builds |
| `9-fillet-corner-setback-1-5-not-past-r2-curvature` | refuses as agreed, `fillet.setback-too-short` |
| `9-fillet-corner-setback-2-not-past-r2-curvature` | refuses as agreed, `fillet.setback-too-short` |
| `every-box-corner-three-edges-r3-curvature-setback-3-refused` | refuses as agreed, `fillet.setback-too-short` |

Eleven cases remain for later batches:

| Case | State after this batch | What it needs |
| --- | --- | --- |
| `cov-fillet-g2-corner-beside-a-cylinder` | refuses, `fillet.unsupported-corner` | a patch between a curved face and two planes |
| `cov-fillet-g2-oblique-three-edge-corner` | refuses, `fillet.unsupported-corner` | a patch for faces not square to each other |
| `cov-fillet-g2-four-edge-apex-corner` | refuses, `fillet.unsupported-corner` | a patch of four sections |
| `cov-fillet-g2-five-edge-apex-corner` | refuses, `fillet.unsupported-corner` | a patch of five sections |
| `cov-fillet-g2-mixed-corner` | refuses, `fillet.unsupported-corner` | a patch between convex and concave strips |
| `report-fillet-g2-corner-of-bar-running-into-cylinder` | refuses at the tangent end | the cut of a rolling-ball round by a tangent wall |
| `report-fillet-g2-corner-of-bar-running-into-cylinder-outside-setback` | refuses | that cut, then a Boolean after a fitted corner |
| `report-fillet-curvature-three-edges-at-bar-corner-solver-residues-outside-setback` | refuses, `features.tolerant-input` | a Boolean after a fitted corner |
| `report-fillet-curvature-three-edges-at-bar-corner-solver-residues` | its corner builds from exact input; no test has faces off square by solver residues | a fixture whose faces are square only within the `10^-9` rule |
| `9-fillet-corner-curvature-with-reduce-fit` | the plain corner at radius 2 builds; the fit option is SolidCraft's and has no recipe field | a recipe option for the fit |
| `9-fillet-corner-curvature-with-taper-fit` | the same | the same |

### Checks

`crates/catallax-features/tests/g2_fillets.rs` builds each through
`evaluate_incremental_outcome` under the 100M allowance and checks the
carriers against the sections and the patch's definition. The STEP files
were read with OpenCASCADE through cadquery-ocp 8.0.1.1
(`tools/step-regressions/test_g2_fillets.py`). All read as one valid solid.

| Body | Faces | OpenCASCADE volume (mm³) | Closed form (mm³) | Build work | STEP export work |
| --- | --- | --- | --- | --- | --- |
| Block into a cylinder, G2 2 | 8 | 13972.999521 | 13972.999529 | 10.1M | 0.6M |
| Peg front, G2 2 | 8 | 9395.419890 | 9395.419890 | 35.9M | 0.8M |
| Box corner, G2 3 | 10 | 23892.808994 | none | 8.4M | 8.1M |
| Pocket corner, G2 2 | 15 | 21029.053701 | none | 8.4M | 8.4M |
| Bar corner beside its peg, G2 2 | 11 | 9382.064450 | none | 38.4M | 10.1M |
| Box corner, ball 5, curvature corner | 10 | 47406.635213 | none | 50.0M | 65.4M |
| Box corner, ball 3, setback 3.5 | 10 | 23835.743395 | none | 49.8M | 63.9M |

The closed forms integrate the section over the strip's length to the wall.
A corner has none. The box corner leaves 2.43 mm³ more than three rounds
run whole to the vertex would, and the pocket corner 0.72 mm³ less, both
inside the cube of side `r` at the vertex.

OpenCASCADE's surface normals and second fundamental forms were compared
across every seam between a patch and its strips, at 23 stations a seam. Both
forms are taken on one frame, the seam's tangent and the direction across it
in the patch's tangent plane, with the strip's normal turned to the patch's
side. The step is the largest difference of the three signed terms: the
normal curvature along the seam, the one across it and the mixed term. A
strip that bent the other way, or twisted differently along the seam, would
step by the whole difference.

| Body | Largest angle between normals (rad) | Largest step in the second form across the seam (1/mm) | Agreed bound, 0.5% of 1/r |
| --- | --- | --- | --- |
| Box corner, G2 3 | 9.2e-6 | 2.3e-4 | 1.7e-3 |
| Pocket corner, G2 2 | 9.2e-6 | 3.5e-4 | 2.5e-3 |
| Bar corner, G2 2 | 9.2e-6 | 3.5e-4 | 2.5e-3 |
| Box corner, ball 5 | 3.0e-6 | 4.9e-5 | 1.0e-3 |
| Box corner, ball 3, setback 3.5 | 9.2e-6 | 2.3e-4 | 1.7e-3 |

### Work

Every case of this batch refused before, so all of its work is on paths
that returned a refusal. The untouched cases of `g2_fillets` keep their
work to the unit: the box edge 8,371, two edges 14,578, the pipe root
8,202,241, the hole rim 33,422,310 and the boss root 37,656,468.

The partial-chain case still refuses at 9,245 charged units. The stadium's
front edge still refuses at 4,222 charged, 57 refunded and
15,259 uncharged units, matching main. Its cylinder wall has no closed rim,
so the touching-end gate has no cusp proof to run. The peg's closed rim
allows the metered cusp check. Its build now uses 35,945,691 charged, 173
refunded and 142,541,841 uncharged units. Before the metering fix it used
35,945,702 charged, 173 refunded and 142,541,966 uncharged units. The STEP
export uses 784,274 charged units in both builds.

### Limits

- Using the fit target across the entire patch costs more than twice the
  work of the [recipe reference's sampled fit](../RECIPE.md#453-curvature-continuous-fillets).
  OpenCASCADE's bounding box includes the carrier past the trimmed patch.
- The block-and-rod rim still hits the [ring start refusal](../RECIPE.md#453-curvature-continuous-fillets).
  Placing the seam under the ring's start
  builds the rod's top rim of the block and rod at 38.1M, with an
  OpenCASCADE volume of 13957.076905 mm³ against 13957.076908 in closed
  form. That is left for the next batch, with several patches in one
  operation and strips that run into a patch at both ends.
- A corner of rolling-ball rounds costs 50M to build and 65M to export, most
  of it in the three rounds' strips, whose sections are rational and whose
  stations are many. Two such corners in one step would pass the 100M
  allowance.
- P20 batch 4: choose a point inside the clear interval when the arc midpoint
  fails. This batch tries arc midpoints only.
- Two refactors remain open: discard guide-length measurements after placing
  a corner run, and share the guide-end comparison used by both radius-law
  paths. Neither changes a result, refusal code or recorded work.
- The fitted rolling-ball path still counts selected edge ends before it
  checks the same incidence for patch eligibility. Combining those scans
  remains open.
- The patch builder still checks the full strip endpoint network after the
  eligibility check. Collecting only the three approved ends remains open.
- The STEP oracle still inverts each patch seam point twice. Sharing the
  derivative evaluation used for the normal and the second form remains open.
- The patch fit still accumulates normal equations in separate interior and
  section loops. Sharing that update remains open.
- The corner result keeps the fitted atlas in both the patch and the face
  surface. Using one stored reference remains open.

## Fourth batch: corner fans and setback fits

All eleven cases left in the third batch's table now build through the
kernel's recipe evaluator. Three more rows cover the rod rim, two
independent patches and a strip shared by two patches. Two controls use
`fillet_g2` on the same slightly skewed bar as the scalar `fillet`
residue cases. A third control drills the tight-setback box. This is
kernel evidence, not application acceptance.

`g2_fillets` builds each case and writes STEP under separate 100,000,000
work allowances. `tools/step-regressions/test_g2_fillets.py` reads those
exports with OpenCASCADE (cadquery-ocp 8.0.1.1). Each gave one valid solid.
Volumes below are measured, not exact reference answers.

| Case or construction | STEP stem | Volume (mm³) | Build work | STEP work |
| --- | --- | ---: | ---: | ---: |
| `cov-fillet-g2-corner-beside-a-cylinder` | `g2-cylinder-corner` | 1422.169489 | 19,471,284 | 5,638,366 |
| `cov-fillet-g2-oblique-three-edge-corner` | `g2-oblique` | 15880.886950 | 14,231,932 | 3,652,086 |
| `cov-fillet-g2-four-edge-apex-corner` | `g2-four` | 1332.761997 | 25,972,651 | 2,356,944 |
| `cov-fillet-g2-five-edge-apex-corner` | `g2-five` | 1277.308628 | 29,605,376 | 2,962,841 |
| `cov-fillet-g2-mixed-corner` | `g2-mixed` | 20976.003370 | 7,190,757 | 5,371,260 |
| `report-fillet-g2-corner-of-bar-running-into-cylinder` | `rolling-bar` | 9364.562928 | 43,459,811 | 56,318,334 |
| `report-fillet-g2-corner-of-bar-running-into-cylinder-outside-setback` | `rolling-bar-cut` | 9238.899222 | 45,557,429 | 56,339,369 |
| `report-fillet-curvature-three-edges-at-bar-corner-solver-residues` | `rolling-residue` | 9364.562927 | 51,320,120 | 61,134,218 |
| `report-fillet-curvature-three-edges-at-bar-corner-solver-residues-outside-setback` | `rolling-residue-cut` | 9238.899221 | 53,429,763 | 61,155,253 |
| Tight-setback box with a 2 mm radius bore | `rolling-box-cut` | 23584.415983 | 51,180,593 | 63,974,846 |
| `fillet_g2` residue control | `g2-residue` | 9382.064449 | 38,520,117 | 10,238,877 |
| `fillet_g2` residue control with bore | `g2-residue-cut` | 9256.400743 | 40,459,488 | 10,259,900 |
| `9-fillet-corner-curvature-with-reduce-fit` | `rolling-reduce` | 11914.475099 | 44,776,758 | 46,915,995 |
| `9-fillet-corner-curvature-with-taper-fit` | `rolling-taper` | 11915.789923 | 40,295,289 | 39,929,210 |
| Block and rod, top rim | `g2-rod-rim` | 13957.076905 | 38,089,166 | 12,478,514 |
| Opposite corners in one operation | `g2-disjoint` | 47871.521087 | 16,882,135 | 18,141,912 |
| Two corners sharing one strip | `g2-two-corners` | 47893.173860 | 16,638,629 | 16,732,914 |

### What the measurements check

- The oblique prism, clipped cylinder and two apexes use a single graph
  fitted to the strip sections. Three coincident knots at a contact let
  the third derivatives differ while retaining two continuous derivatives.
  The mixed pocket lip has two contacts on the top plane and a fourth
  boundary between them. The fit checks positions and both derivatives
  at interleaved samples. A separate whole-chart check bounds the
  projected derivatives by the Bernstein control differences. It runs
  again on the written STEP controls. It proves the projection, not a
  bound on curvature between samples.
- At 23 points on each patch boundary the STEP reader compares normals
  and second forms in a common tangent frame. The largest normal angle
  among the new patches was 9.239 × 10⁻⁶ rad (limit 10⁻⁴). The largest
  second-form step was 5.593 × 10⁻⁴/mm at the five-edge apex, radius
  0.5 mm. Every seam passed the same 0.005/r limit, including the
  plane boundary on the mixed corner.
- The cylinder corner continues the circular guide past the oblique cap.
  Lifting its angles across the seam keeps the first solve off the
  antipodal branch. On the block and rod, the recovered seam runs under
  the ring's native start; the closed-form volume is 13957.076908 mm³.
  The largest rail curvature error was 2.602 × 10⁻⁵/mm. A clear seam
  stays put. A blocked one can also use the interior of a clear interval
  when an arc midpoint would leave the one-turn chart.
- The tangent wall cuts the rolling strip beyond its transition. Shifting
  a bar endpoint by 8 × 10⁻⁹ mm over 16 mm gives a cosine of about
  5 × 10⁻¹⁰, inside the unchanged 10⁻⁹ squareness rule. On this bar,
  `fillet` with `"corner": "curvature"` gave 11 faces before the bore and
  15 after. The largest normal angle was 9.239 × 10⁻⁶ rad and the largest
  second-form step was 3.491 × 10⁻⁴/mm in both exports. Each bore removes
  40π mm³ within 10⁻⁵ mm³, checked independently on the square bar, the
  shifted bar and the shifted `fillet_g2` control. The box bore removes
  80π mm³ within 10⁻⁵ mm³ and adds four cylindrical faces.
- A finite cylinder through a fitted curvature corner body must clear
  the other trims and span the planar crossings. Positive spline weights
  let a control box prove clearance without subdividing a distant strip.
  If the proof fails, the original Boolean keeps its allowance and deadline.
  At x = 200 mm the cutter misses the bar. The general Boolean still
  refuses at 100,000,000 units (`numbers.operation-budget`); the build
  reports another 77,341 units refunded, not a successful cut.
- The straight-section shortcut requires an affine guide and a seed that
  distinguishes the crossings. The fitter tests cover a curved guide,
  nonuniform speed on a line, both seed branches and an out-of-domain
  crossing with a second root on the strip.
- With a 2 mm radius and an 8 mm setback, the 5 mm edge refuses without
  `fit`. Reduce shortens all three transitions; taper keeps the two long
  ones and leaves 1.314824 mm³ more material. Both preserve the radius.
- The open fitter rejects a closed walk with `IntoCorner`. A corner law
  also refuses with a circular or curvature section rather than losing
  its transition.

The release checks passed for `fillets`, `variable_fillets`, `g2_fillets`
(41 tests), the Booleans after numerical fillets, the public rolling-ball
fitter and the recipe controls. The box edge, two edges, pipe root, hole
rim and boss root kept the charged work above to the unit. So did the peg
front (35,945,691), the clear stepped rim (34,001,804) and its off-start
refusal (71,030,289). No fit target or work allowance changed.
