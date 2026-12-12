# P20: variable fillets on curved edges and G2 sections, first batch

Phase 6 addition P20, step 6.13. This batch builds the fitted construction
for `fillet_variable` and `fillet_g2` on one open edge that the exact
constructors refuse: curved or concave supports, or oblique end faces. Closed
rings and corners are the next batches.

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
| `every-block-cylinder-crease-block-top-edge-r2-curvature`, `report-peg-front-curvature-round-r2` | Refused before the fillet: the source body's embedding has no valid cylinder seam (second batch, below) |
| `every-fillet-after-fillet-curvature-front-then-side-r3-partial-chain` | Refused: the edge continues tangentially into the first round's end section. The agreed answer allows this refusal |
| `every-fillet-after-fillet-curvature-front-then-side-r3` | Refused. `fillet_g2` has no tangent-chain option, and the chain's three edges meet, so they refuse as strips that meet. The agreed answer is a refusal too |
| The 19 corner and setback cases | Corners refuse by name. G2 corner patches are a later batch |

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

A fillet the exact constructor refuses now goes on to the fitted path. Rings
and corners, which the fitted path does not build yet, refuse there by
topology before the walk starts, with the exact constructor's code. Two
untouched refusals still cost more than on `main`, above the sprint's 10%
flag line in proportion but under 1 ms each:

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

A G2 strip whose edge runs on tangentially at an end into an edge it is not
blended with now refuses before the walk, because no face cuts the strip off
there.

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

### Still refused

P20 is not complete: the crease and peg cases still refuse before the
fillet, and the corner and setback cases remain.

- **Seams along a rim edge.** In
  `every-block-cylinder-crease-block-top-edge-r2-curvature` and
  `report-peg-front-curvature-round-r2` a block or a bar meets a cylinder
  along edges parallel to its axis. Every vertex of the cylinder face's rim
  lies on such an edge, so the embedding's seam, which runs from the top
  ring's vertex down through a rim vertex, runs along a rim edge or through a
  vertex. Admission refuses that seam (`numerical.invalid-trim` and rule T5).
  The source needs a seam through a new vertex on a rim arc. That change is
  in the embedding every numerical operation uses, and is left for the next
  batch.
- **Corners and setbacks.** The 19 corner and setback cases need G2 corner
  patches, and several need a setback option `fillet_g2` does not have yet.
  They are the next batch.

## Third batch: seams, tangent ends and corners

This batch builds the two source bodies the embedding refused and adds
corner patches for plane faces square to each other. It does not finish P20:
the table under "Agreed cases" names each case it covers and each it leaves
for the next batch. The exact builders are unchanged, and so is every exact
answer of `fillet`, `fillet_variable` and `fillet_g2`.

### Construction

- **A seam vertex on a rim arc.** A cylinder face with one closed rim gets
  its seam from that rim down the meridian of the other rim's first vertex,
  and the seam ends at that vertex. In both bodies the seam passes another
  vertex of the rim on the way and runs along the line below it, and
  admission refuses it. The embedding now sees this before it draws the seam
  (`rings::seam_meets_rim`), cuts the rim's longest clear circle arc at its
  middle in a scratch copy of the model, and embeds that copy
  (`crates/catallax-features/src/numerical_embedding/seams.rs`). The faces
  keep their keys, and the new vertex is keyed `<edge>:seam-vertex`. The
  check looks at cylinders only, and tests the seam's own segment against
  each edge of the rim, an arc as a level line and an axial edge as a
  meridian. So it also sees a rim that turns back and passes over the seam
  between two of its vertices, and a rim vertex on the same meridian beyond
  the seam's end leaves the body as it was. The arc to cut is chosen by the
  same test: a seam down to it meets no other part of the rim. Starting
  the rim at the cut must also keep every vertex inside the one-turn chart;
  a clear segment alone does not prove this for an overhanging rim. No edge the
  fillet was asked to round is the arc that is cut. Unit tests pin each of
  these. Ring strips are walked from their source vertices before the body
  is embedded. Only if recovery moves a seam are the final ring vertices
  read. A strip whose selected ring moved must be fitted from its new start.
  A clear seam keeps the original walk, refusal order and work.
- **A tangent face that cuts the strip.** The peg's wall is tangent to the
  bar's front face along the line where the rolled edge ends, and no edge
  runs on from there. The tangent-cylinder cut requires a G2 strip and a
  cylinder with a closed circular rim. The end check looks for an edge
  that runs on (`runs_on` in
  `evaluate_numerical_fillet.rs`). Other tangent ends keep the earlier
  refusal. The partial-chain case still uses 9,245 work units. The strip's
  rail on the front face touches the wall at one point. If the ordinary cut
  returns `fillet.numerical-spine`, the cut solver retries from that rail
  (`trace_touching`, `solve_touching` and `solve_leaving` in
  `crates/catallax-shapes/src/spline_fillet/numerical.rs`).
- **Corner patches.** RECIPE.md section 4.5.3 defines the patch that closes
  three strips at a corner of plane faces square to each other. Its carrier
  is fitted in `numerical_corner_patch.rs`: a quintic spline graph on
  whole-number knots, with the three sections weighted 100 to 1 in the fit.
  `fillet_numerical_vertex.rs` builds the corner's ball and sections as it
  does for a sphere corner, and `fillet_rolling_corner_body.rs` publishes
  strips that end on the patch at one end and on a face at the other. A
  strip that ends on a plane square to its edge ends on its own section
  there, with no march. One patch is built in an operation. A selection
  with two corners of three edges refuses by name, and so do more than
  three selected edges at one vertex. The same rule is read from the
  selected edges by the exact builders, the fitted route and the edit of
  a body with tolerant entities: where no vertex has three, a curvature
  corner changes nothing. A refusal of these corner gates, for faces not
  square, for the count of edges at a vertex or for a second corner, is
  the step's refusal under `fillet.unsupported-corner`, whatever the
  exact builders refused first.
- **Rounds that pass into the corner.** With `"corner": "curvature"` the
  rolling ball's rounds pass from their arc to the corner's section within
  the setback (`NumericalRadiusLaw::into_corner`,
  `NumericalFilletSection::IntoCorner`). Only a round that ends at the
  corner does: any other round in the selection keeps the ball's arc. The
  step between them is made of three cubics. The fit starts with 13
  stations at binary fractions of the edge's parameter, checks the carrier
  between those stations and refines it where needed. `station_slopes` takes the stations where the pieces meet and
  keeps each slope's interpolant on one side of them.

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

Eleven are left for the next batch, so P20's done-when line is not yet met:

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

The stadium's front edge still refuses at 4,222 charged, 57 refunded and
15,259 uncharged units, matching main. Its cylinder wall has no closed rim,
so the touching-end gate has no cusp proof to run. The peg's closed rim
allows the metered cusp check. Its build now uses 35,945,691 charged, 173
refunded and 142,541,841 uncharged units. Before the metering fix it used
35,945,702 charged, 173 refunded and 142,541,966 uncharged units. The STEP
export uses 784,274 charged units in both builds.

### Limits

- A patch's carrier is measured against its definition within half the class
  cap away from its three sections, not half the fit target. A patch at the
  target everywhere costs more than twice the work.
- Beside a patch its carrier runs on past the corner's faces by up to about
  2% of the radius. The face is trimmed to the patch, but a bounding box
  taken from the carrier's parameter rectangle, as OpenCASCADE's is, is that
  much too large.
- A ring's strip fits only when it starts where the ring's own curve starts.
  After seam recovery, the strip starts at the selected ring's own vertex
  on the recovered meridian. The new seam endpoint lies on the opposite rim.
  The strip fit still refuses by name when the ring vertex differs from
  the curve's start. Placing the seam under the ring's start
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
