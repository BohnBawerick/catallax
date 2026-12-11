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
