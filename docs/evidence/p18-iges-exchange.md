# P18: IGES spline faces, open shells, face colours and layers

Phase 6 addition P18, kernel half, step 6.11. The SolidDraft half is a later
task.

## The exchange cases

The P2 agreement holds no IGES list, so the exchange cases are the seven IGES
import cases in SolidCraft's kernel case collection
(`tests/kernel-cases/import`, revision `fa961941`). Their input files are
copied unchanged into
[crates/catallax-import/tests/fixtures/iges/exchange](../../crates/catallax-import/tests/fixtures/iges/exchange).
Every face in them is a rational B-spline surface (type 128) inside a trimmed
surface (type 144), with no B-rep solid (type 186). Main refused all seven
with `Unsupported` for the first trimmed surface.

| Case | Expected | Catallax after this change |
| --- | --- | --- |
| 3359 trim pieces written end to start | one 10 x 20 x 30 box, 6 faces | one exact solid, 6 whole-patch spline faces, volume 6000 and area 2200 inside their enclosures |
| 3886 B-spline curve over a tiny knot span | the same box | the same; the degree-one curve is a line |
| 3913 first trim piece reversed | the same box | the same |
| 3972 two separate closed boxes | two solids, 12 faces | two exact solids of 6 faces, each volume 6000 |
| 3912 hole trim, first piece reversed | one sheet, area 84 | one surface body, one planar face with its hole, area 84 inside its enclosure |
| 3806 revolved arc dome | a spherical cap | still refused: the cap is a surface of revolution (type 120), and its arcs carry binary noise (`24.999999999999996` for 25), so no exact reading exists |
| 3845 trim pieces miss by a gap | the box, gap closed | still refused `NotSolid`: one edge stops 0.01 mm short of its corner, and nothing joins by proximity |

Each of the five that build is written back with `write_iges` and read
again. Body count, body kinds, face counts and measured volume or area agree.
The boxes keep their six spline faces, and the sheet comes back as an open
shell. The checks are in
[iges_exchange.rs](../../crates/catallax-import/tests/iges_exchange.rs).

## What changed

- `read_iges` reads a file with no 186 from its trimmed (144) and bounded
  (143, with 141) surfaces. Boundary pieces (110, 100, 126 and nested 102)
  chain by exact endpoint equality, in composite order, whichever way each
  piece is written. Faces share an edge when their pieces are the same exact
  curve between the same points. A closed group becomes a solid and an open
  group a surface model. A standalone shell (514 form 1 or 2) becomes a
  surface model.
- Writers disagree about which side a trim loop runs on. Case 3912's outer
  loop runs clockwise about its patch normal while 3359's runs
  counter-clockwise. So each face takes its side from its geometry where that
  is exact: the corner order of a whole rational patch, or the signed area of
  a planar loop. Other faces keep the IGES reading. Faces are then turned to
  use each shared edge once each way, and a closed group whose exact volume
  enclosure is negative is turned outward.
- A bilinear patch whose net is a parallelogram with equal weights is an
  affine map onto a plane. When its trims are not the whole patch, the face
  is read on that plane, which takes any trim.
- `write_iges` writes whole rational patch faces as 128 with B-spline
  curve edges as 126, and surface bodies as shells outside any solid: 514
  form 2 when the shell has a boundary. Both lie in their control hulls, so
  the whole-domain certificate covers them.
- Faces sew only within their scope: the top level, one group (402 forms 1,
  7, 14 and 15) or one subfigure definition (308). A definition is read
  only through its instances (408). `read_iges` places each instance's
  bodies by its exact rigid motion and keys them by instance, such as
  `D41/D15`. An instance that scales, or whose matrix is not exactly
  orthonormal, is `Unsupported` naming the 408. `read_iges_assembly` keeps
  definitions and groups as products and instances as occurrences with
  exact poses, as `read_step_assembly` does for STEP; it refuses an
  instance that reflects.
- `write_iges_styled` takes an `IgesAppearance` with face styles and body
  names. It and `read_iges_styles` carry face colours (standard colours 1
  to 8, or 314 in percent) and levels. Body names are written as NAME
  properties (406 form 15) on each 186 or sheet 514. `read_iges_names`
  reads them back by body key, from the body's own entity, or else its
  group or subfigure definition.
- The scratch build that turns a sewn solid outward runs under the reader's
  policy and deadline, and a spent deadline is `ResourceLimit`.
- `write_step_styled` refuses `step.style-unsupported-body` when the export
  would regularize a body's faces, because the repaired faces get new
  identities and their styles would be lost.
  `write_step_styled` and `read_step_styles` carry face colours
  (`STYLED_ITEM` on each `ADVANCED_FACE`) and layers
  (`PRESENTATION_LAYER_ASSIGNMENT`). Both round-trip exactly in
  [iges_exchange.rs](../../crates/catallax-import/tests/iges_exchange.rs) and
  [face_styles.rs](../../crates/catallax-import/tests/face_styles.rs).
  Each style is matched to its face by the face's corners.

Two hand-made files check groups and subfigures in
[iges_exchange.rs](../../crates/catallax-import/tests/iges_exchange.rs). One
box of six trimmed surfaces in a 308 with two 408 instances reads as two
solids of volume 6000 at the instance positions, one of them turned a quarter
turn, and as one product with two occurrences. Two boxes that touch along a
face, each in its own 402 group, read as two solids; sewn together their
shared edges would join four faces.

## The explicit repair route

Cases 3806 and 3845 need repairs that strict reading must never make. The
owner allowed them only as an explicitly selected, recorded operation with a
caller-approved movement limit, so they open only on the IGES repair route of
[piece 8](../pieces/08-step-import-repair.md). Strict reading of all seven
cases is unchanged.

| Case | Policy | Outcome |
| --- | --- | --- |
| 3806 revolved arc dome | `reconcile_constraints`, 0.001 mm | one solid of two faces sharing one rim edge, with the cap's volume. The generating arc's centre moves along the axis to the point equidistant from both written ends, and the sweep closes to a full turn; both movements are below 1e-12 mm, inside the file's 1e-6 mm resolution |
| 3845 trim pieces miss by a gap | `close_trim_gaps`, at least 0.011 mm, beyond resolution | the 10 x 20 x 30 box of volume 6000 with six faces. The segment's two uses extend 0.01 mm along their line to the corner where every other piece meets; rule T4 stores 0.011 mm, over the automatic 0.01 mm edge cap |

OpenCASCADE 8.0.1.1 reads the STEP exports of both as valid closed solids of
volume 6000.000000000 and 6733.852203712 mm^3, with no healing step. The
checks are in
[iges_revolution.rs](../../crates/catallax-import/tests/iges_revolution.rs),
[iges_repair.rs](../../crates/catallax-import/tests/iges_repair.rs) and
[iges_repair_exchange.rs](../../crates/catallax-import/tests/iges_repair_exchange.rs).

## Unchanged

A file with a 186 reads as before, and unstyled IGES and STEP files keep
their bytes. Every new path runs only where main refused, so no exact answer
or charged work changes on a case that built before.

## Left for later

- Swept IGES surfaces other than surfaces of revolution (120), which strict
  reading now reads by exact identity.
- IGES export of a repaired body. The IGES writer refuses every marked body.
- Catallax's own STEP reread of a capped sphere. The writer splits the sphere
  face at its seam, and the strict reader does not yet decide that the two
  halves do not overlap.
- Trim gaps such as case 3845 in strict reading. They close only on the
  explicit repair route, by the `close_trim_gaps` operation.
- Partly trimmed spline faces other than parallelogram planes. The exact
  builder admits only whole rational patches.
- IGES level names: a layer whose name is not a positive whole number is
  refused by `write_iges_styled`.
- Subfigure instances that scale (408 scale other than 1), and network
  subfigures (320, 420).
- Face styles on a STEP body whose faces the export regularizes.
