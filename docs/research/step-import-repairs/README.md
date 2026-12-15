# STEP import repairs (P4)

See the [import contract](../../pieces/08-step-import-repair.md#exact-source-repairs-after-a-strict-refusal) for when the openers try these repairs. The base fixtures come from [`step_repair_fixtures.py`](../../../tools/research/step_repair_fixtures.py). The tests open the three fixtures in `crates/catallax-import/tests/fixtures/repairs`. Run the script into an empty folder to get the rest.

The historical comparison below is recorded in `d7eac730`. Both the main baseline and that P4 revision used the default opener through the census observer (`opened_import`, 20M work allowance). The work figures and raw OpenCASCADE 8.0.1 checks (`opened_import_census.py raw`) refer to that run.

## Historical fixture comparison

| Fixture | Defect | Main baseline | P4 at `d7eac730` |
| --- | --- | --- | --- |
| `pocket-touching-top-rim` | A pocket's rim touches the top face's outer edge at one vertex, written as two bounds | Strict build refuses (`topology.euler`). Sampled tolerant solid, 879,326 work | Certified repaired solid, one loop through the vertex twice, 26,062 work. Raw check valid |
| `twisted-roof-short-of-its-trims` | A bilinear roof patch written 1/64 short of its edges at both ends of u | Strict build refuses (a physical edge does not cover a patch row). Sampled tolerant solid, raw check invalid, 6,256,620 work | Certified repaired solid with the patch continued at both ends. 55,319 work. Raw check valid |
| `box-face-on-unread-surface` | One box face on a `SURFACE_REPLICA` | Retained source surfaces, no B-rep, nothing exported. Native admission spends the 20M allowance | Leave-out ran before native admission and produced a checked five-face surface body, naming `#152` as left out. Raw check valid as a surface. Native admission then spent the allowance |

## Current fixture outcomes

For `tube-seam-inside-a-face`, the chart on face `#137` now starts at knot 1, an existing vertical edge. The two other lateral charts keep their original seams. The retry requires identical end controls and weights and rechecks the numerical solid.

The shared certified path and the per-body retry both retain projected faces. The box regression raises the bottom support by 0.000001 mm: `DirectSolid::faces()` sees the checked height and `source_faces()` keeps zero.

The pocket and short roof tests use the default opener and produce checked solids. The roof grows by 1/62 of the original span at each end.

The two-axis roof is short by 1/62 of each end span in both parameters. Projecting the corner equations onto u gives candidate intervals. Both v boundaries must then meet their trims and all four corners must agree before the strict retry.

Extension charges for the control net, knot scans and missing-multiplicity blends before extraction, including initial clamping. It borrows an already clamped full span. Both conversions between Cartesian and homogeneous controls draw on the same work allowance.

The [projected pocket regression](../../../crates/catallax-import/tests/source_repairs.rs) raises the bottom support by 0.000001 mm and expresses a bottom edge as a straight spline. The checked opener joins the rim and projects the bottom vertices. The editor sees the projected bottom in `faces()` and the original bottom in `source_faces()`.

| Opener | Replica fixture | Outcome |
| --- | --- | --- |
| `open_checked_step` | Original | Checked five-face surface body with `#152` left out |
| `open_step` | Original | Native admission spends the 20M allowance. The body retains its source surfaces |
| `open_step` | Zero-scale variant | Native admission refuses with work remaining. Leave-out produces a checked five-face surface body with `#152` left out |

## Fixtures that do not change

Orientation by shared-edge parity already works on main, so there is no refusal-to-checked orientation fixture. These fixtures opened the same way in the historical comparison. Their exports passed the raw check:

| Fixture | Main baseline and P4 at `d7eac730` |
| --- | --- |
| `box-one-face-inside-out`, `cylinder-top-inside-out`, `cylinder-side-inside-out`, `cylinder-bottom-inside-out` | Repaired numerical solid. Healing reverses the face whose edge uses agree with a neighbour's |
| `twisted-roof-bottom-inside-out` | Repaired certified solid |
| `box-all-inside-out`, `cylinder-all-inside-out`, `twisted-roof-all-inside-out` | Valid certified solid. The strict build accepts a consistently reversed shell |

Moving a closed patch's seam remains open. `tube-seam-inside-a-face` is a rounded-square tube on a spline patch that closes in u, with its seam inside one lateral face. It opens as a sampled tolerant solid in both historical runs, and its export failed the raw check. The control `control-tube`, with its seam on an edge between two faces, fails the same way. The strict build refuses every closed patch (`shapes.rational-patch-unproven`, no whole-domain projected Jacobian bound). The sampled export places the trims of a face that reaches the seam on the wrong period. A fix needs per-face seam handling in the native export.

`control-roof` and `roof-patch-short-of-its-trims` put the patch on a parabolic roof with spline edges. Both stay sampled tolerant solids: the full-size roof already refuses the strict build, which cannot prove its spline-plane contacts at knots. The short roof's export failed the raw check in both historical runs.

## Census controls

All 822 files that passed in the [P1 baseline](../step-census-phase-6/README.md) still pass at the merged revision. The comparison ran main (`67e579b`) against `b0a626d`, the final head of the change, under the P1 protocol. The observer used `u64::MAX` for its work allowance and 600 seconds per file.

- No file lost or gained a pass, and no body changed tier or proof.
- No file took a source repair.
- Work rose by at most 0.65% (`00009779`, 20,289,466 to 20,421,491). No file rose over 10%.

An earlier comparison at `7e19ea9d`, before review changed the admission order, the extension search and the incidence proof for joined bounds, gave the same passes with a largest rise of 0.08%.

The D5 manifold-part split remains a separate open item. The roadmap lists 27 files for D5. The 20M comparison covered the 31 files the [opened census](../../archive/research/step-census-opened/README.md) marked `shell.open-or-nonmanifold`. Both revisions yielded 1,612 retained-surface bodies, 8 certified solids, 1 numerical solid and 4 sampled solids. Twenty files spent the 20M allowance. The shell refusals name no face for the leave-out repair to remove.
