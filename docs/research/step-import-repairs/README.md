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

`box-with-flange` has three uses of one box edge. Peeling faces forced out by single-use edges leaves a checked six-face box. `separated_surfaces()` lists the checked flange as `#181 surface #179`. Both roots retain the same prototype and occurrence binding in the selected document.

A square sheet incorrectly labelled `CLOSED_SHELL` still refuses the strict build. The opener checks an open copy as one surface and retains the source closure flag. An open sheet alone cannot contribute a solid to the census.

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

## Historical controls and remaining limits

Orientation by shared-edge parity already works on main, so there is no refusal-to-checked orientation fixture. These fixtures opened the same way in the historical comparison. Their exports passed the raw check:

| Fixture | Main baseline and P4 at `d7eac730` |
| --- | --- |
| `box-one-face-inside-out`, `cylinder-top-inside-out`, `cylinder-side-inside-out`, `cylinder-bottom-inside-out` | Repaired numerical solid. Healing reverses the face whose edge uses agree with a neighbour's |
| `twisted-roof-bottom-inside-out` | Repaired certified solid |
| `box-all-inside-out`, `cylinder-all-inside-out`, `twisted-roof-all-inside-out` | Valid certified solid. The strict build accepts a consistently reversed shell |

In the original P4 comparison, `tube-seam-inside-a-face` and `control-tube` both opened as sampled tolerant solids and failed the raw check. The strict builder could not prove a whole-domain projected Jacobian bound for the closed patch. After P22 the control admitted numerically. The crossing face still needed the per-face chart change described above.

`control-roof` and `roof-patch-short-of-its-trims` put the patch on a parabolic roof with spline edges. Both stay sampled tolerant solids: the full-size roof already refuses the strict build, which cannot prove its spline-plane contacts at knots. The short roof's export failed the raw check in both historical runs.

## Census controls

All 822 files that passed in the [P1 baseline](../step-census-phase-6/README.md) still pass at the merged revision. The comparison ran main (`67e579b`) against `b0a626d`, the final head of the change, under the P1 protocol. The observer used `u64::MAX` for its work allowance and 600 seconds per file.

- No file lost or gained a pass, and no body changed tier or proof.
- No file took a source repair.
- Work rose by at most 0.65% (`00009779`, 20,289,466 to 20,421,491). No file rose over 10%.

An earlier comparison at `7e19ea9d`, before review changed the admission order, the extension search and the incidence proof for joined bounds, gave the same passes with a largest rise of 0.08%.

The original 20M comparison covered the 31 files the [opened census](../../archive/research/step-census-opened/README.md) marked `shell.open-or-nonmanifold`. Both revisions yielded 1,612 retained-surface bodies, 8 certified solids, 1 numerical solid and 4 sampled solids. Twenty files spent the 20M allowance. The shell refusals named no face for the leave-out repair to remove.

### D5: which 27 files?

The [checkpoint count](../../archive/checkpoints/checkpoint-4.md#step-census) is a **first blocker per body**, not a list of solids with extra faces. Replaying `opened_import` at `v0.5.0` (`a59f3aa9a07a217b0c963d68c97865a9804619ee`) on the 3,000 hash-verified P1 inputs at 20M with one kernel thread reproduced 697 `shell_incidence` / `import.tolerant-non-manifold` bodies in 27 files. All 697 are `SHELL_BASED_SURFACE_MODEL` declarations. Peeling singly used edges leaves no closed core in any of those shells. They cannot yield 27 new solids. A solid sibling remains separate; checking an open sheet never asserts material.

| Intersection with the earlier 31-file set | Files | Blocked bodies | Model IDs |
| --- | ---: | ---: | --- |
| Both | 14 | 673 | 00000662, 00001058, 00001136, 00001198, 00001222, 00001762, 00002892, 00002893, 00006503, 00008459, 00008464, 00009065, 00009314, 00009562 |
| Checkpoint only | 13 | 24 | 00001046, 00002374, 00002438, 00002868, 00002873, 00002877, 00002879, 00003341, 00003701, 00003941, 00005930, 00007084, 00008543 |

The other 17 files in the earlier set did not have that first blocker at the checkpoint. The two sets together cover 44 files.

### Follow-up measurements

The [P1 protocol](../step-census-phase-6/README.md) and [v0.7.0 recount](../../evidence/v0.7.0-comparison.md) define the inputs and pass rule. The release observer at `062cd5f9ea1a834a7b5997435eb05ac6ef0ca166` ran on all 3,000 matching SHA-256 inputs with one kernel thread, four observers, 6,144 MiB per process, a 600-second deadline per file and `u64::MAX` work for opening and export. The independent raw reader used OCP 8.0.1.1. No opening outcome changed against [the release rows](../../evidence/v0.7.0-p1.csv). **843 checked exports, up from 841, zero lost.** Both gains (`00003045`, `00008611`) already pass on main `a0a73e19dd72a37880cce64558f6b20f1af9295e`. Neither is a new whole-file pass from these repairs. The 43 timeouts and 15 memory limits are not passes. The SHA-256 of the sorted checked IDs (eight digits and LF per row) is `047ff15e9e1513e0473746ec4506ccf85f1cc8eef8e9b3b91bc374659d88a624`.

Paired against that main on 899 distinct files (the [822 controls and 35 P8 inputs](../../evidence/p22-batch3-delivery-census.csv) plus the two shell sets, counting overlaps once):

| Allowance per operation | Control passes, main → candidate | Control open + export work, main → candidate | P8 passes | D5 checked sheets added |
| --- | --- | --- | --- | --- |
| 20M | 779 → 779 | 2,772,907,914 → 2,772,907,447 | 0 → 0 | 17 in 10 files |
| Uncapped | 822 → 822 | 2,926,809,560,557 → 2,926,809,560,090 | 0 → 0 | 17 in 10 files |

The control body evidence did not change. Uncapped D5 kept 11 numerical and 9 sampled solids. Certified bodies rose from 2 to 19 and retained surfaces fell from 847 to 830. `00001058` and `00001762` gained valid subset exports. The remaining source-only sheets stay available by name, not as checked geometry.

Of 2,943 files with both release and candidate work counters, 16 rose over 10%. Replaying all 16 on main left **one** combined increase over 10%: `00000402` (+14.85%, 200 newly checked sheets, outside the 27). Export alone also rose over 10% on `00001058`, `00001762`, `00002893` and `00005293` as sheets became exportable. None of the 822 controls cost more.

Eleven of 12 ellipse-bearing P8 inputs supplied both work counters (`00009206` did not). Combined work was unchanged at 20M (209,087,134) and rose from 288,896,227,613 to 288,896,708,250 uncapped, at most 0.19% on any file. These are whole-batch figures. The aligned two-rim regression isolates the single read: 2,203,304 → 2,203,055 opening units, unchanged 31,594 export units and one valid numerical solid at both allowances.

The crossing tube changed from sampled and raw-invalid to numerical and raw-valid (3,757,113 opening units, 314,014 export). The document checker expects only solids, so the flange fixture was checked separately with `raw_solid` and `raw_surface` on the same exported bytes. Both roots passed `BRepCheck_Analyzer`: one six-face solid and a one-face sheet with no solid. The mixed file gets no all-solids credit.

### Reusing the checked sheet on 00000402

The uncapped observer at `2ae00bd240e58b5ff43934f2e36de788c534b882` spent 1,297,295,094 opening and 501,976 exporting. At `e554b7f26c8a2c40a0b8715b423991195690c722` those counts were 1,488,688,388 and 1,812,106. The entire opening increase was in checked upgrade. All 200 newly certified bodies recorded one `OpenedSheet` repair. Each strict build had checked every face before rejecting the closed-shell declaration. For a single shell, reuse those faces and check the complete surface body after the declaration repair.

With reuse, opening costs 1,297,296,992 and export 1,812,106: combined work is 0.10% above the earlier figure. The 200 sheets remain checked. This file lies outside the 2,706 reference positives. The separate `shapes.rational-patch-unproven` refusal still prevents full admission. No solid is inferred.
