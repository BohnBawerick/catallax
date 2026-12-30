# P19 first batch: imprint, split and exact sheet extension

Roadmap item P19 (section 6.10). This batch is the kernel half; the SolidDraft commands come later. The [second batch](p19-surface-tools.md) adds projection, open-curve imprint and split by a sheet.

## What builds

| Case | Where | Result |
|---|---|---|
| A segment across the top of a 10 mm cube, as a wire tool | `catallax-boolean` test `imprint` | 7 faces, 15 edges, 10 vertices; same material; body check clean |
| A circle inside the top, as a wire tool | same | 7 faces (a disk and a ring), 13 edges |
| A cylinder through the cube, as a solid tool | same | both caps cut: 8 faces, 14 edges |
| A block over one end of the cube, `split_body` | same | inside and outside parts, each a clean 6-face box |
| The plane `z = 4`, `split_by_plane` | same | both parts on the cut, each a clean 6-face box |
| A segment ending inside a face, and one above the cube | same | refused: `boolean.imprint-open-end`, `boolean.imprint-off-body` |
| Recipe: block, `split` at `z = 5` keeping `above`, then `imprint` of a cylinder | `catallax-features` test `imprint_split` | 8 faces; the top and the cut are each a ring and a disk under their own names |
| The same recipe edited to `z = 7` keeping `below`, rebuilt from the first checkpoint | same | 8 faces; the bottom and the cut each cut in two |
| A rational biquadratic saddle extended past each of its four sides | `catallax-topology` test `surface_extension` | equal to the old sheet at every sample of the old domain, exactly, with no sample check; a strip whose weight would reach zero falls back to the sampled candidate, which refuses it as main did |

## Exact sheet extension, measured

The sheet type, its test and its example were removed on 30 December 2026 ([interface change](../interface-changes/2026-12-30-no-separate-spline-sheet.md)). The measurements below are the record of the batch and can no longer be repeated on the present version.

`cargo run -p catallax-step --example surface_bodies` builds a curved sheet, trims it, extends it and thickens it. Work units for the whole chain, construction and export, on one x86_64 Linux build host:

| Thickness | main at a8341f34 | this branch |
|---|---:|---:|
| 2/5 | 24,448,846 | 2,524,356 |
| -2/5 | 24,447,229 | 2,523,784 |

OpenCASCADE 8.0.1.1 reads every exported sheet and both thickened solids with `read.stdsameparameter.mode=0` and `read.maxprecision.mode=0`. Each solid built through `StepToTopoDS_Builder` passes `BRepCheck_Analyzer`, and the volumes are the ones SURFACE-BODIES.md records: 12.808125482551871 and 12.792125695277552 mm³.

## Extension refusals, main against this branch

Before the fallback, the exact strip refused some sheets that main built. Each case below ran on one build host under its own 100M operation allowance. The sheet is the saddle of the `surface_extension` test with unit weights except one row along u.

| Sheet | Extension | main at a8341f34 | exact strip alone | this branch |
|---|---|---|---|---|
| Row i = 3 at weight 1/2 | u to 5/4, 3/2 and 3 | builds | refuses: extension weight is not positive | builds, sampled |
| Row i = 2 at weight 3/2 | u to 3/2 and 3 | builds | refuses: extension weight is not positive | builds, sampled |
| Control (1, 1) at weight 2 | v to 3/2 | refuses: `shapes.rational-patch-unproven` | refuses | refuses |

So the extension tries the exact strip first and, when it refuses, runs main's binary64 candidate with its sampled check. No case that built on main refuses here.

## Decisions taken in this batch

- Imprint edges are a second bounded exception to the maximal face rule (RECIPE.md section 1.4). A later boolean or split merges the pieces back.
- A recipe `split` cuts by a plane and keeps one side per step. Splitting by a solid tool stays a boolean; `split_body` gives both parts to kernel callers.
- The recipe `split` step uses `boolean_merging_gaps`, like the `boolean` step. The 1 nm gap merge does not fire for stacked block planes, through `split` or the `boolean` step, on main or this branch. So the split gap test in `imprint_split.rs` checks only that `split` and the `boolean` step agree.
- The extension continues each row's last control leg in homogeneous coordinates. For equal end-leg weights this is SMLib's strip; for unequal weights it differs from SMLib's Euclidean continuation and still joins the old sheet C1.

## Not in this batch

- No owner-agreed list of surface examples exists yet. The cases above are a proposal for it.
- Split by a sheet, curves projected onto curved faces, and imprint of open curves through a recipe step.
- The field kernel refuses `imprint` and `split` with `field.unsupported-operation`.
