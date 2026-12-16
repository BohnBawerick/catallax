# Stacked planes in split and Boolean construction

[P19](p19-imprint-split-extension.md) records a thin slab left by a split just below the top of a block. The half-space and a recipe stock block both give new names to faces by copying them with their loops. Each coedge still records its first owner, the unnamed face. Filtering those owners by the tool's named faces missed the moved edges. The merge now collects incidence from the tool faces while visiting their vertices. The plain exact Boolean does not call this merge.

`stacked_split_and_boolean_planes_merge_only_below_the_modelling_tolerance` uses a 20 × 20 × 10 mm block. It keeps the region above `10 − gap` by split and independently by intersection with a 40 × 40 × 10 mm tool.

| Gap (mm) | Earlier construction | Proposed construction |
|---|---|---|
| `1e-10` | Six-face slab; export refuses `step.sub-tolerance-edge` | Empty, one merge mark bounded by `1e-10` mm |
| `2^-33` | Six-face slab; export refuses `step.sub-tolerance-edge` | Empty, one merge mark bounded by `2^-33` mm |
| `1e-6` | Six-face slab, no mark | Six-face slab, no mark |

The modelling tolerance is strict. At equality the tool does not move. Recovery of copied owners is limited to opposing face normals, accounting for each face's sense. Same-facing inset walls must keep their exact ledge until STEP export. Applying recovery to those walls also moved three bracket planes, replaced an exact answer with a `2e-30` mm mark and lost the export regularization record. `test_step_import` covers three rotations, reversed operands and the stream record. The change to stacked recipe answers requires a separate merge decision.
