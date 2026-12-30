## 2026-12-30: lattices and gyroids print from their distances

Pieces: catallax-field, SolidDraft

Change:

- `lattice_stage::Stage::export` and `printing::mesh_plan` build a body filled with one constant lattice of a named cell, or one constant network gyroid, by `printing/conforming.rs`. The calls and limits are the same. A body it cannot prove goes to the earlier route.
- The mesh is never coarser than a fifth of the beam radius, or of the gyroid's period over 2π, whatever accuracy is asked for. `max_deviation` says what was proved.
- Material or a gap thinner than the accuracy may be missing. Loose pieces under half the accuracy thick are left out and do not count as `field.print-disconnected`.
- A beam thinner than the minimum detail no longer refuses.

Why: a lattice with the application's own settings could not be printed from a 20 mm cube.

Migration: none.
