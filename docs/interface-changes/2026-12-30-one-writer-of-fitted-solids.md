## 2026-12-30: one writer of solids within a tolerance

Pieces: 3 (topology), 7 (STEP export), 8 (STEP import), CLI, judge interface

Change: `catallax_import::tolerant::edit::write_fitted` writes every solid within a tolerance to STEP, reads its own file again and refuses one that is not the solid it was given. `catallax_step::numerical` is gone with `NumericalStepOptions`, `NumericalStepReport`, `build`, `build_for_selection` and `audit_written`, and so are its export at 1000 times the size and its receiver profiles (`ReceiverProfile`, `FeatureBand` and rule T8 of the tolerance rules). `catallax_step::seam_start` is in the crate's root.

In the manifests, `numerical.written` holds `recorded_tolerance_mm` and `rounding_error_mm`; `largest_errors`, `levers`, the separate rounding errors of lengths, directions and splines and the native trim count are gone, and so is the operation `numerical-step-reread`. The solid and its product have the name of the body, or of the recipe that made it. Faces and edges have no names in the file. It states its tolerance as an uncertainty too, which the earlier file did not.

Why: two writers of the same solid gave two files with two records.

Migration: call `write_fitted(&body, None, dec)`, and take `bytes`, `tolerance_mm` and `rounding_mm` of what it returns. A reader of manifests drops the fields above, and finds the last step of a numerical answer in `numerical-step`. A numerical surface body, which no recipe makes, has no STEP file.
