## 2026-12-25: the command line answers with bodies that state a tolerance

Pieces: 5, 8, command line
Change: a hole, or a tool against a body with a fitted fillet, gives `EvaluationOutcome::Tolerant` with no opened part passed in. `catallax-verify` now writes that body's STEP file and answers with a `catallax-numerical-manifest/1`. Its `numerical.source.checks` hold one entry of kind `measured`, its `rounding_error_mm` is 0, because the body was opened from the bytes written, and `numerical.touches_mm` lists where the body touches itself. It has no `scalar_rounding`, `max_direction_ratio_rounding_error` or `spline_rounding` fields. `TolerantEvaluation::bodies` gives each body with its file. This corrects the migration note of [the first fragment](2026-12-24-steps-after-a-tolerant-part.md).
Why: the command took this outcome for impossible and panicked, on recipes it had answered before.
Migration: callers that pass no opened part can get `Tolerant` too and need a branch for it. Readers of the manifest take the checks by their `kind`.
