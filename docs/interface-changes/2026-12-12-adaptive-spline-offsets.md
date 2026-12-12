## 2026-12-12: adaptive spline offset fits

Pieces: 3 (topology), 8 (import)

Change: The free spline fitter can retry with local refinement, and callers can select the global or adaptive fit explicitly. See the [free spline offset contract](../SURFACE-BODIES.md#fitting-a-spline-without-a-sheet).

Why: Opened STEP admission can use its remaining allowance to retry eligible spline offsets after established admission finishes.

Migration: Use `certified_global_offset` when the caller requires a global-only fit. Callers matching refusal codes should handle `surface-body.offset-zero-normal`.
