## 2026-12-17: fitted shells and inward offsets of convex spline prisms

Pieces: features, the application build through `evaluate_incremental_outcome`, the verifier

Change: a `shell` with a positive thickness and an `offset` with a negative distance that the exact construction refuses now go to the fitted construction, as a refused fillet does (`fitted_verdict`). For a convex spline prism it returns `EvaluationOutcome::Numerical`; [recipe section 7.15](../RECIPE.md#715-distance-feature-coverage) states the family. `NumericalFilletEvaluation::offset_bounds` returns an `OffsetBounds`: each wall's bound on its distance from the exact offset of its side, by stable face key. The verifier's numerical manifest writes them under `numerical.offset`. The exact evaluation is unchanged and still refuses these shells and offsets.

Why: P9 asks for shells on spline faces as checked solids.

Migration: handle the numerical outcome for `shell` and `offset` steps. Where the fitted construction refuses too, the exact verdict stands, with the construction's refusal added to its detail, and the attempt's work is refunded. A cavity wall keeps the `inner.of` name of its side, and an inset wall keeps its side's origins.
