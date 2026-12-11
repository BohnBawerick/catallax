## 2026-12-11: Fitted curvature-continuous rings

Pieces: 2 (shapes), 7 (features), the application build through `evaluate_incremental_outcome`

Change: A `fillet_g2` step on closed edges, such as a hole's rim or a boss's root, that the exact constructor refuses now returns `EvaluationOutcome::Numerical` where the fitted construction builds. Each selected closed edge must be a ring of its own; rings that meet other strips, and radius laws on closed edges, still refuse. The blend face of a ring has one loop: its two rails, each a closed edge, and its seam section used at both ends of the strip. A G2 strip whose edge runs on tangentially at an end into an edge it is not blended with now refuses before the walk, with a detail that says so; the outward code stays the exact constructor's. `NumericalSplineFillet::fit_closed_section` fits a strip walked once round a closed edge so that it closes exactly. Exact answers are unchanged.

Why: [Roadmap addition P20](../../ROADMAP.md#phase-6-additions-5-dec-2026) asks for G2 sections on the agreed cases, two of which are rings. See the [first batch](2026-12-11-fitted-variable-and-g2-fillets.md).

Migration: None for callers that already handle the numerical outcome of `fillet_g2`. The recipe schema and evaluation signatures are unchanged. A fitted guide of a closed edge now has one tangent direction at both its ends.

See the [evidence page](../evidence/p20-variable-g2-fillets.md#second-batch-closed-rings).
