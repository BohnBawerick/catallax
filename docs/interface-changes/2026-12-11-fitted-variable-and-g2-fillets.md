## 2026-12-11: Fitted variable and curvature-continuous fillets

Pieces: 2 (shapes), 7 (features), the application build through `evaluate_incremental_outcome`

Change: A `fillet_variable` or `fillet_g2` step that the exact constructor refuses now returns `EvaluationOutcome::Numerical` where the fitted construction builds. The exact attempt runs with no work cap, as before, so every exact body and every exact refusal is unchanged. The fitted construction runs only after an exact refusal. The construction covers one open edge on curved or concave supports, or with oblique end faces. Before, the step refused with `fillet.unsupported-variable-contact` or `fillet.unsupported-g2-contact`. This batch kept the exact constructor's refusal code and appended the fitted cause to its detail. See the [corner update](2026-12-12-g2-corners-and-seam-vertices.md) for later changes. See the recipe reference for [variable-radius](../RECIPE.md#452-variable-radius-fillets) and [curvature-continuous](../RECIPE.md#453-curvature-continuous-fillets) fillets.

`NumericalSplineFillet::fit_section` takes a `NumericalFilletSection`, circular or curvature-continuous. `NumericalFilletSpine::walk_with_law` takes a `NumericalRadiusLaw`, linear in the edge's arc length. A support on a spline atlas now builds each chart's polynomial support at its first contact, not all charts up front.

Why: [Roadmap addition P20](../../ROADMAP.md#phase-6-additions-5-dec-2026) asks for variable fillets on curved edges and G2 sections on the agreed cases.

Migration: Handle the numerical outcome for these two operations, as for `fillet`. The recipe schema and evaluation signatures are unchanged. The blend face has the origin `blend.edge` of the edge it rounds.

See the [evidence page](../evidence/p20-variable-g2-fillets.md) for the agreed cases, OpenCASCADE volumes and measured work.
