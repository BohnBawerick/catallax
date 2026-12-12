## 2026-12-12: Curvature-continuous corners, tangent strip ends and seam vertices

Pieces: 2 (shapes), 7 (features), the recipe, the application build through `evaluate_incremental_outcome`

Supported `fillet_g2` corners now return `EvaluationOutcome::Numerical`
with a fitted patch. Recipe format 5 adds `"corner": "curvature"` and its
optional `"setback"` to `fillet`. The
[recipe reference](../RECIPE.md#453-curvature-continuous-fillets) defines
the corner names, refusal codes, field behavior, closed-rim requirement for
tangent cuts and seam recovery. A recovered seam vertex uses the key
`<edge>:seam-vertex`.

`Operation::Fillet` adds the `setback` field and `FilletCorner` adds
`Curvature`. The shapes crate adds `NumericalCornerPatch`,
`NumericalCornerRun`, `NumericalRadiusLaw::into_corner`,
`NumericalFilletSection::IntoCorner` and
`NumericalSplineFillet::tangent_cylinder_cut`.

Why: [Roadmap addition P20](../../ROADMAP.md#phase-6-additions-5-dec-2026) asks for G2 sections on the agreed cases, which include two bodies the embedding refused and the corner and setback cases.

Migration: Code that builds `Operation::Fillet` by name adds `setback: None`. Code that matches `FilletCorner` exhaustively handles `Curvature`. Callers that already handle the numerical outcome of `fillet` and `fillet_g2` need no change.

See the [evidence page](../evidence/p20-variable-g2-fillets.md#third-batch-seams-tangent-ends-and-corners).
