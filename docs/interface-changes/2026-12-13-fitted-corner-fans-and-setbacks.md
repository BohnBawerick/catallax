## 2026-12-13: Fitted corner fans and setbacks

Pieces: 2 (shapes), 7 (features), recipe

Change: `Operation::Fillet` adds an optional `fit` field of type `FilletFit`.
Shapes adds `NumericalRadiusLaw::into_corners` for two-ended laws and
`NumericalCornerPatch::fit_sections` for corner fans. The
[recipe reference](../RECIPE.md#453-curvature-continuous-fillets) defines the
fitted corner and setback options. The
[Boolean section](../RECIPE.md#44-boolean) defines the through-bore continuation.

Why: Complete the remaining kernel cases from the [previous corner and seam
change](2026-12-12-g2-corners-and-seam-vertices.md).

Migration: Add `fit: None` when constructing a Rust `Operation::Fillet` to
keep the default behavior. Exhaustive matches must account for the new field.
Pass `NumericalFilletSection::IntoCorner` with an open walk when fitting a
strip with a corner law. Existing recipe files can omit `fit`.
