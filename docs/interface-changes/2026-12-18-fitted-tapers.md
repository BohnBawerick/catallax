## 2026-12-18: Fitted tapers of ellipse and spline outlines

Pieces: 7 (features), app

Change: `requires_numerical` and `exact_stops_before` report an
`extrude_tapered` step whose sketch has an ellipse, an elliptic arc or a
Bezier segment. The numerical evaluator builds it by fitting each wall to the
true draft surface under its stated tolerance. The [tapered extrusion
section](../RECIPE.md#413-tapered-extrusion) states the construction.

Why: SolidDraft's taper of any outline refused every ellipse and spline
outline; such a wall has no exact form.

Migration: None. The exact evaluator refuses these steps as before. A caller
that picks the numerical evaluator by `requires_numerical` now builds them.
