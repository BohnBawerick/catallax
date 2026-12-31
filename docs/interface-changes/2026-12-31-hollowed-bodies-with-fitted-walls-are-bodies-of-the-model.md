## 2026-12-31: hollowed bodies with fitted walls are bodies of the model

Pieces: 7 (STEP export), the feature and command line crates, judge interface

Change: a `shell` or an inward `offset` with fitted walls, of a spline prism or of a turned body with spline meridians, writes the one `Model`. Its result is no `NumericalBody` any more.

- features: such a step answers `EvaluationOutcome::Model`. `model_body::ModelBody::offset_bounds` gives each fitted wall's bound, and `face_bound` gives it by face. `NumericalFilletEvaluation::offset_bounds` is gone.
- command line: the manifest states the same bounds and tolerances. `numerical.source.checks` is one measured row.

Why: one type stores every solid.

Work: shapes, bounds, tolerances and STEP sizes are unchanged and a build costs a little less. A shell of an arch prism with a wall of 0.001 or 0.00001 mm now builds, where the earlier admission refused `numerical.invalid-trim`: its volume is its outer area times the wall.

Migration: match `EvaluationOutcome::Model` for such a step and read its bounds from the body.
