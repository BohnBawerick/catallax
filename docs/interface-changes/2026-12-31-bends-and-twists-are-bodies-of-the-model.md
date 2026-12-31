## 2026-12-31: bends and twists are bodies of the model

Pieces: 3 (topology), 7 (STEP export), the feature and command line crates, judge interface

Change: `bend` and `twist` write the one `Model`, as `form` does. Their result is no `NumericalBody` any more.

- features: a bend or a twist answers `EvaluationOutcome::Model`. `ModelBody` moved to `model_body::ModelBody` and gained `deform_bounds`, `face_bound` and `edge_bound`. `NumericalFilletEvaluation::deform_bounds` is gone.
- topology: `numerical::audit_traces` runs the gap checker on every derived copy of a body of the model.
- command line: the manifest of a bend or a twist states the same bounds and tolerances. `numerical.source.checks` is one measured row with the widest stored tolerance.

Why: one type stores every solid.

Work: shapes, tolerances, bounds and STEP sizes are unchanged, and a build costs less, under half for a twisted bar that is then bent. The model's own check looks for faces that cross, which the earlier admission did not: it takes up to 4 s on a form stretched a thousand times, and about 0.3 s on a long one.

Migration: match `EvaluationOutcome::Model` for a bend or a twist, read its bounds from the body, and use `model_body::ModelBody`.
