# One outcome for every build

`EvaluationOutcome` and `catallax_app::EvaluatedApplicationOutcome` have one arm, `Model`,
which holds a `catallax_features::model_body::ModelBody`: one body of a model, whatever
made it.

| Before | Now |
| --- | --- |
| `Exact(checkpoint)` | `Model(body)` with `body.checkpoint()` |
| `Tolerant(evaluation)` | `Model(body)` with `body.opened()`, `step_bytes()`, `touches()` |
| `Model(body)` | `Model(body)` with neither |

- `body.model()` and `body.body()` answer every query. A body that came from an opened part
  holds all its lumps in that one body.
- `body.tolerance_mm()` is the accuracy, zero for an exact body.
- `catallax_app::body_step(body, dec)` writes the STEP file of any of them.
  `catallax_app::body_names(body)` gives the picking names, and
  `EvaluatedApplicationBody::of(body)` the checkpoint and names of an exact one.
- `catallax_features::TolerantEvaluation` is gone.
- `catallax_app::Error` has a new arm, `Export`.
- `checkpoint`, `opened`, `step_bytes` and `touches` are not carried by
  `write_model` and `read_model`.
