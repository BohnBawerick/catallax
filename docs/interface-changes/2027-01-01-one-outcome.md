# One outcome for every build

`EvaluationOutcome` and `catallax_app::EvaluatedApplicationOutcome` have one arm, `Model`,
which holds a `catallax_features::model_body::ModelBody`, whatever made it.

| Before | Now |
| --- | --- |
| `Exact(checkpoint)` | `Model(body)` with `body.checkpoint()` |
| `Tolerant(evaluation)` | `Model(body)` with `body.opened()`, `step_bytes()`, `touches()` |
| `Model(body)` | `Model(body)` with neither |

- `body.solids(dec)` gives the models of any body. A body that a file holds has one for each
  lump, read from the file the first time they are asked for. A build does not make them.
- `body.model()`, `body.body()` and `body.counts()` are now `Option`s: `None` where a file
  holds the body.
- `body.tolerance_mm()` is the accuracy, zero for an exact body.
- `catallax_app::body_step(body, dec)` writes the STEP file of any of them.
  `catallax_app::body_names(body)` gives the picking names of a body with a model, and
  `EvaluatedApplicationBody::of(body)` the checkpoint and names of an exact one.
- `catallax_features::TolerantEvaluation` is gone.
- `catallax_app::Error` has a new arm, `Export`.
- `write_model` refuses a body that a file holds (`handover.filed-body`): hand over its file.
  It does not carry the checkpoint of an exact body.
