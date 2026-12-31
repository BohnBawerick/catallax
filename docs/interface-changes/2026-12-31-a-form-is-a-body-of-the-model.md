## 2026-12-31: a form is a body of the model

Pieces: 3 (topology), 7 (STEP export), the feature, app and command line crates, judge interface

Change: the `form` step writes the one `Model`, with its vertices, ranged edges, each face's copy of every edge and the tolerances. A form is no `NumericalBody` any more.

- features: `EvaluationOutcome::Model(Arc<form::ModelBody>)` is the answer for a recipe whose result is a form. `ModelBody` gives its recipe, model, body, counts, declared tolerance and STEP file (`publish`). `form_solid` returns it.
- app: `EvaluatedApplicationOutcome::Model`, `handover::write_model` and `read_model`, and `preview::model_display_description`.
- topology: `numerical::measured_proved_body` is `measured_body` for a maker that has proved that no face runs into another. It checks the topology and leaves out the search for crossing faces, which took minutes on long flat forms.
- command line: in the manifest of a form, `numerical.source.checks` is one measured row with the widest stored tolerance, where it listed each sampled check of the earlier admission. The tolerances are unchanged.

Why: one type stores every solid.

Work: a form costs less to build, about a quarter less for a box-like cage. Shapes, volumes and tolerances are unchanged. The entities of its STEP file come in another order. A later step now reads each face's copy of an edge, so the curves it fits can be cut into other pieces: volumes agree to 3 parts in 10^13.

Migration: match `EvaluationOutcome::Model` and `EvaluatedApplicationOutcome::Model` beside the numerical outcomes. Save and reopen such a body with `write_model` and `read_model`, draw it with `model_display_description` or `catallax_mesh::preview_body`, and weigh it with `catallax_measure::weigh::weigh_body`.
