# A body within a tolerance is laid out in the Model

`NumericalDefinition` with its `NumericalVertex`, `NumericalEdge`, `NumericalFace`,
`NumericalTrim` and `NumericalNativeTrim`, and the `Admission` that read it, are gone. A
maker writes the body into a `Model`, and the measurement reads it there.

| Before | Now |
| --- | --- |
| `NumericalDefinition { vertices, edges, faces, .. }` | `BodyEdit`: `add_vertex`, `add_edge`, `add_face` |
| `NumericalTrim`, `NumericalNativeTrim` | `EdgeUse` with `UseCopy::Foot`, `Straight` or `Curve` |
| `build_numerical(definition, options, dec)` | `FittedBody::measured(edit, kind, &shells, options, dec)` |
| `admission.definition()` | `body.edit()`, or the model itself |
| `admission.tolerances()`, `evidence()` | the tolerances on the model's edges and corners, `body.largest_mm()` |
| `write_fitted(&admission, name, dec)` | `write_fitted(&body.model, body.body, &tolerance, dec)` |
| `NumericalRecipe { source: definition, .. }` | `NumericalRecipe { name, source: BodyEdit, .. }` |

- On a plane an edge's copy is always the foot of the edge. Places given beside it are no
  longer part of a body, so a saved `catallax-numerical-recipe/1` keeps none.
- A sheet and a solid are told apart by the `BodyKind` the maker names, and the shells of a
  solid by `BodyEdit::solid_shells`.
- Refusals of the old measurement that began with `numerical.` for holes, crossings and
  overlaps are now the faults of `Model::check_tolerances`, which begin with `topology.`.
  `numbers.numerical-tolerance-exceeded` stays for a gap that is too wide,
  and `numerical.shell-nesting` where nothing tells which shell lies in which.
- In the verifier's manifest `numerical.source.checks` holds one `measured` check with the
  largest tolerance. `NumericalCheck::ProvedRange` had no maker left and is gone.
