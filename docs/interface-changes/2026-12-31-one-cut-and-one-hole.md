## 2026-12-31: one cut and one hole for every body

Pieces: 4 (boolean), 5 (shapes), 6 (features), 7 (CLI)

Change: a Boolean or a hole on a body that is not exact, or one the exact construction refuses, is made by `EditSolid::boolean` and `EditSolid::drill` of `catallax_import::tolerant::edit`, whatever step made the body. The result is `EvaluationOutcome::Tolerant` with its measured tolerance. The same goes for a fillet or a chamfer on such a body.

Gone:

- `catallax_boolean::numerical` and the certified rebuild of a trimmed carrier;
- the hole through a curved wall that was assembled from its caps (`hole/{assembly,cap,cap_ring}.rs`);
- the cut of a loft by a box in the CLI (`numerical_loft_step`);
- the second round and bevel after a fitted round (`fillet_native::bevel`).

`EvaluationOutcome::Numerical` is no longer the answer of a recipe that ends with a cut, a hole or an edit of an edge after a fitted round.

Why: a cut had two constructions, tried in turn, with two sets of refusals and two readings of a contact. One of them knew only the bodies that this kernel had fitted itself.

Migration: take `EvaluationOutcome::Tolerant` after such a step. A refusal of these steps has a `tolerant.*`, `fillet.*`, `chamfer.*` or `hole.*` code of the edit. The face names keep their origins. A fillet or chamfer goes on over a corner of at most 0.1 radians, as on every body with a tolerance ([RECIPE 4.18.3](../RECIPE.md#4183-steps-after-a-part-that-is-not-exact)).
