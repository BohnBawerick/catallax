## 2026-12-07: Booleans after a numerical fillet

Pieces: 3 (topology), 7 (features), and the application build through `evaluate_incremental_outcome`

Change: Supported Booleans after a numerical fillet return `EvaluationOutcome::Numerical`. See the [recipe reference](../RECIPE.md#44-boolean) for the supported inputs and the [implementation](../../crates/catallax-features/src/boolean_tolerant.rs) for construction refusal codes.

Why: [Roadmap addition P3, slice 1](../../ROADMAP.md#phase-6-additions-5-dec-2026) adds kernel support for cuts, bosses and patterned cuts after a rolling-ball fillet.

Migration: Handle the numerical outcome and propagate the refusal from construction or admission when the edit fails. Calls use the existing recipe schema and evaluation signature. The numerical topology API adds `boolean_operand_bounds`, `NumericalBody::boolean_edge_bounds` and `NumericalBody::rebuild_with_certified_edges`.

Surviving target faces retain their origins. The first region of a split face keeps its key and the other regions use `<key>/<step>/<n>`. When assembly splits a cylindrical face into two charts, the second chart has the base key `<key>:half`. Retained tool faces carry their tool origins and use the base key `<step>/<tool face key>`.

The [STEP comparison script](../../tools/step-regressions/check_tolerant_boolean.py) documents how to check the exported fixtures with OpenCASCADE.
