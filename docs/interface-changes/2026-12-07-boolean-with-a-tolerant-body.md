## 2026-12-07: Booleans after a numerical fillet

Pieces: 3 (topology), 7 (features), the application build through `evaluate_incremental_outcome`, and the verifier's `catallax-numerical-step/1` request

Change: Supported Booleans after a numerical fillet return `EvaluationOutcome::Numerical`. See the [recipe reference](../RECIPE.md#44-boolean) for the supported inputs and the [implementation](../../crates/catallax-features/src/boolean_tolerant.rs) for construction refusal codes.

Why: [Roadmap addition P3, slice 1](../../ROADMAP.md#phase-6-additions-5-dec-2026) adds kernel support for cuts, bosses and patterned cuts after a rolling-ball fillet.

Migration: Handle the numerical outcome and propagate the refusal from construction or admission when the edit fails. Calls use the existing recipe schema and evaluation signature. The numerical topology API adds `boolean_operand_bounds`, `NumericalBody::boolean_edge_bounds` and `NumericalBody::rebuild_with_certified_edges`. The last takes the bounds the second gave, and an edge the edit leaves as it is carries its proved bound into the result where that bound is over rule T1's floor.

Surviving target faces retain their origins. The first region of a split face keeps its key and the other regions use `<key>/<step>/<n>`. When assembly splits a cylindrical face into two charts, the second chart has the base key `<key>:half`. Retained tool faces carry their tool origins and use the base key `<step>/<tool face key>`.

A `catallax-numerical-step/1` request may now carry `"build": "application"`. The verifier then builds the recipe as the application does and writes the numerical result, as [the verifier interface](../VERIFY-INTERFACE.md#numerical-step-output) describes. A request without `build` is read as before. The [STEP regression](../../tools/step-regressions/test_tolerant_boolean.py) builds every case this way and reads each file with OpenCASCADE, without healing.

Not in this slice: a tool that reaches a face on a fitted spline carrier, such as a cut across a rounded loft seam, refuses `boolean.tolerant-fitted-face`, and is the first case of the next slice. Cones and spheres refuse `boolean.tolerant-carrier`. A union with a tool of several lumps, an intersection, and a target made by bend or twist refuse `features.tolerant-input` as before.
