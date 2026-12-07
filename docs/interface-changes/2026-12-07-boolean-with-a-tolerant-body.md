## 2026-12-07: Booleans after a numerical fillet

Pieces: 3 (topology), 7 (features), the application build through `evaluate_incremental_outcome`

Change: Supported Booleans after a numerical fillet return `EvaluationOutcome::Numerical`. See the [recipe reference](../RECIPE.md#44-boolean) for the supported inputs and the [implementation](../../crates/catallax-features/src/boolean_tolerant.rs) for construction refusal codes.

Why: [Roadmap addition P3, slice 1](../../ROADMAP.md#phase-6-additions-5-dec-2026) adds kernel support for cuts, bosses and patterned cuts after a rolling-ball fillet.

Migration: Handle the numerical outcome and propagate the refusal from construction or admission when the edit fails. Calls use the existing recipe schema and evaluation signature. The numerical topology API adds `boolean_operand_bounds`, `NumericalBody::boolean_edge_bounds` and `NumericalBody::rebuild_with_certified_edges`. The rebuild takes the bounds from the same source body, and an edge the edit leaves as it is carries its proved bound into the result. An unchanged exact edge stays exact when its proved gap is within rule T1's floor.

Surviving target faces retain their origins. The first region of a split face keeps its key and the other regions use `<key>/<step>/<n>`. When assembly splits a cylindrical face into two charts, the second chart has the base key `<key>:half`. Retained tool faces carry their tool origins and use the base key `<step>/<tool face key>`.

The [STEP regression](../../tools/step-regressions/test_tolerant_boolean.py) runs the Rust fixture with `CATALLAX_TOLERANT_BOOLEAN_STEP_DIR` set to a temporary directory. The fixture writes and checks each STEP file. OpenCASCADE reads those files directly without healing. Set the same variable when running the Python test to check files the fixture already wrote.

Not in this slice: a tool that reaches a face on a fitted spline carrier, such as a cut across a rounded loft seam, refuses `boolean.tolerant-fitted-face`, and is the first case of the next slice. Cones and spheres refuse `boolean.tolerant-carrier`. A union with a tool of several lumps, an intersection, and a target made by bend or twist refuse `features.tolerant-input` as before.
