## 2026-12-07: Booleans after a numerical fillet

Superseded on 31 December 2026: [one cut and one hole](2026-12-31-one-cut-and-one-hole.md). The text below is as it was written.

Pieces: 3 (topology), 7 (features), the application build through `evaluate_incremental_outcome`

Change: Supported Booleans after a numerical fillet return `EvaluationOutcome::Numerical`. See the [recipe reference](../RECIPE.md#44-boolean) for the supported inputs and the implementation of that time for construction refusal codes.

Why: [Roadmap addition P3, slice 1](../../ROADMAP.md#phase-6-additions-5-dec-2026) adds kernel support for cuts, bosses and patterned cuts after a rolling-ball fillet.

Migration: Handle the numerical outcome and propagate the refusal from construction or admission when the edit fails. Calls use the existing recipe schema and evaluation signature. For the new numerical topology API, see [`boolean_operand_bounds`, `BooleanEdgeBounds` and the certified rebuild methods](../../crates/catallax-topology/src/numerical/native.rs).

Exhaustive Rust matches on `NumericalCheck` need a `ProvedRange` arm. See the [Rust type and handover rules](../../crates/catallax-numbers/src/numerical.rs) and the [CLI numerical evidence format](../VERIFY-INTERFACE.md#numerical-step-output).

Surviving target faces retain their origins. The first region of a split face keeps its key and the other regions use `<key>/<step>/<n>`. When assembly splits a cylindrical face into two charts, the second chart has the base key `<key>:half`. Retained tool faces carry their tool origins and use the base key `<step>/<tool face key>`.

The [STEP regression](../../tools/step-regressions/test_tolerant_boolean.py) runs the Rust fixture with `CATALLAX_TOLERANT_BOOLEAN_STEP_DIR` set to a temporary directory. The fixture writes and checks each STEP file. OpenCASCADE reads those files directly without healing.
