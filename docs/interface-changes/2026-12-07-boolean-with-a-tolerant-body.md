## 2026-12-07: Booleans after a numerical fillet

Pieces: 3 (topology), 7 (features), the application build through `evaluate_incremental_outcome`

Change: Supported Booleans after a numerical fillet return `EvaluationOutcome::Numerical`. See the [recipe reference](../RECIPE.md#44-boolean) for the supported inputs and the [implementation](../../crates/catallax-features/src/boolean_tolerant.rs) for construction refusal codes.

Why: [Roadmap addition P3, slice 1](../../ROADMAP.md#phase-6-additions-5-dec-2026) adds kernel support for cuts, bosses and patterned cuts after a rolling-ball fillet.

Migration: Handle the numerical outcome and propagate the refusal from construction or admission when the edit fails. Calls use the existing recipe schema and evaluation signature. For the new numerical topology API, see [`boolean_operand_bounds`, `BooleanEdgeBounds` and the certified rebuild methods](../../crates/catallax-topology/src/numerical/native.rs).

Rust callers read an edge-use proof as `NumericalCheck::ProvedRange`, a new variant of the public evidence type with the range and the bound proved over it. A `match` on `NumericalCheck` with no wildcard arm needs an arm for it. A sampled record keeps its meaning. CLI consumers read the same proofs in the [numerical evidence format](../VERIFY-INTERFACE.md#numerical-step-output). The numerical handover format is unchanged: a proved range is written in the layout of a sampled record, under a whole-range name, and read back as a proved range.

Surviving target faces retain their origins. The first region of a split face keeps its key and the other regions use `<key>/<step>/<n>`. When assembly splits a cylindrical face into two charts, the second chart has the base key `<key>:half`. Retained tool faces carry their tool origins and use the base key `<step>/<tool face key>`.

The [STEP regression](../../tools/step-regressions/test_tolerant_boolean.py) runs the Rust fixture with `CATALLAX_TOLERANT_BOOLEAN_STEP_DIR` set to a temporary directory. The fixture writes and checks each STEP file. OpenCASCADE reads those files directly without healing.
