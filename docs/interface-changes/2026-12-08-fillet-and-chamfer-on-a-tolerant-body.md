## 2026-12-08: Fillets and chamfers after a numerical fillet

Pieces: 7 (features), the application build through `evaluate_incremental_outcome`

Change: A `fillet` or `chamfer` step on a body with tolerant entities returns `EvaluationOutcome::Numerical` where its construction builds. Before, it refused `features.tolerant-input`. See the recipe reference for the supported edges of a [fillet](../RECIPE.md#45-fillet) and a [chamfer](../RECIPE.md#46-chamfer), and the [implementation](../../crates/catallax-features/src/boolean_tolerant/blend.rs) for the rule and the refusal codes.

Why: [Roadmap addition P3, slice 2](../../ROADMAP.md#phase-6-additions-5-dec-2026) adds kernel support for a second rolling-ball fillet and a chamfer after a rolling-ball fillet.

Migration: Handle the numerical outcome, and propagate the refusal from construction or admission when the edit fails. Calls use the existing recipe schema and evaluation signature. A step that used to refuse `features.tolerant-input` can now refuse `fillet.tolerant-selection`, `-source`, `-support`, `-end`, `-border` or `-clearance`, the same six under `chamfer.`, `fillet.radius-too-large`, `fillet.non-positive-radius`, `chamfer.non-positive-distance`, `chamfer.ambiguous-order`, `chamfer.conflicting-distances`, `chamfer.lost-edge`, `fillet.lost-edge` or `features.numerical-fillet-closure`.

Every face of the source keeps its key and its origins. A new face has the key `<step>/<n>` and the origin `blend.edge` or `bevel.edge` of the edge it replaces, named by the first origins of that edge's two faces. An edge a strip ends on keeps its curve to a new end, under the key `<edge key>/<step>/0`.

The [STEP regression](../../tools/step-regressions/test_tolerant_edge_edits.py) runs the [Rust fixture](../../crates/catallax-features/tests/edge_edits_after_numerical_fillet.rs) with `CATALLAX_TOLERANT_EDGE_STEP_DIR` set to a temporary directory. The fixture writes and checks each STEP file. OpenCASCADE reads those files directly without healing and finds each volume at its closed form. The [evidence record](../evidence/p3b-tolerant-edge-edits.txt) has the measured work, the volumes and the refusals.
