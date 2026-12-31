## 2026-12-08: Fillets and chamfers after a numerical fillet

Superseded on 31 December 2026: [one cut and one hole](2026-12-31-one-cut-and-one-hole.md). The text below is as it was written.

Pieces: 7 (features), the application build through `evaluate_incremental_outcome`

Change: A `fillet` or `chamfer` step on a body with tolerant entities returns `EvaluationOutcome::Numerical` where its construction builds. Before, it refused `features.tolerant-input`. See the recipe reference for the supported edges of a [fillet](../RECIPE.md#45-fillet) and a [chamfer](../RECIPE.md#46-chamfer), and the implementation of that time for the rule and the refusal codes.

Why: [Roadmap addition P3, slice 2](../../ROADMAP.md#phase-6-additions-5-dec-2026) adds kernel support for a second rolling-ball fillet and a chamfer after a rolling-ball fillet.

Migration: Handle the numerical outcome and propagate refusals from selection, construction or admission. Calls use the existing recipe schema and evaluation signature.

Each retained face keeps its key and origins. A new face has the key `<step>/#<n>` and the origin `blend.edge` or `bevel.edge` of the edge it replaces, named by the first origins of that edge's two faces. A shortened edge keeps its curve under the key `<edge key>/<step>/0`.

See the [evidence record](../evidence/p3b-tolerant-edge-edits.txt) for the STEP checks, measured work, volumes and refusals.
