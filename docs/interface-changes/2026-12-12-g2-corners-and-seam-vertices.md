## 2026-12-12: Curvature-continuous corners, tangent strip ends and seam vertices

Pieces: 2 (shapes), 7 (features), the recipe, the application build through `evaluate_incremental_outcome`

Change: Three `fillet_g2` edges that end at one vertex between three plane faces square to each other now return `EvaluationOutcome::Numerical` with a fitted corner patch, named `{"corner": {"vertex": ...}}`, where they refused with `fillet.unsupported-corner`. `fillet` takes `"corner": "curvature"` and an optional `"setback"` in recipe format 5: the same patch closes its rolling-ball rounds, which pass into the corner's section within the setback. `Operation::Fillet` has a new `setback` field and `FilletCorner` a new `Curvature` variant. A setback of at most the radius refuses with `fillet.setback-too-short`, and one that does not fit its edge with `fillet.setback-too-long`. The field plan refuses `"corner": "curvature"` with `fillet.unsupported-corner`. A `fillet_g2` strip whose end runs tangent into a face that holds no continuation of its edge is now cut by that face, and a source cylinder whose seam would pass another vertex of its rim before its end is embedded with a seam vertex on a rim arc, keyed `<edge>:seam-vertex`. One patch is built in an operation: two corners of three edges, or more than three selected edges at one vertex, refuse with `fillet.unsupported-corner`. `NumericalCornerPatch`, `NumericalCornerRun`, `NumericalRadiusLaw::into_corner` and `NumericalFilletSection::IntoCorner` are new in `catallax-shapes`. Exact answers are unchanged, and so is the embedding of every body that embedded before.

Why: [Roadmap addition P20](../../ROADMAP.md#phase-6-additions-5-dec-2026) asks for G2 sections on the agreed cases, which include two bodies the embedding refused and the corner and setback cases.

Migration: Code that builds `Operation::Fillet` by name adds `setback: None`. Code that matches `FilletCorner` exhaustively handles `Curvature`. Callers that already handle the numerical outcome of `fillet` and `fillet_g2` need no change.

See the [evidence page](../evidence/p20-variable-g2-fillets.md#third-batch-seams-tangent-ends-and-corners).
