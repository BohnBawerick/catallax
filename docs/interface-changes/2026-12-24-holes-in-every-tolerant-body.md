## 2026-12-24: Holes in every body with stored tolerances

Pieces: 7 (features), the application build through `evaluate_incremental_outcome`

Change: A `hole` step on a body with tolerant entities returns `EvaluationOutcome::Tolerant`, with every depth, tip and head. A `boolean` that subtracts from or adds to a body with a fitted curvature corner does too. Both returned `EvaluationOutcome::Numerical` or refused. The module `catallax_features::hole::through_tolerant` and its codes `hole.numerical-tool`, `hole.numerical-frame`, `hole.numerical-not-clear`, `hole.numerical-oblique-face` and `hole.numerical-crossings` are removed.

Why: [Roadmap 7.15](../../ROADMAP.md) asks for every command on a tolerant part. The old construction drilled one plain through hole, square to flat faces with a rational normal and clear of every edge. The [Boolean of bodies with stored tolerances](../../crates/catallax-import/src/tolerant/edit.rs) has no such limits.

Migration: Handle `EvaluationOutcome::Tolerant` after a hole. Its body is `TolerantEvaluation::opened`, and `step_bytes` holds its STEP file. A caller of `through_tolerant::through` writes the hole as a recipe step and passes the opened part to `evaluate_outcome_with_opened`. A bend or a twist reads a numerical body, so put it before the hole. `face_origins` names one wall where the old result had four quarter walls.
