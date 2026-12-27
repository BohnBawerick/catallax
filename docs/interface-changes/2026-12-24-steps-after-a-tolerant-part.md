## 2026-12-24: a recipe goes on from an imported part that is not exact

Pieces: 5, 8, SolidDraft
Change: `catallax_features::evaluate_outcome_with_opened` and `catallax_app::build_with_opened_without_display` take STEP files the caller has already opened (`OpenedFiles`, by SHA-256). Booleans, holes, fillets, chamfers, mirrors and patterns then run on a part that is not exact. `EvaluationOutcome` and `EvaluatedApplicationOutcome` gain `Tolerant`, which holds the opened result, its face origins, its stated tolerance and the points where it touches itself. `catallax_import::tolerant::edit` is the body the steps work on (`EditSolid`), and `write_iges` there writes any opened file as IGES through `catallax_iges::tolerant`. See [the rules](../RECIPE.md#4183-steps-after-a-part-that-is-not-exact) and [the evidence](../evidence/tolerant-parts.md).
Why: most public STEP files open approximate, and no command worked on them.
Migration: exhaustive matches on the two outcomes need the new variant. Callers that pass no opened file get the answers they had.
