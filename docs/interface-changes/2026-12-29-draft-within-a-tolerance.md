## 2026-12-29: draft on parts within a tolerance

Pieces: 1 (recipe), 6 (features), 8 (import), SolidDraft

Change: a `draft` step runs on a body with stored tolerances and gives `EvaluationOutcome::Tolerant`. It refused with `features.tolerant-input` before. An opened part with an exact model comes here only where the exact step has no answer. See [the rules](../RECIPE.md#4183-steps-after-a-part-that-is-not-exact).

New in `catallax_import::tolerant::edit`: `Draft` holds the pull, a point and the normal of the neutral plane, and the angle in degrees. `EditSolid::draft(faces, draft, keep, dec)` tilts the chosen faces.

Why: an opened part is often not exact, and its walls could not be tilted.

Migration: none for a recipe. A caller that matched on `features.tolerant-input` for a draft now gets a result, one of the `draft.` codes of section 4.10, or `tolerant.draft` where a wall no longer meets a face that it was joined to. The other `tolerant.` codes mean that no right body was found.

Change: a part that the neutral plane does not come to stays, exact or not. Before, an exact `draft` gave an empty body for it. Where the draft parts such a solid, the step refuses with the new code `draft.missing-keep-region`. Only an empty `keep_regions` still gives an empty body.

For SolidDraft: send the same step as for an exact part. Where a wall goes on into a rounding, choose the rounding too.
