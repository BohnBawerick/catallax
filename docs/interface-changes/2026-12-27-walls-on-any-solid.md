## 2026-12-27: walls and offsets on any solid with a tolerance

Pieces: 5, 8, SolidDraft

Change: `shell` and `offset` run on every body that states a tolerance: an imported part that is not exact, a form, and what earlier steps made of either. With `OpenedFiles` they also run on a part with an exact model where the exact step has no construction. `EditSolid` gains `shell` and `offset`. The rules are in [RECIPE.md](../RECIPE.md#4183-steps-after-a-part-that-is-not-exact) and the evidence in [walls.md](../evidence/walls.md).

- `shell` and `offset` on a body that the numerical evaluator built, a rounded one included, give `EvaluationOutcome::Tolerant`. They refused with `features.tolerant-input` before. Split, thicken and draft still refuse so.
- New refusals: `tolerant.too-thick` with the place and, where one was found, the largest wall that works; `tolerant.level-edge`; `tolerant.lost-face`.
- `SkinOptions` gains `may_meet`. It is false by default, and nothing changes for a caller that does not set it.

Why: ROADMAP 8.9 hollows smooth forms and imported parts. Nothing asks where a body came from.
Migration: a caller that fell back to another path on `features.tolerant-input` from a `shell` or an `offset` gets a body, or one of the refusals above.
