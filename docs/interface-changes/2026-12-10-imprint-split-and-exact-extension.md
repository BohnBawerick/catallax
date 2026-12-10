## 2026-12-10: imprint, split and exact sheet extension

Pieces: 3 (topology), 5 (boolean); the recipe and feature crates

Change: Recipe format 6 adds the `imprint` and `split` operations and the `cut` role ([RECIPE.md sections 4.23 and 4.24](../RECIPE.md#423-imprint)). `catallax-boolean` adds `imprint_body`, `split_body`, `split_by_plane`, `half_space` and `SplitAnswer`, with the refusal codes listed in [piece 5](../pieces/05-boolean-engine.md#imprint-and-split-as-user-operations). `SplineSurfaceBody::extend` now builds its strip in exact rational arithmetic and keeps the old patch exactly, so its sheet no longer carries the `surface.extension-retained-source-samples` check.

Why: Roadmap item P19 makes imprint and split user operations and replaces the sampled check of the sheet extension with an exact construction.

Migration: Match `Operation::Imprint`, `Operation::Split` and `Role::Cut` where you match recipe operations or roles; both enums are non-exhaustive. A caller that read the extension sample check reads none now; the extended sheet equals the old one exactly on the old domain. The extended sheet's geometry and STEP bytes change slightly, because the strip is no longer a binary64 candidate.
