## 2026-12-17: sheet tools and projected imprints

Pieces: 5 (boolean); the recipe and feature crates

Change: In recipe format 6, `imprint` takes a `path` in place of `tool`, with an optional `direction` and `faces`, and `split` takes a `path` and `direction` in place of `plane` ([RECIPE.md sections 4.23 and 4.24](../RECIPE.md#423-imprint)). `Operation::Imprint::tool` and `Operation::Split::plane` become `Option`s, and both variants gain `path` and `direction`; `Imprint` also gains `faces`. `catallax-boolean` adds `split_by_sheet` with `SheetSplit`, `SheetPiece` and `SheetSide`, and `imprint_faces`; `imprint_body` now takes a surface body as its tool. `catallax-features` adds `spline_sheet`, a one-face sheet body on an exact spline surface. The refusal codes are listed in [piece 5](../pieces/05-boolean-engine.md#imprint-and-split-as-user-operations).

Why: ROADMAP 6.10 item P19: each surface tool builds and edits the agreed examples ([evidence](../evidence/p19-surface-tools.md)).

Migration: Recipes written before this change read and build as before: `tool` and `plane` are still accepted, and the new keys are optional. Rust code that builds `Operation::Imprint` or `Operation::Split` wraps `tool` or `plane` in `Some` and sets the new fields to `None` and an empty `faces`; code that matches them binds the options.
