## 2026-12-29: split and extrude to a face on parts within a tolerance

Pieces: 1 (recipe), 6 (features), 8 (import), SolidDraft

Change: `split` and `extrude_to` steps run on a body with stored tolerances and give `EvaluationOutcome::Tolerant`. They refused with `features.tolerant-input` before. An opened part with an exact model comes here only where the exact step has no answer. See [the rules](../RECIPE.md#4183-steps-after-a-part-that-is-not-exact).

New in `catallax_import::tolerant::edit`:

- `EditSolid::split_by_plane(point, normal, above, cut, dec)` gives one side of a plane.
- `EditSolid::split_by_sheet(sheet, above, dec)` gives one side of an `EditSheet`: the faces of an exact sheet body (`EditSheet::of_model`) or chosen faces of any solid (`EditSheet::of_faces`).
- `EditSolid::sweep_up_to(limit, sweep, way, end, dec)` ends a swept profile at the first chosen face that each of its lines comes to.

Refusals: the codes of sections 4.1.2 and 4.24 of the recipe language, and `tolerant.empty` where a plane leaves nothing on the side that was asked for.

For SolidDraft: send the same steps as for an exact part. To add or cut the result of `extrude_to`, use a `boolean` step, as before.
