## 2026-12-30: one drawing for any body of the model

Pieces: 3 (topology), 7 (mesh), 8 (STEP import), all callers that draw an opened part

Change: `catallax_mesh::preview_body(model, body, options, dec)` draws a body of the model, exact or within a tolerance, and answers by its faces and edges. `TolerantImport::filled_to_draw(index, dec)` gives an opened body as a model without the copies of its edges on its faces, to be drawn and dropped. `PreviewMesh::named(&filled)` puts the file's names in place of the model's. `Filled::edges` now has the name of each edge beside it. `preview_tolerant_body`, `preview_step` and `StepPreview` are gone.

Why: an opened part was drawn by code of its own, from types that only an opened part has. One solid needs one drawing.

Migration: draw an opened body with

```rust
let filled = import.filled_to_draw(index, dec)?;
let mesh = preview_body(&filled.model, filled.body, options, dec)?;
```

and add `.named(&filled)` where the names of the file are needed. A caller of `preview_step` opens the file first.

`preview_mesh_body`, which drew exact bodies only, is gone too. `preview_body` takes the same arguments in its place. A body that the old call refused whole because one face could not be drawn is now drawn without that face, which `PreviewMesh::omitted` names with the reason: look there before a drawing is taken for a whole one.
