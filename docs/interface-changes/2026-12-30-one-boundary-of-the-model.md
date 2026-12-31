## 2026-12-30: one reading of a body's boundary, and of its holes

Pieces: 6 (measurement), 7 (mesh), 8 (STEP import), callers of feature recognition

Change: `catallax_mesh::skin::skin_body(model, body, dec)` and `catallax_app::recognition::recognise(model, body, dec)` take any body of the model, exact or within a tolerance, and a `&mut Decider`. They answer by the model's faces. Positions in a `Skin` are the body's own, without an origin to add. `OpenedStep::solid(index, dec)` is public and gives a body of an opened file as a body of the model. `skin_numerical_body`, `skin_tolerant_body`, `TolerantSkin`, `recognise_numerical` and `recognise_tolerant` are gone, and `Recognised`, `Skin` and `SkinFace` have no type parameter.

Why: the boundary of an opened part was read by code of its own, from types that only an opened part has.

Migration:

```rust
let solid = opened.solid(index, dec)?;
let found = recognise(&solid.model, solid.body, dec)?;
```

`Filled::faces` has the file's name of each face.
