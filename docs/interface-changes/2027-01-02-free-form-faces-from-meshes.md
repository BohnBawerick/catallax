## 2027-01-02: spline faces for the free-form areas of a mesh

Pieces: catallax-shapes (binary64), catallax-app (scene), 8 (import), SolidDraft's scene import

Change: `solid_from_mesh` gives areas that no plane, cylinder, cone, sphere or torus fits spline faces that share their edges. `FitOptions` has a new field, `free_form`, which is on by default. `FittedSurface` has a new variant, `FreeForm(Arc<FreeFormSurface>)`, whose `kind()` is `"spline"`, and is no longer `Copy`. `FreeFormSurface` gives its `knots()`, `controls()` and `spans()`; it is cubic both ways and not rational. `deviation_mm` is measured both ways now, and along every edge, so it can be larger than before for the same solid. Where the simple faces alone make a solid that says more than half of the mesh, spline faces only add to it and the result lies no farther from the mesh. A fit may spend 1,000 work units for each triangle beside the 20 million, unless the caller holds an allowance. `catallax_shapes::binary64` has two new types for it: `Heights`, a bicubic height over a plane, and `Cells`, the rows with which a fit finds one.

Why: a scanned or sculpted part came back as flat facets, so nobody could pick a face of it or round an edge.

Migration: a caller that builds `FitOptions` field by field adds `free_form`. One that matches `FittedSurface` handles `FreeForm`. One that copied a `FittedSurface` clones it. `free_form: false` gives an answer without spline faces.

### Calling it from SolidDraft

1. Call `solid_from_mesh` as before, with a deadline on the decider for Cancel. The result comes back within about a second of it.
2. Tell the user how each area was fitted. `faces` has one entry for each face: `surface.kind()` is `plane`, `cylinder`, `cone`, `sphere`, `torus` or `spline`, `triangles` are the mesh triangles it replaces, `deviation_mm` is how far it is from them, and `facet` marks one flat facet of an area that stayed flat. `unfitted` lists those areas with the reason.
3. A solid with spline faces has `takes_features` false: it is a solid within a tolerance. Keep `file` with the document, open it with `open_step` and pass the opened part in `OpenedFiles` to `evaluate_outcome_with_opened`. An `import_step` step with the same file then takes cuts, holes and rounds, as for any opened STEP file.
4. Offer a larger tolerance when a scan stays flat. It has to be well above the roughness of the scan's skin. [The measurements](../evidence/p7-mesh-free-form.md) give examples.
