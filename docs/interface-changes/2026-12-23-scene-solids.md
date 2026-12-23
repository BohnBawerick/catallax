## 2026-12-23: checked solids from scene meshes and USD BrepArray data

Pieces: catallax-app (scene), 8 (import), SolidDraft's scene import

Change: `catallax_app::scene` is new. `solid_from_mesh(mesh, fit, dec)` turns a closed mesh into a checked solid and, with `fit`, replaces its triangles with planes, cylinders, cones, spheres and tori within a stated tolerance. `solids_from_brep_array(array, millimetres_per_unit, dec)` turns the arrays of a USD `BrepArray` prim into checked solids. The work is in `catallax_import::mesh::fit` and `catallax_import::brep_array`.

Why: roadmap step 7.10. An imported mesh had only flat faces, so a bore could not be measured as a cylinder or an edge rounded.

Migration: none. `import_mesh`, `import_step` and every existing answer are unchanged.

### Calling it from SolidDraft

The kernel reads no scene files. Pass each part's arrays in the part's own frame and keep its placement in the assembly.

For a mesh:

1. Fill `SceneMesh` with the positions, the triangles and `millimetres_per_unit` (1000 for glTF, `metersPerUnit` x 1000 for USD). Repeated vertices at one position join by themselves; nothing joins by distance.
2. Call `solid_from_mesh` with `Some(&FitOptions::default())`. The tolerance is 0.05 mm and covers the whole triangle, not only its corners, so a coarse mesh needs a larger one: a cylinder of radius `r` drawn with `n` sides needs `r (1 - cos(180°/n))`. Pass `None` for the exact flat solid.
3. Save `file` with the document, add `import(name)` as a recipe step and pass `file` in `ImportFiles` under `sha256`. `import` picks `import_step` or `import_mesh` and carries the pose.
4. When `takes_features` is false, do not add the step: the exact importer refuses it. Open `file` with `open_step` instead, as for a STEP file, for display, measurement and direct edits. This happens for a solid with a cavity and for one with an edge that has no closed form, such as a boss on the side of a cylinder.
5. Show `unfitted`, `deviation_mm` and `empty_triangles`. Each `Unfitted::reason` is a phrase for the user. `FittedFace::triangles` indexes the caller's triangles, so per-triangle materials can move to faces through `FittedFace::key`.

A mesh that bounds no solid is refused with the mesh reader's code and the place of the fault. Nothing is closed or repaired.

For a `BrepArray`:

1. Copy the prim's attributes into `BrepArray`; each field names its attribute. `brep:curveUv` is not needed. Tokens become `SurfaceKind`, `CurveKind` and booleans.
2. `solids_from_brep_array` gives one answer per boundary representation in the prim. A refused one does not stop the others. `BrepSolid::faces` pairs each imported face key with its index in the prim.
3. Import `step` as in points 3 and 4 above. `skipped` names what was left out.

### New refusal codes

| Code | Meaning |
| --- | --- |
| `scene.mesh` | The mesh arrays make no mesh. |
| `mesh-fit.tolerance` | The tolerance is not a positive length. |
| `mesh-fit.no-curved-face`, `mesh-fit.free-form`, `mesh-fit.not-solid` | From `fit_solid` only. `solid_from_mesh` answers with the flat solid and lists the reason. |
| `brep-array.units`, `brep-array.size`, `brep-array.index`, `brep-array.order`, `brep-array.knots`, `brep-array.number` | The arrays do not fit together; the whole prim is refused. |
| `brep-array.no-solid`, `brep-array.sheet`, `brep-array.shell`, `brep-array.loops`, `brep-array.not-solid` | One boundary representation is not a solid. |

Admission takes no solid whose faces and edges miss each other by more than 0.01 mm, the import cap.
