## 2026-12-23: checked solids from scene meshes and USD BrepArray data

Pieces: catallax-app (scene), 8 (import), SolidDraft's scene import

Change: `catallax_app::scene` is new. `solid_from_mesh(mesh, fit, dec)` turns a closed mesh into a checked solid and, with `fit`, replaces its triangles with planes, cylinders, cones, spheres and tori within a stated tolerance. `solids_from_brep_array(array, millimetres_per_unit, dec)` turns the arrays of a USD `BrepArray` prim into checked solids. The work is in `catallax_import::mesh::fit` and `catallax_import::brep_array`.

Why: roadmap step 7.10. An imported mesh had only flat faces, so a bore could not be measured as a cylinder or an edge rounded.

Limits: every call stops at the decider's deadline. Fitting, the solid checks and the question whether features can follow share 20 million work units, unless the caller holds an allowance of its own. Reading the mesh is bounded by the reader's triangle limit and the deadline, and counts only against an allowance the caller holds: proving an ordinary scene mesh sound can take more than all the rest. When fitting runs out, the mesh comes back flat with the reason. When only the last question runs out, the fitted solid comes back with `takes_features` false.

Migration: none. `import_mesh`, `import_step` and every existing answer are unchanged.

### Calling it from SolidDraft

The kernel reads no scene files. Pass each part's arrays in the part's own frame and keep its placement in the assembly.

For a mesh:

1. Fill `SceneMesh` with the positions, the triangles and `millimetres_per_unit` (1000 for glTF, `metersPerUnit` x 1000 for USD). Repeated vertices at one position join by themselves; nothing joins by distance.
2. Call `solid_from_mesh` with `Some(&FitOptions::default())`. The tolerance is 0.05 mm and holds both ways: over the whole triangle, not only its corners, and along the solid's edges between the mesh's vertices. A coarse mesh needs a larger one: a cylinder or a cone's rim of radius `r` drawn with `n` sides needs `r (1 - cos(180°/n))`. Pass `None` for the exact flat solid.
3. Save `file` with the document, add `import(name)` as a recipe step and pass `file` in `ImportFiles` under `sha256`. `import` picks `import_step` or `import_mesh` and carries the pose.
4. When `takes_features` is false, do not add the step: the exact importer refuses it. Open `file` with `open_step` instead, as for a STEP file, for display, measurement and direct edits, and place what it shows with `pose`: a part turned in its file is written square to its own faces, and only the import step applies the turn by itself. This happens for a solid with a cavity, for one with an edge that has no closed form, such as a boss on the side of a cylinder, and when the importer did not answer within the deadline and allowance.
5. Show `unfitted`, `deviation_mm` and `empty_triangles`. Each `Unfitted::reason` is a phrase for the user. `FittedFace::triangles` indexes the caller's triangles, so per-triangle materials can move to faces through `FittedFace::key`.

A mesh that bounds no solid is refused with the mesh reader's code and the place of the fault. Nothing is closed or repaired.

For a `BrepArray`:

1. Copy the prim's attributes into `BrepArray`; each field names its attribute. `brep:curveUv` is not needed. Tokens become `SurfaceKind`, `CurveKind` and booleans.
2. `solids_from_brep_array` gives one answer per boundary representation in the prim. A refused one does not stop the others. `BrepSolid::faces` pairs each imported face key with its index in the prim.
3. Import `step` as in points 3 and 4 above. `skipped` names what was left out: loose edges, and the faces that bound no solid by their index in the prim. Solid regions that touch open with `takes_features` false. A `BrepArray` needs no pose.

### New refusal codes

| Code | Meaning |
| --- | --- |
| `scene.mesh` | The mesh arrays make no mesh. |
| `mesh-fit.tolerance` | The tolerance is not a positive length. |
| `mesh-fit.no-curved-face`, `mesh-fit.free-form`, `mesh-fit.not-solid` | From `fit_solid` only. `solid_from_mesh` answers with the flat solid and lists the reason. |
| `brep-array.units`, `brep-array.size`, `brep-array.index`, `brep-array.order`, `brep-array.knots`, `brep-array.number`, `brep-array.face-uses` | The arrays do not fit together; the whole prim is refused. |
| `brep-array.no-solid`, `brep-array.sheet`, `brep-array.shell`, `brep-array.loops`, `brep-array.not-solid` | One boundary representation is not a solid. |
| `brep-array.inside-out` | Its faces do not all face away from the material, or that could not be shown. Nothing is turned round. |
| `brep-array.overlap` | Two of its solids share material. |
| `numbers.deadline`, `numbers.operation-budget` | The deadline or the allowance ended before a mesh was read or a `BrepArray` was checked. |

Admission takes no solid whose faces and edges miss each other by more than 0.01 mm, the import cap.
