## 2026-12-25: each face of an imported mesh has a name, and a tolerant part opens in a pose

Pieces: 1 (recipe), 8 (import), features, catallax-app (scene), SolidDraft

Change, names: `import_mesh` gives each planar face its own origin, `{"imported": {"key": "t42"}}`, after the face's first triangle in the file, counted from 0. Before, every face had the one origin `mesh`. Mesh Booleans, decimation and every later step keep these names. Where a mesh step makes a face into several that share an edge or lie in different planes, the name ends and the pieces get keys such as `t44.45` (RECIPE.md section 4.21). A saved reference to the ended name refuses. `ClosedMesh::planar_faces` gives the same faces, triangles and keys without building a body, and `MeshSolid::faces` is filled for a flat solid too, with `facet` set where fitting was asked for.

Change, pose: `tolerant::opened::open_step_placed` is `open_step` with a `Pose` in millimetres. The file's points and directions are moved, exactly, before any body is read, so drawing, mass, measuring, direct edits and STEP export all have the placed body. `saved_controls` keeps the pose and `opened::reopen` applies it. `open_step` and an identity pose give the bytes they gave before.

Why: with one name for every face, a colour, a sketch or a fillet could not stay on one face of a flat part. A part that opens within a tolerance had to be put in place by its caller, which left stored edits and exports in another frame.

Migration: a saved reference with the role `mesh` still chooses every face of the import, also inside the name of a copy, a wall, an edge or a corner. Code that compared a face's origin with `Role::Mesh` must ask `Origin::names` or `OriginPattern::matches`, because no face carries that role now. After a decimation, neighbours from different imported faces that end in one plane stay two faces. `ToleranceRecord` gains the optional field `pose`; records without it read as before.

Limit: a shift or a quarter turn keeps each body's tier. A turn off the axes can cost a body its checked tier, because the exact and numerical proofs take more work, or refuse, on faces that do not lie along the axes, as they do for a file written that way. Such a body opens as `TolerantSolid`, with the same shape and measured tolerances. For a body the exact importer takes, use `import_step` with its `pose`, which places the body after the proof.

This corrects two points of [the scene solids fragment](2026-12-23-scene-solids.md). In point 4, open a solid whose `takes_features` is false with `open_step_placed(&solid.file, &solid.sha256, &step, options, &solid.pose, dec)`: what it shows needs no placing afterwards. In point 5, `FittedFace::triangles` and `key` move colours to the faces of a flat solid too.

New refusal: `import.file-pose`, with a pose other than the identity, where a file places a part by a transformation operator, uses a two-dimensional placement in space, or has a point or direction of fewer than three numbers whose representation does not say its dimension. A short point or direction that a body reaches is filled up with zeros, as the readers do, and moved.
