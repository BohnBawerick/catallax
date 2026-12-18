## 2026-12-18: mesh Booleans across shared planes

Pieces: 8 (the import crate's mesh module); the feature crate's tests

Change: `mesh_boolean` builds when triangles of the two meshes overlap in one plane, instead of refusing with `mesh-boolean.coplanar`. That refusal code is retired. Coincident faces are kept once or dropped by orientation ([RECIPE.md section 4.21](../RECIPE.md#421-mesh-booleans)). `mesh-boolean.non-manifold` and `mesh-boolean.internal` keep their meanings.

Why: ROADMAP 6.13 asks for mesh Booleans on general input ([evidence](../evidence/p6-mesh-booleans.md)).

Migration: None for recipes. A caller that matched `mesh-boolean.coplanar` now gets a result. Every mesh Boolean that built before builds the same mesh with the same work.
