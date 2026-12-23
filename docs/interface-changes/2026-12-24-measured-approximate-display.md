## 2026-12-24: approximate bodies are drawn within the chord target or refused

Pieces: 8 and mesh display
Change: `preview_tolerant_body` and `preview_numerical_body` no longer fall back to a sampled grid of 16, 8, 4, 2 or 1 steps a face. Every pass measures its triangles against its chord target and checks that they cover each face once. Limits that do not reach the target select 4, 16 or 64 times it. `preview_tolerant_body` leaves out a face it cannot cover once and logs why; `preview_numerical_body` refuses with `mesh.tolerant-preview-unresolved` or `mesh.import-preview-unresolved` and names the face. A face whose sense flag contradicts its boundary is turned to face as its neighbours do. `tolerant::native::DisplaySurface` gains `align_parameters`. `describe_numerical_body` reads elliptic edges.
Why: one face that failed the detailed pass sent the whole body to the grid, which measured nothing. Curved faces were drawn at up to eleven times their area, and round ones up to 2.5% light in volume.
Migration: none in signatures. Meshes of approximate bodies change; meshes of exact bodies do not. A body can now carry more triangles than the grid gave it.
