# Exports of opened parts

- `mesh_body`, `mesh_body_reusing`, `mesh_body_cached`, the face level plan and every preview join neighbouring corners that are one corner in 32 bit numbers, and leave no triangle without area in such numbers. The bounds of a `Mesh` hold what that moved. A face that was touched has no `max_aspect_ratio` and no `max_angular_deviation`. Where the joining would open the mesh or press a thin plate flat, the mesh is left as it is.
- `catallax_iges::tolerant::Face::loops` lists `Use`s instead of pairs of a number and a direction. A `Use` on a surface that is not flat has a `Path`: where the edge runs in the parameters of the surface as IGES has them.
- An IGES file of an opened part has the faces, seams and edges of its STEP file. A whole ball is three faces, and a ring has its seams. The face of a cone that goes up to its tip stays as the part has it. The number of faces in the report can therefore be higher than in the part.

- An edge that lies beside its face, as in a file of few digits, has a path of few pieces in STEP and IGES. At a loose corner a seam's path ends where a straight path beside it does, so that the boundary is closed in the parameters.

Why: a 12 digit file ends an arc 1e-12 mm past a quarter turn. The mesh had two corners there, and an STL of the part was refused. IGES faces had no paths, so a reader found them itself and took the wrong side of a seam or a pole. A whole ball had no boundary to write.

Migration: a caller of `catallax_iges::tolerant::write` gives each use its path, or none on a plane. A caller that needs the sampled corners as they are has no way to ask for them: ask for a finer chord.
