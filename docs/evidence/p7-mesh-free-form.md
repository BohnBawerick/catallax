# Free-form faces from meshes

[The interface note](../interface-changes/2027-01-02-free-form-faces-from-meshes.md) describes the calls. This page is about the last stage of [turning a mesh into a solid](p7-scene-solids.md): the areas that no plane, cylinder, cone, sphere or torus fits become spline faces that share their edges. The code is in `crates/catallax-import/src/mesh/fit`: `pieces.rs`, `patch.rs` and `seams.rs`.

## Method

1. **Simple faces first.** The mesh is read for planes, cylinders, cones, spheres and tori as it is without spline faces. What they hold to the last digit stays. Only what they leave flat goes on.
2. **Areas.** In a mesh that bends freely, some simple faces hold a few rows of triangles by chance: any two rings of a vase lie on a cone. Those go back to the area. What gives them away is that they are only a few rows deep where the mesh runs on smoothly, or that their misses run on from corner to corner, which noise does not. Sharp edges and the faces that stay bound the areas. A crease of a few degrees counts as sharp when it turns much more than the mesh about it and is long.
3. **Noise.** If the vertices are usually off by more than a tenth of the tolerance, their noise is taken out first (Taubin, 1995) without moving any by more than 35 % of it. The result is still measured against the mesh as it came.
4. **Pieces.** A simple surface that holds a whole area takes it. Otherwise the area is cut by the way its normals point (Cohen-Steiner, Alliez and Desbrun, 2004), until every piece faces one plane and covers no place of it twice. Each piece is then a height over its plane. Such a face cannot fold.
5. **First fit.** Each piece gets one bicubic spline by least squares with a small weight on bending (Eilers and Marx, 1996). It reaches a little past its borders. Knots are added only where the error asks for them, down to the mesh's own noise. Where the mesh is so coarse that its triangles lie most of the tolerance inside the surface through its corners, the face runs halfway between the two.
6. **Edges.** The first fits say where the edges are. A sharp edge is where two faces cross. A smooth one is a calm line halfway between them. Where neither is clear, the mesh's own line serves.
7. **Second fit.** Every face is fitted again through its edges, and along the smooth ones with the normal that both sides share. What the edges ask for fades out over a few triangles (Shepard's method with slopes; Franke and Nielson, 1980).
8. **Checks.** Every face is measured against the mesh in each of its spans, no edges of a face may cross, and the STEP file goes through the ordinary importer. It takes no gap over 0.01 mm. The opened solid is then weighed. One that does not weigh what the mesh does, or whose inside is not sure, is not handed out. A piece that fails is cut in two, up to six times. After that the piece alone stays flat, and the reason is given.

A part that simple faces say nearly all of keeps them: spline faces may add to that solid and take no simple face from it.

## Parts with a known shape

Each part was built from a recipe, meshed at 0.01 mm and fitted at 0.05 mm. "Noise" moves each vertex by up to 0.005 mm along each axis. "Off" is the largest distance of the vertices of a mesh five times as fine from the fitted faces. Times are from the shared build station with six parts at once.

| Part | Triangles | Noise | Simple faces | Spline faces | Off (mm) | Volume (mm³) | True volume (mm³) | Time (s) |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Mouse shell | 25,734 | no | 1 | 4 | 0.031 | 143,153.2 | 143,154.2 | 9 |
| | | yes | 1 | 4 | 0.026 | 143,153.5 | | 8 |
| Grip | 30,824 | no | 1 | 5 | 0.039 | 98,194.4 | 98,195.2 | 11 |
| | | yes | 1 | 5 | 0.033 | 98,194.2 | | 11 |
| Bottle | 48,324 | no | 2 | 6 | 0.037 | 714,353.7 | 714,355.4 | 20 |
| | | yes | 2 | 4 | 0.037 | 714,351.2 | | 14 |
| Three-way joint | 48,926 | no | 1 | 9 | 0.033 | 147,520.0 | 147,520.5 | 18 |
| | | yes | 1 | 8 | 0.039 | 147,519.7 | | 15 |
| Saddle | 26,934 | no | 2 | 8 | 0.041 | 133,408.6 | 133,409.3 | 10 |
| | | yes | 1 | 5 | 0.037 | 133,408.2 | | 11 |
| Cast bracket | 39,536 | no | 12 | 6 | 0.036 | 300,117.0 | 300,114.0 | 21 |
| | | yes | 11 | 4 | 0.033 | 300,112.0 | | 12 |

The bracket is the joint on a flat plate with a drilled round boss. Its plate, boss and bore come back as eight planes and two cylinders. One or two small spheres are chance fits in its skin. So is one torus of the saddle.

All twelve solids took a through hole. All but the mouse shells, where it was not tried, also took a 1 or 2 mm round at its mouth. All but the grips, where it was not tried, were cut in half. The hole in the grip and in the joint came within 1 mm³ of the same hole in the true part.

A 1 or 2 mm round along the whole rim of the foot crosses the smooth edges that end there. It was tried on all but the brackets and built on seven of ten. Both joints and the noisy saddle refuse it and name the place.

OpenCASCADE 8.0.1.1 read all twelve files as one valid closed solid each (`BRepCheck_Analyzer`), with the volumes above to 0.1 mm³.

The mouse shell with 193,060 triangles took 39 s alone on the station and came within 0.018 mm with 4 spline faces. Asked to stop after 1 to 20 s, the call came back within 1.1 s.

## Measured and sculpted meshes

These come from public collections. They are not in the repository. Each was scaled to 100 mm. There is no true shape to compare with, so the table gives the largest distance from the mesh.

| Mesh | Triangles | Result at 1 mm | Result at 2 mm |
| --- | ---: | --- | --- |
| Asteroid Geographos | 16,380 | 8 spline faces, 0.77 mm, volume +0.13 % | 9, 0.99 mm, +0.15 % |
| Asteroid Toutatis | 12,796 | 16, 0.97 mm, +0.13 % | 8, 1.31 mm, +0.16 % |
| Asteroid Kleopatra | 4,092 | 29, 0.95 mm, +1.6 % | 8, 1.80 mm, +0.25 % |
| Asteroids Mithra, Golevka, 1996 HW1 | 2,780 to 5,996 | flat | flat |
| Asteroid Bennu | 49,152 | flat, out of work after 120 s | flat, out of work after 82 s |
| Asteroid Eros, one half | 104,334 | flat, out of work after 136 s | not tried |
| Asteroid Itokawa, one half | 100,230 | refused: the mesh crosses itself | not tried |
| Spot, a sculpted cow | 5,856 | flat | flat |

The three that became solids took a cut and a hole, and OpenCASCADE read all six files as valid. At 0.5 mm only Geographos became one, with 25 spline faces, and at 0.3 mm none of the seven tried did.

Three more meshes could not be fitted at all. A sculpted ogre and the meteorite Block Island have open edges, and the asteroid Vesta has 398,174 triangles.

Sources: the asteroids are from [NASA 3D Resources](https://github.com/nasa/NASA-3D-Resources), "free and without copyright". Spot and the ogre are by Keenan Crane, [CC0](https://www.cs.cmu.edu/~kmcrane/Projects/ModelRepository/).

## Limits

- A mesh whose skin is rough at the size of its own triangles stays flat, unless the tolerance is well above that roughness. Mithra, Golevka, 1996 HW1 and Spot stayed flat at 2 mm.
- The tolerance has to be above half the chord error of the mesh, and comes out with few faces only well above it. A turned part drawn at 0.05 mm stayed flat at 0.05 mm and became nine faces at 0.1 mm.
- What stays flat beside a smooth face keeps the mesh's own straight edges. Many such spots can still add up to more than the 2,000 faces a fitted solid may have, and then all of it stays flat.
- The faces do not meet quite smoothly. OpenCASCADE compared their normals at 201 points of every smooth edge. In the twelve parts of known shape the median turn is at most 0.03 degrees and the largest 1.1. In the six solids from scans the median is 0.5 to 0.9 degrees and 1 point in 20 turns by more than 3 to 7. Single places turn by 15 to 87 degrees, so a scan can show a crease there.
- Where knots go depends on small differences, so the number of faces changes with the last digits of a mesh.
- A mesh of more than 200,000 triangles is refused by the mesh reader.

To run a part again: `cargo run --release -p catallax-app --example mesh_to_solid`. The head of the file has the arguments. The tests are in [`free_form_solids.rs`](../../crates/catallax-app/tests/free_form_solids.rs).
