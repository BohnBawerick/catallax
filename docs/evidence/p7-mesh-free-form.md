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
8. **Checks.** The distance between a face and the mesh is measured both ways, in each span of the face. A point of the mesh can be near the side of a bulge whose top is far from the mesh. From the farthest places the search goes on uphill, so the stated distance is not just that of the points picked. Every edge is followed along the way it is written too. No edges of a face may cross, and the STEP file goes through the ordinary importer. It takes no gap over 0.01 mm. The opened solid is then weighed. One that does not weigh what the mesh does, or whose inside is not sure, is not handed out. A piece that fails is cut in two, up to six times. After that the piece alone stays flat, and the reason is given.

Where the simple faces alone make a solid that says more than half of the mesh, spline faces may only add to it. They take no simple face from it and lie within half of the tolerance. The mesh is off the real part by up to about as much, so both together stay within what was asked for. A single triangle that was read as a plane and runs on smoothly into the area does not count as a simple face. So a small sculpted bump on a drilled plate, drawn at 0.01 mm and fitted at 0.05 mm, becomes four spline faces within 0.017 mm.

A mesh that cannot become a solid is given up early: when an area would take more than 100 pieces, when more than 40 % of many faces fail at once, or after 12 rounds. None of some 150 meshes that became solids came near these limits. They took at most 8 rounds and 32 spline faces, and at most 35 % failed at once.

## Parts with a known shape

Each part was built from a recipe, meshed at 0.01 mm and fitted at 0.05 mm. "Noise" moves each vertex by up to 0.005 mm along each axis. "Off" is the largest distance of the vertices of a mesh five times as fine from the fitted faces. Times are from the shared build station with four parts at once.

| Part | Triangles | Noise | Simple faces | Spline faces | Off (mm) | Volume (mm³) | True volume (mm³) | Time (s) |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Mouse shell | 25,734 | no | 1 | 4 | 0.021 | 143,153.4 | 143,154.2 | 5 |
| | | yes | 1 | 4 | 0.020 | 143,153.7 | | 8 |
| Grip | 30,824 | no | 1 | 4 | 0.038 | 98,192.4 | 98,195.1 | 7 |
| | | yes | 1 | 4 | 0.024 | 98,194.2 | | 12 |
| Bottle | 48,324 | no | 2 | 4 | 0.027 | 714,353.3 | 714,355.4 | 11 |
| | | yes | 2 | 6 | 0.033 | 714,352.2 | | 23 |
| Three-way joint | 48,926 | no | 2 | 8 | 0.016 | 147,519.7 | 147,520.5 | 9 |
| | | yes | 1 | 8 | 0.027 | 147,519.6 | | 16 |
| Saddle | 26,934 | no | 1 | 4 | 0.027 | 133,407.6 | 133,409.3 | 6 |
| | | yes | 1 | 4 | 0.035 | 133,407.6 | | 9 |
| Cast bracket | 39,536 | no | 11 | 5 | 0.022 | 300,112.8 | 300,114.0 | 10 |
| | | yes | 10 | 5 | 0.035 | 300,113.3 | | 13 |

The bracket is the joint on a flat plate with a drilled round boss. Its plate, boss and bore come back as eight planes and two cylinders. Without noise the joint and the bracket each have one small sphere in their skin that fits there by chance.

All twelve solids took a through hole. All but the mouse shells, where it was not tried, also took a 1 or 2 mm round at its mouth. All but the grips, where it was not tried, were cut in half.

A 1 or 2 mm round along the whole rim of the foot crosses the smooth edges that end there. It was tried on all but the brackets and built on six of ten. Both bottles, the noisy mouse shell and the joint without noise refuse it and name the place.

OpenCASCADE 8.0.1.1 read all twelve files as one valid closed solid each (`BRepCheck_Analyzer`) that does not run through itself, with the volumes above to 0.1 mm³.

The mouse shell with 185,554 triangles took 23 s on the station and came within 0.010 mm with 4 spline faces. Asked to stop after 1, 5 and 20 s, the call came back within 0.7 s.

## Parts as other programs mesh them

110 meshes of parts with a known shape were fitted at 0.05 mm: turned, extruded, lofted and sculpted ones, drawn finely and coarsely, with noise and without, by OpenCASCADE and by simple scripts. 99 became solids with no flat facet left. 3 more became solids with some areas flat, 7 stayed flat and one was refused because its mesh crosses itself. OpenCASCADE found all 102 solids valid and none that runs through itself, and no point of a solid was more than 0.05 mm from its mesh.

For 213 solids, these, the recipe parts above, most of the machined ones below and 34 fits of four asteroids at 0.7 to 3 mm, the stated distance was compared with one measured apart from the fit: OpenCASCADE laid up to 150,000 points on each and their distance from the mesh was taken. None was farther than stated and none past its tolerance.

The seven that stayed flat are four meshes of a knotted tube, a coarse ellipsoid, and a noisy spoon and superellipsoid. Their free-form faces do not come to fit together, or would be more than 2,000 with the flat rest. On the knots and the ellipsoid the triangles lie nearly the whole tolerance off the surface they were drawn from.

Of 84 meshes of machined parts from public STEP files, 81 give the file they gave before there were spline faces, byte for byte. Of the other three:

- One that was flat throughout has five cylinders and nine planes.
- One keeps its simple faces. Two more cylinders and four spline faces take the place of 340 flat facets, 0.006 mm from the mesh where it was 0.005 before.
- One has the same faces, but an edge no longer runs 0.19 mm past its corner and back.

Reading all 84 takes 51.1 s on one thread where it took 50.0 s. Meshes that stay flat cost more, up to 1.8 times as long.

## Measured and sculpted meshes

These come from public collections. They are not in the repository. Each was scaled to 100 mm. There is no true shape to compare with, so the table gives the largest distance from the mesh.

| Mesh | Triangles | Result at 1 mm | Result at 2 mm |
| --- | ---: | --- | --- |
| Asteroid Geographos | 16,380 | 9 spline faces, 0.78 mm, volume +0.13 % | 11, 0.80 mm, +0.12 % |
| Asteroid Toutatis | 12,796 | 10, 0.83 mm, +0.14 % | 8, 1.15 mm, +0.14 % |
| Asteroid Kleopatra | 4,092 | 12, 0.80 mm, +1.6 % | 8, 1.12 mm, +0.36 % |
| Asteroid Mithra | 5,996 | flat | 8, 1.85 mm, +0.40 % |
| Asteroids Golevka, 1996 HW1 | 2,780 and 4,092 | flat | flat |
| Asteroid Bennu | 49,152 | flat after 19 s | flat after 17 s |
| Asteroid Eros, one half | 104,334 | flat after 26 s | flat after 25 s |
| Asteroid Itokawa, one half | 100,230 | refused: the mesh crosses itself | the same |
| Spot, a sculpted cow | 5,856 | flat | flat |

The seven solids each took a cut and a hole, and OpenCASCADE read all seven files as valid. At 0.5 mm none of these meshes became one.

Three more meshes could not be fitted at all. A sculpted ogre and the meteorite Block Island have open edges, and the asteroid Vesta has 398,174 triangles.

Sources: the asteroids are from [NASA 3D Resources](https://github.com/nasa/NASA-3D-Resources), "free and without copyright". Spot and the ogre are by Keenan Crane, [CC0](https://www.cs.cmu.edu/~kmcrane/Projects/ModelRepository/).

## Limits

- A small bump on a part of simple faces can stay flat. Four of eleven did: on one, drawn at 0.02 mm, the smooth faces did not come to fit together, one had too few triangles, and on two a smooth face would have taken less than 1 mm² from the simple ones.
- A mesh whose skin is rough at the size of its own triangles stays flat, unless the tolerance is well above that roughness. Golevka, 1996 HW1 and Spot stayed flat at 2 mm.
- The tolerance has to be above half the chord error of the mesh, and comes out with few faces only well above it. A turned part drawn at 0.05 mm stayed flat at 0.05 mm and became nine faces at 0.1 mm.
- What stays flat beside a smooth face keeps the mesh's own straight edges. Many such spots can still add up to more than the 2,000 faces a fitted solid may have, and then all of it stays flat.
- The faces do not meet quite smoothly. OpenCASCADE compared their normals along every smooth edge. In the twelve parts of known shape the median turn is at most 0.03 degrees. The largest is 0.5, but for one place of 5 degrees in the noisy bracket. In the seven solids from scans the median is 0.2 to 0.4 degrees and 1 point in 20 turns by more than 3 to 14. Single places turn by 17 to 58 degrees, so a scan can show a crease there.
- A mesh that stays flat takes longer than it did without spline faces. An armadillo scan of 99,976 triangles took 5.9 s instead of 2.8 at 2 mm and 14.6 s instead of 3.6 at 1 mm.
- Where knots go depends on small differences, so the number of faces changes with the last digits of a mesh.
- A mesh of more than 200,000 triangles is refused by the mesh reader.

To run a part again: `cargo run --release -p catallax-app --example mesh_to_solid`. The head of the file has the arguments. The tests are in [`free_form_solids.rs`](../../crates/catallax-app/tests/free_form_solids.rs).
