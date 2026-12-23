# Scene meshes to solids (roadmap 7.10)

[The interface note](../interface-changes/2026-12-23-scene-solids.md) describes the calls. This page records how the fit works and what was checked.

## How a mesh becomes a solid

1. The existing mesh reader proves the mesh closed, consistently oriented and free of crossings.
2. Coplanar neighbours join into flat pieces. Curved surfaces grow over the pieces from small patches. A triangle joins a face only while its corners lie within the vertex limit and a grid of 45 points on it lies within the tolerance. The vertex limit starts at binary32 accuracy; a mesh that mostly fails there is read again at half the tolerance.
3. A part that is turned in its file is fitted square to its own faces, and the turn goes into the import pose, which the recipe applies exactly.
4. Directions, axes, radii and offsets settle on shared or round values where the vertices allow it, and rounds move to touch the faces they round into.
5. Each edge is the curve where its two surfaces meet beside the mesh's own edge. Curves with no closed form are traced to 1e-6 mm.
6. The result is written as STEP and opened by the ordinary importer. Fitted faces get no shortcut past its checks.

A curved face that does not meet its neighbours goes back to flat facets with that reason. More than 2,000 facets, or 500 failed starts inside smooth areas, keep the whole mesh flat.

## Checked parts

Each part was built from a recipe, meshed at 0.01 mm, rounded to binary32 and fitted at the default 0.05 mm. OpenCASCADE 8.0.1.1 (`cadquery-ocp`) read the STEP files with its normal transfer, and `BRepCheck_Analyzer` found every one valid. "Features" says whether a recipe can build on the solid.

| Part | Triangles | Faces | Largest deviation (mm) | Volume, OpenCASCADE (mm³) | Volume of the source part (mm³) | Features |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| Block, all edges rounded 3 mm | 19,288 | 26 | 0.0132 | 23,340.849375 | 23,340.849375 | yes |
| Block with a bore | 1,040 | 7 | 0.0007 | 21,738.053289 | 21,738.053289 | yes |
| Frustum | 7,604 | 3 | 0.0008 | 1,960.353816 | 1,960.353816 | yes |
| Cone | 12,506 | 2 | 0.0007 | 1,256.637061 | 1,256.637061 | yes |
| Domed cylinder | 34,458 | 3 | 0.0015 | 8,377.580410 | 8,377.580410 | yes |
| Cylinder with a rounded rim | 12,100 | 4 | 0.0034 | 3,980.499822 | 3,980.499822 | yes |
| Cylinder with a spherical cavity | 18,164 | 4 | 0.0018 | 672.300828 | 672.300828 (214π) | no |
| Cylinder with a boss on its side | 27,080 | 5 | 0.0062 | 13,581.945244 | not compared | no |

The tests are in [`scene_solids.rs`](../../crates/catallax-app/tests/scene_solids.rs). They also round and cut a fitted part, fit a mesh with 4 µm of noise, and refuse open and crossing meshes. An ellipsoid of 65,024 triangles stays flat after 6.5 s on the shared build station.

## Limits

- Only the five analytic families fit. Free-form areas stay flat; organic fitting is outside this step.
- A solid with a cavity or a traced edge opens and measures but takes no recipe features, because the exact importer refuses both.
- The deviation is measured at points, not proved over the whole surface.
- The `BrepArray` cases are generated: a drum with a seam and a box with a spline face. No `BrepArray` written by another program was tested.
