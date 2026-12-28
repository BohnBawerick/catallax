## 2026-12-28: display and mass of a placed part

Pieces: display mesh (`catallax_mesh`), measurement (`catallax_measure`), numbers (`catallax_numbers`), Booleans (`catallax_boolean`), features (`catallax_features`)

Change: three new methods carry an answer to where a part was placed.

- `Mesh::moved(model, source, copy, map, dec)` and `PreviewMesh::moved` with the same arguments give the mesh of `copy` from the mesh of `source`. `map` is the isometry that took one to the other, and a mirror is allowed. Each chord error grows by the rounding of the new coordinates. The answer is `None` where the bodies do not match face by face. `Mesh::moved` also answers `None` where rounding would leave a triangle of a curved face flat or turned over. Triangles of flat faces and of previews are not looked at, so one that is thinner than rounding can come out flat or turned over.
- `MassProperties::moved(map, dec)` keeps volume and area, moves the centre and turns the inertia tensor.

`mesh_body`, `preview_mesh_body`, `mass_properties`, `volume_area_centroid`, `volume`, `area`, `centroid` and `inertia` use the same step for a body that `transformed_body` turned: they work on the body it was made from and move the answer. The answer has the accuracy that was asked. `Integer` has two new methods, `cofactors` and `divided_by_factor`. `catallax_boolean::edge_bounds` gives a box round an edge, and `HoleTool::all_disjoint` compares only tools that are beside each other.

Why: a turned copy has long numbers in place of short ones, and it was sampled, triangulated and integrated from those. A pulley of 50 teeth that drew in under a second did not draw at 20 times the allowance after a turn.

`bounding_box` reads a turned copy to 64 bits first and to more only where the accuracy asked needs it. The digits of such a box can differ from those it had. It holds the body as before.

Migration: none is needed. An application that keeps the mesh and the mass of a part should call `moved` when it places the part, and not ask for them again. The edges and triangles of a turned copy can differ from those it had before, since they are now its source's.
