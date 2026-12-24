# Triangulating a face that closes on itself

## What was read

Manuel Caroli and Monique Teillaud, "Delaunay triangulations of closed Euclidean d-orbifolds", Discrete & Computational Geometry 55(4):827-853, 2016. Abstract only. The open PDF request returned an access challenge, not the paper. The abstract reports: a Delaunay triangulation of a point set on a closed Euclidean d-manifold, a geometric criterion that a partition is a triangulation, an incremental algorithm, and a fallback that returns a finite-sheeted cover when the triangulation of the quotient does not exist. The criterion and the algorithm were not read. No step below is taken from the paper. The cover in the method is the one the mesh code already builds.

OpenCASCADE 7.9.3, class comments only: `BRepMesh_CylinderRangeSplitter`, `BRepMesh_SphereRangeSplitter`, `BRepMesh_TorusRangeSplitter`. `BRepMesh_Delaun` is in the same package. Its body was not read.

## The problem

A cylinder identifies one pair of sides of its parameter rectangle. A torus identifies both pairs. A sphere collapses two sides to poles. A triangulation of the flat rectangle either cuts the face on an arbitrary seam or joins a vertex to itself when an edge crosses the identification. A trim that winds on both parameters, or a rim that is not monotone once a seam is chosen, is the case the flat triangulation refuses. One rule covers these: triangulate a finite cover of the domain, fold it back, and check the result.

## The method

This is what can be built without the unread criterion.

1. Record the identifications. None: an ordinary trimmed face. One axis: a cylinder, or a torus face that does not wrap the other way. Both axes: a torus. One axis collapsed: a sphere. The collapsed side is a pole.
2. Place vertices in one fundamental domain. A vertex on a seam is one vertex of the quotient, stored once, with every identified parameter recorded on it.
3. Copy the domain across each identified side by one tile and triangulate that planar region, as `crates/catallax-mesh/src/triangulate.rs` does. Vertices the identification sends to the same point are one vertex when the cover is folded. Keep one copy of each triangle.
4. Check the folded mesh. No triangle holds one vertex twice. Every edge off the face boundary is used by two triangles in opposite directions, and every boundary edge by one. A sparse point set or two copies that split a cell differently can fail this. Then add points and repeat, and refuse when a work limit is reached.
5. A pole is one vertex, shared by every triangle that touches the collapsed side. The parameter along that side is not a coordinate of the vertex.
6. A rim that winds on both parameters is a boundary of the region in the cover. It is not a reason to refuse the face.

## What it guarantees, and where it fails

A folded mesh that passes step 4 is closed and matches the face boundary. Nothing here says it is Delaunay on the quotient, or that adding points will always make it pass. A builder who needs either has to read the paper.

A seam vertex stored twice and then welded by distance will weld the wrong pair when two distinct points of the face lie closer than the weld tolerance. The identification is a fact about the parameters.

## Cost

One extra tile each side of an identified parameter: three copies for a cylinder, a 3 by 3 block for a torus. `crates/catallax-mesh/src/triangulate.rs` says the same thing. A face tiled both ways pays nine copies, and the preview keeps whole tiles because it does not check which facets are kept. The triangulation is the planar one on that block.

## How OpenCASCADE does it

7.9.3 does not triangulate the quotient. The range splitters generate interior parameter nodes:

- `BRepMesh_CylinderRangeSplitter` generates internal nodes for a cylindrical surface and computes the parametric step from the lengths along U and V.
- `BRepMesh_SphereRangeSplitter` generates internal nodes for a spherical surface.
- `BRepMesh_TorusRangeSplitter` extends the UV splitter. Its comment says it generates internal nodes for a NURBS surface, on the torus class. The comment and the class disagree. The body was not read.

`BRepMesh_Delaun` was not read, so this note does not say how a seam or a pole is treated after the nodes exist. From the comments, the splitters fill the parameter rectangle.

## What it would replace

`crates/catallax-mesh/src/preview/tolerant.rs`, `cut_band`, cuts two winding rims along one seam. It errors when the winding-rim count is not two, when a rim also moves on the other parameter by more than 1e-6 of the period ("paired rims have incompatible native winding"), and when a rim is not monotone at the seam. A rim that winds both ways is that incompatible-winding error. The cover is meant to accept it.

`crates/catallax-mesh/src/periodic.rs` is a lattice for a loopless sphere or torus after the periodic constrained Delaunay is exhausted. A sphere adds two pole vertices and does not repeat the collapsed row. That is step 5 for the loopless case.

`crates/catallax-mesh/src/ruled.rs` accepts a band only when the two rails are constant in the periodic parameter and disjoint.

`crates/catallax-mesh/src/triangulate.rs` already seeds neighbouring tiles. The replacement is to make that cover the mesh of record for a closed face, and to stop refusing the rim in `cut_band`.

## Sources

- Caroli, M. and Teillaud, M. Discrete & Computational Geometry 55(4):827-853, 2016. Abstract only.
- OpenCASCADE 7.9.3. Class comments of the three range splitters. `BRepMesh_Delaun` not read.
