# Proving faces apart

## What was read

Eitan Grinspun and Peter Schroder, "Normal Bounds for Subdivision-Surface Interference Detection". Read in part from the open PDF: section 2 (the algorithm and its pseudo-code), the two self-interference conditions (section 2.4 and section 3.1), and the results (section 4). The subdivision-matrix algebra in the middle of section 3 was not read line by line. The extracted pages print no proceedings header, so no page range is stated from the file.

Volino, P. and Thalmann, N. M., Computer Graphics Forum 13(3):155-166, 1994, as printed in Grinspun's reference [33]. Not obtained. Grinspun states their criterion, and only that restatement was read.

Sederberg, T. W. and Meyers, R., Computer Aided Geometric Design 5(2):161-171, 1988, as printed in Grinspun's reference [27]. Not obtained. No step below is taken from it.

`crates/catallax-import/src/hull.rs` was read as a header. It is the convex-hull half of this test, already built for splines.

## The problem

To show a part does not run through itself, every close pair of faces goes to a surface intersection. Cases that ran out of work then got their own shortcuts: extruded walls by outlines, parallel cylinders by a slab, splines by a separating plane. The general question is one question. Does a plane separate the two faces, or, when they share an edge, do their normals stay in a cone that lets them meet only along that edge? Intersect only the pairs the test cannot rule out.

## The method

Grinspun's two tests do not depend on Loop subdivision. The hierarchy does.

Patches that are not adjacent are ruled out by boxes. The box of a spline patch is a box of its control hull. Disjoint boxes do not meet. He says three refinements are a practical compromise for axis-aligned boxes.

Two patches are adjacent when they share boundary at any level: the coarser one is an ancestor of a neighbour of the finer one. Adjacent patches are tested by applying the self-interference test to their union. If the union does not self-intersect, they meet only on the shared boundary.

The self-interference test has two sufficient conditions.

1. The normals lie in an open hemisphere. All unit normals lie strictly on one side of a plane through the origin, so their cone has half-angle under pi/2. The patch cannot fold back on itself by bending.
2. The projection of the contour onto that plane does not cross itself. This catches a fold by stretching in the plane. Grinspun says many applications drop it, citing Provot [26] and Thalmann [8, 33], and that his thin-shell use confirmed the drop. A kernel that must not miss a tangent contact keeps the condition. Dropping it is a stated gap.

If either condition fails, subdivide and repeat. A user tolerance decides when an interfering leaf pair is small enough to report.

For a spline face the same steps are concrete, and `hull.rs` already does the spatial half.

1. A rational B-spline with positive weights lies in the convex hull of its controls. Two faces with no common vertex are apart when a plane strictly separates the hulls. `hull.rs` tries a finite set of candidate planes and checks each in exact arithmetic. No plane found proves nothing.
2. Two faces that share one edge, and no vertex off it, meet only along that edge when a plane through the edge's two vertices has every control of one face strictly on one side and every control of the other strictly on the other, except controls on the closed segment between the vertices.
3. For a neighbour pair that plane does not separate, bound the normals of the union by a cone. Subdivide while the half-angle is pi/2 or more. On a polynomial spline, take the cross product of every control of the u derivative with every control of the v derivative. The unnormalised normal is a non-negative combination of those vectors, so a cone holding them all holds every normal. A cone on the normals of the control net does not bound the surface normals. A rational face needs its own derivative bound. Grinspun's one-degree tightening is his termination test for Loop patches, not a CAD tolerance.
4. Project the contour onto the plane that cuts the cone and test that curve for self-intersection. For a curve, a tangent wedge of half-angle under pi/2 is the same criterion. He states that reduction.
5. What remains goes to the surface intersection. The test reports "apart", "meet only on this shared edge", or "not proved". It never reports a crossing.

Whether a march can miss a closed interior loop is a different question, and this note does not answer it.

## What it guarantees, and where it fails

The conditions are sufficient. A patch that passes does not self-intersect. Adjacent patches whose union passes meet only on their shared boundary. A pair that fails may or may not meet.

A loose cone fails closed: the pair goes to the intersector. Grinspun's limits: Loop subdivision only, and high curvature (a nose, an ear, a molecular peak) keeps patches small, so little is pruned. Flat regions prune early. His detection times run from 0.1 s to 30 s, most of it outside the cone test.

Omitting the contour test accepts a flat overlap the cone cannot see. A negative weight voids the hull hypothesis. `hull.rs` states the positive-weight requirement. Such a face is "not proved".

## Cost

Boxes and candidate planes are finite checks on the controls. The cone subdivides only where the surface bends. The intersector runs on what remains. `hull.rs` caps a face at 9 controls and leaves a larger net to the intersector. The general method can keep that cap and subdivide until each piece is under it or a box answers. His times are for subdivision meshes, not trimmed NURBS.

## How OpenCASCADE does it

`BOPAlgo_PaveFiller` intersects pairs. Its class comment describes no normal cone. The glue option skips section edges when sub-shapes are already known to coincide: `MakeBlocks` returns immediately unless glue is off. That is a coincidence shortcut, not a separation proof.

`IntTools_FaceFace::TangentFaces` reports tangency after the intersection. The body was not read. No file read for this note implements a Gauss-map cone between neighbours.

## What it would replace

`crates/catallax-import/src/prism.rs` proves extruded walls apart by flattening them to outlines. The header limits it to planes, circular cylinders and extruded splines along one axis.

`crates/catallax-import/src/curved.rs`, `bands_apart`, proves two bands of parallel cylinders apart by separate slabs.

`crates/catallax-import/src/sheet.rs` reduces a self-touching ring against a flat or a cylinder to lines in a half-plane. That is where two surfaces of revolution meet, a different question, and it stays until that question has its own method.

`crates/catallax-import/src/hull.rs`, `apart`, is steps 1 and 2 for splines and should remain their implementation. The cone is what it does not do. A neighbour pair that shares an edge and is not separated by a plane through that edge is today left to the intersector.

## Sources

- Grinspun, E. and Schroder, P. Normal Bounds for Subdivision-Surface Interference Detection. Open PDF, read in part as above.
- Volino, P. and Thalmann, N. M. Computer Graphics Forum 13(3):155-166, 1994. Not obtained.
- Sederberg, T. W. and Meyers, R. Computer Aided Geometric Design 5(2):161-171, 1988. Not obtained.
- `crates/catallax-import/src/hull.rs`, header.
