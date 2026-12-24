# Contact in a Boolean

## What was read

David J. Jackson, "Boundary representation modelling with local tolerances", 3rd ACM Symposium on Solid Modeling and Applications, 1995, pages 247-253. Read in full.

OpenCASCADE 7.9.3, as named below. The class comments of `BOPAlgo_PaveFiller` and `BOPDS_CommonBlock` were read. `IntTools_FaceFace` was read as a header. `PerformFF` and the opening of `MakeBlocks` were read. The bodies of `PerformVV`, `PerformVE`, `PerformEE`, `PerformVF` and `PerformEF` were not. The Boolean overview page was not read.

## The problem

A real part has two faces on one surface, an edge lying in a face, and walls that only touch. Those are contacts. A Boolean that looks for a clean crossing refuses them, and a later step then invents a gap so a crossing exists. The general method decides coincidence first, at the sum of the two tolerances, and makes one shared piece of everything that coincides. Faces are cut and sorted after that.

## The method

Jackson puts the tolerance on the topology. A vertex carries a sphere, default radius 5.0e-9 m or any larger value. An edge at the default tolerance is one 3D curve. A tolerant edge is a curve in the parameter space of each face it bounds, and its tolerance region is a tube of the edge tolerance about one of those curves. The other parameter curves lie in the tube. A face carries a slab. In the Parasolid of this paper the face tolerance was still the default. The vertex tolerance is at least each incident edge tolerance, and the edge tolerance is at least each incident face tolerance. Parameter curves end inside the vertex sphere. Curves that bound a face need not meet end to end.

A test uses the sum of the two tolerances. Edges meet only at end vertices: if two tubes meet, each connected component of the meeting meets a shared vertex and contracts onto it. Faces meet only at vertices or along edges: each component of a meeting of two slabs contracts onto a set of shared edges or vertices.

The Boolean is imprint, then join, then select. Imprint adds topology so each entity of one body meets the other only at topology, low dimension first.

1. Vertex against vertex. One vertex may match several.
2. Vertex against edge. A vertex inside an edge splits it. The new vertex takes the edge tolerance. The split may delete topology already matched.
3. Edge against edge, at the sum of the edge tolerances. A stretch of coincidence that already contains a vertex was found in step 2. Any other stretch splits both edges. The intersector returns one hit per stretch, to the tolerance.
4. Vertex against face. A vertex in the interior of a face adds a matching vertex on the face.
5. Edge against face. Coincidence adds an edge on the face between existing vertices and matches it. A crossing adds vertices. A new piece is compared again with other edges, because the shorter piece can coincide where the longer one did not.
6. Face against face. The intersector returns curves and point contacts sufficient to separate the two sides of each surface and to represent each contact. It does not recompute a curve already known from an edge match. Jackson notes that a near-tangent intersection curve is unstable, which is why the skip matters. Curves are trimmed to the faces. A section on both faces becomes a pair of corresponding edges. New edges are compared again, and only edges that already share a vertex need be considered.

After imprint, each face lies inside, outside, or on the other body. Join uses the larger tolerance when two matched entities differ, and that can swallow a neighbour, which is removed. Topology is compressed until matched vertices, edges and faces correspond one to one, then joined. The result may be non-manifold. Select keeps or deletes by the operation. Inside and outside are unambiguous because imprint has finished.

If a split cannot be done because entities collide, local tolerances are raised and redundant topology is removed. Jackson's case is an imprinted line whose new vertices coincide, leaving a face collapsed to an edge: merge the vertices and delete the face.

Sewing, for import of bodies known to abut, is this Boolean with face-face and edge-face left out.

## What it guarantees, and where it fails

A unite produces a boundary representation the modeller accepts, modelling the set union to the tolerances of the matched pieces. It does not keep tolerances from growing. Join takes the larger tolerance, and compression grows them further. Section 7.3 says bodies built to one tolerance ought to unite to the same or a similar tolerance, that this is not always achievable, and that the growth should be contained. Section 7.2 says general compression was only partly implemented. Section 6.1 says sewing can leave a thin hole if faces miss the expected tolerance, closed by raising edge tolerances and sewing again. That is a repair.

Section 7.1 says a face tolerance is how to avoid intersecting two nearly coincident surfaces, which otherwise produce many unstable curves. The paper gives no proof that every pair of valid tolerant solids has a valid unite. It describes the algorithm shipped in Parasolid and the consistency rules it maintains.

## Cost

One walk from vertices up to faces. Each pair is tested at one tolerance, the sum. Face-face is the expensive step, and the saving Jackson states is to skip a curve an edge match already implies. No operation count is given. The cost that matters is how far the tolerances move.

## How OpenCASCADE does it

In 7.9.3 the intersection phase is `BOPAlgo_PaveFiller`. Its class comment (lines 62-72) says it intersects sub-shapes in this order: vertex/vertex, vertex/edge, edge/edge, vertex/face, edge/face, face/face. A glue option covers sub-shapes that already coincide.

A shared piece is a `BOPDS_CommonBlock`: pave blocks that coincide, within a tolerance, with other pave blocks or with faces. The first pave block is the one whose original edge has the smallest index. `SplitPaveBlocks` says that splits of a common block form a common block, and that vertices of a pave block with no valid range are united into one same-domain vertex. `UpdateVerticesOfCB` writes the block's tolerance onto its vertices.

`IntTools_FaceFace::Perform` uses the sum of the two face tolerances. `ComputeTolReached3d` sets the curve tolerance to the largest deviation between the 3D curve and the 2D curves, or between the 3D curves and the surfaces if there are no 2D curves. `SetFuzzyValue` is on the same class. The header was read. The body was not.

`PerformFF` passes an approximation tolerance of 1e-7 into `SetParameters`. `MakeBlocks` returns immediately unless glue is off, then walks face-face interferences ("Building section edges") and, by its comment, processes some pairs a second time so a section edge is not missed. The condition that marks a pair was not read.

The class comment warns on a self-interfering argument, an edge with no valid range, an edge too small to split, positioning that creates small edges, a failed pair, a sub-shape connected through another shape, and a p-curve that could not be built.

## What it would replace

`crates/catallax-features/src/boolean_tolerant.rs` names this outline (`BOPAlgo_PaveFiller`, `IntTools_FaceFace`, `BOPAlgo_BuilderFace`) and then refuses the case OpenCASCADE absorbs. The refusal is `boolean.tolerant-contact`: an edge within tolerance of a face without a clean crossing, two faces that touch, two coplanar faces whose boundaries cross, or an unresolved shallow plane-cylinder pair. The header says a near miss refuses because the cap for own geometry is 1e-5 mm.

The replacement is the shared piece, at the sum of the tolerances, with the vertex tolerance `UpdateVerticesOfCB` records. A result that would push a tolerance past that cap, or that fails the validity test in [the tolerant-solid note](02-tolerant-validity.md), is still a named refusal.

`crates/catallax-boolean/src/numerical.rs` is a separate partition of numerical faces. One Boolean that shares coincident pieces first is the path that retires it. Its intersection code was not read.

`crates/catallax-import/src/tolerant/admission/fit/crossing.rs` takes a derivative step of 0.00001 of the parameter span (line 67) and initialises vertex-tolerance accumulators at 0.00001 (line 341). Those measure a crossing. They are not the coincidence test.

## Sources

- Jackson, D. J. Boundary representation modelling with local tolerances. Solid Modeling 1995, pages 247-253. Read in full.
- OpenCASCADE 7.9.3. `BOPAlgo_PaveFiller.hxx`, `BOPDS_CommonBlock.hxx`, `BOPAlgo_PaveFiller_6.cxx` (`PerformFF`, `MakeBlocks`), `IntTools_FaceFace.hxx`. Headers and the two openings. Intersection bodies not read.
