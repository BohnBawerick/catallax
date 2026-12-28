# A nearest-point search that cannot miss

Built on 28 December 2026 as `crates/catallax-shapes/src/binary64/nearest.rs`, for every caller and not only the importer. The section "What it would replace" describes the code before that. [The evidence](../../evidence/one-evaluator.md) has what was measured.

## What was read

YingLiang Ma and W. T. Hewitt, the curve paper in Theory and Practice of Computer Graphics 2003, 8 pages. Read in part: algorithm 1, lemma 1, theorem 1, algorithms 2 and 3, and sections 9 and 10. Theorem 1 is not used below, for the reason given in the method. Section 9 says they are still working on the closest point on a NURBS surface. The journal paper of the same title, Computer Aided Geometric Design 20(2):79-99, 2003, was not obtained and is not the source of the surface steps.

Xiao-Diao Chen, Gang Xu, Jun-Hai Yong, Guozhao Wang and Jean-Claude Paul, "Computing the minimum distance between a point and a clamped B-spline surface", Graphical Models 71 (2009) 107-112. Read in part: section 2 and theorems 1, 2 and 3. Used for the surface exclusion. The product formula for the coefficients was not re-derived.

Cohen, E. and Johnson, D. E., "Distance extrema for spline models using tangent cones", Graphics Interface 2005, pages 169-175, as printed in Chen's reference [2]. Abstract only. The paper was not obtained. Tangent cones and a hierarchy, built on demand, find every distance extremum, and a patch is pruned when its cone cannot contain a perpendicular from the query. The cone algebra was not read.

## The problem

A nearest point found from a grid of starts is the nearest of those starts. A bump between the stations is invisible, and a cap on restarts only stops the search. A search that cannot miss throws a region away only when a proved test says the nearest point is not in it. Newton polishes a survivor. Newton is not the search.

## The method

Curves, from Ma and Hewitt.

1. Split the NURBS at its knots into Bezier spans.
2. Discard a span when its convex hull lies outside the ball of the best point found.
3. Otherwise subdivide at the middle, until the span is flat enough or a recursion limit stops it.
4. From algorithm 3, project a flat span onto its chord to get a candidate. That projection is not a certificate. Evaluate the curve there, and Newton-polish the nearest candidate.

Do not use the paper's theorem 1, or the convexity split of algorithm 1 that feeds it. Theorem 1 says that for a simple convex control polygon P0..Pn and a test point P, with R1 = P0P · P0P1, R2 = PPn · Pn-1Pn, R3 = PnP0 · PnP and R4 = PnP0 · P0P, if (R1 < 0 or R2 < 0) and R3*R4 > 0, the nearest point is an endpoint. As stated here it is false. The control polygon (0,0), (-0.5,0.5), (-0.2,1.5), (1.2,1.5), (1.5,0.5), (1,0) is simple and convex, and with P = (10,0.5) the condition holds. The nearer endpoint is 9.01 from P, but the Bezier curve at t = 0.846 is 8.81 from P.

Surfaces, from Chen, Xu, Yong, Wang and Paul. Clamped B-spline.

1. Keep a candidate q and a radius a = |p - q|. The nearest point lies in that sphere. A corner control is a legal first q.
2. Build F(u,v) = |p - S(u,v)|^2 as a spline. Theorem 1: if every control coefficient of F is at least a^2, then F is at least a^2 everywhere, by the convex hull property, and the patch is outside the sphere.
3. Theorem 2: if every coefficient is at least the coefficient in its own row or column on one boundary, the minimum is on that boundary. Continue with the curve method.
4. Otherwise subdivide. Each new candidate shrinks a. When the remaining patches are flat or under the tolerance, Newton-polish each survivor. They cite a globalised Newton (Polak). That reference was not read. A Newton started inside a patch the exclusions could not throw away is a polish. A Newton started from a grid, with no exclusion, is the search this replaces.
5. Control points all outside a sphere do not put the surface outside it, because their hull can still reach into it. The coefficients of F can decide this.

Johnson's cone is the pruning test for every local extremum, not only the global minimum. It was not read. Do not build it from this note. The hull and Chen's theorems 1 and 2 already discard regions that cannot hold the global minimum.

## What it guarantees, and where it fails

The hull discards a span, and Chen's theorem 1 discards a patch, only when every point of it is at least a from the query, and a is a distance that was evaluated. The pieces that survive are what is still unproved. Report the best evaluated point with the lowest distance bound over the survivors, or say "not proved" when the recursion limit leaves that bound too far below it.

Newton diverges from a bad start. Ma says so for a self-intersecting curve. The exclusion is what keeps a bad start from being the only start. In 3D the paper projects the polygon onto the plane of its first two edges. That can discard a span the hull would keep. Use the hull.

Chen's theorems are for a clamped B-spline. A rational patch with positive weights still lies in its control hull, so a hull that misses the sphere proves the patch is outside. Points of the hull inside the sphere prove nothing. The coefficient test is the stronger one and was stated for the clamped polynomial case.

## Cost

A span or patch is discarded by a few dot products or a scan of its coefficients, or it is cut in two. The piece count follows the curvature and the distance to the query, not a fixed grid. Ma's and Chen's tables are examples, not bounds. The restart cap goes away once every other region has been discarded.

## How OpenCASCADE does it

`Extrema_LocateExtPC` is the local locate `BRepLib_ValidateEdge::processApprox` uses when the parameter intervals differ. A locate that fails marks the check failed. That is a polish from a sample. `GeomLib_CheckCurveOnSurface` reports the parameter of a maximum distance. Its header was read and its body was not, so the solver is not named. Neither class is a hull exclusion.

## What it would replace

`crates/catallax-import/src/tolerant/native.rs` projects from a station grid. `GRID` is 5 and `FINE_GRID` is 9 on each parameter. A point farther than `FAR_MM` (0.001 mm) is searched again, and `RESTART_WORK` (2_000_000) caps the restarts. The module header says these types confer no exact-model authority.

`crates/catallax-import/src/tolerant/native/family_seeds.rs`, `FamilySeeds`, supplies extra starts. The exclusions retire the seeds, both grids and the cap. The result is the nearest evaluated point with every other region proved farther, or a named unfinished search when the limit hits.

## Sources

- Ma, YingLiang and Hewitt, W. T. Theory and Practice of Computer Graphics 2003. Read in part. The journal surface paper was not read.
- Chen, X.-D., Xu, G., Yong, J.-H., Wang, G. and Paul, J.-C. Graphical Models 71 (2009) 107-112. Read in part. Extra source.
- Cohen, E. and Johnson, D. E. Graphics Interface 2005, pages 169-175. Abstract only.
