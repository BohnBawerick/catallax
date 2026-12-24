# Bounding the gap along a whole edge

## What was read

OpenCASCADE 7.9.3, `BRepLib_ValidateEdge.cxx`, read in full. `GeomLib_CheckCurveOnSurface.hxx`, the header only. The body of `Perform` was not read, so its solver is not named.

No paper is the source of the bound. Filip, Magedson and Markot, Computer Aided Geometric Design 3(4):295-311, 1986, is not open and was not read. The bound is the mean value theorem on the gap, plus the convex hull property.

`crates/catallax-topology/src/numerical/edge_proof.rs` was read at its types and its two entry points. The bisection and the harmonic bound were not read. This note does not describe them and does not claim they implement the bound below.

## The problem

A distance measured at 17 points of an edge is the distance at those points. The gap between them can be larger, and storing the largest sample as a tolerance says something the samples do not show. A certificate names one number that is at least the gap everywhere, or it names why it has no such number. Until that certificate exists, the statement is "measured at 17 points".

## The method

Let C be the 3D curve and S(p(t)) the point of the face at the edge's parameter curve. The vector gap is

g(t) = C(t) - S(p(t))

and the distance is the length of g(t). Bound g. A bound on |C'| + |(S composed with p)'| measures how fast each curve moves. That sum is a valid Lipschitz constant for the gap, but the gap can stay almost constant while both speeds are large, so it is far too loose.

On one parameter piece, either bound is enough.

Hull. If g is a polynomial, or a rational with positive weights, its image lies in the convex hull of its controls. The length is convex, so its maximum on the hull is its maximum at a control. That is an upper bound on the gap. A lower bound is the distance from the origin to the hull. A plane that strictly separates the hull from the origin gives a positive one. If the hull contains the origin, the lower bound is zero and the piece has to be cut before anyone can say the gap is over a limit.

Derivative. If |g'| is at most L on a piece of length h, the values of g differ by at most L times the distance in the parameter. About the midpoint, the gap lies between |g(mid)| - L h/2 and |g(mid)| + L h/2. L is a bound on g', computed from g.

The loop:

1. Compute an upper and a lower bound, by the hull or by the derivative test.
2. Upper bound within the limit: the piece is proved. Record the upper bound.
3. Lower bound above the limit: the piece is over the limit. The edge is not within the tolerance.
4. Otherwise cut the piece in two and repeat.
5. A work cap, a cancellation, or a piece that cannot be bounded stops with no number. The largest sample seen is not a consolation tolerance.

The certificate is the maximum of the proved upper bounds, and only when every piece was proved. Each face use has its own parameter curve, so its own g. The edge is proved when every use is proved. The published number is the maximum of those upper bounds.

## What it guarantees, and where it fails

A proved upper bound is at least the true maximum of |g|. A lower bound above the limit means some point of the edge, not necessarily a sample, is over the limit. A stop at the work cap means neither.

A negative weight, or a curve that is not the net it was given, and the hull does not contain the image. That piece is "cannot bound".

An L taken from the separate speeds can sit far above the true one, and a piece that would have proved gets subdivided until the cap. Compute L from g.

Samples are the midpoint value inside the derivative test. They are not the certificate.

## Cost

Each piece is a hull of a fixed control count, or one derivative bound and one evaluation. Pieces well inside or well outside the limit stop at the first test. A piece whose gap crosses the limit splits until the lower bound clears it, without finding the maximum. The work cap is the cost bound. There is no fixed sample count.

## How OpenCASCADE does it

`BRepLib_ValidateEdge` checks the distance between a reference curve and a curve on a surface. The constructor sets `myControlPointsNumber` to 22.

`Process` calls `processExact` when the exact method is on and the curves share a parameter. Otherwise `processApprox`.

When the parameter intervals match, `processApprox` evaluates both curves at i from 0 through 22 inclusive, 23 points, and keeps the largest squared distance. It may return early once that distance exceeds the tolerance being checked. When the intervals differ, it evaluates the endpoints and runs `Extrema_LocateExtPC` both ways at each interior sample. A locate that fails sets `myIsDone` false and stops. The sample distance is not used in its place.

`GetMaxDistance` and `UpdateTolerance` multiply the stored distance by 1.00001. `correctTolerance` adds the larger of `BRepCheck::PrecCurve` and `BRepCheck::PrecSurface` to the tolerance being checked. Neither padding bounds the gap between samples.

`processExact` calls `GeomLib_CheckCurveOnSurface::Perform`. The header says it computes the maximum distance and returns the parameter where the distance is maximal. Status 0 is success, 1 a null input, 2 a bad range, 3 an error in the calculation. The body was not read. This note does not treat a success from that path as a proved bound, and does not treat it as a sample. The approximate path is a sample, and 23 is the count.

## What it would replace

`crates/catallax-import/src/tolerant/admission/fit.rs` sets `STATIONS` to 16 and loops `0..=STATIONS`, which is 17 points. The same constant is in `crates/catallax-import/src/tolerant/healing/native_sewing.rs`. A comment in `fit.rs` on an endpoint residual says it "is not a nearest-distance proof". The published tolerance is still that residual.

`crates/catallax-topology/src/numerical/edge_proof.rs` already has the shape of the answer. `prove_exact_edges` and `prove_numerical_edges` return `Proved { upper_mm }` or `CouldNotProve` of `AboveLimit`, `WorkCap`, `Cancelled`, `Unsupported` or `Unresolved`. The header calls these whole-edge certificates, independent of sampled admission. The bodies were not read. If the bound inside them is the sum of the separate speeds, that is the bound to replace. If it is a bound on g, the missing call is the replacement.

Admission calls the prover and publishes `upper_mm` on `Proved`. On any other outcome it says the edge was measured at 17 points and stores no tolerance from those points. `crates/catallax-features/src/boolean_tolerant.rs` already describes this for a Boolean: it reuses a recorded proof or runs the prover, and an edge stored from samples is published with the proved gap. Import admission is the path that does not do that yet.

## Sources

- OpenCASCADE 7.9.3. `BRepLib_ValidateEdge.cxx`, read in full. `GeomLib_CheckCurveOnSurface.hxx`, header only.
- The bound on g is the mean value theorem plus the convex hull property. Filip, Magedson and Markot 1986 was not read.
