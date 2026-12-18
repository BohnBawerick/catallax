## 2026-12-18: numerical rounds on closed atlases and Bezier extrusions, and closed circle lofts on their first weight

Pieces: 2 (shapes), 3 (topology), 5 (Boolean), 6 (features), STEP writer

Change: the numerical rolling ball rounds a closed edge between a rational atlas that closes round the edge and a Bezier extrusion, where it refused `fillet.unsupported-topology`. A Bezier extrusion is a numerical fillet support, and numerical curved STEP writes it as its carrier patch. A loft through closed circular sections now ends a whole turn at the weight it starts with: each span takes the normal form that keeps the running weight scale nearest one, so the loft's rational weights and parametrization change while its point set does not. Point containment counts a ray aimed at a plane face's origin first when control nets prove it clear of every curved face and do not prove the cap normal's ray clear; `ray_misses_patch` now covers every chart of an atlas and a Bezier extrusion's span. The parameter-loop check sweeps in u, and the fillet guide's fit evaluates each trace point once. New public queries: `BezierExtrusion::atlas`, `RationalPatch::controls_miss_box`, `NumericalFilletSupport::closed_axis` and `NumericalFilletSpine::seam_station`.

Why: the curved housing edit chain rounds its cut within the 100M allowance (ROADMAP 6.2). See [the round's evidence](../evidence/edit-chain-curved-housing-fillet.md).

Migration: callers that matched `fillet.unsupported-topology` for such rings get a numerical body now. Parameters of points on a loft through closed circles, and the bytes such a loft writes, change; its points, volumes and intersections do not. Containment, loop checks and guides give the same answers for less charged work.
