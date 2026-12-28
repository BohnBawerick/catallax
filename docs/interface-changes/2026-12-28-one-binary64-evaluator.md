## 2026-12-28: one binary64 evaluator for curves and surfaces

Pieces: 2 (shapes), 3 (topology), 8 (STEP import), features, mesh, application views

Change: new `catallax_shapes::binary64`. Opening, edits, fits, measured gaps, drawing and hidden lines ask it for a point, a derivative or a nearest point of a curve or surface in ordinary binary64 numbers. `Net` and `Strand` are spline surfaces and curves of any degree, `Round` the plane and the round surfaces, `Conic` the conics, `Axis` one direction of knots. `Net::nearest`, `Strand::nearest` and `Round::foot` give the nearest point of the whole carrier. `Nearest::short` says by how much a point elsewhere could still be nearer where a search met its limit, and is zero otherwise. `catallax_shapes::binary64::vector` has the vector operations.

Exact and interval evaluation are unchanged. They are what proofs use. A few builders keep a Bezier span of their own, because they round and prove their result and a changed last digit would change it. The middle of a rolling ball in the field is no spline and keeps its own search. `tools/checks/test_one_evaluator.py` names every such function with its reason.

In `catallax_import`:

- `geometry_source::Binary64Chart` and `ParameterChart::binary64` are gone.
- `NativeSurface::for_display`, `NativeCurve::for_display`, `DisplaySurface` and `DisplayCurve` are gone. Every native carrier now costs what a display carrier did.
- `NativeSurface::chart_count` and `domain`, and the same on `NativeCurve`, are replaced by `limits`: the ends of each parameter, or none.
- `NativeCurve::project` takes no start. It answers for the whole curve.
- `NativeProjection::iterations` is gone. `settled` says whether the answer is known to be the nearest point.
- `NativeUvCurve::from_source` takes no length unit, which a curve in a surface's parameters never used. Its `sample` takes the parameter alone.

Why: a point was worked out in ten places, each with its own knot span search, its own basis functions and its own way to look for a nearest point. Most of those searches began from a grid of starts, so a narrow part between two starts stayed unseen. They also disagreed in the last digits.

Migration: draw and sample a native carrier directly instead of calling `for_display` first. Read `limits` where the charts' domains were joined. For a new carrier use `catallax_shapes::binary64`. `tools/checks/test_one_evaluator.py` runs with `ci/run fmt` and fails when a replaced file returns or other code works out a spline from its knots.
