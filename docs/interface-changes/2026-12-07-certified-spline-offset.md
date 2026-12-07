## 2026-12-07: certified spline offsets

Pieces: 2 (shapes), 3 (topology)

Change: `SplineSurfaceBody::certified_offset` fits a spline at a nonzero signed distance along the oriented unit normal. It returns `numerical::surface::CertifiedSplineOffset` with `source()`, `distance_mm()`, `net()`, and `error_upper_mm()`. The bound covers Euclidean position error on every closed knot rectangle, including one-sided boundary values. The certificate covers position alone. Regularity, fold checks, and solid admission require separate proofs. If refinement reaches the fit or cell cap without proving the tolerance, the method returns `surface-body.offset-not-certified`. Arithmetic and work limits can also refuse the operation.

Why: A caller needs a whole-face bound to use a fitted offset between sample points.

Migration: Call `certified_offset` with the desired signed distance to opt in. Use `BSplineSurface::normal_offset_span_error` to check an existing fit span against a containing rational source span. It returns `Some(bound)` for a proved position bound, `None` when the hulls cannot prove a denominator or side, and `shapes.normal-offset-distance` for zero distance. Pass an optional tolerance to let the span checker subdivide rectangles when a finite bound is too loose. The span checker uses budgeted exact rational arithmetic for high-degree bounds. The certified fit uses `RationalSplineSurface::bicubic_grid_on_knots` to solve for controls in its prescribed bicubic clamped basis.
