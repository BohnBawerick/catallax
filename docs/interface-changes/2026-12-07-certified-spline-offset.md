## 2026-12-07: certified spline offsets

Pieces: 1 (numbers), 2 (shapes), 3 (topology)

Change: `SplineSurfaceBody::certified_offset` fits a spline at a nonzero signed distance along the oriented unit normal. It returns `numerical::surface::CertifiedSplineOffset` with `net()` and `error_upper_mm()`. The bound covers Euclidean position error on every closed knot rectangle, including one-sided boundary values. The certificate covers position alone. Regularity, fold checks, and solid admission require separate proofs. If refinement reaches the fit or cell cap without proving the tolerance, the method returns `surface-body.offset-not-certified`. Arithmetic and work limits can also refuse the operation.

Why: A caller needs a whole-face bound to use a fitted offset between sample points.

Migration: Call `certified_offset` with the desired signed distance to opt in. Use `BSplineSurface::normal_offset_span_error` to check an existing fit span against a containing rational source span. It returns `Some(bound)` for a proved position bound, `None` when the hulls cannot prove the requested side, and `shapes.normal-offset-distance` for zero distance. Pass a tolerance so the span checker can subdivide rectangles with unresolved or loose bounds. The span checker uses budgeted exact rational arithmetic for high-degree bounds. The certified fit uses `RationalSplineSurface::bicubic_grid_on_knots` to sample at Greville nodes derived from the prescribed clamped knots and solve for the bicubic controls.

The certified path charges exact coefficient realization, knot and tolerance comparisons, interpolation, and Bernstein proof arithmetic to the caller's allowance. Each proof rectangle takes its denominator bound from the positive Bernstein product of the two weight nets before degree reduction.

The span checker can tighten finite bounds using the supplied tolerance and skips the alternate split once the preferred split proves coverage. Both behaviors are covered in this change.

- Shapes callers can use `BSplineSurface::rational_span_polynomials` for exact homogeneous span equations in the original parameters. `rational_point_on_span` and `rational_first_on_span` evaluate the position and, for the latter, first derivatives on a selected closed rational span. `RationalSplineSurface::to_unit_surface_budgeted` constructs a carrier from a clamped unit-weight fit.
- The certified path uses `Decider::exact_add`, `exact_sub`, `exact_mul`, `exact_div`, `exact_cmp`, and `exact_knot_upper_bound` for charged rational arithmetic and knot lookup. `exact_clone`, `reserve_rational_copies`, and `exact_eq` price wide copies and comparisons. `exact_rational_sqrt` retains exact square roots when they are rational. `exact_real`, `exact_ball`, `exact_ball_mid`, and `exact_ball_sqrt` reserve work for numeric conversions and enclosures.
- `Real::rational_budgeted` realizes structurally rational coefficients without reading or writing the shared expression memo. `UPoly::div_rem_budgeted` and the `MPoly` methods `scale_budgeted`, `partial_budgeted`, `at_coordinate`, `add_budgeted`, `sub_budgeted`, `mul_budgeted`, `clone_budgeted`, and `to_upoly_budgeted` provide charged polynomial operations.
