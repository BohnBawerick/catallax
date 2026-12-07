## 2026-12-07: certified spline offsets

Pieces: 1 (numbers), 2 (shapes), 3 (topology)

Change: `SplineSurfaceBody::certified_offset` returns a `numerical::surface::CertifiedSplineOffset` with a fitted net and a whole-sheet position bound. See the [sheet offset contract](../SURFACE-BODIES.md#certified-spline-offset) for the guarantee and refusals.

Why: A caller needs a whole-face bound to use a fitted offset between sample points.

Migration: Call `certified_offset` to opt in, then read the fit with `net()` and the bound with `error_upper_mm()`. For an existing fit, use `BSplineSurface::normal_offset_span_error` with a tolerance and compare any returned bound with that tolerance. To construct a fit from samples, use [prescribed-knot bicubic interpolation](../NURBS-TOOLKIT.md#public-api).

- Shapes callers can use `BSplineSurface::rational_span_polynomials` for exact homogeneous span equations in the original parameters. `rational_point_on_span` and `rational_first_on_span` evaluate the position and, for the latter, first derivatives on a selected closed rational span. `RationalSplineSurface::to_offset_fit` prepares the value net of a clamped unit-weight fit. `OffsetFit::normal_offset_span_error` checks it against a source span with the same position-bound and refusal contract.
- The certified path uses `Decider::exact_add`, `exact_sub`, `exact_mul`, `exact_div`, `exact_cmp`, and `exact_knot_upper_bound` for charged rational arithmetic and knot lookup. `exact_clone`, `reserve_rational_copies`, and `exact_eq` price wide copies and comparisons. `exact_rational_sqrt` retains exact square roots when they are rational. `exact_real`, `exact_ball`, `exact_ball_mid`, and `exact_ball_sqrt` reserve work for numeric conversions and enclosures.
- `Real::rational_budgeted` realizes structurally rational coefficients without reading or writing the shared expression memo. `UPoly::div_rem_budgeted` and the `MPoly` methods `scale_budgeted`, `partial_budgeted`, `at_coordinate`, `add_budgeted`, `sub_budgeted`, `mul_budgeted`, `clone_budgeted`, `eq_budgeted`, and `to_upoly_budgeted` provide charged polynomial operations. `MPoly::degree_in` reads the largest exponent of a variable from the stored monomials.
- `Decider::reserve_exact_steps` checks both the decision cap and the request allowance before fixed-cost traversal or storage. Certified blossoms count endpoint and identity blends; budgeted polynomial conversion counts dense coefficient slots before allocating them.
