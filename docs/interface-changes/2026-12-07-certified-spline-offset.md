## 2026-12-07: certified spline offsets

Pieces: 1 (numbers), 2 (shapes), 3 (topology)

Change: See the [sheet offset contract](../SURFACE-BODIES.md#certified-spline-offset) for `SplineSurfaceBody::certified_offset`.

Why: A caller needs a whole-face bound to use a fitted offset between sample points.

Migration: Opt in through `SplineSurfaceBody::certified_offset`. To supply your own samples, see [prescribed-knot bicubic interpolation](../NURBS-TOOLKIT.md#public-api).

- For lower-level shapes callers, see `BSplineSurface::{rational_span_polynomials, rational_point_on_span, rational_first_on_span}` and `RationalSplineSurface::to_offset_fit`. Compare any bound from `OffsetFit::normal_offset_span_error` with the requested tolerance.
- The certified path uses `Decider::exact_add`, `exact_sub`, `exact_mul`, `exact_div`, `exact_cmp`, and `exact_knot_upper_bound` for charged rational arithmetic and knot lookup. `exact_clone`, `reserve_rational_copies`, and `exact_eq` price wide copies and comparisons. `exact_rational_sqrt` retains exact square roots when they are rational. `exact_ball`, `exact_ball_mid`, and `exact_ball_sqrt` reserve work for numeric conversions and enclosures.
- `Real::rational_budgeted` realizes structurally rational coefficients without reading or writing the shared expression memo. `UPoly::div_rem_budgeted` and the `MPoly` methods `scale_budgeted`, `partial_budgeted`, `at_coordinate`, `add_budgeted`, `sub_budgeted`, `mul_budgeted`, `clone_budgeted`, `eq_budgeted`, and `to_upoly_budgeted` provide charged polynomial operations. `MPoly::degree_in` reads the largest exponent of a variable from the stored monomials.
- Certified blossom evaluation uses `Decider::reserve_exact_steps` before traversal, including endpoint and identity blends. Budgeted polynomial specialization computes only needed powers. Dense univariate conversion reserves coefficient slots before allocation.
