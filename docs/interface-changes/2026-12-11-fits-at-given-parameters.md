## 2026-12-11: curve fits at given parameters and free certified offsets

Pieces: catallax-trace (SMLib port), 3 (topology)

Change: `curve_fit::approximate_within_at` fits points within a tolerance at parameters the caller gives, which must strictly increase. The curve's domain runs from the first parameter to the last. `approximate_within` is unchanged. `numerical::surface::certified_offset` fits a certified offset of a rational spline surface outside a surface body, at a given tolerance, with net controls rounded to 15 significant digits and decimal split points.

Why: P22 fits u/v curves at an edge's own parameter and reads `OFFSET_SURFACE` faces as certified offset nets that the numerical STEP writer can write without changing their charts.

Migration: none. Both are additions. `SplineSurfaceBody::certified_offset` keeps its exact net.
