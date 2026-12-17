## 2026-12-17: a fold test for certified spline offsets

Pieces: 2 (shapes), 3 (topology)

Change: `BSplineSurface::normal_offset_span_fold_free` proves that every normal offset of one knot span, from 0 up to a signed distance, is regular. `numerical::surface::certify_offset_regularity` runs that proof over a whole spline and returns an `OffsetRegularity`, which encloses the fold radius. A span it cannot prove refuses with `surface-body.offset-may-fold` (`OFFSET_MAY_FOLD`). See the [fold test](../SURFACE-BODIES.md#fold-test).

Why: P9 needs a spline face's offset proved free of folds before it can bound a shell or offset wall. `certified_offset` bounds positions only.

Migration: none. These are additions, and `certified_offset` is unchanged.
