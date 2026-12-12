## 2026-12-12: circular patch sections

Pieces: 1, 2, 4.

Change: `intersect_surfaces` can return an exact crossing circle for a
plane and rational patch that previously reached the section search limit.
The [circle proof](../evidence/p7-tracer-fixes.md#the-circle-proof) describes
the supported cuts and work limit.

Why: The general search can reach its limit before isolating a small
closed loop whose shape can be proved directly from the patch controls.

Migration: Keep handling refusals. Use `curve_form` to read the existing
`CurveForm::Circle` representation for the new crossings.
`Real::rational_leaf_ref` and `SectionSurface::plane_at_cell_search_limit`
are additive helpers.
