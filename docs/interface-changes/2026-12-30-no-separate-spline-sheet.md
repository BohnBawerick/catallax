## 2026-12-30: the separate spline sheet is gone

Pieces: topology (`catallax_topology::numerical::surface`), shapes (`catallax_shapes::spline_tools`)

Change: `SplineSurfaceBody` is removed with its `new`, `surface`, `body`, `trim`, `extend`, `certified_offset` and `thicken`, and so are the `surface.extension-retained-source-samples` check and the `surface_bodies` example. `RationalSplineSurface::through_grid_on_knots`, which only the sheet used, is removed too. The free `certified_offset`, `certified_global_offset`, `certified_adaptive_offset`, `certify_offset_regularity` and `skin::move_skin` are unchanged.

Why: every solid and sheet becomes a body of the one model. The sheet was a second kind of body that no recipe step, application command or file reader used.

Migration: call `numerical::surface::certified_offset` with the spline and a tolerance for the offset of one spline; its net has controls of 15 significant digits. `RationalSplineSurface::split` cuts a spline at a parameter. There is no replacement for `extend` and `thicken` of a single sheet.
