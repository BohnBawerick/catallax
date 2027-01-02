# The two readings of a curve or surface in binary64

2 January 2027, at commit `bf883624f2` of the branch that gave the editing engine its own crate.

The model's shared forms (`catallax_shapes::binary64::{CurveForm, SurfaceForm}`) and the editing engine's own (`catallax_edit::geom::{Curve, Surface}`) describe the same shapes. This page says how far the two agree, on what, and why they differ where they do. The method: every face and edge of 60 public files of the ABC data set (chunk 0000) and of the 20 STEP fixtures of `catallax-features`, at most 500 faces and 1,000 edges a body; 10 base points on each, each at 0, 0.01, 0.3 and 2 mm along the normal or square to the tangent; for each probe the nearest point, the distance and the normal or tangent by both.

## By kind (median / largest)

| entity (shared to engine) | entities | probes | distance differs by, mm | over 1e-12 of the size | over 1e-6 mm |
|---|---|---|---|---|---|
| line | 9,113 | 364,520 | 0 / 0 | 0 | 0 |
| ellipse | 4,783 | 191,320 | 1.4e-16 / 4.9e-11 | 0 | 0 |
| hyperbola | 26 | 1,040 | 1.1e-16 / 1.3e-12 | 0 | 0 |
| spline edge | 3,196 | 127,840 | 4.7e-16 / 5.3e-12 | 0 | 0 |
| plane | 3,642 | 145,680 | 0 / 0 | 0 | 0 |
| cylinder | 1,920 | 76,800 | 0 / 5.3e-14 | 0 | 0 |
| cone | 424 | 16,960 | 2.8e-16 / 9.1e-13 | 0 | 0 |
| sphere | 47 | 1,880 | 0 / 2.2e-15 | 0 | 0 |
| torus | 160 | 6,388 | 0 / 5.3e-14 | 0 | 0 |
| turned face | 122 | 4,880 | 1.9e-15 / 7.7e-12 | 0 | 0 |
| spline face | 896 | 35,828 | 6.7e-16 / 5.3e-8 | 11 | 0 |
| extruded face, a patch in the engine | 200 | 8,000 | 1.1e-15 / 1.3e-9 | 13 | 0 |
| offset face, a fitted patch in the engine | 84 | 3,360 | 1.0e-7 / 5.7e-4 | 3,202 | 97 |

## What the differences are

- **Spline faces, 11 probes on 5 faces.** All 2 mm above the face, about where a 2 mm blend has its centre, so a whole stretch of the face is equally near. Both searches are the same one (`Net::nearest`) and both stop at their limit of 2,048 parts and say so (`Nearest::short` is 6.8e-8 to 3.7e-7 mm); they were started on different rectangles and end at feet 0.9 to 1.9 mm apart whose distances differ by at most 5.3e-8 mm, less than what `short` states. Both feet lie on both surfaces to 3e-14 mm.
- **Extruded faces, 13 probes on 2 faces of one file.** Points on the face. The engine says a distance of 0 and the shared search up to 1.3e-9 mm: it does not look for a point nearer by less than the rounding of the surface there, 7.1e-9 mm, since the file states its sweep from an origin 500 m away.
- **Offset faces.** The engine holds a fit, good to 2e-6 mm; the shared form evaluates the offset itself. At every foot tried the fit is within 1.34e-6 mm of the true offset. The one probe 5.7e-4 mm apart (file 00001882, face #243) was the shared search: at a border where the offset surface has a cusp, its steps took the standing slope for a pole and left the right foot for a farther place. The search said so (`short` = 5.7e-4 mm). The steps no longer do that (`climb`; test `steps_from_a_border_where_the_slope_stands_still_do_not_end_farther_off`).
- **Tangents of spline edges.** Two edges of file 00009609 slow to a stand at an end: their last two control points are 1e-8 mm apart. The derivative there points where the curve goes for that far and no farther, up to 1.57 rad from where it goes over any longer stretch. The engine's rule for such a place now lives in the shared layer (`binary64::heading`, `CurveForm::tangent`); with it no edge of the set has two tangents more than 4.4e-10 rad apart.

So there is one evaluation. What stays two is named in [piece 10](../pieces/10-editing-engine.md): the engine's feet of a point, which add a sign, a normal and a border to the shared search; the closed form for the nearest point of a conic; and fitted offsets.
