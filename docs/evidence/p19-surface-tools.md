# P19 surface tools: projection, open-curve imprint and split by a sheet

Roadmap item P19 (section 6.10), second batch. The [first batch](p19-imprint-split-extension.md) made imprint and split user operations and the sheet extension exact. This batch adds the tools that work on surfaces: a path imprinted where it lies on a part, a path projected along a direction onto chosen faces, and a part split by the sheet a path sweeps. [RECIPE.md sections 4.23 and 4.24](../RECIPE.md#423-imprint) define them; [piece 5](../pieces/05-boolean-engine.md#imprint-and-split-as-user-operations) gives the kernel calls and refusal codes.

Done when: "each tool builds and edits the agreed surface examples". The owner agreed the example list below on 17 Dec 2026. It was proposed, then amended once while the kernel work showed what each example needs; the amendments are marked below.

## How the tools work

A path and a direction define one sheet: the points `c + t d` for each `c` on the path and every real `t`. A line sweeps a plane, an arc a circular cylinder (direction along its axis) or an elliptic cylinder (oblique), and each Bezier span of a spline one ruled rational chart. The sheet runs past the target's certified bounding sphere both ways, so its far edges never meet the target.

- **Imprint by projection** sections the sheet against every face of the target and keeps the cuts on the chosen faces. Each free edge of the sheet is checked against the target exactly first. An edge that ends a cut inside a chosen face refuses, because a face cannot hold an edge with a free end.
- **Split by a sheet** imprints the sheet on the target, keeps the sheet's pieces inside it, and finds the cells by union-find over edge uses. Where two target faces meet a sheet edge, each takes the sheet face used against its own sense; the two uses of a sheet face border the cells on its two sides. The cells are sewn with that fixed pairing. Each piece's side comes from the sense of the sheet faces that bound it.
- **Open-curve imprint** builds a wire body from the path and uses the existing wire imprint.

OpenCASCADE has the same tools as `BRepProj_Projection` (cylindrical projection along a direction, both ways), `BRepFeat_SplitShape` (curves on faces) and `BRepAlgoAPI_Splitter` with a face tool. Its splitter keeps a sheet that ends inside a solid as an internal face: with OpenCASCADE 8.0.1.1, a plane face that stops halfway through a box gives one solid holding one `INTERNAL` face. Catallax refuses that cut, because its solids hold no internal faces.

## The examples

Each recipe example builds through `evaluate_incremental_outcome`, is checked, and rebuilds from its first checkpoint after one edit. Tests: `catallax-features` `tests/surface_tools.rs`.

| Example | Edit | Checks |
|---|---|---|
| A1 open line across a block's top | move the start | 7 faces, top in two; volume kept; STEP read back |
| A2 two-segment path over an edge | move the corner | top and side each in two; volume kept; STEP |
| A3 open cubic spline across the top | move a control point | top in two; volume kept; STEP |
| B1 line projected onto a cylinder wall | move the line | wall in two; volume kept; STEP |
| B2 line projected across a top and a 6 mm round | move the line | top and round each in two; volume kept; STEP |
| B3 line and circle projected onto a dome | circle radius 4 to 5 | dome in three; volume kept; STEP |
| B4 line through the axis projected onto a torus rim (amended) | turn the line | band in two along meridians; volume kept; STEP |
| B5 line projected onto the spline face a split leaves (amended) | move the line | spline face in two; point classification |
| C1 block split by an arc sheet | radius 15 to 25 | both sides; sides sum to the block; STEP |
| C2 block split by a cubic spline sheet | move a control point | both sides; point classification |
| C3 round bar split by a cylinder across it | move the arc | both sides; sides sum to the bar; STEP |
| C4 slab split by a two-dip quadratic wave (amended) | deepen the dips | two lenses above, one piece below; point classification |
| C5 block split by an exact biquadratic saddle, kernel only (amended) | a saddle too small refuses | two pieces, Front and Back; point classification |

"Volume kept" compares Catallax's volume enclosure of the result with that of the target, each to 1e-5. "Sides sum" adds the enclosures of both sides of one sheet. Catallax's volume integrals do not cover spline atlas faces (`measure.unsupported-surface`), so the spline examples use exact point classification on both sides of each cut instead.

### OpenCASCADE read-back

OpenCASCADE 8.0.1.1 (`cadquery-ocp`) read every STEP export with `StepToTopoDS_Builder` at 1e-7 mm, with `read.stdsameparameter.mode` and `read.maxprecision.mode` off. Each solid passes `BRepCheck_Analyzer`. Volumes use adaptive integration (`VolumeProperties_s(shape, props, 1e-9, False, False)`) and are compared with values worked out by hand:

| Export | OpenCASCADE volume (mm³) | Expected | Relative error |
|---|---:|---:|---:|
| A1, A2, A3 | 4000.000000000 | 20 × 20 × 10 | ≤ 2.3e-16 |
| B1 | 12566.370614358 | 4000π | 1.1e-13 |
| B2 | 15690.973355292 | 16000 − 40(36 − 9π) | 1.0e-15 |
| B3 | 2094.395102393 | 2000π/3 | 6.9e-14 |
| B4 | 3028.370183989 | 1000π less the rim by Pappus | 1.5e-16 |
| C1 above + below | 4000.000000000 | the block | 4.6e-16 |
| C3 above + below | 3141.592653589 | 1000π | 1.5e-13 |

The check is `tools/step-regressions/check_surface_tools.py`. It takes the folder the tests write to when `CX_SURFACE_TOOLS_STEP` names one: `CX_SURFACE_TOOLS_STEP=out cargo test -p catallax-features --test surface_tools`, then `python check_surface_tools.py out` with OCP 8.0.1.1.

The STEP writer covers a spline face as a whole chart, or trimmed beside a spline fillet. A spline face that a cut trims (C2, C4, B5) is refused with `numbers.geometric-gap-unproven` ("a physical edge does not cover a complete rational patch row"); the tests pin that refusal so a writer for trimmed charts updates them.

### Display

Keeping C3's lower side built, but its display refused with `mesh.precision-or-budget` ("periodic or trimmed triangulation did not close consistently"). That side's piece of the bar's cylinder crosses the cylinder's seam inside the face, and its one loop is the curve where the two cylinders meet, so no boundary sample lies on the seam. The display mesher triangulates a periodic face over shifted copies of its parameter domain and keeps one copy of each triangle. It chose the copy by the triangle's centroid, so the two halves of a lattice cell across the seam came from two copies, and those copies had broken the tie of the cell's Delaunay diagonal differently: the halves overlapped. The mesher now keeps the copy whose lowest vertex parameter lies in the first period, which takes both halves of a cell from one copy. Both sides of C3 display at both arc heights, and their mesh volumes add up to the bar's within the chord tolerance times the mesh area (`crates/catallax-mesh/tests/periodic_seam.rs`).

## Amendments to the proposed list

- **B4.** A line off the axis cuts the torus band in a spiric curve, which the exact section refuses (`intersect.traced-pair-required`). A line through the axis cuts it along two meridian circles.
- **B5.** The proposal named a smooth loft. Its side faces are spline atlases next to spline atlases, and the section stage has no cut of a curve on one atlas against another (`intersect.parametric-surface`). The spline face that C2's split leaves has plane neighbours, so the projection onto it builds.
- **C4.** Cubic spans took about 0.4 billion work units for one build and an exact-coincidence proof refused one edit. Quadratic spans take 2.7M to 4.0M per build.
- **C5.** The extended saddle of D1 has C1 joins at its old edges, so it is several charts; the sheet split takes one-chart spline sheets (`catallax_features::spline_sheet`). C5 uses a one-span saddle large enough to cut through.

## Refusals

| Input | Refusal |
|---|---|
| A sheet with a free edge inside the target | `boolean.split-sheet-open` |
| A cut across a tube, whose one piece lies on both sides | `boolean.split-sheet-joins` |
| A projected or wire cut that ends inside a face | `boolean.imprint-open-end` |
| One cut from rim to rim of a closed band | `boolean.imprint-slit` |
| A line along the direction, an arc whose plane holds it | `features.sheet-along-direction`, `features.sheet-arc-in-plane` |
| A piece with the sheet on both sides, or not bounded by it | `features.split-side` |

Tests: `a_sheet_that_ends_inside_and_curves_that_divide_nothing_refuse` and `imprint_and_split_tools_are_checked` in `catallax-features`, `a_sheet_that_does_not_cut_through_refuses` in `catallax-boolean` `tests/imprint.rs`.
