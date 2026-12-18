# Lofted duct: the subtract, its export and its display

ROADMAP 6.2 counts the phase-2 [lofted duct](../../tools/checkpoint/phase2/P9-lofted-duct.json) among its three target edit chains. The outer loft runs from a 40 by 20 rounded rectangle at z = 0 to a radius-12 circle at z = 40. The inner loft runs from a 36 by 16 rounded rectangle at z = -1 to a radius-10 circle at z = 41, and the duct is the outer loft minus the inner one. The scoreboard's edit sets the inner outlet radius to 10.5. [The loft page](edit-chain-lofted-duct-lofts.md) covers the two lofts; this page covers the subtract, its STEP export and its display.

## Where main stops

On main at `4a001bd8`, both lofts build and the subtract refuses after 51.4M work, for the original and the edit alike:

```
intersect.spline-pair-irrational: rational atlas with rational atlas: the spline pair search needs rational patch coefficients
```

## Why the subtract was expensive

Both lofts have side carriers with coefficients in √2, so every exact question about a side point or a side curve works in Q(√2). Once the pair search answered, the subtract asked many such questions. It classified each of 22 face pieces with a ray from an algebraic witness point, and the ray met the other loft's sides and caps at algebraic points. It placed each hit in a cap by meeting a probe line with the cap's spline boundary, which isolated roots of norm polynomials of degree 6 to 20. It oriented the result shell from its first face, a loft side, with a ray along an algebraic normal. It also proved the two lofts' sides apart with 128-bit ball nets, and it took normal forms of the section equation on every chart, including charts the section plane never reaches. Measured on a 2G allowance part way through this work, the subtract spent 928M: 111M intersecting, 39M imprinting, 368M classifying and 449M sewing.

## What changed

- **Chart rows on curves.** A B-spline curve can record that it is a row of a rational patch by construction (`PatchRow`). Loft side edges, section rows and chart boundaries record their rows, shared by every chart with that row. Points on such curves are placed in the patch's parameters without a solve, and a recorded side row is accepted as the side without proving two polynomials equal. That alone takes the two lofts from 50M to 32M.
- **Cells of row-bounded atlas faces.** Where every loop of an atlas face runs along recorded rows, imprinting walks the loops in the atlas's source parameters and finds each cell's winding there (`imprinting/atlas_rows.rs`). A rational parameter point strictly inside a face is its witness, but only when no barrier besides the face's own edges divides it.
- **Control nets in hardware intervals.** A patch's control hull (`rational_patch/hull.rs`) excludes points and lines from charts before any preimage or line hit. The separation of the two lofts' sides runs on the same nets, and the section search skips a chart whose net lies strictly on one side of the section plane. None of these makes a decision; a case they cannot settle goes to the exact test.
- **Clear rays.** Classification first tries small whole directions that the nets prove clear of every spline face with algebraic coefficients, so that only the other faces are met exactly (`containment.rs`). In a body with such faces, a ray meets a plane by substitution, which gives the ray's own parameter in closed form. A solid whose shells are not closed now refuses containment instead of answering from one ray.
- **Planar faces bounded by splines.** A point in a planar face bounded by lines and B-splines is placed by cutting the boundary into arcs that each lie in an open half-plane of the point. A ray then crosses an arc an odd number of times exactly when the arc's ends lie on opposite sides of the ray's line (`carrier_bounds/plane_region.rs`). The witness probes of cap cells use the same arcs to clear their straight paths; the probe's own curve is crossed once at its start, shown by monotone Bernstein coefficients.
- **Shell orientation.** When a shell's first face is a spline with algebraic coefficients, its orientation ray starts on a planar face instead, from a rational witness along an exact normal.
- **Atlas faces of one source stay apart.** Sewing no longer merges two atlases of the same source with different charts into one face (`RationalAtlas::same_charts`). Without this, sewing merged pieces of different charts into faces whose kept surface did not cover them: the kernel reported 4 faces and OCCT read 6 from the export. Both now count 10.
- **STEP export.** An atlas face with several charts is written as one piecewise Bezier B-spline surface. Each grid cell is its chart restricted to the cell, interior knots have full multiplicity, and a cover that wraps round a periodic parameter is unrolled first (`RationalAtlas::piecewise_carrier`). Shared chart rows must have equal homogeneous controls, which the export proves before it writes each row once. The exact writer takes this path only where every face on the atlas runs along recorded chart rows, whose pcurves are exact lines in the atlas's parameters; other trims keep the approximate path they take on main.
- **Display.** The mesher accepts an atlas cover that crosses a periodic seam as its two runs. After its 48 centroid rounds, refinement splits a still-failing facet's longest free edge for up to 48 more rounds; a thin facet against the inner sides' trim had kept its centroid on one line. Faces that finished within 48 rounds are unchanged.
- **Roots in one quadratic tower.** Spline-line meetings whose coefficients lie in one quadratic tower are solved through the tower's rational norm. A line-patch system with an equation linear in one parameter is solved by substitution, and a known root at the line's placed origin is divided out exactly.

## Results

Release builds on a shared build station, through the head-to-head driver and the OCCT 8.0.1.1 check of the edit-chain scoreboard, at the scoreboard's 100M allowance per phase, at `90ff6415`.

| Variant | Build work | Display work | STEP work | OCCT check of the export |
| --- | ---: | ---: | ---: | --- |
| original | 79,061,473 | 38,542,697 | 19,928,973 | valid closed solid, 10 faces as the kernel reports |
| edited, inner outlet radius 10.5 | 78,949,169 | 38,334,691 | 19,928,223 | valid closed solid, 10 faces as the kernel reports |

The scoreboard records the duct as done for Catallax, OpenCASCADE (CadQuery 2.6.1) and SMLib (smlibpy 0.4.0):

| Target | Catallax | OpenCASCADE (CadQuery 2.6.1) | SMLib (smlibpy 0.4.0) | Catallax work (build, edit) | Catallax names |
| --- | --- | --- | --- | ---: | --- |
| phase2/P9-lofted-duct | done | done | done | 79,061,473, 78,949,169 | passed |

Measurement still refuses on the duct (`measure.unsupported-surface`): there is no measurement definition for atlas faces yet. The scoreboard does not count measurement.

## Volume witness

[`tools/checks/loft_volume.py`](../../tools/checks/loft_volume.py) integrates the RECIPE 4.12 definition of a two-section loft without Catallax. Its new `--between Z0 Z1` option measures the slab of a loft between two horizontal planes. The inner loft cuts through both of the outer loft's caps, so the duct is the outer loft less the inner loft's slab between z = 0 and z = 40. The script's orders 20, 40 and 80 agree to 1e-11.

| Variant | Outer loft | Inner slab | Witness | OCCT volume of the Catallax export |
| --- | ---: | ---: | ---: | ---: |
| original | 24448.303020513 | 17715.155228914 | 6733.147791598 | 6733.147791613 |
| edited | 24448.303020513 | 18445.669059009 | 6002.633961504 | 6002.633961518 |

OCCT's volumes are `BRepGProp::VolumeProperties` at a tolerance of 1e-9; both agree with the witness to about 2e-12 relative. The reference kernels' own exports have other volumes (6853.30 and 6138.21 for CadQuery) because their lofts join the sections by another correspondence. The scoreboard checks validity and face counts, not volumes across kernels.

## Census controls

The 822 Phase 6 census controls ([results](../research/step-census-phase-6/results.csv)) were opened and exported by main at `4a001bd8` and by this change at `90ff6415`, at the default 20M allowance and uncapped. All 822 responses are identical at both allowances, and no control's total work changed:

| Allowance | Identical responses | Controls with other work | Open work charged | Export work charged |
| --- | ---: | ---: | ---: | ---: |
| 20M | 822 of 822 | 0 | 2,396,368,970 on both | 358,633,136 on both |
| uncapped | 822 of 822 | 0 | 1,537,763,874,246 on both | 532,094,708 on both |

## Tests

- `crates/catallax-app/tests/p9_lofted_duct.rs`: both variants build inside one 100M allowance, have 10 faces, check clean and export exact STEP with 10 faces.
- `crates/catallax-app/tests/display_bounds.rs` now meshes the duct, because it builds, and samples all 10 faces inside their reported bounds.
- `crates/catallax-boolean/src/carrier_bounds/plane_region.rs`: points in a quarter disc bounded by a rational arc are placed as the exact test places them, points on the boundary are left alone, and a probe path from its own arc clears it while a path across does not.
- `crates/catallax-shapes/tests/atlas_piecewise_carrier.rs`: the piecewise carrier of a two-span atlas equals each chart on its rectangle.
- The downstream suites that first failed on this branch pin its fixes: `surface_tools` c5 (a whole-face witness in the wrong cell), `spline_bounds` (a body short of a face), and the pinned work in `clash_assembly`, `end_condition_baseline`, `numerical_step`, `fillet_mixed_vertices` and `hidden_line_views`, which is back to main's.

## Reproduce

```
python3 tools/checks/loft_volume.py tools/checkpoint/phase2/P9-lofted-duct.json outer
python3 tools/checks/loft_volume.py tools/checkpoint/phase2/P9-lofted-duct.json inner --between 0 40
cargo test --release -p catallax-app --test p9_lofted_duct
CATALLAX_DISPLAY_CASES=phase2-P9-lofted-duct cargo test --release -p catallax-app --test display_bounds
```

The scoreboard row comes from the edit-chain scoreboard driver run on `tools/checkpoint/phase2/P9-lofted-duct.json` with all three engines.

## Limits

- Measurement refuses on atlas faces, as above.
- The export spends about 15M of its 19.9M proving shared chart rows equal.
