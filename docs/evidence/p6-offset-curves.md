# Offset spline curves (ROADMAP 6.10)

Roadmap item 6.10 lists "offset spline curves" among the surface tools. Done when: "Each tool builds and edits the agreed surface examples." Projection, wrapping, fill, point fitting, imprint and split have their evidence in [P19](p19-surface-tools.md). This page covers the offset.

Status: built and tested. The example list below was proposed by this lane and is waiting for the owner's agreement.

## What was built

`offset_path` is a recipe step (format 6): a path moved square to a direction `d` by a signed distance, within a stated tolerance, 1/1000 mm by default ([RECIPE.md section 4.27](../RECIPE.md#427-offset-path)). Its value is a path, so imprint and the other path readers take it. The kernel call is `catallax_features::offset_recipe_path`.

- **Offset rule.** Each point `c` with tangent `T` moves to `c + s N`, with `N` the unit vector along `T × d`. Heights along `d` stay. Outside a corner, an exact arc of radius `|s|` about the corner joins the two offsets. Inside, both stop where they cross, seen along `d`.
- **Fit and proof** (`catallax_shapes::curve_offset`, [piece 2](../pieces/02-shapes.md#curve-offsets)). Each arc or spline segment is fitted with cubic Hermite pieces whose points lie on a dyadic grid. Each piece is proved within the tolerance of the true offset at the same parameter, by the signs of Bernstein coefficients in exact rational arithmetic. Regularity is proved first: `d` is never along the tangent, and the offset does not fold. Each join point is proved within an eighth of the tolerance.
- **Imprinting consecutive splines.** An imprint of a path whose spline segments follow each other refused with `boolean.imprint-ambiguous`, because the boolean curve-pair solver had no rule for two splines. `catallax_intersect::native_spline_end_meetings` now proves, where it can, that two splines meet only at the ends they share ([piece 5](../pieces/05-boolean-engine.md)). It runs only where the solver refused before. Authored paths with consecutive splines gain from it too.

## The examples

Each recipe example builds through `evaluate_incremental_outcome` within 100 million work, is checked, and rebuilds from its first checkpoint after one edit. Tests: `catallax-features` `tests/offset_curves.rs`. Every example uses a 40 × 30 × 10 block, offsets along `+z` and the default tolerance.

| Example | Edit | Checks | Build work, first and edited |
| --- | --- | --- | ---: |
| O1 an open cubic spline across the top, offset 3 both ways; the source and both offsets imprinted | distance 3 to 2 | top in four; volume kept; STEP | 21,322,239 and 19,158,250 |
| O2 a smooth path of a line, a tangent cubic, a tangent arc and a line, offset 2 both ways; both offsets imprinted | distance 2 to 5/2 | no corner joins; every sampled offset point at the distance from the source within 1.1e-3 mm, at its foot's height; top in three; volume kept; STEP | 80,972,669 and 82,148,266 |
| O3 a line, then a spline leaving it at a corner; the source and both offsets imprinted | move the corner from x = 15 to 18 | one rounded corner on the outside, one trimmed corner on the inside; the corner arc's ends at radius 3 about the corner; the trimmed line ends short of it; distance check; top in four; STEP | 24,086,837 and 18,817,279 |
| O4 a closed loop of four cubic splines near a circle of radius 8, offset 2 outward and inward; all three loops imprinted | distance 2 to 3 | both offsets close; distance check; the ring between them has the area 2 s L of the loop's length L within 0.01 mm²; top in four; STEP | 54,071,655 and 79,336,813 |
| O5 a spline rising from z = 2 to 6, offset 4 square to z | the rise 6 to 9 | distance check in plan; heights kept along it | 251,631 each |
| O6 refusals | none | an offset of 8 inside a bend of radius about 7: `offset.curve-folds`; a line along `d`: `offset.direction-along-tangent`; a tolerance at least the distance: recipe error | |

The distance check is independent of the fit: the test evaluates the offset's own lines, arcs and Bézier spans from their stored controls, and measures the plan distance from each sample to a 2,000-point polyline of the source.

O2 imprints only the offsets. The source path holds an exact arc beside a spline, and the curve-pair solver has no rule for a circle and a spline; the offsets replace the arc by fitted cubic spans. A split by the sheet of a fitted offset is slow, because each cubic span sweeps its own ruled patch: a slab split by a 14-span offset sheet did not finish inside 400 million work. The examples therefore imprint.

## Generated set

`catallax-shapes` `tests/curve_offset.rs` draws 200 seeded planar Bézier spans: degree 3 or 5, a third of them rational with weights in [1, 2]. Each is offset either way by half its sampled fold radius, at most 4 mm. Each offset is proved regular, then fitted and proved at tolerances 1e-2, 1e-4 and 1e-6 mm. An independent binary64 evaluation, written in the test from the Bernstein basis, compares each fitted piece with the true offset at 41 parameters. All 200 × 3 offsets certify: 24,988 pieces, the largest sampled error a quarter of the tolerance (0.250). No possible offset in the set refused.

`tests/spline_end_meetings.rs` in `catallax-intersect` checks the shared-end rule on a tangent join, a corner of nearly a half turn and two splines closing a loop. A crossing in a span's interior, a cusp at the shared end and an overlap stay undecided.

## OpenCASCADE read-back

`tools/step-regressions/check_offset_curves.py` reads each exported block with OpenCASCADE 8.0.1.1's raw STEP builder at 1e-7 mm, with healing off.

| Export | Solids | Valid | Faces | Volume relative error |
| --- | ---: | --- | ---: | ---: |
| o1, o1-edit | 1 | yes | 9 | 0, 1.5e-16 |
| o2, o2-edit | 1 | yes | 8 | 1.5e-16 |
| o3, o3-edit | 1 | yes | 9 | 1.5e-16 |
| o4, o4-edit | 1 | yes | 9 | 4.5e-16, 3.0e-16 |

## Census controls and suites

The curve-pair rule changes a boolean path, so all 822 published Phase 6 census controls ran on base `2dc0757dee49d5c350ac88c50a3eeea2623a9606` and on `eff5321cb8a15f46ca20e58879ae5b0ad0aea9bc`, this change's code, at the default allowance of 20 million and at `u64::MAX`. The observer is `opened_import`, patched as in [the circular hole nesting rerun](numerical-circular-hole-nesting.md#rerun-procedure) to record refunded and uncharged work, with sources from the pinned public archive.

| Work allowance | Identical responses | Controls with different total work | Charged work, open | Charged work, export |
| --- | ---: | ---: | ---: | ---: |
| Default (20 million) | 822 / 822 | 0 | 2,396,372,816 on both | 358,633,136 on both |
| Uncapped | 822 / 822 | 0 | 1,537,845,145,687 on both | 532,324,308 on both |

No control lost anything, and no work rose.

At that revision `cargo clippy --workspace --all-targets -- -D warnings` is clean. The release suites of `catallax-recipe`, `catallax-shapes`, `catallax-intersect` and `catallax-boolean` pass. So do these `catallax-features` tests: `offset_curves`, `surface_tools`, `imprint_split`, `fill`, `incremental`, `recipes`, `straight_sweeps`, `line_arc_sweeps`, `curved_line_arc_sweeps`, `spline_offset_refusal` and both mesh Boolean suites.

## Rerun

```sh
cargo test --release -p catallax-shapes --test curve_offset
cargo test --release -p catallax-intersect --test spline_end_meetings
CX_OFFSET_CURVES_STEP=out cargo test --release -p catallax-features --test offset_curves
python tools/step-regressions/check_offset_curves.py out   # OCP 8.0.1.1 (cadquery-ocp)
```
