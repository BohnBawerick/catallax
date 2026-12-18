# P6 6.13: curvature-continuous blends

Roadmap step 6.13 lists curvature-continuous blends among its rare tools, done when "each works on the agreed cases through the app". COVERAGE E8 sets the bar as general input, not a first build. In Catallax these blends are the `fillet_g2` operation and the `"corner": "curvature"` option of `fillet` ([RECIPE.md section 4.5.3](../RECIPE.md#453-curvature-continuous-fillets)). Phase 6 addition P20 built them on curved edges, rings, seams, tangent ends and corners. The closing audit found no evidence page that names this line. This page links the existing evidence to the agreed cases. It adds no code.

## The agreed cases

The agreed lists ([p2-case-lists.md](p2-case-lists.md), agreed by the owner on 10 December 2026) send 29 fillet cases to `6.13-curvature`. The P20 page counts 30; [p2-case-lists.json](p2-case-lists.json) holds 29 with `"where": "6.13-curvature"`, and the table below lists each of them.

Tests: `catallax-features` [tests/g2_fillets.rs](../../crates/catallax-features/tests/g2_fillets.rs). Each builds through the kernel's recipe evaluator under a 100M allowance. The P20 page gives the OpenCASCADE read-back, the closed-form volumes and the curvature steps across each seam.

| Case | Result on main | Evidence |
| --- | --- | --- |
| `862-fillet-curvature-continuous-box-edge` | builds exactly | `a_box_edge_builds_exactly_with_curvature_continuous_contact`; [P20 first batch](p20-variable-g2-fillets.md#agreed-cases) |
| `cov-fillet-section-curvature-box-edge-r3` | builds exactly | the same test and section |
| `every-l-bracket-inside-bend-r3-curvature` | builds, fitted, 9 faces | [P20 first batch checks](p20-variable-g2-fillets.md#checks): OpenCASCADE 7524.359353 mm³ against 7524.359369 in closed form |
| `2708-fillet-curvature-continuous-angled-ends` | builds, fitted, 7 faces | the same table: 11867.724497 against 11867.724600 |
| `cov-fillet-section-curvature-pipe-on-plate-r2` | builds, fitted | `a_pipe_root_takes_the_pipe_curvature_at_its_contact` |
| `every-hole-top-rim-r1-curvature` | builds, fitted ring | `rings_take_the_curvature_section_in_every_meridian_plane`; [second batch](p20-variable-g2-fillets.md#second-batch-closed-rings) |
| `cov-fillet-section-curvature-boss-root-r2` | builds, fitted ring | the same test and section |
| `every-block-cylinder-crease-block-top-edge-r2-curvature` | builds | `a_block_edge_running_into_a_cylinder_wall_is_fitted`; [third batch](p20-variable-g2-fillets.md#agreed-cases-1) |
| `report-peg-front-curvature-round-r2` | builds | `a_bar_edge_running_tangent_into_a_peg_is_fitted`; third batch |
| `report-fillet-curvature-three-edges-at-bar-corner` | builds | `a_bars_corner_beside_its_peg_closes_on_a_fitted_patch`; third batch |
| `cov-fillet-g2-pocket-corner` | builds | `a_pockets_inner_corner_closes_on_a_fitted_patch`; third batch |
| `9-fillet-corner-r5-curvature-default-setback` | builds | `rolling_rounds_at_a_box_corner_close_on_a_curvature_patch`; third batch |
| `every-box-corner-three-edges-r3-curvature-setback-3-5` | builds | `rolling_rounds_take_a_setback_just_past_their_radius`; third batch |
| `9-fillet-corner-setback-1-5-not-past-r2-curvature` | refuses as agreed, `fillet.setback-too-short` | `a_curvature_corner_of_rolling_rounds_needs_its_setback_past_the_radius` |
| `9-fillet-corner-setback-2-not-past-r2-curvature` | refuses as agreed, `fillet.setback-too-short` | the same test |
| `every-box-corner-three-edges-r3-curvature-setback-3-refused` | refuses as agreed, `fillet.setback-too-short` | third batch |
| `cov-fillet-g2-corner-beside-a-cylinder` | builds | `corner_on_a_cylinder` (STEP stem `g2-cylinder-corner`); [fourth batch](p20-variable-g2-fillets.md#fourth-batch-corner-fans-and-setback-fits) |
| `cov-fillet-g2-oblique-three-edge-corner` | builds | `oblique_corner` (`g2-oblique`); fourth batch |
| `cov-fillet-g2-four-edge-apex-corner` | builds | `four_edges_end_at_one_apex` (`g2-four`); fourth batch |
| `cov-fillet-g2-five-edge-apex-corner` | builds | `five_edges_end_at_one_apex` (`g2-five`); fourth batch |
| `cov-fillet-g2-mixed-corner` | builds | `mixed_corner_at_a_pocket_lip` (`g2-mixed`); fourth batch |
| `report-fillet-g2-corner-of-bar-running-into-cylinder` | builds | `rolling_bar_at_a_tangent_wall` (`rolling-bar`); fourth batch |
| `report-fillet-g2-corner-of-bar-running-into-cylinder-outside-setback` | builds | `rolling_bar_cut_outside_the_setback` (`rolling-bar-cut`); fourth batch |
| `report-fillet-curvature-three-edges-at-bar-corner-solver-residues` | builds | `scalar_corner_with_solver_residue` (`rolling-residue`); fourth batch |
| `report-fillet-curvature-three-edges-at-bar-corner-solver-residues-outside-setback` | builds | `scalar_corner_with_solver_residue_cut_outside_the_setback` (`rolling-residue-cut`); fourth batch |
| `9-fillet-corner-curvature-with-reduce-fit` | builds | `corner_fit_modes_keep_the_requested_radius` (`rolling-reduce`); fourth batch |
| `9-fillet-corner-curvature-with-taper-fit` | builds | the same test (`rolling-taper`); fourth batch |
| `every-fillet-after-fillet-curvature-front-then-side-r3-partial-chain` | refuses as agreed: the edge runs on tangentially into the first round's end section | `unsupported_and_invalid_g2_fillets_refuse_by_name`; [P20 first batch](p20-variable-g2-fillets.md#agreed-cases) |
| `every-fillet-after-fillet-curvature-front-then-side-r3` | refuses as agreed: `fillet_g2` has no tangent-chain option, so the chain's edges refuse as strips that meet | [P20 first batch](p20-variable-g2-fillets.md#agreed-cases) |

All 29 agreed cases build, or refuse where the agreed answer is a refusal.

## Rerun on main

On 18 December 2026, on the shared build station, main at `2dc0757de` passed `cargo test --release -p catallax-features --test g2_fillets --test variable_fillets`: 43 tests in `g2_fillets` and 10 in `variable_fillets`, none ignored.

## Status against the done-when line

The kernel half is met on main: every agreed curvature case builds or refuses as agreed, through the same recipe evaluator the application calls. The app half, the SolidDraft fillet options, is separate. The limits the P20 page records stay: two corners of rolling-ball rounds in one step pass the 100M allowance, and the patch fit costs more than the sampled fit of the recipe reference.
