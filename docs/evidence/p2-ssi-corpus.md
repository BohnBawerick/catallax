# P2: Catallax on the SSI corpus

Phase 6 addition P2 under step 6.2. This records how Catallax main scores on
the public SSI corpus: 119 surface pairs with exact truth and their own scorer
(<https://github.com/jyviko/ssi-corpus>, MIT OR Apache-2.0, commit
`b04c8a6093a8`). Each pair ran as given and in moved, turned and scaled copies.

Run on 7 Dec 2026 at commit `0e5d2fda1ca1`. That commit is main `7a86b7cca`
plus the runner in `crates/catallax-intersect/examples/ssi_case` and
`tools/ssi-corpus`. No kernel source differs from main. The full per-pair data,
with work and time for every pose, is in [p2-ssi-corpus.json](p2-ssi-corpus.json).

The tables below preserve that run. Its runner approximated the slope in
`c2_cones_tangent_ruling`, so the recorded refusal does not measure Catallax
on the intended tangent cones. A new run reconstructs the shared ruling and
reports failures to represent input or draw an answered intersection as
`runner error`. This includes declared spline seams that the encoded control
net cannot represent exactly. It also includes `y23_t6_ex4_tangential_point`,
whose written decimals separate the surfaces by about 5.9e-17 at the stated
contact. The current report classifies an exact disjoint answer there as
`runner error` with code `runner.input`. The tables below still need a run
with the corrected runner.

To score the current runner:

```sh
python3 -B tools/ssi-corpus/run.py --out /tmp/ssi-scores
```

[tools/ssi-corpus/README.md](../../tools/ssi-corpus/README.md) explains the
runner, the poses and the outcomes.

## Scores

The scorer graded every pose at approximation tolerance 1e-6.

| Pose | Answered | Refused | Wrong | Crashed |
| --- | ---: | ---: | ---: | ---: |
| as given | 62 | 57 | 0 | 0 |
| moved | 61 | 58 | 0 | 0 |
| turned | 61 | 58 | 0 | 0 |
| scaled | 62 | 57 | 0 | 0 |

No pair is wrong in any pose. Every answer Catallax gave passed the corpus's
coverage, topology and accuracy checks, and every other pair refused with a
named code.

The corpus's README reports, with the same scorer and tolerance, 81 passes for
SMLib's `GlobalSurfaceIntersect` and 47 for SolidCraft's face/face
intersection. It does not split their other pairs into wrong and refused.

## By class, as given

| Class | Pairs | Answered | Refused |
| --- | ---: | ---: | ---: |
| 1 transversal | 14 | 10 | 4 |
| 2 tangent curve | 10 | 5 | 5 |
| 3 isolated point | 7 | 4 | 3 |
| 4 singular | 6 | 3 | 3 |
| 5 boundary | 8 | 6 | 2 |
| 6 coincident | 7 | 4 | 3 |
| 7 near-degenerate | 24 | 20 | 4 |
| 8 periodic/seam/pole | 12 | 8 | 4 |
| 9 high degree/rational | 6 | 2 | 4 |
| Y23 published parameters | 6 | 0 | 6 |
| Y23 reconstruction | 19 | 0 | 19 |

The 25 Y23 pairs come from Yang, Jia and Yan (2023): torus and ellipsoid pairs,
and high-degree spline pairs fitted to that paper's figures. Catallax answers
none of them.

## Refusals, as given

| Code | Pairs | What it means |
| --- | ---: | --- |
| `work-limit` | 16 | The intersection used the whole 100,000,000-unit allowance. |
| `shapes.rational-patch-unproven` | 14 | Catallax could not admit the NURBS patch as a proved rational patch or atlas. |
| `intersect.unsupported-pair` | 14 | No intersection method covers the surface pair. |
| `intersect.rational-patch-section` | 11 | A spline patch's section by an analytic surface did not complete. |
| `intersect.traced-pair-required` | 2 | The analytic pair needs a traced proof, and the traced path refused too. |

## Pairs whose outcome depends on the pose

Two spline pairs run out of work in one pose and answer in the other poses.

| Pair | As given | Moved | Turned | Scaled |
| --- | --- | --- | --- | --- |
| c9n_deg6_circle | answered, 21.7M | answered, 21.7M | work-limit | answered, 21.7M |
| c9n_rational_deg5_cyl_arc | answered, 34.9M | work-limit | answered, 90.5M | answered, 35.1M |

The scorer reports work increases over 10% separately from outcome changes.
In the recorded run, turning `c9n_rational_deg5_cyl_arc` raised its work from
34,934,611 to 90,522,227 units. Turning `c4_viviani_figure8` raised its work
from 1,016 to 5,339 units. Both pairs answered as given and when turned.

The work meter counts decisions only, so most closed-form pairs show 0.

## Every pair

| Pair | Class | as-given | moved | turned | scaled | Work, as given |
| --- | --- | --- | --- | --- | --- | ---: |
| c1_cone_plane_ellipse | 1 transversal | answered | answered | answered | answered | 0 |
| c1_cone_plane_hyperbola | 1 transversal | answered | answered | answered | answered | 0 |
| c1_cyl_cyl_two_loops | 1 transversal | answered | answered | answered | answered | 10 |
| c1_plane_cyl_ellipse | 1 transversal | answered | answered | answered | answered | 0 |
| c1_plane_halfcyl_arc | 1 transversal | answered | answered | answered | answered | 0 |
| c1_plane_sphere_circle | 1 transversal | answered | answered | answered | answered | 0 |
| c1_sphere_cyl_two_loops | 1 transversal | answered | answered | answered | answered | 66 |
| c1_torus_plane_nested | 1 transversal | answered | answered | answered | answered | 8 |
| c1n_cylN_plane_ellipse | 1 transversal | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | 134,921 |
| c1n_parab_parab_circle | 1 transversal | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | 1,558 |
| c1n_parab_plane_circle | 1 transversal | answered | answered | answered | answered | 17,525 |
| c1n_saddle_plane_hyperbola | 1 transversal | answered | answered | answered | answered | 3,501 |
| c1n_sphereN_cylN_two_loops | 1 transversal | refused: work-limit | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | refused: work-limit | 99,999,946 |
| c1n_torusN_planeN_nested | 1 transversal | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | 14,930,478 |
| c2_cones_tangent_ruling | 2 tangent curve | refused: intersect.traced-pair-required | refused: intersect.traced-pair-required | refused: intersect.traced-pair-required | refused: intersect.traced-pair-required | 0 |
| c2_cyl_cyl_external | 2 tangent curve | answered | answered | answered | answered | 0 |
| c2_cyl_on_plane | 2 tangent curve | answered | answered | answered | answered | 0 |
| c2_sphere_in_cyl | 2 tangent curve | answered | answered | answered | answered | 0 |
| c2_sphere_in_torus | 2 tangent curve | answered | answered | answered | answered | 0 |
| c2n_cylN_on_planeN | 2 tangent curve | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | 240,577 |
| c2n_parabcyl_plane | 2 tangent curve | answered | answered | answered | answered | 1,507 |
| c2n_quartic_circle | 2 tangent curve | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | refused: work-limit | refused: intersect.rational-patch-section | 45,049 |
| c2n_quartic_contact_parabola | 2 tangent curve | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | 312,760 |
| c2n_sphereN_in_cyl | 2 tangent curve | refused: work-limit | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | refused: work-limit | 99,999,583 |
| c3_sphere_on_plane | 3 isolated point | answered | answered | answered | answered | 0 |
| c3_sphere_torus_outer | 3 isolated point | refused: intersect.traced-pair-required | refused: intersect.traced-pair-required | refused: intersect.traced-pair-required | refused: intersect.traced-pair-required | 0 |
| c3_spheres_external | 3 isolated point | answered | answered | answered | answered | 0 |
| c3_spheres_internal | 3 isolated point | answered | answered | answered | answered | 0 |
| c3n_four_points | 3 isolated point | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | refused: work-limit | refused: intersect.rational-patch-section | 785,020 |
| c3n_parab_apex | 3 isolated point | answered | answered | answered | answered | 2,158 |
| c3n_parab_parab_apex | 3 isolated point | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | 1,558 |
| c4_cone_apex_plane | 4 singular | answered | answered | answered | answered | 0 |
| c4_steinmetz | 4 singular | answered | answered | answered | answered | 0 |
| c4_viviani_figure8 | 4 singular | answered | answered | answered | answered | 1,016 |
| c4n_cusp | 4 singular | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | 19,017 |
| c4n_saddle_tangent_plane | 4 singular | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | 696 |
| c4n_viviani_nurbs | 4 singular | refused: work-limit | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | refused: work-limit | 99,999,946 |
| c5_corner_to_corner | 5 boundary | answered | answered | answered | answered | 0 |
| c5_curve_on_edge | 5 boundary | answered | answered | answered | answered | 0 |
| c5_cyl_end_circle | 5 boundary | answered | answered | answered | answered | 0 |
| c5_cyl_quilt_seam | 5 boundary | answered | answered | answered | answered | 0 |
| c5_hemisphere_equator | 5 boundary | answered | answered | answered | answered | 0 |
| c5_shared_border_L | 5 boundary | answered | answered | answered | answered | 0 |
| c5n_curve_on_edge | 5 boundary | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | 82,373 |
| c5n_cylN_quilt_seam | 5 boundary | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | 8,483 |
| c6_cyl_overlap | 6 coincident | answered | answered | answered | answered | 0 |
| c6_planes_identical | 6 coincident | answered | answered | answered | answered | 0 |
| c6_planes_overlap | 6 coincident | answered | answered | answered | answered | 0 |
| c6_spheres_overlap | 6 coincident | answered | answered | answered | answered | 0 |
| c6n_cyl_vs_nurbscyl | 6 coincident | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | 132,501 |
| c6n_plane_vs_nurbsplane | 6 coincident | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | 1,486 |
| c6n_sphere_vs_nurbssphere | 6 coincident | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | 132,546 |
| c7_angle_planes_1e-3 | 7 near-degenerate | answered | answered | answered | answered | 1,681 |
| c7_angle_planes_1e-4 | 7 near-degenerate | answered | answered | answered | answered | 1,816 |
| c7_angle_planes_1e-5 | 7 near-degenerate | answered | answered | answered | answered | 1,816 |
| c7_angle_planes_1e-6 | 7 near-degenerate | answered | answered | answered | answered | 1,816 |
| c7_angle_planes_1e-7 | 7 near-degenerate | answered | answered | answered | answered | 1,816 |
| c7_angle_planes_1e-8 | 7 near-degenerate | answered | answered | answered | answered | 1,563 |
| c7_offset_planes_1e-3 | 7 near-degenerate | answered | answered | answered | answered | 62,136 |
| c7_offset_planes_1e-5 | 7 near-degenerate | answered | answered | answered | answered | 74,890 |
| c7_offset_planes_1e-7 | 7 near-degenerate | answered | answered | answered | answered | 62,136 |
| c7_offset_spheres_1e-3 | 7 near-degenerate | answered | answered | answered | answered | 0 |
| c7_offset_spheres_1e-5 | 7 near-degenerate | answered | answered | answered | answered | 0 |
| c7_offset_spheres_1e-7 | 7 near-degenerate | answered | answered | answered | answered | 0 |
| c7_sunk_cyl_1e-3 | 7 near-degenerate | answered | answered | answered | answered | 8 |
| c7_sunk_cyl_1e-4 | 7 near-degenerate | answered | answered | answered | answered | 8 |
| c7_sunk_cyl_1e-5 | 7 near-degenerate | answered | answered | answered | answered | 8 |
| c7_sunk_cyl_1e-6 | 7 near-degenerate | answered | answered | answered | answered | 8 |
| c7_tiny_loop_parab_1e-4 | 7 near-degenerate | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | 7,191 |
| c7_tiny_loop_parab_1e-5 | 7 near-degenerate | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | 9,511 |
| c7_tiny_loop_parab_1e-6 | 7 near-degenerate | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | 7,191 |
| c7_tiny_loop_parab_1e-7 | 7 near-degenerate | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | 9,540 |
| c7_tiny_loop_sphere_1e-4 | 7 near-degenerate | answered | answered | answered | answered | 0 |
| c7_tiny_loop_sphere_1e-5 | 7 near-degenerate | answered | answered | answered | answered | 0 |
| c7_tiny_loop_sphere_1e-6 | 7 near-degenerate | answered | answered | answered | answered | 0 |
| c7_tiny_loop_sphere_1e-7 | 7 near-degenerate | answered | answered | answered | answered | 0 |
| c8_cone_plane_seam | 8 periodic/seam/pole | answered | answered | answered | answered | 0 |
| c8_cyl_plane_seam_line | 8 periodic/seam/pole | answered | answered | answered | answered | 0 |
| c8_sphere_cyl_through_poles | 8 periodic/seam/pole | answered | answered | answered | answered | 66 |
| c8_sphere_plane_poles | 8 periodic/seam/pole | answered | answered | answered | answered | 0 |
| c8_sphere_plane_poles_seam | 8 periodic/seam/pole | answered | answered | answered | answered | 0 |
| c8_sphere_polar_cap | 8 periodic/seam/pole | answered | answered | answered | answered | 0 |
| c8_torus_axis_plane_seam | 8 periodic/seam/pole | answered | answered | answered | answered | 0 |
| c8_torus_equator_seam | 8 periodic/seam/pole | answered | answered | answered | answered | 0 |
| c8n_cylN_seam_line | 8 periodic/seam/pole | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | 134,921 |
| c8n_sphereN_polar_cap | 8 periodic/seam/pole | refused: work-limit | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | refused: work-limit | 99,999,583 |
| c8n_sphereN_poles | 8 periodic/seam/pole | refused: work-limit | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | refused: work-limit | 99,999,583 |
| c8n_torusN_equator_seam | 8 periodic/seam/pole | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | 14,930,478 |
| c9n_deg6_circle | 9 high degree/rational | answered | answered | refused: work-limit | answered | 21,698,578 |
| c9n_elevated_paraboloids | 9 high degree/rational | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | 2,671,127 |
| c9n_many_spans_plane_sphere | 9 high degree/rational | refused: work-limit | refused: work-limit | refused: work-limit | refused: work-limit | 99,985,280 |
| c9n_rational_deg5_cyl_arc | 9 high degree/rational | answered | refused: work-limit | answered | answered | 34,934,611 |
| c9n_rational_deg5_sphere_arc | 9 high degree/rational | refused: work-limit | refused: work-limit | refused: work-limit | refused: work-limit | 99,999,983 |
| c9n_refined_torus_sphere | 9 high degree/rational | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | 24,822,994 |
| y23_appendix_ex2 | Y23 published parameters | refused: work-limit | refused: work-limit | refused: work-limit | refused: work-limit | 99,999,928 |
| y23_fig1a_two_loops_cross | Y23 reconstruction | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | 43,948,857 |
| y23_fig1b_two_arcs_and_point | Y23 reconstruction | refused: shapes.rational-patch-unproven | refused: work-limit | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | 4,565,896 |
| y23_fig1c_boundary_triangle | Y23 reconstruction | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | 57,260,320 |
| y23_fig1d_two_quads | Y23 reconstruction | refused: work-limit | refused: work-limit | refused: work-limit | refused: work-limit | 99,999,991 |
| y23_fig1e_loops_touching | Y23 reconstruction | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | 11,868,018 |
| y23_fig1f_high_order_contact | Y23 reconstruction | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | 35,668 |
| y23_fig1g_three_points | Y23 reconstruction | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | 21,452,000 |
| y23_t2_ex1_tangent_line | Y23 reconstruction | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | 216,298 |
| y23_t2_ex2_tangential_curve | Y23 reconstruction | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | 37,496 |
| y23_t2_ex3_loop_two_curves | Y23 reconstruction | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | 365,200 |
| y23_t2_ex4_tangential_curve_saddle | Y23 reconstruction | refused: work-limit | refused: work-limit | refused: work-limit | refused: work-limit | 99,999,999 |
| y23_t2_ex5_two_loops | Y23 reconstruction | refused: work-limit | refused: work-limit | refused: work-limit | refused: work-limit | 99,999,994 |
| y23_t2_ex6_loop_and_point | Y23 reconstruction | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | 503,200 |
| y23_t3_ex1_torus_ellipsoid | Y23 published parameters | refused: work-limit | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | refused: work-limit | 99,999,754 |
| y23_t3_ex2_torus_ellipsoid | Y23 published parameters | refused: work-limit | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | refused: work-limit | 99,999,580 |
| y23_t3_ex3_torus_ellipsoid | Y23 published parameters | refused: work-limit | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | refused: work-limit | 99,999,730 |
| y23_t3_ex4_torus_ellipsoid | Y23 published parameters | refused: work-limit | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | refused: work-limit | 99,999,973 |
| y23_t3_ex5_torus_ellipsoid | Y23 published parameters | refused: work-limit | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | refused: work-limit | 99,999,580 |
| y23_t6_ex1_tangent_line | Y23 reconstruction | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | 13,236 |
| y23_t6_ex2_tangential_arc | Y23 reconstruction | refused: shapes.rational-patch-unproven | refused: work-limit | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | 108,808 |
| y23_t6_ex3_two_crossing_curves | Y23 reconstruction | refused: shapes.rational-patch-unproven | refused: work-limit | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | 951,397 |
| y23_t6_ex4_tangential_point | Y23 reconstruction | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | 16,196 |
| y23_t6_ex5_four_boundary_curves | Y23 reconstruction | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | refused: intersect.unsupported-pair | 15,728 |
| y23_t6_ex6_four_boundary_curves | Y23 reconstruction | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | 4,817,309 |
