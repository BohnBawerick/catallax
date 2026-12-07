# P2: Catallax on the SSI corpus

Phase 6 addition P2 under step 6.2. This records how Catallax main scores on
the public SSI corpus: 119 surface pairs with exact truth and their own scorer
(<https://github.com/jyviko/ssi-corpus>, MIT OR Apache-2.0, commit
`b04c8a6093a8`). Each pair ran as given and in moved, turned and scaled copies.

Run on 7 Dec 2026 at commit `5b7416cc50e8`, which is main `7a86b7cca` plus
the runner in `crates/catallax-intersect/examples/ssi_case` and
`tools/ssi-corpus`. No kernel source differs from main. A later commit skips
the unmetered admission precheck for smooth open splines such as those in
`c9n_deg6_circle`. The runner now checks exact spline joins before chart
admission for both mixed and spline-only pairs. It also preserves a kernel
answer when drawing fails. The tables below predate those changes and still
count `c6n_cyl_vs_nurbscyl` as a kernel refusal.
The full per-pair data, with work and time for every pose the runner measured, is in
[p2-ssi-corpus.json](p2-ssi-corpus.json).

To score again:

```sh
python3 -B tools/ssi-corpus/run.py --out /tmp/ssi-scores
```

[tools/ssi-corpus/README.md](../../tools/ssi-corpus/README.md) explains the
runner, the poses and the outcomes.

## Scores

The scorer graded every pose at approximation tolerance 1e-6, with a work
allowance of 100,000,000 units per pair and pose.

| Pose | Answered | Refused | Wrong | Crashed | Runner error |
| --- | ---: | ---: | ---: | ---: | ---: |
| as given | 63 | 33 | 0 | 0 | 23 |
| moved | 62 | 34 | 0 | 0 | 23 |
| turned | 61 | 35 | 0 | 0 | 23 |
| scaled | 63 | 33 | 0 | 0 | 23 |

No pair is wrong in any pose. Every pair counted as answered passed the
corpus's coverage, topology and accuracy checks, and every refusal names its
code.

Four pairs have approximated input: `c1_cone_plane_ellipse`,
`c1_cone_plane_hyperbola`, `c4_cone_apex_plane` and `c8_cone_plane_seam`.
Each declares a 30-degree cone, whose slope sqrt(1/3) is not rational, so the
runner gives Catallax a rational slope within the corpus's scoring tolerance.
All four answer in every pose. They are marked "approximated input" in the
per-pair table and in [p2-ssi-corpus.json](p2-ssi-corpus.json), and are kept
apart from the 115 exact-input pairs.

A runner error is a pair the runner could not hand to Catallax faithfully, or
could not draw. It says nothing about the kernel. As given, all 23 are input
limitations:

| Runner code and detail | Pairs |
| --- | ---: |
| `runner.input`: a spline direction the case declares closed has unequal exact end rows | 20 |
| `runner.input`: the spline patch is not one connected G1 face, decided once from the case's unmoved control net for every pose | 2 |
| `runner.input`: the written decimals separate the surfaces by about 5.9e-17 | 1 |

The closed-direction rows are NURBS cylinders, spheres, tori and the fitted
Y23 surfaces. Their seam rows differ in the last digits, for example
`-2.4492935982947064e-16` where the other end has `0`. The runner takes
closure only from the case's own declaration and never from a distance
threshold, so it does not treat these as closed. A clamped direction whose
exact end corners differ is open by the same reading of the case, so
`y23_appendix_ex2` reaches Catallax. It refuses on the work allowance in every
pose.

`y23_t6_ex4_tangential_point` states a tangential point. Its written decimals
do not touch: at 80 significant digits the closest-point system between the
two biquadratic patches converges (residual about 1e-79) with a gap of 5.9e-17
along the first patch's normal, next to the stated point. Catallax answers an
exact "disjoint", which is right for the input it was given.

`c2_cones_tangent_ruling` takes its cone frames and slopes from the exact
written decimals of its axes, so the two cones share their ruling exactly, as
the case intends. Catallax refuses that pair with
`intersect.traced-pair-required` in every pose.

The corpus's README reports, with the same scorer and tolerance, 81 passes for
SMLib's `GlobalSurfaceIntersect` and 47 for SolidCraft's face/face
intersection. It does not split their other pairs into wrong and refused.

## By class, as given

| Class | Pairs | Answered | Refused | Runner error |
| --- | ---: | ---: | ---: | ---: |
| 1 transversal | 14 | 11 | 0 | 3 |
| 2 tangent curve | 10 | 5 | 3 | 2 |
| 3 isolated point | 7 | 4 | 3 | 0 |
| 4 singular | 6 | 3 | 2 | 1 |
| 5 boundary | 8 | 6 | 2 | 0 |
| 6 coincident | 7 | 4 | 3 | 0 |
| 7 near-degenerate | 24 | 20 | 4 | 0 |
| 8 periodic/seam/pole | 12 | 8 | 0 | 4 |
| 9 high degree/rational | 6 | 2 | 3 | 1 |
| Y23 published parameters | 6 | 0 | 1 | 5 |
| Y23 reconstruction | 19 | 0 | 12 | 7 |

The 25 Y23 pairs come from Yang, Jia and Yan (2023): torus and ellipsoid pairs,
and high-degree spline pairs fitted to that paper's figures. Catallax answers
none of them that the runner can hand over.

## Refusals, as given

| Code | Pairs | What it means |
| --- | ---: | --- |
| `work-limit` | 15 | The intersection stopped at the 100,000,000-unit allowance. |
| `intersect.rational-patch-section` | 11 | A spline patch's section by an analytic surface reached a point it cannot certify, such as a higher-order crossing. |
| `intersect.traced-pair-required` | 2 | The analytic pair needs a traced proof, and the traced path refused too. |
| `intersect.spline-pair-tangent` | 2 | Two spline patches meet at a nonregular contact the pair solver cannot certify. |
| `shapes.rational-atlas-unproven` | 2 | Catallax could not prove the spline patch as a rational atlas. |
| `shapes.rational-patch-unproven` | 1 | Catallax could not prove the spline patch as one rational patch. |

## Pairs whose outcome depends on the pose

| Pair | As given | Moved | Turned | Scaled |
| --- | --- | --- | --- | --- |
| c1n_parab_parab_circle | answered, 1.2M | answered, 1.2M | work-limit | answered, 0.6M |
| c9n_deg6_circle | answered, 21.3M | answered, 21.3M | work-limit | answered, 21.3M |
| c9n_rational_deg5_cyl_arc | answered, 36.1M | work-limit | answered, 91.2M | answered, 36.2M |

## Work over 10% above the as-given run

These pairs keep their outcome or change it as listed above, but at least one
pose costs more than 10% over the as-given work. Turned copies dominate.

- c1n_parab_parab_circle (turned)
- c1n_saddle_plane_hyperbola (turned)
- c2n_parabcyl_plane (turned)
- c2n_quartic_circle (turned)
- c3n_four_points (turned)
- c3n_parab_apex (turned)
- c3n_parab_parab_apex (turned)
- c4_viviani_figure8 (moved, turned, scaled)
- c4n_cusp (turned)
- c4n_saddle_tangent_plane (turned)
- c6n_cyl_vs_nurbscyl (moved, turned)
- c6n_plane_vs_nurbsplane (turned)
- c6n_sphere_vs_nurbssphere (moved)
- c7_angle_planes_1e-3 (turned)
- c7_angle_planes_1e-4 (turned)
- c7_angle_planes_1e-5 (turned)
- c7_angle_planes_1e-6 (turned)
- c7_angle_planes_1e-7 (turned)
- c7_angle_planes_1e-8 (turned)
- c9n_deg6_circle (turned)
- c9n_rational_deg5_cyl_arc (moved, turned)
- y23_t6_ex5_four_boundary_curves (turned, scaled)

Work counts accepted arithmetic reservations and cancellation checkpoints.
Closed-form answers charge none, so most analytic pairs show 0. A pair that
fails input checks before the intersection starts has no work or time.

## Every pair

| Pair | Class | as-given | moved | turned | scaled | Work, as given |
| --- | --- | --- | --- | --- | --- | ---: |
| c1_cone_plane_ellipse (approximated input) | 1 transversal | answered | answered | answered | answered | 0 |
| c1_cone_plane_hyperbola (approximated input) | 1 transversal | answered | answered | answered | answered | 0 |
| c1_cyl_cyl_two_loops | 1 transversal | answered | answered | answered | answered | 10 |
| c1_plane_cyl_ellipse | 1 transversal | answered | answered | answered | answered | 0 |
| c1_plane_halfcyl_arc | 1 transversal | answered | answered | answered | answered | 0 |
| c1_plane_sphere_circle | 1 transversal | answered | answered | answered | answered | 0 |
| c1_sphere_cyl_two_loops | 1 transversal | answered | answered | answered | answered | 66 |
| c1_torus_plane_nested | 1 transversal | answered | answered | answered | answered | 8 |
| c1n_cylN_plane_ellipse | 1 transversal | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows |  |
| c1n_parab_parab_circle | 1 transversal | answered | answered | refused: work-limit | answered | 1,221,962 |
| c1n_parab_plane_circle | 1 transversal | answered | answered | answered | answered | 17,525 |
| c1n_saddle_plane_hyperbola | 1 transversal | answered | answered | answered | answered | 3,501 |
| c1n_sphereN_cylN_two_loops | 1 transversal | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows |  |
| c1n_torusN_planeN_nested | 1 transversal | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows |  |
| c2_cones_tangent_ruling | 2 tangent curve | refused: intersect.traced-pair-required | refused: intersect.traced-pair-required | refused: intersect.traced-pair-required | refused: intersect.traced-pair-required | 0 |
| c2_cyl_cyl_external | 2 tangent curve | answered | answered | answered | answered | 0 |
| c2_cyl_on_plane | 2 tangent curve | answered | answered | answered | answered | 0 |
| c2_sphere_in_cyl | 2 tangent curve | answered | answered | answered | answered | 0 |
| c2_sphere_in_torus | 2 tangent curve | answered | answered | answered | answered | 0 |
| c2n_cylN_on_planeN | 2 tangent curve | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows |  |
| c2n_parabcyl_plane | 2 tangent curve | answered | answered | answered | answered | 1,507 |
| c2n_quartic_circle | 2 tangent curve | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | refused: work-limit | refused: intersect.rational-patch-section | 45,952 |
| c2n_quartic_contact_parabola | 2 tangent curve | refused: work-limit | refused: work-limit | refused: work-limit | refused: work-limit | 99,999,995 |
| c2n_sphereN_in_cyl | 2 tangent curve | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows |  |
| c3_sphere_on_plane | 3 isolated point | answered | answered | answered | answered | 0 |
| c3_sphere_torus_outer | 3 isolated point | refused: intersect.traced-pair-required | refused: intersect.traced-pair-required | refused: intersect.traced-pair-required | refused: intersect.traced-pair-required | 0 |
| c3_spheres_external | 3 isolated point | answered | answered | answered | answered | 0 |
| c3_spheres_internal | 3 isolated point | answered | answered | answered | answered | 0 |
| c3n_four_points | 3 isolated point | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | refused: work-limit | refused: intersect.rational-patch-section | 785,020 |
| c3n_parab_apex | 3 isolated point | answered | answered | answered | answered | 2,158 |
| c3n_parab_parab_apex | 3 isolated point | refused: intersect.spline-pair-tangent | refused: intersect.spline-pair-tangent | refused: intersect.spline-pair-tangent | refused: intersect.spline-pair-tangent | 187,190 |
| c4_cone_apex_plane (approximated input) | 4 singular | answered | answered | answered | answered | 0 |
| c4_steinmetz | 4 singular | answered | answered | answered | answered | 0 |
| c4_viviani_figure8 | 4 singular | answered | answered | answered | answered | 1,016 |
| c4n_cusp | 4 singular | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | 19,017 |
| c4n_saddle_tangent_plane | 4 singular | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | 696 |
| c4n_viviani_nurbs | 4 singular | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows |  |
| c5_corner_to_corner | 5 boundary | answered | answered | answered | answered | 0 |
| c5_curve_on_edge | 5 boundary | answered | answered | answered | answered | 0 |
| c5_cyl_end_circle | 5 boundary | answered | answered | answered | answered | 0 |
| c5_cyl_quilt_seam | 5 boundary | answered | answered | answered | answered | 0 |
| c5_hemisphere_equator | 5 boundary | answered | answered | answered | answered | 0 |
| c5_shared_border_L | 5 boundary | answered | answered | answered | answered | 0 |
| c5n_curve_on_edge | 5 boundary | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | 82,394 |
| c5n_cylN_quilt_seam | 5 boundary | refused: work-limit | refused: work-limit | refused: work-limit | refused: work-limit | 99,999,918 |
| c6_cyl_overlap | 6 coincident | answered | answered | answered | answered | 0 |
| c6_planes_identical | 6 coincident | answered | answered | answered | answered | 0 |
| c6_planes_overlap | 6 coincident | answered | answered | answered | answered | 0 |
| c6_spheres_overlap | 6 coincident | answered | answered | answered | answered | 0 |
| c6n_cyl_vs_nurbscyl | 6 coincident | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | refused: shapes.rational-patch-unproven | 135,074 |
| c6n_plane_vs_nurbsplane | 6 coincident | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | 1,486 |
| c6n_sphere_vs_nurbssphere | 6 coincident | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | refused: intersect.rational-patch-section | 135,385 |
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
| c8_cone_plane_seam (approximated input) | 8 periodic/seam/pole | answered | answered | answered | answered | 0 |
| c8_cyl_plane_seam_line | 8 periodic/seam/pole | answered | answered | answered | answered | 0 |
| c8_sphere_cyl_through_poles | 8 periodic/seam/pole | answered | answered | answered | answered | 66 |
| c8_sphere_plane_poles | 8 periodic/seam/pole | answered | answered | answered | answered | 0 |
| c8_sphere_plane_poles_seam | 8 periodic/seam/pole | answered | answered | answered | answered | 0 |
| c8_sphere_polar_cap | 8 periodic/seam/pole | answered | answered | answered | answered | 0 |
| c8_torus_axis_plane_seam | 8 periodic/seam/pole | answered | answered | answered | answered | 0 |
| c8_torus_equator_seam | 8 periodic/seam/pole | answered | answered | answered | answered | 0 |
| c8n_cylN_seam_line | 8 periodic/seam/pole | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows |  |
| c8n_sphereN_polar_cap | 8 periodic/seam/pole | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows |  |
| c8n_sphereN_poles | 8 periodic/seam/pole | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows |  |
| c8n_torusN_equator_seam | 8 periodic/seam/pole | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows |  |
| c9n_deg6_circle | 9 high degree/rational | answered | answered | refused: work-limit | answered | 21,256,185 |
| c9n_elevated_paraboloids | 9 high degree/rational | refused: work-limit | refused: work-limit | refused: work-limit | refused: work-limit | 99,742,178 |
| c9n_many_spans_plane_sphere | 9 high degree/rational | refused: work-limit | refused: work-limit | refused: work-limit | refused: work-limit | 99,998,732 |
| c9n_rational_deg5_cyl_arc | 9 high degree/rational | answered | refused: work-limit | answered | answered | 36,120,220 |
| c9n_rational_deg5_sphere_arc | 9 high degree/rational | refused: work-limit | refused: work-limit | refused: work-limit | refused: work-limit | 99,999,983 |
| c9n_refined_torus_sphere | 9 high degree/rational | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows |  |
| y23_appendix_ex2 | Y23 published parameters | refused: work-limit | refused: work-limit | refused: work-limit | refused: work-limit | 99,999,994 |
| y23_fig1a_two_loops_cross | Y23 reconstruction | runner error: runner.input: closed v spline direction has unequal exact end rows | runner error: runner.input: closed v spline direction has unequal exact end rows | runner error: runner.input: closed v spline direction has unequal exact end rows | runner error: runner.input: closed v spline direction has unequal exact end rows |  |
| y23_fig1b_two_arcs_and_point | Y23 reconstruction | runner error: runner.input: closed v spline direction has unequal exact end rows | runner error: runner.input: closed v spline direction has unequal exact end rows | runner error: runner.input: closed v spline direction has unequal exact end rows | runner error: runner.input: closed v spline direction has unequal exact end rows |  |
| y23_fig1c_boundary_triangle | Y23 reconstruction | refused: work-limit | refused: work-limit | refused: work-limit | refused: work-limit | 99,999,995 |
| y23_fig1d_two_quads | Y23 reconstruction | refused: work-limit | refused: work-limit | refused: work-limit | refused: work-limit | 99,999,976 |
| y23_fig1e_loops_touching | Y23 reconstruction | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows |  |
| y23_fig1f_high_order_contact | Y23 reconstruction | refused: work-limit | refused: shapes.rational-atlas-unproven | refused: work-limit | refused: work-limit | 99,999,997 |
| y23_fig1g_three_points | Y23 reconstruction | refused: shapes.rational-atlas-unproven | refused: shapes.rational-atlas-unproven | refused: shapes.rational-atlas-unproven | refused: shapes.rational-atlas-unproven | 20,440,479 |
| y23_t2_ex1_tangent_line | Y23 reconstruction | refused: work-limit | refused: work-limit | refused: work-limit | refused: work-limit | 99,999,930 |
| y23_t2_ex2_tangential_curve | Y23 reconstruction | refused: work-limit | refused: work-limit | refused: work-limit | refused: work-limit | 99,999,933 |
| y23_t2_ex3_loop_two_curves | Y23 reconstruction | refused: work-limit | refused: work-limit | refused: work-limit | refused: work-limit | 99,997,235 |
| y23_t2_ex4_tangential_curve_saddle | Y23 reconstruction | refused: work-limit | refused: work-limit | refused: work-limit | refused: work-limit | 99,999,990 |
| y23_t2_ex5_two_loops | Y23 reconstruction | runner error: runner.input: closed v spline direction has unequal exact end rows | runner error: runner.input: closed v spline direction has unequal exact end rows | runner error: runner.input: closed v spline direction has unequal exact end rows | runner error: runner.input: closed v spline direction has unequal exact end rows |  |
| y23_t2_ex6_loop_and_point | Y23 reconstruction | refused: work-limit | refused: work-limit | refused: work-limit | refused: work-limit | 99,999,997 |
| y23_t3_ex1_torus_ellipsoid | Y23 published parameters | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows |  |
| y23_t3_ex2_torus_ellipsoid | Y23 published parameters | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows |  |
| y23_t3_ex3_torus_ellipsoid | Y23 published parameters | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows |  |
| y23_t3_ex4_torus_ellipsoid | Y23 published parameters | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows |  |
| y23_t3_ex5_torus_ellipsoid | Y23 published parameters | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows | runner error: runner.input: closed u spline direction has unequal exact end rows |  |
| y23_t6_ex1_tangent_line | Y23 reconstruction | refused: work-limit | refused: work-limit | refused: work-limit | refused: work-limit | 99,999,986 |
| y23_t6_ex2_tangential_arc | Y23 reconstruction | runner error: runner.input: the spline patch is not one connected G1 face | runner error: runner.input: the spline patch is not one connected G1 face | runner error: runner.input: the spline patch is not one connected G1 face | runner error: runner.input: the spline patch is not one connected G1 face |  |
| y23_t6_ex3_two_crossing_curves | Y23 reconstruction | runner error: runner.input: the spline patch is not one connected G1 face | runner error: runner.input: the spline patch is not one connected G1 face | runner error: runner.input: the spline patch is not one connected G1 face | runner error: runner.input: the spline patch is not one connected G1 face |  |
| y23_t6_ex4_tangential_point | Y23 reconstruction | runner error: runner.input: the written decimals separate the surfaces by about 5.9e-17 | runner error: runner.input: the written decimals separate the surfaces by about 5.9e-17 | runner error: runner.input: the written decimals separate the surfaces by about 5.9e-17 | runner error: runner.input: the written decimals separate the surfaces by about 5.9e-17 | 20,144,578 |
| y23_t6_ex5_four_boundary_curves | Y23 reconstruction | refused: intersect.spline-pair-tangent | refused: intersect.spline-pair-tangent | refused: intersect.spline-pair-tangent | refused: intersect.spline-pair-tangent | 775,444 |
| y23_t6_ex6_four_boundary_curves | Y23 reconstruction | refused: shapes.rational-atlas-unproven | refused: shapes.rational-atlas-unproven | refused: shapes.rational-atlas-unproven | refused: shapes.rational-atlas-unproven | 4,712,386 |
