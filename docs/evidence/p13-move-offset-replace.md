# P13 evidence: move, offset and replace on imported solids, and curved neighbours

Roadmap step 6.7, item P13, second batch. Kernel half only: `catallax_import::direct` on imported STEP solids. It builds on [Delete Face](p13-delete-face.md). The SolidDraft commands are a later task.

The cases come from the agreed 6.7 list in [p2-case-lists.md](p2-case-lists.md). Each test in `crates/catallax-import/tests/direct.rs` writes its part as STEP text, opens it and checks that the edited body writes a checked STEP file.

## Main's answers

A probe commit ran the new tests against main's source. Each test failed at its first edit with these refusals:

| Agreed case | Test | Refusal on main |
| --- | --- | --- |
| `transform-face-tilt` | `turning_a_face_tilts_it_between_its_planar_neighbours` | No request: `MoveFace` had no turn |
| `5182-delete-chamfered-hole-of-block` | `deleting_a_chamfered_hole_closes_the_block` | `direct.hole-wall` |
| `5368-delete-rounds-of-block-top-edges` | `deleting_a_round_removes_its_chain_and_restores_the_sharp_block` | `direct.neighbourhood`, high-valence corner |
| `14412-offset-face-cone-cap-grows` | `offsetting_a_cap_slides_its_rim_along_the_cone` | `direct.neighbourhood` |
| `4492-offset-top-face-of-block-with-rounded-top-edges`, one round | `offsetting_a_face_carries_its_round_with_it` | `direct.neighbourhood` |
| `3468-offset-face-boss-wall-next-to-fillet` | `offsetting_a_boss_wall_grows_its_base_fillet` | `direct.neighbourhood` |

## After the change

| Request | Rule | Result on the case |
| --- | --- | --- |
| `MoveFace` with a `Turn` | A planar support turns about a line by a rational number of degrees, then translates. The turned plane is exact when it has a rational equation. Otherwise it is rounded, and the residual of its equation at the moved face's corners bounds its distance from the exact plane. | A 10 mm cube's top turned 45 degrees about the x line at z = 10 and lifted 2 mm becomes z = 12 + y, exactly. A 30 degree turn is rounded within 1e-9 mm. |
| `DeleteHole` | Coaxial inward cones join the cylinders as walls of the cavity, so a chamfer or countersink goes with its hole, and either can be picked. | Picking the chamfer of a chamfered through hole removes the chamfer and the wall, and closes the block. |
| `DeleteFillet` | When the four-sided rule refuses, the pick grows to every cylindrical blend it meets across an edge that is not a rail. Each blend's two tangent planar supports extend until they meet, and each corner moves to where its supports and remaining faces meet. | One of four mitred r2 rounds removes all four and restores the sharp 35 x 25 x 25 block. |
| `OffsetFace`, `MoveFace`, `ReplaceFace` on a plane | A cap on a cone slides its rim along the cone. The cone's other rim, or its apex, fixes the line its rims lie on, so the new radius is rational. | The top of a 10 degree frustum moved from z = 30 to z = 32 takes the exact rim radius on the frustum's own generators. |
| `OffsetFace`, `MoveFace` on a plane | When the face alone refuses, the tangent rounds along it move with it by one translation. Every other face they touch must contain the move, so it stays while its edges stretch. | A block's top offset 19 mm up carries its r3 round; the walls grow to z = 26 under it. |
| `OffsetFace` on a cylinder | When the face alone refuses, the coaxial tori tangent to it grow with it. Each keeps its tube radius, and its other rims grow by the same amount on planes across the axis. | An r10 boss offset out 1 mm becomes r11, and its r2 base fillet's torus grows from 12 to 13 with its rim on the box's top. |

Every result is a rational construction, apart from the rounded 30 degree turn, which states its bound. Each result sews, passes numerical admission and writes a checked STEP file.

Two agreed cases already build with unchanged paths. Two sequential `OffsetFace` edits move two adjacent walls of a box out (`14412-offset-face-adjacent-walls-out`). `ReplaceFace` with the plane z = 15 replaces a block's top (`cov-replace-face-top-onto-a-plane`).

## No changed answer

Each new rule runs only where main's rule refuses with a `direct.` refusal. Main's rule then runs first on a copy of the faces, which charges no work, so every edit that built on main takes the same path and charges the same work. The turn is a new request. The cone rim replaces a refusal of `plane_vertices`, and the conical hole walls widen a refusal of `hole`. A countersink whose rim on the cylinder is an inner bound keeps main's answer when the cylinder is picked: only the cylinder goes, and the cone left with one rim refuses admission. The tangency test of `DeleteFillet` moved into a function that makes the same calls in the same order.

## Still refused

- Sphere offsets (`2939-offset-face-sphere`). Numerical admission of an edited body has no sphere family, so any edit of a body with a spherical face refuses at admission.
- Rounds that meet in elliptical mitres and move with a face (the four-round `4492` block) now take offsets and moves through numerical admission; see [app-written rounded top](app-written-rounded-top.md). The import's exact self-intersection check still refuses the source block, whose mitres have the decimal semi-axis r times the square root of 2, so it opens as a numerical solid.
- Changes of topology. A probe gave `direct.intersection` for one piece of a split face (`12-offset-one-split-face-piece`) and `direct.topology-change` for a lower top raised to a higher one (`cov-replace-face-step-onto-the-higher-face`). This batch did not try faces parting at a shared corner (`26124`, `26328`) or moves past pins, notches or a hole (`24992`, `26099`, `18301`).
- `745-offset-face-on-body-with-distant-freeform-boss` and `3283-offset-face-cylinder-wall` were not tried here.
- Cone offsets, turns of curved supports, and Delete Face with curved neighbours other than blend chains. Curved neighbours need surface extension, which P19 owns.
