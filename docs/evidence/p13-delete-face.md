# P13 evidence: delete a face by extending its planar neighbours

Roadmap step 6.7, item P13. Kernel half only: `catallax_import::direct::Edit::DeleteFace` on imported STEP solids. The SolidDraft command is a later task.

## The refusal on main

`deleting_a_boss_face_extends_its_planar_neighbours_to_meet` in `crates/catallax-import/tests/direct.rs` imports a 40 x 30 x 10 box with a boss and deletes single planar faces. It fails on main at its first edit. A probe on main gave these refusals for its three edits:

- The boss's three-sided corner facet: `direct.four-sided`.
- The chamfer on the boss's top edge, whose end walls are not parallel: `direct.neighbourhood`.
- The top of a second, drafted boss: `direct.neighbourhood`.

## After the change

| Deleted face | Neighbours | Result |
| --- | --- | --- |
| Three-sided corner facet | top, west wall, south wall | The three planes meet at the sharp corner (10, 10, 16). |
| Chamfer between top and north wall, ending on a vertical wall and a leaning wall | top and north wall as sides | One new edge from (10, 20, 16) to (30, 20, 16). Also checked after the facet edit. |
| Top of a boss whose four walls lean in at 45 degrees | the two long walls as sides | A ridge from (14, 14, 14) to (26, 14, 14). |

Each result is a rational construction that sews, passes numerical admission and writes a checked STEP file. The source faces stay unchanged.

For a four-sided face, the existing rule still runs first: one pair of parallel end planes and two side planes that meet. Only when it finds no assignment does the new rule try both. An assignment is kept when its new edge runs the same way as both side edges it replaces and every corner slides forward along its remaining edge. If both pass, the edit refuses as ambiguous. On the drafted boss both assignments meet at points. With the direction check removed, the test fails with the ambiguity refusal.

## No changed answer

The new code runs only where main refused: a three-sided face, or a four-sided face the parallel-end rule rejected. Every edit that built on main takes the same path and charges the same work. `DeleteFillet` keeps the parallel-end rule alone. The shared test helper `polyhedra_step` now calls `polyhedra_with_holes_step` and writes the same text as before.

## Still refused

Faces with five or more sides, corners shared by more than three faces, and curved neighbours. Curved neighbours need surface extension, which P19 owns.
