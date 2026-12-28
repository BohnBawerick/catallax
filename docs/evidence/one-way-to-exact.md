# One way for an imported solid to become exact

What was measured for the [fit of a whole solid](../pieces/08-step-import-repair.md#how-a-solid-becomes-exact), on 28 December 2026.

## The cause

A STEP file writes about 16 digits. Three things follow, and no repair of one surface at a time can mend them together.

- **A tilted wall can never touch another as written.** A direction that is not along an axis has no decimal of length exactly 1 (Bahrdt and Seybold 2017, Theorem 3), so a round next to a tilted flat is always a trace too near or too far.
- **What one repair settles, the next surface undoes.** Walls that touch in a ring, as in a slot or a gear tooth, each depend on both neighbours.
- **Some points have no number at all.** A flat 7 mm from the axis of a bar of radius 10 meets it at the square root of 51.

The fit settles the first two for all surfaces at once. Placing settles the third.

## Results

1,279 files: 422 public files and the 857 of the import census. "Exact" means every edge and corner is proved on its faces and every pair of faces is proved not to cross.

| | Before | Now |
|---|---:|---:|
| Files with every solid exact | 676 | 942 |
| Exact before, not now | | 0 |
| Work of the exact entry, million units | 1,073 | 1,004 |
| Work of the default opening, million units | 6,264 | 4,260 |

- **OpenCASCADE 8.0** read the source and the exported result of 941 of them. All 2,148 solids are valid, the number of solids matches in every file, volumes agree to 3.3 parts in 10^8 and boxes to 0.0000001 mm.
- **Movement.** The largest is 0.0000007 mm, under the 0.000001 mm limit.
- **Planted faults.** One surface of a fitted solid was shifted by 0.000000001 mm and the exact build asked again, five times in each file. It refused all 1,260.
- **Speed.** Opening takes the same processor time as before, within a tenth, on six of the slowest files run back to back.

## Steps on parts that became exact

A hole, a corner cut, a cut in half, a boss, a mirror, a round and a bevel were built on the 188 of these parts that hold one solid. Volumes agree with the approximate results within one part in a thousand everywhere. STEPS_TABLE

## What is still not exact

338 files. 259 have a spline surface or a spline edge, and are not fitted. 79 have none:

- **36 need an answer the surface intersections do not give yet**, mostly a tilted flat or a wall beside a ring's axis.
- **26 have a corner of four or more faces whose directions do not agree.** The fit sets directions before positions, so a polyhedron with such corners all over, or a cone that ends at a rounded corner, has a condition left. Flats that nothing round touches could take their direction from their corners instead. A solid of flats has an order in which every face or corner added touches at most three placed ones, because its faces and corners form a planar graph with two kinds of node, and such a graph always has a node with three links or fewer. Each addition is then a plane through three points or a point on three planes, which is linear.
- **17 run out of work** in the proofs of face pairs, on long numbers.

A solid that mixes splines with flats and rounds could have its flats and rounds fitted while the spline faces stay as written, with every edge they share with a spline held in place. An edge between two flats or rounds that the file writes as a spline is where the two meet, and can be placed there. Half of the 227 files with a spline surface are less than half splines by face count, and a quarter are less than a tenth.
