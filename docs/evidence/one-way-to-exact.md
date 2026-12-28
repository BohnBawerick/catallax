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
| Work of the exact entry, million units | 1,073 | 682 |

Two of the 942 were exact only by a repair of spline edges that [opening first](open-then-prove.md) took out, and that change also proves a solid exact at opening only where it takes little.

- **OpenCASCADE 8.0** read the source and the exported result of 941 of them. All 2,148 solids are valid, the number of solids matches in every file, volumes agree to 3.3 parts in 10^8 and boxes to 0.0000001 mm.
- **Movement.** The largest is 0.0000008 mm, under the 0.000001 mm limit. Half of the parts that became exact moved 0.0000000001 mm or less.
- **Planted faults.** One surface of a fitted solid was shifted by 0.000000001 mm and the exact build asked again, five times in each file. It refused all 1,260.
- **Turned copies.** An independent review of the branch turned and moved 453 files, 171 of which are exact as written. 156 of the copies are exact, where 2 were before. The other 15 are fitted too, but 10 run out of work in the proofs of face pairs, whose numbers are longer in a turned part. Two reach a pair of faces with no exact answer yet, and three are made with gaps or splines.
- **Speed.** Files run back to back take about the processor time they did: on eight slow ones, from an eighth less to a third more. A part of flats and rounds that stays approximate for want of work pays for the attempt. The worst seen, aut-013, went from about 7 to 13 seconds for both entries together.

## Steps on parts that became exact

A hole, a corner cut, a cut in half, a boss, a mirror, a round, a bevel, a wall and an offset inwards were built on the 188 of these parts that hold one solid, 1,659 steps. The numbers before are those of main on 28 December, where these parts are approximate.

| Step | Built before | Built now, exact | Built now, within a tolerance | Lost |
|---|---:|---:|---:|---:|
| Hole | 184 of 188 | 180 | 8 | 0 |
| Corner cut | 188 | 185 | 3 | 0 |
| Cut in half | 188 | 186 | 2 | 0 |
| Boss | 188 | 185 | 3 | 0 |
| Mirror | 188 | 188 | 0 | 0 |
| Round | 154 of 177 | 72 | 83 | 0 |
| Bevel | 155 of 177 | 19 | 136 | 0 |
| Wall, one face open | 145 of 177 | 8 | 139 | 0 |
| Offset inwards | 168 of 188 | 13 | 156 | 0 |

**OpenCASCADE 8.0 measured every result** that both versions built and wrote, 1,556 of them. All are valid now, the number of solids is the same in each, and the volumes agree within 8 parts in 100,000. Two differ by more, a wall and an offset of 00000174: the two runs had asked for 0.317 and 0.318 mm, and each has all 37 faces exactly as deep as it was asked. Two of them had no STEP file at first: the hole in nir-226 needs more than the allowance of this test, though less than the app gives, and the round in nir-001 is on a part with a cone, which the writer of fitted rounds now has. Every part and result has a view, half of them within 28 ms. Of 1,224 views 25 take over a second and two over five, both of nir-001 cut across its cones. The checked mesh, which bounds how far each triangle is off, runs out of its allowance on 4 of the 188 parts: 00000972, 00002682, 00005949 and 00009694.

An exact part takes the exact path first. Where that has no answer, or none within the allowance, the step is built within a tolerance, as it was when the part was approximate. Eight steps did not come back at first, for three reasons:

- **Four had an edge that could not be handed over** to the construction within a tolerance: a hole and a bevel in 00008107, a cut in half of 00006691 and a bevel in 00002318. An edge where two surfaces meet is now followed between its own two corners.
- **Three ran out of work:** rounds in 00006385, 00009106 and nir-267. The exact attempt had spent most of the allowance before it refused. What it spent is now given back.
- **One had a face in which no point was found** to check the result from, a bevel in 00006488. The face is a ring between a circle and 80 sides, and every line that was tried ran inside the 80 sides. Lines now go on past the whole boundary, in flat and round faces alike.

A step's own middle time is 0.04 to 0.2 seconds beside the import's. The numbers are long, up to about 1,000 digits, and that alone does not make a step slow. Two things did, and both are fixed: a search for the length of a round's end that halved for ever where the curve is read with more rounding than it asked for, and a proof of the whole opened file that every rebuild made again.

## What is still not exact

337 files or 338, by the entry. 259 have a spline, swept or turned surface or a spline edge. Most of these are not fitted. The turned ones include button-head screws, whose dome is an arc with its centre past the axis: it comes to a point, and has no exact surface here. 79 have only flats and round surfaces:

- **36 need an answer the surface intersections do not give yet**, mostly a tilted flat or a wall beside a ring's axis.
- **26 have a corner of four or more faces whose directions do not agree.** The fit sets directions before positions, so a polyhedron with such corners all over, or a cone that ends at a rounded corner, has a condition left. Flats that nothing round touches could take their direction from their corners instead. A solid of flats has an order in which every face or corner added touches at most three placed ones, because its faces and corners form a planar graph with two kinds of node, and such a graph always has a node with three links or fewer. Each addition is then a plane through three points or a point on three planes, which is linear.
- **17 run out of work** in the proofs of face pairs, on long numbers.

A solid that mixes splines with flats and rounds could have its flats and rounds fitted while the spline faces stay as written, with every edge they share with a spline held in place. An edge between two flats or rounds that the file writes as a spline is where the two meet, and can be placed there. Half of the 227 files with a spline surface are less than half splines by face count, and a quarter are less than a tenth.
