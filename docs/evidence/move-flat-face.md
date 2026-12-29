# Moving a flat face

Measured on 28 and 29 December 2026 on Linux x86, release builds. "Before" is main at `fdc0f768d`.

## Root cause

The direct editor moved a flat face by rebuilding its neighbours. It took each corner of the face, found the three surfaces that meet there, and solved for the new corner and the new edges. So it worked where every corner had three known surfaces, every neighbour lived on, and nothing else stood in the way. Of 2,020 flat faces sampled on 422 public files it moved 245 by 0.1 mm. 1,129 failed at a corner and 206 at a rounding.

The corners were not the fault. A move is a cut or a join with the space between the old face and the new one, and the faces beside it go on along their own surfaces. What the new edges and corners are follows from where those surfaces really meet. No list of corner kinds is needed for that.

## Method

The moved face, with what carries its neighbours on to it, is one open sheet. The sheet takes the place of the part of the body's boundary that the face belongs to (`crates/catallax-import/src/tolerant/edit/push.rs`). The cut runs through the route that Booleans and rounds use, so there is one place that decides how faces meet and what stays.

- **A neighbour that has to be longer** gets a strip of its own surface from the old edge to the new one. A spline, or a side turned from one, is carried on past its end for that: on its own curve at first, and farther out straight on. Its border with the next neighbour is followed as the plane goes up. A border edge that shrinks to nothing on the way ends there and its two neighbours meet, as at an edge event of a straight skeleton (Aichholzer and Aurenhammer, 1996), here on any surfaces.
- **A neighbour that has to be shorter** is cut by the new plane where it really is. So a hole, a boss, a pocket or a whole neighbour that ends on the way needs no rule of its own.
- **A neighbour that never comes to the new plane**, because it is tangent to the face or bends away, leaves the face to take a wall square to itself.
- **A rounding goes along** as a ball that rolls. Its centre keeps its distance from the moved plane and from every face it rests on, flat or round (Rossignac and Requicha, 1984), and it keeps its radius. Two flats that one rounding touches move together.
- **A bevel under a rounded corner** turns the corner as a cone on the rounding's axis. The cone goes where the rounding goes, and the flat of the bevel goes with its cones. One flat of such a bevel cannot leave the rest, so the whole strip moves: the offset of a cone is a shift along its axis, and the same shift offsets every flat that touches it.

A file's roundings are off tangent by up to a degree, and some of its creases are no sharper. Such a neighbour is first taken to go along as a rounding. If it cannot, it is taken for the crease it is.

Offsetting a boundary face by face and trimming the result is described by Rossignac and Requicha ("Offsetting operations in solid modelling", 1986) and Stroud ("Boundary Representation Modelling Techniques", 2006).

## What it checks

The result is written, read back and compared with the body before the move.

- Nothing may differ outside the space that the face and its roundings pass.
- The material that a point of the face passes has to be there afterwards, or gone.
- The face may not take the ground along that it stands on. What stands apart falls away from the moved face, over its bevels to its walls, and never turns out again. The first face that does turn out, over a hollow edge or by looking more the way of the move, is ground. It may be flat, sloped, a shaft or a ball. Two faces are compared where they meet, so a rounding that goes on into the next one round a corner is no ground, and a hollow rounding at the foot still belongs to its wall. What is lost has to be under the moved face or under what falls away from it, holes and grooves in a side included. As the face goes out, the same is asked of the gap over it, so a groove fills up to the land beside it and no farther.
- The body may not fall apart, and a face that its neighbours close over is refused.

A refusal says what stops the move and where. Where a shorter move works it says how far, and otherwise what to do instead. The search for that distance tries the heights of the body's corners first, because most moves end at one. The distance it says is one that was made, written, read back and checked in the same way as the move that was asked for.

## Names

The moved face keeps its key. A new wall beside it is a new face, named by the edge it stands on, and takes a key of its own. So do the other parts of a face that is parted. No key is given twice, and none that a face of the body ever had comes back for another.

## What it replaces

The corner solver of the direct editor stays first for bodies that pass the numerical checks, because its results pass those too. Every body within a stated tolerance, and every move the solver refuses, now goes through the sheet. Such a result is a file that Catallax wrote and opened again, with its tolerance stated.

Two changes in the cutter are not only for this:

- A circle turned about an axis in its plane is read as the ring or ball it is. Files of gears write their rounded edges that way, and the general form had no closed answer and was slow.
- Faces that a sheet replaces whole are not cut along the sheet any more. The old and the new place of a rounding nearly touch, and where they do says nothing about the result.

## Proof

Each sampled face was moved, saved, and read by OpenCASCADE 8.0.1 beside the body before the move. Files of 422 public models that led to this work, up to four bodies each and five flat faces of each body; and 190 files of the public FreeCAD library, drawn by a fixed seed before any result was seen and never used while the method was made.

| Set | Moves | Give a result | True limit | Refused otherwise |
| --- | --- | --- | --- | --- |
| 422 files, before | 2,020, by 0.1 mm outward | 245 (12%) | | |
| 422 files, 0.1 mm out and in | 4,194 | 3,619 (86%) | 233 (6%) | 342 (8%) |
| 190 fresh files, 0.1 mm out and in | 1,930 | 1,851 (96%) | 19 (1%) | 60 (3%) |
| 190 fresh files, 1 mm out and in | 1,930 | 1,706 (88%) | 106 (5%) | 118 (6%) |
| 190 fresh files, 5 mm out and in | 1,930 | 1,519 (79%) | 257 (13%) | 154 (8%) |

A true limit is a move at which the neighbours have closed over the face, nothing of the body is left, or the ground beside the face would go too. 928 of all 1,289 refusals say how far the face can go.

None of the 8,695 results was found wrong. What was asked of each:

- The volume is the area of the face times the move, with what the sides that lean and the roundings add, within 2%. Where a side ends on the way, or a body with ball and spline faces has a volume that OpenCASCADE itself gives differently by its two methods, the volume alone says nothing.
- No point away from the move changes sides, and points over the old face have changed sides, of 290 tried on each result.
- Where the volume alone does not settle it, the body is measured along 6,000 lines square to the face, before and after. No line may change by less than nothing or by more than the move, but beside a rounding that slid, and the sum has to be the change of volume.
- For the same results, every face lies on a surface of the body before, on the moved plane, on a moved rounding or bevel, or on a wall square to the face.

Some 65 results met one of these only in part. In most of them a rounding slid along what it rests on, as it should. One of each kind was looked at by itself.

These questions do not see everything. They ask how high a change reaches and not how far sideways, so they let through a boss that took sloped or round ground along. A review found that. The ground is now found from the shape of the body, with tests for ground that is sloped, a shaft and a ball. 19 moves of the two sets are refused since. Each would cut something beside the face too: a sloped arm, a peg on a side, a collar level with the face, the next tooth of a gear.

A refusal's distance was tried on 980 random parts, blocks with bosses, pockets, holes and some rounded or bevelled edges: every distance that was offered has a result.

After that main got one point search for every spline and new rules for solids that touch, and a side turned from a spline is carried on along its curve instead of getting a square wall. A tenth of the files was run again on all of it: 930 of 931 moves still give a result, with volumes that agree to a part in 8,000 or better. On `nir-124` a curve can no longer be followed closely enough. Of the 183 face moves in the [list of public parts](../PART-CHECK.md) 80 give a result that main refuses.

The median move takes 0.7 s on the 422 files and 0.06 s on the fresh ones, and 95 of 100 take less than 10.4 s and 1.8 s. The longest took 61 s on a runner that made four at a time.

Tests in `crates/catallax-features/tests/tolerant_parts.rs` hold moved bodies to formulas along 400 random lines: a box with every edge rounded, a boss and a hole that end on the way, a slab with round ends, sides that lean and close, a side turned from a curve, a dome, and a bevel round rounded corners. One test plants faults and asks the check to find them: a body that did not move, one that moved half way or twice as far, and one with a hole somewhere else.

## What still refuses

- **A blend that runs into another blend, a ring or a spline.** It would have to be made again and not moved. Most refusals on freeform parts are of this kind.
- **A flat in a chain of short arcs**, such as one facet of a gear tooth or of a drawn letter. Its neighbours are tangent on both sides and shorter than the roundings would need.
- **A move past the end of what it rests on**, where the body beside the face has no surface to carry on.

A refusal of the first two kinds suggests to extrude from the face, or to cut into it.

## Trade-offs

- A rounding keeps its radius, so a tip between two sides that meet at a small angle can go back much farther than the move. On a spoke whose sides meet at 15 degrees, 1 mm on one side takes 3.9 mm off the tip.
- One flat of a bevel round rounded corners moves the whole bevel.
- A result is within a stated tolerance and no exact model, as after a round on such a part.
- A refusal costs a few times what the move itself would, because the farthest move that works is searched for, and then made and checked. On large spline bodies that can take a minute, and a body of over a thousand faces can take longer for the move itself.
