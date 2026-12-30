# Draft on parts within a tolerance

Measured on 29 and 30 December 2026 on Linux x86, release builds.

## Root cause

A draft was built only as an exact solid, from a list of shapes: blocks and prisms, one cylinder, a tube, a plate with bores or a boss. An opened part that is not exact had no draft at all, and one that is exact had none when its shape was not on the list.

None of these shapes matters to what a draft is. Every line of a chosen wall turns about the point where the wall meets the neutral plane. The faces beside the wall keep their surfaces and end where the wall is now.

## Method

The code is `crates/catallax-import/src/tolerant/edit/draft.rs`. The rules are in [RECIPE.md section 4.18.3](../RECIPE.md#4183-steps-after-a-part-that-is-not-exact).

1. Each chosen wall gets its new surface: a plane, a cone, or a ruled spline through the lines of its neutral curve.
2. The boundary keeps its faces and corners, with the new surfaces. A corner is followed from its old place to the point that its faces have in common now. A corner of more than three faces parts into corners of three. The new edges come from the search that moves a flat face uses.
3. Where an edge has shrunk to nothing its two faces part and the faces at its ends meet, as at an edge event of a straight skeleton (Aichholzer and Aurenhammer, 1996), here on any surfaces.
4. The boundary may still run through itself. Then its faces are cut along each other as in a Boolean. A part of a face stays where the boundary goes round one side of it once and round the other not at all. Counting so is the rule for offset polygons of Chen and McMains ("Polygon offsetting by computing winding numbers", 2005).
5. That count is one again past the place where walls meet, because there each of them is turned over: the tip of a pyramid goes on as a second pyramid, and a closed hole as a second hole. Wall parts that are turned over are taken away with what they close.

The result is written, read back and judged as every result of these steps is. It may differ from the body before only between the old place of a wall and the new one.

## The check on what the walls have swept

A body can be closed, valid and wrong. Where the walls of a five-sided hole met inside a block, an early version left a wedge that stuck out of the block's side, and OpenCASCADE called it valid. So each result is asked a question that knows nothing of how it was made (`draft_check.rs`). In a plane beside the neutral one a wall is a line that moves from its old place to its new one.

- A point that changed has to lie between the two places of a chosen wall. Straight across from the wall itself nothing more is asked. Elsewhere the wall has to bound the part of the plane that the point is in, and the point may not lie past the face that ends the wall.
- A point straight across from a wall, with nothing between, has to have changed.

The points lie on both sides of every face that is new or gone. A draft for which the answer is no, or for which there is none, is refused.

## What it replaces

Nothing of the exact draft. That runs first where the part has an exact model, and where it has no construction the step goes on within a tolerance. The search for new edges was taken out of the flat-face move, so there is one.

## A part that the neutral plane misses

The rule for what stays after a draft was: the pieces that the neutral plane goes through. A part that lies wholly above the plane has no such piece, and became an empty body. So did a turned block with the plane through its own base, because its corners are off the plane by the last digits. The rule is now asked of each solid by itself, and a solid without such a piece stays while it is in one. Where the draft parts it, the step asks which part to keep. It holds in both exact kernels too ([section 4.10.1](../RECIPE.md#4101-swallowed-faces-and-retained-regions)).

## Proof

The volumes in `crates/catallax-features/tests/tolerant_draft.rs` are worked out by hand: walls about planes below, through and above a part, rounded corners, a swallowed bevel, tips of cones and pyramids, holes that close, a wall that opens a bore, a boss over a wall that leans in, and a round wall about a slanted plane.

The larger proof is on the 422 public files of `tools/guard/public-parts.jsonl`. None of them was drawn for this work. In each file the largest flat face with flat walls square to it is the base. Its three largest walls are drafted by 1 degree each way about the base, alone and with the walls they go on into, and by 3 degrees about their own middle. Last, all walls are drafted together. 111 files have no flat wall square to a flat base.

| Set | Drafts | Right | Wrong | Refused |
| --- | --- | --- | --- | --- |
| 422 public files | 3,628 | 2,617 | 0 | 1,011, of which 921 are walls that leave a face they go on into |
| Random blocks with a hole, pocket or boss, 400 of them with only some walls chosen and half of those turned | 819 | 784 | 0 | 35 |
| Irregular blocks with one or two pockets, half of them turned with axes of 5 digits | 300 | 293 | 0 | 7 |

The random parts were drawn by fixed seeds, and the volume of each was worked out before it was drafted: the outline at each height, offset by the slope, and summed over the height. Three public files (az9-001, fin-020, nir-008) ran out of time before all their drafts were tried, and those drafts are not in the table.

The exact draft was asked the same way, on 715 random holes, pockets and bosses of recipes with some or all walls drafted. 420 are right, 295 are refused and none is wrong. The version before this change got 47 of them wrong. In all of these the neutral plane was away from where the hole or boss begins.

OpenCASCADE 7.9 read each result on the public files back. What was asked of it:

- It reads a valid solid.
- Its volume is the one Catallax states. Its integration has to be asked for an accuracy: by default it was off by up to 6 parts in 10,000 on spline faces, and with an accuracy of 0.000001 it agrees.
- Every plane, cylinder and cone is one of the file's own or the tilted wall at the place that the definition gives.

## What it refuses

The check on what the walls have swept refuses some drafts that are right. It takes the face that ends a wall as going on without an end, and 14 drafts of the public files (nir-045, 056, 057, 116, 118, 213, 214 and umb-022) are refused for that alone.

Most refusals name a wall that goes on smoothly into a face that was not chosen, such as a side beside a rounded edge. The wall leaves that face at once, whatever builds the step. Choosing the rounding too takes it along.
