# Where a hole starts

Measured on 28 December 2026. The rule is in [RECIPE.md section 4.3](../RECIPE.md#43-hole-and-countersink), the tests in [`hole_starts.rs`](../../crates/catallax-features/tests/hole_starts.rs).

## Root cause

The recipe gave a hole's tool no upper end, so that a hole started on a slanted or curved face leaves no lip. The exact way, the way for bodies with stored tolerances and the field all built it so. The purpose was right and the endless length was not: the tool also cut whatever stood in front of the start face. A hole on the floor of a channel drilled the opposite flange as well.

## Method

A hole starts on a face. Above its placement point the tool takes only what lies behind that face, within the width of the hole's mouth.

| Start face | Nothing in front | Something in front |
| --- | --- | --- |
| flat | the tool goes on past the body | it starts in the open space between the lip and what stands in front |
| flat, with a wall beside the mouth | the same | it starts on the face's plane, or is cut off by it where the face leans |
| curved | the same | it starts in the open space between the lip and what stands in front |
| curved, with a wall beside the mouth | the same | refused, with what to do instead |

The first column is the tool as it was, so those holes keep their shape, their names and their work. Whether something stands in front is told from bounds of the faces, which are never too narrow. Where they are too wide the second column builds, and gives the same solid.

For a curved start face the material over the mouth is cut out as a body. Its pieces that reach the placement point are the lip, and the others stand in front.

## Results

Each part is drilled exact and from a file with one corner 0.003 mm off its faces. The volume taken was worked out by hand, and the exact result meets it within 0.00001 mm³. The two results agree along 52,900 upright lines within 0.02 mm.

| Case | Taken by the old rule | Taken now |
| --- | --- | --- |
| channel, blind and through, from the inner floor | both flanges | 8π |
| channel, through, from the outside | both flanges | 16π, both flanges |
| sloping floor under a roof | floor and roof | 20π |
| sloping floor beside a wall that the hole cuts into | the wall to the top, and the roof | 31π, the wall only below the slope carried on |
| top and side of a round bar under a plate | bar and plate | the bar |
| spline face under a roof | both | the part under the spline |
| pocket floor narrower than the head | the pocket's walls to the top | 66π, the walls stay |
| head beside a wall | the wall to the top | 44π, the wall stays |
| point inside the material, under a plate | material and plate | 28π, the material |
| older bore made wider, under a plate | rim and plate | 20π, the rim |

The field takes the same material at the places asked in five of these cases.

### Public files

88 holes on flat faces of public files, one on each part, with the volume OpenCASCADE takes for the same hole recorded beforehand. The volume taken here is summed along 1,806 lines through the drill, which is good to about 2 %.

| Result | Holes |
| --- | ---: |
| within 2 % of OpenCASCADE | 77 |
| further off: two by the coarse sum on holes that only graze the part, one as before the change | 3 |
| not comparable: one assembly file read whole, and one file with two solids in one place | 5 |
| refused, each with the same words as before the change | 3 |

The files that led to the change now agree with OpenCASCADE:

| File | Before | Now | OpenCASCADE |
| --- | ---: | ---: | ---: |
| census 00000166, a plate 16 mm in front | 100.003 | 54.679 | 54.679 |
| nir-012 | 0.1738 | 0.0366 | 0.0366 |
| nir-049 | 0.0929 | 0.0398 | 0.0398 |

## What still refuses

- A hole whose start face is curved, with a wall beside it inside the mouth: `hole.start-beside-wall`.
- An exact body that cannot be read for the search of its start face, where the start is curved or inside the material and something may stand in front. The refusal is that of the reading.
- The field refuses a curved or buried start with something in front: `field.hole-start`.
