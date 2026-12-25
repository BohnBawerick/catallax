# Fillets and chamfers on a part that is not exact

A third of the fillets and chamfers tried on the 422 public files were refused, and OpenCASCADE builds most of them. The rules are in [RECIPE.md](../RECIPE.md#4183-steps-after-a-part-that-is-not-exact). This page says why they were refused, how a strip is made now and what was checked.

## Root cause and class

Every refusal was sorted by what lies at the ends and beside its run. 668 steps were refused: 318 fillets and 350 chamfers.

| Cause | Steps | Example |
| --- | ---: | --- |
| The run stops at a corner of 0.6 to 15 degrees, and the strip ends there in the middle of the part | 287 | nir-036 |
| The strip is wider than a face or an edge beside it | 190 | fin-012 |
| An exact chamfer whose edge is picked by a point near it | 63 | umb-020 |
| The strip misses the edge beside it at its end | 56 | tur-003 |
| More than one face lies across the end | 23 | umb-024 |
| The faces of the run do not go on smoothly | 19 | nir-164 |
| Two rings run within a touch of each other | 9 | umb-008 |
| The work ran out | 1 | tur-001 |
| Others, one or two of a kind | 20 | nir-101 |

- **Root cause.** A strip was a tool: a closed body with caps, cut from the part or added to it. A tool has to end somewhere, so every way a strip can meet a corner, a wall or a small face needed a construction of its own, and most had none.
- **Class.** Every run of edges of one opened solid, of any length, over any faces, with any ends.

## Method

A run becomes an open sheet of strips. The sheet and the part's boundary are cut along each other as two bodies are. Then the piece of the boundary that holds the edges is dropped, from curve to curve of the sheet, and the sheet takes its place. Which side of a curve is dropped follows from the way the sheet goes along it. Where the curves do not close round a piece, no body comes out. So nothing counts corners or faces, and a face the strip uses up needs no rule.

| Question | Rule | Source |
| --- | --- | --- |
| Where does the ball go when it leaves a face? | Its contact goes on onto the next face over a smooth edge. | Vida, Martin and Varady, *A survey of blending methods that use parametric surfaces*, 1994 |
| How do strips end on each other? | On the curve their surfaces share. Where one goes deeper, it cuts the other's face from there. | the same, on mitred corners |
| And at three rounded edges? | On the ball that touches all three faces. It is a small sheet of its own, put in after the strips. | the same, on setback and ball corners |
| What if a wall stands in the way, or at the end? | The strip stops at the wall's surface, carried on, and a piece of that surface closes the gap. | Braid, *Non-local blending of boundary models*, 1997 |
| How far does a run go on by itself? | Over corners up to 0.1 radians. OpenCASCADE was measured on prisms: it goes on at 5.6 degrees and stops at 5.8. | |
| Where does a strip have no place? | Where its section folds over itself, or its two ends cross. The strips beside it meet each other instead. | |

**A strip touches its faces along its border, and a search for crossings has no clear answer there.** So none is made, and that they do not cross elsewhere is proved. A plane, cylinder, cone or sphere has an equation. Along a part of the strip it is a Bezier polynomial, and one whose coefficients have one sign keeps that sign (Sederberg and Meyers, 1988). For splines and turned faces both surfaces are cut into parts, each in the hull of its control points, and a plane between the hulls proves two parts apart. A strip has to stay on one side of the face wherever it is over it, so one that goes through at a small angle is found too. Beside its border, within a quarter of its size, it may go 0.0001 mm and its own tolerance through the face. What is not proved is refused.

**What it replaces.** The strip as a tool, its caps, and the rules for where it may end are gone. An exact chamfer finds an edge by a near point the way an exact fillet does. An opened exact part whose fillet or chamfer has no exact form goes on within a tolerance.

**Faults found on the way, which every Boolean had.** The box of a small face on a large spline was the box of the whole spline. The outline of a face was open at a corner whose edges miss each other within its tolerance, and a path could slip through. The end of a written u/v curve could lie one digit past the edge's own.

## The 422 public files

| Step | Tried | Built before | Built now | Refused now | OpenCASCADE builds |
| --- | ---: | ---: | ---: | ---: | ---: |
| Fillet | 1,092 | 761 | 1,032 | 60 | 24 |
| Chamfer | 1,014 | 654 | 975 | 39 | 12 |

Before, 668 were refused and 23 on two exact parts gave no answer, since the run died. The last column counts the refused steps that OpenCASCADE has a valid body for. Every body built is valid in OpenCASCADE's check. What changed, by cause:

| Change | Steps | Why |
| --- | ---: | --- |
| Refused, now right or exact | 468 | The causes above |
| Exact part, no answer before, now right or exact | 20 | The step goes on within a tolerance, or finds its edge |
| Refused, now built, volume not OpenCASCADE's | 103 | In 63 OpenCASCADE's own body is invalid. The others were judged by points. |
| Refused, now built, a face left out of the picture | 4 | pri-001 and pri-002 as they were opened, and two on nir-046 |
| Differed or not drawn, now right | 26 | The run goes on over small corners |
| Right, now differs | 4 | nir-059, nir-197 and nir-239. The runs are the same edges. On nir-239 OpenCASCADE takes off half of what a round of 0.107 mm on a square edge has to. |
| Differed, now refused | 4 | nir-050, nir-051, nir-197 and nir-198. The run stopped at a small corner before. It goes on now, and what comes after the corner is refused. |

No step that was right is refused. Volumes say little where OpenCASCADE is wrong itself. So 585 results, all that were refused before or differ in volume, were judged by points: 1,200 near the run and across the part, against the part as it was opened. In 567 material goes one way only, near the run, and the edge is gone. The other 18 were looked at. In 14 the judge takes more edges as the run than the step or OpenCASCADE does, or one point lies a little farther out. In 4 one or two points changed side, and 15 lines through each say they did not.

The other steps were run again as well, since the Boolean is the same: 2,520 cuts, slots, bosses, mirrored copies and rows. 11 more are built and 14 more are drawn whole. One is lost: the mirrored copy of aut-001 used 19.9 of its 20 million units of work and now runs over.

## Shapes that did not lead to it

Prisms with sharp, shallow and hollow corners, solids of six or seven planes with one to all edges chosen, and plates with a slot, hole, step, boss or post beside the edge, each turned at random and written with one loose corner. The right answer is a formula, and no other kernel is asked. Of 3,600 steps from two seeds, 3,575 are right or exact, 20 are refused, 4 are right but have a face left out of the picture, and one has a single point of 1,500 on the wrong side by 0.003 mm, which is how far its corner was moved. 5.3 million points were tested.

## Work

Base and result were timed one after the other on 15 of the files, with the station busy for both. The 62 steps both build take 91 s where they took 71 s, and the median step takes 0.14 s where it took 0.06 s. On all files the median step takes 0.33 s and nine in ten under 3.7 s, at a time when forty ran at once; the longest runs, on freeform parts, take most of it. Longer runs, more curves to find and the proof each take a share.

## What is left

- **The strip runs into the part (38).** Most are walls and bosses that cover the contact on both sides at once, or lie across a freeform end.
- **Strips miss each other by more than 0.005 mm (12)** on freeform parts where the faces beside the run kink.
- **A strip that never meets the wall at its end (10),** because the wall curves away.
- **Five that could not be fitted, and five pairs of faces too close to tell apart.** The other 29 have causes of their own.
- **Display.** Where two strips meet at a slant they may leave an edge of a few hundredths beside a long curve, and the display leaves such faces out: 2 results on the public files and 4 of the 3,600.
- **A round wider than both faces of its edge is refused.** One wider than one of them takes that face away.
