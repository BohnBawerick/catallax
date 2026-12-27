# Rounds that run over many spline faces

The rim of a smooth form, or of an imported freeform part, runs over a row of spline faces. A round along such a rim took minutes or was refused. The rules are in [RECIPE.md](../RECIPE.md#4183-steps-after-a-part-that-is-not-exact) and the way a strip is made is on [the page on fillets](tolerant-blends.md). This page says what was wrong, what changed and what was checked.

## Root cause

| What was seen | Cause |
| --- | --- |
| Minutes for one round | A closed run's last strip meets its first. The test for "these two are beside each other" did not go round the end of the list, so that joint was always taken for a corner. Two strips that go on smoothly then went into the search for the curve two surfaces share, where they are level with each other all along. That was 73 to 94 percent of the time, and it left gaps of 0.0004 to 0.0017 mm. |
| Seconds more in every round | Each point of a spline was worked out two or three times over, with memory taken each time. What was read of an edge was thrown away and read again. |
| The pod's foot refused at 2 and 5 mm | The ball was looked for beside the edge's own two faces only, carried on straight. On a skin that bends sharply it rests on the next face and never on those two. |
| The same, in the search for a contact | The nearest point of a spline was sought with first derivatives alone. For a ball's centre as far off a nose as the nose is round, such steps go as far past the foot as they came. |
| The palm stone and the mouse refused from some starting edges | The distance from a face jumped a little past its border, where one formula took over from another, and very short pieces of a rim gave slopes that were rounding noise. The strip then lay 0.0000086 mm off its face where its file states 0.000004. |
| Imported rims: "could not be followed closely enough" | A strip was fitted by halving. Where a contact goes from one piece of a spline to the next it turns a corner, and halves never come to it. |
| Imported rims: "two strips of the run miss each other" | A point of a strip was looked for in the plane square to the edge. A ball need not touch its faces square to the edge, so the point came back up to 0.017 mm along the strip, and the curve the two strips do share was thrown away as another one. |

## Class it covers

Every run of edges on a solid that is exact only within a tolerance, over any number of spline faces, whatever made the solid. No rule asks for a form, a cage or a count of faces. The same steps now also run on a bent or twisted body, and after a numerical fillet where its own construction has no answer.

## Method and source

- **The ball goes on from where it was.** A section starts from the last one, and each contact steps to the next face over a smooth edge while the ball is being found (Vida, Martin and Varady, *A survey of blending methods that use parametric surfaces*, 1994, on rolling balls).
- **The nearest point** comes from Newton steps with the second derivatives (Piegl and Tiller, *The NURBS Book*, section 6.1). A step stands where the distance falls by at least a quarter of what the derivatives tell. Otherwise the step by first derivatives is tried too and the nearer one is taken (Nocedal and Wright, *Numerical Optimization*, section 4.1).
- **A face carried on** has one distance on both sides of its border.
- **A strip breaks where a contact turns a corner.** The place is found by which piece of the spline the contact is on, and the fit goes on from there.
- **A point of a strip** is in the section whose centre and two contacts are in one plane with it. For two smooth strips at a joint, that is the section about one ball.
- **A chart of a written file is worked out when it is read.** Reading back a file that was just written needs the limits of each spline piece, and seldom its polynomials.

## What it replaces

The search with first derivatives alone, the second formula past a border, halving as the only way to refine a strip, the search square to the edge, and the check of a round before it is written, which the check of the written file covers. A second way into the steps, for forms and bent parts alone, is gone: one rule sends every body with tolerances on.

## The nine rounds

Times are for the round alone. Before and after ran one after the other on a work PC that was busy with other runs, and after also on idle GitHub machines, which differ in speed among themselves. The volumes are OpenCASCADE 8.0.1's of the written file. It finds each of them valid, with one solid.

| Round | Before | After | After, on GitHub | Volume | Planned |
| --- | ---: | ---: | ---: | ---: | ---: |
| Palm stone, 1 | 9.0 s | 2.6 s | 1.9 s | 112,463.0299 | |
| Palm stone, 3 | 183.8 s | 3.1 s | 2.2 s | 111,836.7432 | 111,836.6 |
| Grip, mouth and end, 2 | 18.3 s | 3.3 s | 2.4 s and 0.7 s | 89,077.2457 | 89,077.2 |
| Joint, mouth and base, 2 | 36.2 s | 5.9 s | 4.0 s and 0.7 s | 139,727.7771 | 139,727.8 |
| Mouse, 3 | 134.5 s | 4.5 s | 3.2 s | 142,191.9340 | |
| Bottle, 4 | 18.2 s | 3.4 s | 2.6 s | 714,270.3555 | 714,270.4 |
| Pod foot, 0.5 | 236.1 s | 4.5 s | 3.1 s | 245,597.3805 | |
| Pod foot, 2 | refused | 5.1 s | 3.5 s | 245,858.5360 | |
| Pod foot, 5 | refused | 6.4 s | 4.3 s | 247,109.7865 | 247,108.7 |

On GitHub the two rims of the grip and of the joint were timed one by one. The bottle is cut at 5 and 200 for its volume and at 8 and 203 for its times. The charged work of a round is 0.9 to 3.5 million units, of 20 million allowed. Every edge is within 0.000004 mm of its faces; before, two of these had gaps of 0.0004 and 0.0017 mm. The mouse, the bottle and the palm stone were also rounded from ten different edges of the rim each. All thirty build. The volume is the same from every edge measured: all ten of the mouse, all ten of the palm stone and two of the bottle.

**The ball itself is the judge.** From a point of a strip, the ball's centre is one radius away along the normal, and has to be one radius from the body before the round. For the palm stone at 5, the mouse at 3 and the pod at 5 the worst point is 0.0000011, 0.000001 and 0.0000004 mm off. OpenCASCADE's own rounds of the same edges are 0.00035, 0.0066 and 0.0175 mm off. So where the two volumes differ, by 0.27 mm3 on the pod at 5 and 0.09 on the mouse, the ball is with these.

## Proof beyond the forms

**Rounds beside spline faces of imported parts.** On 40 of the public files, six edges beside a spline face each took a small and a large round, 446 that both versions answered.

| | Before | After |
| --- | ---: | ---: |
| Built | 129 | 162 |
| "Could not be followed closely enough" | 207 | 5 |
| Time of all of them, on the busy PC | 3,529 s | 1,524 s |

36 are new and 3 are lost. OpenCASCADE finds all 36 valid. In 34 of them the strip is wide enough to read, and the ball rests on a face of the part at 4,349 of 4,500 points. In seven it rests on two faces along most of the strip. In the others it is wider than the rim it rounds, so its second contact is past that face, as the rules say. The other two are on a shell half a millimetre thick, with strips too narrow to judge this way. OpenCASCADE built few of these rounds itself. The 126 that both versions build have the same volume to a millionth, but for seven. The largest of those differs by 0.015 mm3 of 534.

**The 422 public files,** with cuts, holes, bosses, copies, fillets and chamfers, 4,626 steps:

| | Main before | Now |
| --- | ---: | ---: |
| Right | 4,114 | 4,123 |
| Exact | 294 | 294 |
| Built, volume not OpenCASCADE's | 65 | 67 |
| Built, a face left out of the picture | 2 | 2 |
| Refused | 151 | 140 |

No step that was right is refused.

| Change | Steps | Why |
| --- | ---: | --- |
| Refused, now right | 3 | aut-001 cut0, fin-018 pattern and gas-003 pattern ran out of work. They cost less now. |
| Refused, now right | 6 | Fillets on nir-170, nir-193, nir-194 and pri-006 (two) and a chamfer on nir-138. OpenCASCADE's own body is invalid for four of them. The ball rests on both faces at every point read on nir-193, nir-194 and pri-006, and on one at nearly every point on nir-170. |
| Refused, now built, volume differs | 2 | Fillets on nir-029 and nir-139, by 0.03 and 0.12 percent. On nir-139 the ball rests on both faces at all 540 points read. On nir-029 it is wider than one of them. |

Eight of the steps that main lost to its own charge for reading a face's boundary still run out of work ([the page on parts](tolerant-parts.md)).

The tests are in [`smooth_rim_rounds.rs`](../../crates/catallax-features/tests/smooth_rim_rounds.rs). They build four rims of forms as a recipe does and the rim of a spline prism that was turned off its axes in binary64. They find balls on the faces alone and hold the rounded body to one radius from each centre.

## What is left

- **Two faces of a rim that meet at a crease.** Imported rims often kink by 0.2 to 4 degrees where two faces meet. Most joints there close now. 86 rounds of the set above still have two strips that miss each other.
- **"A curve two faces share stops inside a face"** is the next cause, 51 rounds, and the 3 that are lost. The strips are made, and the search that joins them to the body loses a curve.
- **Time on slow machines.** The slowest of the nine took 4.3 s on idle GitHub machines and 6.4 s on the busy PC.