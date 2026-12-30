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
| A ball on the other side of the part taken for the next one | The plane square to the edge can hold two balls. The search went to whichever its steps came to, and nothing held it to the ball before. The pod's foot refused at 16 mm. |
| Refused beside bends little wider than the ball, or slivers there | Sections were square to the edge. Beside such a bend those planes cross each other before they reach the ball's centre, though the ball goes round with room to spare. In short pieces of a rim they also show the last digits of the edge's direction, 0.0000001 radians, and the strip folds. The mouse refused at 7, 8 and 12 mm and at 4.5 and 5.5, and the palm stone at 12. One such fold built and was sound, but its drawing left that face out, so the body had no volume. |
| "Two strips miss each other by 0.034 mm" | The mouse bends to 4.8 mm at one spot on each side, and there a ball of 5 mm rests on two places at once. The two strips end on one ball, and nothing joined them. |
| The joint refused at 1 mm | A contact came to the border of two faces 0.00001 mm from the end of an edge. The strip after it began beside its face. |
| Imported rims: "a curve two faces share stops inside a face" | Where two strips meet at a slight angle, their common edge may lie up to 0.005 mm off one of them. It was kept as exact. A face that cuts through both strips then missed the corner on that edge. |
| Imported rims: "two strips of the run miss each other" | A point of a strip was looked for in the plane square to the edge. A ball need not touch its faces square to the edge, so the point came back up to 0.017 mm along the strip, and the curve the two strips do share was thrown away as another one. |

## Class it covers

Every run of edges on a solid that is exact only within a tolerance, over any number of spline faces, whatever made the solid. No rule asks for a form, a cage or a count of faces. The same steps now also run on a bent or twisted body, and after a numerical fillet where its own construction has no answer.

## Method and source

- **The ball goes on from where it was.** A section starts from the last one, and each contact steps to the next face over a smooth edge while the ball is being found (Vida, Martin and Varady, *A survey of blending methods that use parametric surfaces*, 1994, on rolling balls). It stands only if it follows the last one: the way a ball rolls is square to both contacts, so the line from the one centre to the next has to leave the first and reach the second along that way. If not, the step is halved, and where no step is short enough the ball stops there (Allgower and Georg, *Introduction to Numerical Continuation Methods*, chapter 6, on step lengths). The first ball grows from the edge.
- **Sections square to the ball's own way.** Where the centre goes at less than a quarter of the edge's pace, or a stretch is shorter than a tenth of the radius, the ball is rolled along its own way from one sound stretch to the next, and the strip's sections are square to that way.
- **A ball that rests on two places** ends both strips on one arc. The arc comes down on the edge between the two faces, and a short line on the ball leads to each contact. How far these lines are off is measured and kept with them.
- **Strips meet where a contact goes over a border,** to the last digit, and the edge two strips share keeps how far it is off them.
- **A refusal names the place and the reason:** the ball is too large there, it comes to another place than along the next edge, it rests on two places with too much between, or the two strips do not cross in one curve.
- **The nearest point** comes from Newton steps with the second derivatives (Piegl and Tiller, *The NURBS Book*, section 6.1). A step stands where the distance falls by at least a quarter of what the derivatives tell. Otherwise the step by first derivatives is tried too and the nearer one is taken (Nocedal and Wright, *Numerical Optimization*, section 4.1).
- **A face carried on** has one distance on both sides of its border.
- **A strip breaks where a contact turns a corner.** The place is found by which piece of the spline the contact is on, and the fit goes on from there.
- **A point of a strip** is in the section whose centre and two contacts are in one plane with it. For two smooth strips at a joint, that is the section about one ball.
- **A chart of a written file is worked out when it is read.** Reading back a file that was just written needs the limits of each spline piece, and seldom its polynomials.

## What it replaces

The search with first derivatives alone, the second formula past a border, halving as the only way to refine a strip, the search square to the edge, and the check of a round before it is written, which the check of the written file covers. A second way into the steps, for forms and bent parts alone, is gone: one rule sends every body with tolerances on.

## The nine rounds

Times are for the round alone, before on a shared machine that was busy with other runs, and now on a GitHub machine. The volumes are OpenCASCADE 8.0.1's of the written file. It finds each of them valid, with one solid.

| Round | Before | Now | Volume | Planned |
| --- | ---: | ---: | ---: | ---: |
| Palm stone, 1 | 9.0 s | 1.3 s | 112,463.0299 | |
| Palm stone, 3 | 183.8 s | 1.7 s | 111,836.7432 | 111,836.6 |
| Grip, end and mouth, 2 | 18.3 s | 1.4 s and 0.5 s | 89,077.2457 | 89,077.2 |
| Joint, base and mouth, 2 | 36.2 s | 3.0 s and 0.5 s | 139,727.7771 | 139,727.8 |
| Mouse, 3 | 134.5 s | 2.4 s | 142,191.9340 | |
| Bottle, 4 | 18.2 s | 1.5 s | 714,270.3555 | 714,270.4 |
| Pod foot, 0.5 | 236.1 s | 1.7 s | 245,597.3805 | |
| Pod foot, 2 | refused | 2.4 s | 245,858.5360 | |
| Pod foot, 5 | refused | 2.6 s | 247,109.7865 | 247,108.7 |

GitHub machines differ in speed. A slower one took 1.5 times as long for the same work, up to 4.6 s for the joint.

The two rims of the grip and of the joint were timed one by one. The bottle is cut at 5 and 200 for its volume and at 8 and 203 for its times. The charged work of a round is 0.9 to 3.1 million units, of 20 million allowed. Every edge is within 0.000004 mm of its faces; before, two of these had gaps of 0.0004 and 0.0017 mm. The mouse, the bottle and the palm stone were also rounded from ten different edges of the rim each, before the last changes. All thirty built, with the same volume from every edge measured.

**Other sizes on the same forms.** These refused while the sizes of the plan built. In each a ball of that size goes all the way round, found by rolling it over the form's faces with nothing of this code.

| Form, cut at | Radius | What refused it | Now |
| --- | --- | --- | ---: |
| Mouse, 4 | 4.5 and 5.5 | a strip 0.013 or 0.1 mm wide that folded | 3.6 s and 3.3 s |
| Mouse, 4 | 5 | the ball rests on two places | 4.6 s, within 0.00005 mm |
| Mouse, 4 | 7 | planes square to the edge cross | 2.9 s |
| Mouse, 0 | 8 and 12 | the same | 4.0 s and 2.2 s |
| Palm stone, 0 | 12 | the same | 2.1 s |
| Pod on its plate | 16 | the ball on the other side | 3.5 s |
| Joint, 8 | 1 | a contact at the border 0.00001 mm from an edge's end | 3.0 s |

The pod at 30 is refused as it should be: the plate is 90 mm wide and the ball leaves it. The refusal says "too large" and gives the place on the plate's edge.

**The drawing.** The five forms that are cut level, at 22 sizes in all, were built with six tools of other widths and depths, since the last digits decide which strips come out thin. That is 132 bodies. 123 build, and all of them draw closed, with a volume within 0.08 percent of the solid's at a chord of 0.01 mm. The other nine are cut with a tool that leaves a slab about 1 mm high, too low for the ball. The pod at nine sizes from 0.5 to 16 mm draws closed too. Of 60 such bodies of the mouse and the joint, the version before drew five open.

**The ball itself is the judge.** From a point of a strip, the ball's centre is one radius away along the normal, and has to be one radius from the body before the round. For the palm stone at 5, the mouse at 3 and the pod at 5 the worst point is 0.0000011, 0.000001 and 0.0000004 mm off. OpenCASCADE's own rounds of the same edges are 0.00035, 0.0066 and 0.0175 mm off. So where the two volumes differ, by 0.27 mm3 on the pod at 5 and 0.09 on the mouse, the ball is with these.

## Proof beyond the forms

**Rounds beside spline faces of imported parts.** On 40 of the public files, up to six edges beside a spline face each took a small and a large round, 456 in all.

| | Main | Now |
| --- | ---: | ---: |
| Built | 129 | 185 |
| Time of those both answered, on the busy PC | 3,308 s | 1,855 s |

56 are new and none is lost. OpenCASCADE finds all 56 valid. In 54 of them the strip is wide enough to read. The ball rests on a face of the part at every point or nearly so in 46. In the other eight it is wider than the rim it rounds, and for part of the strip or all of it both contacts lie past the borders of their faces, on the faces carried on. Main builds three rounds of that kind too.

**Three rounds that an earlier version of this work lost** are among those that build. They are nir-099 at 3.4 on the edges near (22.533, -57.916, 39.964) and (-24.179, -62.079, 46.239), and nir-143 at 1.3 on the edge near (-7.081, 71.461, 132.472). The walls there are thinner than the round, so the face behind the wall cuts through the strips. Two strips met in an edge 0.0004 mm off one of them, kept as exact, and the corner on it was missed. Main builds these three; why its edge lies closer was not traced. Keeping the distance brought these back and 20 more that main refuses.

**The 422 public files,** with cuts, holes, bosses, copies, fillets and chamfers. Eleven of them are assemblies that open with every repeated part in place since batch 64, as OpenCASCADE reads them. The volumes to compare with are from before that, so they are left out here; on them main alone gives the same answers. The other 411 files take 4,527 steps. "Before" is main of 27 December, before it charged for reading a face's boundary.

| | Before | Now |
| --- | ---: | ---: |
| Right | 4,042 | 4,052 |
| Exact | 294 | 294 |
| Built, volume not OpenCASCADE's | 65 | 66 |
| Built, a face left out of the picture | 2 | 2 |
| Refused | 124 | 113 |

No step that was right is refused.

| Change | Steps | Why |
| --- | ---: | --- |
| Refused, now right | 1 | The pattern on fin-018 ran out of work. It costs less now. |
| Refused, now right | 9 | Fillets on nir-151, nir-157, nir-170, nir-193, nir-194 and pri-006 (two) and chamfers on nir-138 and nir-143. OpenCASCADE's own body is invalid for six of them; on nir-143 it has a hundred times the part's volume. It finds these results valid. The ball rests on both faces at every point read on nir-193, nir-194 and pri-006, and on one at nearly every point on nir-170. |
| Refused, now built, volume differs | 1 | A fillet on nir-139, by 0.12 percent. The ball rests on both faces at all 540 points read. |

The tests are in [`smooth_rim_rounds.rs`](../../crates/catallax-features/tests/smooth_rim_rounds.rs). They build the rims of forms as a recipe does, at the sizes above, and the rim of a spline prism that was turned off its axes in binary64. They find balls on the faces alone, hold the rounded body to one radius from each centre, and ask that its drawing closes. The lost corner has no test here: it needs an imported part, and those files are not part of this repository.

## What is left

- **Two faces of a rim that meet at a crease.** Imported rims often kink by 0.2 to 4 degrees where two faces meet. Most joints there close now. 72 rounds of the set above still have two strips that do not cross in one curve.
- **"The strip runs into the body",** 63 rounds, mostly where a wall or a boss covers the contact on both sides.
- **"A curve two faces share stops inside a face",** 17 rounds, from 51.
- **One fillet on a coil,** nir-029 of the public files. An earlier version of this work built it, with a joint 0.00014 mm off that it kept as exact. Two corners lie 0.0009 mm apart there, and the round is refused, as on main.
- **Time on slow machines.** The nine take under 5 s on both kinds of GitHub machine. Of the other sizes, the mouse at 5 and at 8 took 6.5 to 7.6 s on the slower kind, measured before the last merge with main. A busy PC takes longer.
