# Drawing faces that turn round on themselves

How `preview_tolerant_body`, `preview_numerical_body` and `preview_step` open a face on a surface that closes on itself, and what is still written by hand. The code is `crates/catallax-mesh/src/preview/region.rs`.

## Method

A chart of a cylinder, ball or ring repeats every turn, and draws a pole as a line. A face is drawn from one closed outline in that chart, so its boundary has to be opened first. The steps are the same for a body opened from a file, a file read directly and a fitted body.

- **Which part of the surface a face covers** is one rule (`turning.rs`): the part its boundary keeps on its left, seen against the normal its sense flag gives. Each boundary is unrolled and its whole turns along each axis counted. One with none is an outline or a hole, by the way it runs. One with some is a rim, and which way it runs says whether the face lies above or below it. The other end is the next rim or the next pole that way, on any turn of a ring. If the surface has no such part in one finite piece, the flag is wrong and the face is the other part.
- **Beside a pole** (`round_poles` and `beside_pole` in `turning.rs`) the two parameters are polar, and four things follow.
  - Neighbouring samples are joined the short way round. That is the edge's way only while the piece between them is shorter than its distance from the pole. An edge that passes closer gets its point nearest the pole, then others as far apart as the pole is away. Each step nearly doubles the distance, so a rim 1e-7 mm from the pole of a 20 mm ball takes about forty.
  - A sample is a pole only if its own digits, or its corner's tolerance, cannot tell the two apart. The rule used to be a hundred-thousandth of the surface's width, 0.0002 mm on that ball, which put a rim beside the pole on it.
  - The way round is looked for all round, at the point's distance from the pole. A search by steps stops within 1e-7 mm, which that near is any side at all.
  - A face goes round a pole once at most. Where the edge that only cuts it open ends at the same corner as its rim, that cut is left out.
- **Every side between two triangles** (`sides.rs`). Two faces that meet at a shallow angle can each join the same two points of their shared edge, which leaves four triangles at one side. The first face keeps the side, and the next goes round it by a point of its own surface.
- **What closes a surface** is read from the surface: its periods, ends that meet, and places where the turning circle shrinks to nothing against the widest one. The chord target has no part in it. A boundary that passes a pole runs along the pole's line, the way that keeps the face on its left.
- **One check of each closed shell** (`shell.rs`) follows. On a surface that closes on itself a boundary leaves a finite part on either side, and the flag alone says which is meant. Just outside every face a shell must go round nothing. Rays from sixteen places on each such face count that (the winding number; Jacobson, Kavan and Sorkine-Hornung 2013). Where the count is wrong, the faces that can be read the other way are, in the order that helps most (Kernighan and Lin 1970). Which faces have a choice follows from their surfaces, so no route has to say so.
- **The cut** (`cut.rs`) is straight where nothing is in its way. Otherwise one turn of the chart is triangulated with its opposite sides joined, and a walk from triangle to triangle that crosses no boundary finds the way. It visits each triangle once, is charged for each, and counts turns as it goes. A ring whose boundaries are all holes is first opened along such a walk that comes back to where it started. This is the usual cut of a surface into a disc (Erickson and Har-Peled 2004). The three papers are cited from knowledge and were not reread for this.
- **How finely it is drawn** is one rule for every route: edges within an eighth of the chord target, faces within the target. A cell is cut into as many pieces as its bend asks for, not halved until it fits. Each triangle is judged once, and a side by the height of the surface over it, since uneven parameters slide a sample along the surface and that is no gap.

## Proof

`preview/table.rs` generates a solid for every cell of: cylinder, cone, ball and ring; written plainly, as a surface of revolution and as a spline that closes without saying so; 35 places of the rims on both sides of the chart's start, among them caps, elbows and bands over half the ring; edges run either way; the sense flag right and wrong; opened, read directly and fitted; chord target 0.01 and 0.64 mm. The area of the face and the volume of the solid are compared with those of its outline in a half plane. All 2,240 cells are right. A fitted body has no surface of revolution, so its splines stand for both. The usual test run leaves out three of four direction and flag pairs for the splines and turned curves at 0.01 mm; `cargo test --release -p catallax-mesh --lib every_cell -- --ignored` draws all.

A wrong flag can describe another solid. The edge of a disc becomes the edge of a pulley, and a dome on a thick block becomes a round pocket. The table draws what the file says there. On a thinner block the pocket would break through the bottom, and the dome is drawn.

## Result

The 422 public files of 24 December 2026, chord target 0.01 mm, 100M work a body. "First" is the opening branch at `6a63da4aa`, "before" this change is `4ea5988e0`. Times are the least of two runs a file on the shared Oracle station. First was timed on another day.

| | First | Before | Now |
| --- | ---: | ---: | ---: |
| Bodies refused | 1 | 0 | 0 |
| Bodies not closed | 104 | 0 | 0 |
| Bodies with a face drawn as the wrong part | not known | 13 | 0 found |
| Neighbours that turn back on each other | not known | 39 | 0 |
| Triangles | 24.9 M | 6.0 M | 5.9 M |
| Time to draw them all | 619 s | 65 s | 63 s |
| Files more than 1% off OpenCASCADE's volume | 40 of 332 | 2 of 375 | 2 of 375 |
| Files the preview straight from the file draws, of 415 | 84 | 348 | 351 |

Thirteen bodies in five files changed: `aut-001` 3, 15, 19, 20, 23 and 26, `az9-001` 7, body 11 of `gas-001`, `gas-002` and `gas-003`, and `lou-001` 3, 21 and 33. Each had a face drawn as the wrong part of its surface, closed and passed as good, up to 46% off in volume. Solid by solid, volume and area now agree with OpenCASCADE's within 0.2%. Only the folds of one, `aut-001` 23, had been noticed. The two files over 1% are the assemblies `pok-002` and `aut-001`: OpenCASCADE counts every placed copy and this counts each part once.

Eight of 703 bodies take over a tenth longer than before this change, the most 52 ms. Against the first, the largest loss was `az9-001` body 0, from 2.0 to 4.2 s, now 2.7 s. One free-form face, `#8687`, is the cause: it was drawn with 858 triangles and now takes 34,580 to come within the target. The body was 7.9% short of OpenCASCADE's 32,898 mm3 and is 0.06% short now. The time is the price of the face, not of a method that could be spared.

The check compares a triangle with the surface and not with its neighbour. Body 23 of `aut-001` used to keep 39 folds that passed it. They came from a face drawn as the wrong part, and went with it.

## Rims beside a pole or a point

634 solids that OpenCASCADE 8 cut with a flat, 28 December 2026: a ball, a cone, a round and a pointed turned body, and the same four as splines. The flat leans 10, 30, 45, 60 or 90 degrees and passes 0, 1e-7, 1e-4 or 1e-2 mm from the pole or point, on either side. About a third are drawn again turned, moved and scaled by 0.13 or 7. Each is drawn at 0.64, 0.1 and 0.01 mm and held to be right when it leaves nothing out, closes, and has the volume asked for.

| | Before | Now |
| --- | ---: | ---: |
| Drawings that are wrong, of 1,902 | 233 | 6 |
| with a face left out or the solid refused | 83 | 6 |
| not closed | 150 | 0 |

The six are five files whose edge curves run out and back on themselves beside the point, by less than 0.02 mm. Each names the face it leaves out.

On the 422 public files nothing is lost in 2,570 drawings, and four bodies that did not close at 0.64 mm now do. 2,544 drawings are the same to the last digit.

An exact solid is drawn by `triangulate.rs`. It had the same faults and three of its own: a cone's face stopped short of a point it did not name, so the tip was cut off without a word; a corner on the point had a chance longitude; and a triangle with no area was dropped from between its neighbours.

## Open work

| Case | What it assumes |
| --- | --- |
| A wrong flag that describes another solid | The file means what it says. |
| A shell that is open, or has a face left out | Its flags are right: the check needs a closed shell. |
| A face with no boundary at all (`domain_loop`) | Four straight sides, joined where their points agree. |
| An edge whose curve doubles back on itself | Its chords cross where they are finer than the fold. The face is left out and named. |

The display samples a file's surface through a formula made from its definition. The reader of `tolerant::plain` has its own binary64 surfaces, with the textbook forms. One of the two is enough, and the edge-gap checker uses the first, so that is a change to both.
