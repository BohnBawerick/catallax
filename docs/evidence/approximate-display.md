# Drawing faces that turn round on themselves

How `preview_tolerant_body`, `preview_numerical_body` and `preview_step` open a face on a surface that closes on itself, and what is still written by hand. The code is `crates/catallax-mesh/src/preview/region.rs`.

## Method

A chart of a cylinder, ball or ring repeats every turn, and draws a pole as a line. A face is drawn from one closed outline in that chart, so its boundary has to be opened first. The steps are the same for a body opened from a file, a file read directly and a fitted body.

- **Which part of the surface a face covers** is one rule (`turning.rs`): the part its boundary keeps on its left, seen against the normal its sense flag gives. Each boundary is unrolled and its whole turns along each axis counted. One with none is an outline or a hole, by the way it runs. One with some is a rim, and which way it runs says whether the face lies above or below it. The other end is the next rim or the next pole that way, on any turn of a ring. If the surface has no such part in one finite piece, the flag is wrong and the face is the other part.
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

## Open work

| Case | What it assumes |
| --- | --- |
| A wrong flag that describes another solid | The file means what it says. |
| A shell that is open, or has a face left out | Its flags are right: the check needs a closed shell. |
| A face with no boundary at all (`domain_loop`) | Four straight sides, joined where their points agree. |
| Which turn a trim runs on | Neighbouring samples lie less than half a turn apart. No edge is drawn with fewer chords than show which way it turns. |

The display samples a file's surface through a formula made from its definition. The reader of `tolerant::plain` has its own binary64 surfaces, with the textbook forms. One of the two is enough, and the edge-gap checker uses the first, so that is a change to both.
