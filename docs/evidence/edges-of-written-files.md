# Edges of parts within a tolerance, when they are written

Measured on 28 December 2026. The tests are in [`edges_of_files.rs`](../../crates/catallax-features/tests/edges_of_files.rs).

Holes on 18 parts of a public set ended in "This hole could not be made". The holes were right. The parts could not be written, also with nothing done to them. A changed part is written with a copy of each edge in the parameters of its faces, and five things about edges were taken for granted there.

| Taken for granted | Not so | Now |
| --- | --- | --- |
| a curve goes through its first and last control | a file may give a closed curve knots that run on past its ends | every curve and face is brought into the form that ends at its controls when it is read |
| an edge starts inside its curve | an edge may start where a closed curve ends, and was given the straight line past the end | such an edge runs from the curve's start |
| 32 steps follow any edge round its face | the edge of a thread goes round many times, and a step over a whole turn looks like none | a step counts only where two places inside it are where it says, and is halved otherwise |
| the slope of the path is known everywhere | at a pole the angle has none, and the reading there is noise | in a stretch under 0.0001 mm the slope is held to what the two ends bear out (Fritsch and Carlson, "Monotone piecewise cubic interpolation", 1980) |
| the nearest place on a face moves on smoothly | over a crease, or along a step in the face, it jumps | a path along one line of the face stays on it, and over a crease it may cross within what the written file has to keep |

Each has a part made for it, and every one of those fails on the code before.

## Public parts

The volume a drill took is compared with what its cylinder holds of the part as opened, along 1,806 lines.

@@PUBLIC@@
