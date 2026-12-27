# Evidence: walls and offsets on any solid

`shell` and `offset` on solids that are not exact: imported parts, smooth forms, and what earlier steps made of either. The rules are in [RECIPE.md](../RECIPE.md#4183-steps-after-a-part-that-is-not-exact). The public files below are other people's work, so none is stored here.

## Root cause and class

- **Root cause.** An exact wall is built face by face: each face is moved, and its edges are looked for where the same neighbours meet again. That needs an exact offset, which a spline face does not have. It also needs every face to survive, and a wall changes that: a rounding tighter than the wall leaves nothing, its neighbours meet instead, and round an inner corner there is a surface that no face of the part becomes.
- **Class.** Every solid whose faces the tolerance path can read, with any set of open faces. Nothing asks where a body came from.
- **Method.** The inner side is the set of points whose nearest kept point is exactly the wall away (Federer, *Curvature measures*, 1959). Three kinds of sheet hold all of it: moved faces, pipes about edges and balls about corners. All of them, and the openings, are cut along each other. A part of a sheet stays where a step away from the body is a step away from every kept face. That distance is measured to the body's own faces and knows nothing of how the sheets were made. The parts that stay close the hollow, and with the outer faces and the rims of the openings they are the wall.
- **Sources.** Cutting many faces along each other at once is OpenCASCADE's general fuse ([specification](https://dev.opencascade.org/doc/overview/html/specification__boolean_operations.html)). A point where a face is curved more tightly than the distance has nearer points of the same face beside it (do Carmo, *Differential Geometry of Curves and Surfaces*, 1976, section 3.5), so what folds over is never the nearest and falls out by the same test. Smooth spline skins are moved and proved as [SURFACE-BODIES.md](../SURFACE-BODIES.md#moving-a-whole-skin) says.
- **What it replaces.** The refusal `features.tolerant-input` of these steps. The exact constructions stay for exact parts, and an opened part with an exact model comes here only where they have no construction.

## What the files showed

| Found on | Cause | Rule |
| --- | --- | --- |
| A hex nut with two corners at one place | The file joins them with an edge of no length | Corners no farther apart than they state are one before anything is moved |
| A socket screw with a corner a few billionths of a mm off its faces | The ball about the corner is nearer to the faces by as much | How far each edge and corner lies off its faces is measured, and the test allows for that and no more |
| A pen cap with circles turned about an axis | The circle's two radii differ in the last digit, so it was not taken for one | Radii that differ by rounding are one. A turned circle or line is the ring, ball, cylinder, cone or plane it makes |
| A button head screw | The inner side touches, far outside the faces, the surface it was moved from | The wall is put together with its hollow in one go. Two of its shells that are proved apart are not searched for shared curves |

## Judged from outside

OpenCASCADE 8.0.1 read each result, checked it, and measured the distance from points on every face of the hollow to the nearest kept face of the source. A wall that is too thin and one that is too thick both show.

| Parts | Walls | Right | Refused | Wrong | Points | Farthest off |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Own parts: roundings, bevels, bosses, pockets, drilled holes, steps, cones, a ball, lofts, a turned vase, a wavy prism, closed and with one to three openings, and grown and shrunk | 57 | 57 | 0 | 0 | 16,982 | 0.0000045 mm |
| 131 files at random from a public library of parts, each closed and with one opening | 262 | 257 | 5 | 0 | 59,270 | 0.0000033 mm |
| 9 more files from it, chosen for spline, turned or swept faces | 18 | 10 | 8 | 0 | 5,891 | 0.0000032 mm |

A judge that cannot see a fault proves nothing: asked for a wall of 2.001 mm on the mouse, it reads every point as 0.001 mm off.

The wall was 3 % of each public part's smallest size. The five refusals in the random files are three parts: a shared curve that is not followed closely enough (two), two faces that run along each other too closely to tell apart (one), and a boundary in the file that all but touches itself (two). In the last row four walls are too thick for a tight curve, and the place and limit are named. Two have an edge where a rounding runs out into a flat face, and two have a spline face with knots 0.00000007 apart, which is refused as too tight without a limit.

## The agreed parts

The recipe builds the form, hollows it and is judged as above. The expected volumes come from a separate program: Peters' construction in numpy, with the inner side as the outer one moved by the wall.

| Part | Wall | Expected | Result | Work | Time |
| --- | ---: | ---: | ---: | ---: | ---: |
| Mouse, open below | 2 mm | 21,459.5 mm³ of wall | 21,459.51 mm³ | 9.8 M | 47 s |
| Bottle, open at the mouth | 1.5 mm | 648.6 ml inside | 648.605 ml | 16.6 M | 81 s |
| Bottle, open at both ends | 1.5 mm | | 653.249 ml | 18.9 M | 97 s |
| Mouse, closed | 2 mm | | 33,219.12 mm³ | 8.8 M | 57 s |
| Palm stone, closed | 2 mm | | 35,971.81 mm³ | 5.9 M | 29 s |
| Joint, closed | 1.5 mm | | 23,565.83 mm³ | 16.4 M | 117 s |
| Grip, grown | 2 mm | | 130,051.85 mm³ | 11.4 M | 55 s |

The times are of the whole recipe with the form, on a shared machine with more jobs than cores. No point of these is off by more than 0.0000037 mm.

| Asked | Refused at | Largest that works |
| --- | --- | ---: |
| Grip, closed, 2 mm | (-12.22, -8.72, 3.63) | 1.73 mm |
| Pod, closed, 2 mm | (69.43, -5.91, 5.44) | 1.08 mm |
| Mouse, open below, 12 mm | (-52.07, -15.47, 11.76) | 4.46 mm |

A wall on one of the random public parts took 0.22 s at the middle, less than 0.9 s for nine in ten, and 222 s at most. The sprocket among the nine files took 654 s.

## What is left

- An edge along which a rounding runs out into a flat face, or that turns from hollow to round, is refused. The end of a round can leave such an edge: a block with a pocket whose rim is rounded grows by 0.5 mm as it should, and its wall of 2 mm is refused.
- The largest wall is 5 to 15 % under the true limit on a skin of spline faces, so a wall just under the limit is refused.
- Pairs of sheets 2 mm apart are still searched, and every pair of shells is compared. A sprocket of 109 sheets, right in the table above, took 654 s, most of it there.
