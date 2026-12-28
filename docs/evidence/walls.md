# Evidence: walls and offsets on any solid

`shell` and `offset` on solids that are not exact: imported parts, smooth forms, and what earlier steps made of either. The rules are in [RECIPE.md](../RECIPE.md#4183-steps-after-a-part-that-is-not-exact). The public files below are other people's work, so none is stored here.

## Root cause and class

- **Root cause.** An exact wall is built face by face: each face is moved, and its edges are looked for where the same neighbours meet again. That needs an exact offset, which a spline face does not have. It also needs every face to survive, and a wall changes that: a rounding tighter than the wall leaves nothing, its neighbours meet instead, and round an inner corner there is a surface that no face of the part becomes.
- **Class.** Every solid whose faces the tolerance path can read, with any set of open faces. Nothing asks where a body came from.
- **Method.** The inner side is the set of points whose nearest kept point is exactly the wall away (Federer, *Curvature measures*, 1959). Three kinds of sheet hold all of it: moved faces, pipes about edges and balls about corners. All of them, and the openings, are cut along each other. A part of a sheet stays where a step away from the body is a step away from every kept face. That distance is measured to the body's own faces and knows nothing of how the sheets were made. The parts that stay close the hollow, and with the outer faces and the rims of the openings they are the wall.
- **Sources.** Cutting many faces along each other at once is OpenCASCADE's general fuse ([specification](https://dev.opencascade.org/doc/overview/html/specification__boolean_operations.html)). A point where a face is curved more tightly than the distance has nearer points of the same face beside it (do Carmo, *Differential Geometry of Curves and Surfaces*, 1976, section 3.5), so what folds over is never the nearest and falls out by the same test. The cut is only as good as the list of what can cross, so that list is proved. A pair of sheets is left out where a plane parts every two parts of them that are near each other, or where the two are one smooth sheet at an edge or corner they share. What a proof leaves open is cut. A sheet that runs into itself is parted first. For a turned face that is asked of its profile in the plane through the axis: a run of the profile whose directions lie within less than half a turn cannot come back. For a spline or a pipe it is asked of its parts. Smooth spline skins are moved and proved as [SURFACE-BODIES.md](../SURFACE-BODIES.md#moving-a-whole-skin) says.
- **What it replaces.** The refusal `features.tolerant-input` of these steps. The exact constructions stay for exact parts, and an opened part with an exact model comes here only where they have no construction.

## What the files showed

| Found on | Cause | Rule |
| --- | --- | --- |
| A hex nut with two corners at one place | The file joins them with an edge of no length | Corners no farther apart than they state are one before anything is moved |
| A socket screw with a corner a few billionths of a mm off its faces | The ball about the corner is nearer to the faces by as much | How far each edge and corner lies off its faces is measured, and the test allows for that and no more |
| A pen cap with circles turned about an axis | The circle's two radii differ in the last digit, so it was not taken for one | Radii that differ by rounding are one. A turned circle or line is the ring, ball, cylinder, cone or plane it makes |
| A flat face with a hook that comes back under it, in one face | Two faces with a common edge were taken not to cross anywhere else | They are proved to share the edge only, or are cut along each other elsewhere |
| A groove that closes when its body is grown, turned and drawn out | A sheet was never held against itself | It is parted between the places that meet, and each part carries its own piece of the curve into the file |
| A pin with a waist, a round at a pin's foot, a ring grown over its hole | A turned face past its axis was refused, with a largest wall that was none | It ends on the axis in a point |
| A neck 0.5 mm wide in a smooth form | Two sides of a smooth skin that would meet refused the whole wall | They are cut along each other, and the neck stays solid |
| A drinks can | A corner needs a ball where little of it shows, less than the spacing of the directions tried. A cut with wall on both sides was left in the rim | Directions between the ball's own arcs are tried too. A face is joined again across a cut that parts nothing |
| A countersunk hole, a frustum, a chamfered pin, where the file turns a line about an axis | A cone has two halves. The reader stated these by the other one, with a radius below zero, and their circles were not found | A cone is stated by the half that its face is on, once, where a body is read |
| A chamfered hole grown by 1 mm | A moved cone had its heights counted from another place than the face's, so too much of it was taken for past the axis | A moved face keeps the parameters of its face. A cone is moved by its profile like any other turned face |
| A dome that does not point up | Where a face is drawn together to a point it has no normal, and the world's upward axis stood in for it | The normal there is what the normals beside it go to. A tip that is not smooth parts, and a ball closes it, whatever curve it is turned from |
| A barrel with waves | A turned spline came as a net of controls and was fitted as one | A net whose every line round is a circle about one axis is a turned face. Enough readings in each span make that a proof |
| Closed walls of domes, up to 27 s | A point on the seam of a turned face was looked at along 128 paths that all start on a boundary | A seam bounds nothing, so a point on it is on the face |
| The bottle, open at both ends | The proof that a pipe does not run into itself gave up in silence on what was left when its steps ran out | What is left over is refused. The proof ends at places a thousandth of the wall across, where a fold moves nothing by more than a millionth of it |
| A button head screw | The inner side touches, far outside the faces, the surface it was moved from | The wall is put together with its hollow in one go. Two of its shells that are proved apart are not searched for shared curves |

## Judged from outside

OpenCASCADE 8.0.1 read each result, checked it, and measured the distance from points on every face of the hollow to the nearest kept face of the source. A wall that is too thin and one that is too thick both show.

| Parts | Walls | Right | Refused | Wrong | Points | Farthest off |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Own parts: roundings, bevels, bosses, pockets, drilled holes, steps, cones, a ball, lofts, a turned vase, a wavy prism, closed and with one to three openings, and grown and shrunk | 66 | 66 | 0 | 0 | 35,642 | 0.0000045 mm |
| 131 files at random from a public library of parts, each closed and with one opening | 262 | 257 | 5 | 0 | 59,269 | 0.0000033 mm |
| 9 more files from it, chosen for spline, turned or swept faces | 18 | 12 | 6 | 0 | 21,714 | 0.0000033 mm |

A judge that cannot see a fault proves nothing: asked for a wall of 2.001 mm on the mouse, it reads every point as 0.001 mm off.

On the hex nut OpenCASCADE reads three points as 0.01 to 0.055 mm too far. The file closes the nut's bevels with an edge of no length, and OpenCASCADE takes the foot of those points for outside the face. A point that seems too far is therefore measured a second way: its foot on each surface, with the face's outline taken from its edges in space. There the wall is right.

The parts that a moved face crosses itself or its neighbour on have a judge of their own, in `walls_in_parts.rs`. Each is drawn as a profile, written to a STEP file or built by exact steps, and up to 38,000 points of the result are held to the distance from the profile alone. All 45 walls and moves of these parts are right, and a distance 0.02 mm off is found.

Ordinary turned parts are in `turned_walls.rs`: a countersunk plate, a frustum, a taper, a chamfered pin and hole, an hourglass hole, a pointed cone, a drilled hole, a funnel, a dome, a dish, an ogive, a lens, a dimple and a barrel with nine waves. Each is written with its sloped sides as cones and as turned lines, with the axis both ways, and stands in five places, one of them the way it is drawn and two of them tilted and off the origin. Four of them are also built at 0.05 and 40 times the size. All 398 walls and moves, closed and open, are right by the profile, and the longest takes about a second. OpenCASCADE judged 37 walls and moves of eleven of these parts as above. All are right, and no point is off by more than 0.0000009 mm.

The wall was 3 % of each public part's smallest size. The five refusals in the random files are three parts: a shared curve that is not followed closely enough (two), two faces that run along each other too closely to tell apart (one), and a boundary in the file that all but touches itself (two). In the last row two walls are too thick for a tight curve, and the place and limit are named. In two the proof that a moved face does not run into itself does not end, and two have a spline face with knots 0.00000007 apart, which is refused as too tight without a limit.

## The agreed parts

The recipe builds the form, hollows it and is judged as above. The expected volumes come from a separate program: Peters' construction in numpy, with the inner side as the outer one moved by the wall.

| Part | Wall | Expected | Result | Work |
| --- | ---: | ---: | ---: | ---: |
| Mouse, open below | 2 mm | 21,459.5 mm³ of wall | 21,459.51 mm³ | 7.9 M |
| Bottle, open at the mouth | 1.5 mm | 648.6 ml inside | 648.605 ml | 14.2 M |
| Bottle, open at both ends | 1.5 mm | | 653.249 ml | 16.1 M |
| Mouse, closed | 2 mm | | 33,219.12 mm³ | 7.3 M |
| Palm stone, closed | 2 mm | | 35,971.81 mm³ | 4.1 M |
| Joint, closed | 1.5 mm | | 23,565.83 mm³ | 11.0 M |
| Grip, grown | 2 mm | | 130,051.85 mm³ | 8.6 M |

No point of these is off by more than 0.0000037 mm.

| Asked | Refused at | Largest that works |
| --- | --- | ---: |
| Grip, closed, 2 mm | (-12.22, -8.72, 3.63) | 1.73 mm |
| Pod, closed, 2 mm | (69.43, -5.91, 5.44) | 1.08 mm |
| Mouse, open below, 12 mm | (-52.07, -15.47, 11.76) | 4.46 mm |

## Time

Whole recipes with their forms, before and after the changes above, one after the other on one GitHub runner. The two builds give the same bodies.

| Part | Before | After |
| --- | ---: | ---: |
| Mouse, open below | 25 s | 18 s |
| Bottle, open at the mouth | 42 s | 29 s |
| Joint, closed | 54 s | 47 s |
| Sprocket of 109 sheets | 557 s | 132 s |

- The nearest point of a turned face rebuilt and sorted the pieces of the profile on every call. It took four fifths of the time of a wall on a turned part. The pieces are read once now, and the point is found by the slope between them. A wall of 0.15 mm on a turned ring with one spline face took over 200 s and takes half a second.
- A line was held against the whole of every surface. It is held only where it goes through a box of the surface.
- The two sides of a thin wall are proved apart from the parts of both, and no shared curve is searched for.

A wall on one of the random public parts took 0.08 s at the middle, less than 0.6 s for nine in ten, and 131 s at most, on a shared machine with more jobs than cores. A unit of work takes 0.6 microseconds at the middle and 21 at most there. It took over 100 on the turned ring before.

## What is left

- An edge along which a rounding runs out into a flat face, or that turns from hollow to round, is refused. The end of a round can leave such an edge: a block with a pocket whose rim is rounded grows by 0.5 mm as it should, and its wall of 2 mm is refused.
- The largest wall is 5 to 15 % under the true limit on a skin of spline faces, so a wall just under the limit is refused.
- A spline face that is curved too tightly for the wall in a part of it is refused, where a cylinder or a turned face of the same shape vanishes and lets its neighbours meet.
- For a side with very many bends the largest distance is not named: with 25 waves the search for it uses all the work allowed. The figure that is found with more work may then be refused for a curve that is not followed closely enough.
- Most of the time of a smooth form is spent on moving its skin and on reading the written file back.
- These walls were built with an allowance of 100 M of work. Four of them, on two files, need more than the usual 20 M: the sprocket 42 M, and one random part 56 M. With the usual allowance they are refused.
