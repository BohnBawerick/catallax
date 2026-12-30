# One model for every solid

29 December 2026. The model can hold what a file or a fit gives, a check says whether that is a solid, and a body of a file is put into it when an edit or the weight first asks for it. Every edit of an opened part, its weight, and the search for the material side of its faces take the solid from the model, by one reader. Drawing an opened part and the other readers move to it in the next slice, and the fitted parts after that.

- **Root cause.** The model could not hold an opened or a fitted part, so each source of parts kept a solid type of its own. Three things were missing. An edge had no place for its copy on a face. A tolerance did not say whether it was a bound or a sample. Curves and surfaces needed a proof to be stored at all, and five surface kinds of STEP had none.
- **Class.** Every solid whose edges lie near their faces and not on them, on every curve and surface kind of ISO 10303-42 that has parameters.
- **Method.** Tolerances and copies belong to the topology and geometry stays as given (Jackson, *Boundary representation modelling with local tolerances*, 1995). A solid is valid when what is clearly inside and what is clearly outside still describe one solid (Qi and Shapiro, *Topological formulation of tolerant solid modeling*, 2006). They give no cheap test, so the one used here is ours and is stated in [piece 3](../pieces/03-topology.md#when-a-solid-with-tolerances-is-valid): lines through every face have to enter and leave the solid in turn. Points come from the one binary64 evaluator.
- **What it replaces.** The edits' two readers, one for a file's body and one for a recipe's. The import and fitted solid types go in the slices that follow.

## Checked against formulas

| Solid | Compared with | Held to |
| --- | --- | --- |
| Block, cylinder, ball, ring and cone of the builders, without a seam or a trace | volume and area of the formula, also turned and mirrored | 1e-7 |
| A swept circle, a turned line and a turned spline as walls between two flats | the same, also after saving and reading back | 1e-7 |
| A bowl with one rim that ends in a pole; the closed inside of a ring that crosses its axis | the same | 1e-7 |
| Every new curve and surface kind | the exact enclosure of its points; a grid of up to 26,000 places for the nearest point | 1e-13; no grid place is nearer |

## Checked on files

The numbers of this section were taken before the check drew lines through the faces. What that check says of public bodies is in the next section.

A file's body is put into the model as the file writes it, checked, and measured from its own faces. OpenCASCADE measures the same solids of the same files.

| Files | Solids | Refused | Volume and area against OpenCASCADE |
| --- | --- | --- | --- |
| 52 public files, every eighth of a set of 422 | 198, all sound | none | 196 within 1e-6, 2 within 1e-4 |
| Every STEP file under 1.5 MB of the FreeCAD parts library (2,596), which nothing here was made for | 4,532: 4,509 sound, 23 with a fault | none | 4,438 within 1e-6, 44 within 1e-4 |

The 23 are real: parts of a body that touch or meet at a point, and gaps under a millionth of a millimetre. Today's reader does not admit 21 more bodies or files of the library, so the model was not asked for them.

Four solids of the library differ or have no pair, and 46 in seven files could not be paired because OpenCASCADE counts another number of solids there.

- Two T-nuts: the areas agree to 1e-9, the volumes only to 6e-4 and 8e-4. OpenCASCADE's plain method gives 332.78733 and 316.78510, a mesh of 0.001 mm 332.79099 and 316.79082, and the model 332.78726 and 316.78510. Its adaptive method, used for the table, is the one that is off.
- A drawing pin, whose own edges are half a millimetre off their faces: one of its solids is not read, which leaves the other without its pair.
- A cement mixer lists 57 parts as hollows of the first one. The model has 57 pieces.

The first version of the check refused 14 good bodies of the 52 files for contacts that do not exist, passed broken ones, and took 67 s for them all (68 ms for the middle one, 14.8 s for the slowest). An independent review found that. The causes were in the method: the measure, the box and the inside test each had their own idea of where a face is, and a pair was compared wherever the two came into one box. Now the 198 bodies take 3.9 s, 0.7 ms for the middle one and 0.46 s for the slowest, and the 4,532 of the library between 22 and 35 s on GitHub's machines.

## Edits of public parts

The guard runs 1,468 steps on 213 public and made parts, the way an application sends them, and compares each answer with main's: whether it builds, its volume within the stated error, what OpenCASCADE reads in the saved file, and whether that opens as exact again. Before main's one weight was merged, no step was worse than main and 15 were better. Ten hollows of a pair of balls build where main refuses them, and OpenCASCADE reads the volume of each saved file within 3e-6 of its own.

Getting there found seven differences between the one model and the two readers it replaces. An independent review found two of them, on parts that the guard does not have, and a test of the weight found the last. Each was a rule for a whole class and not for the part that showed it.

| Cause | Class | What holds now |
| --- | --- | --- |
| The pole of a ball was carried as a corner. A cut that kept part of the ball wrote it as a boundary of one point | every ball without an edge | A ball's poles can stand anywhere on it, so they are no corners. The poles of a spline and the tip of a turned curve end the surface's own parameters, and stay |
| A ring as wide as its own tube was kept as a turned circle. A search along a plane that touches it did not end in 400,000 steps | every circle turned about an axis that it touches | It is a ring for a face that keeps clear of the axis, and a turned circle for one that reaches it |
| A corner that is off its edges made the edges as loose as itself | every file with loose corners | The corner has its own tolerance and the edges theirs. A bore 0.000001 mm past the side of a plate with such corners breaks through, where main refuses it. OpenCASCADE reads the saved file as valid and at the true volume, for eight bores from beside the contact to 0.01 mm past it, each drilled and cut. The two that are past it by 0.00000003 and 0.0000001 mm are refused |
| A tolerance found at some places was taken for a bound | every measured edge | An edit allows a tenth more, as for every edge that it measures itself |
| An ellipse turned about its own axis gives every point twice, once with each side out. The model kept the whole ellipse and not which half was meant, so two readers of one face could take different halves, and the face then looked the wrong way | every closed profile that is its own mirror image across the axis it is turned about | The surface says which half of its profile it has. It then ends in two poles, as a ball does |
| A hollow that touches a wall is met in the same place as the wall, so no line says that it is inside. It was taken for a piece of its own and turned over | every shell whose place among the others lines do not prove | The word of the file stands. No shell is ever turned over by the model, and shells that run into each other are refused by every edit |
| Beside the pole of a ball the angle of an edge turns at once. The guess for a place halfway was many turns away, and the copy of the edge then went round the ball: 3.1 mm off, where the edge passes the pole by a millionth of a millimetre or so | every edge that passes near a place where its surface is one point | The guess stays between the two places it is halfway of, and pieces along which the angle still turns are halved further. The edge is within 3e-7 mm of its copy |

## Opening is as fast as before

Files with offset or slanted spline faces opened up to ten times slower with the one model than with the readers it replaces. Each cause was a search over a whole surface where the answer was already near, or work that nobody used.

| Cause | Class | What holds now |
| --- | --- | --- |
| Each place halfway along an edge's copy on a face was searched for over the whole surface | every copy that is not straight | Steps lead from the copy's own place to the nearest one. It is taken where it lies between its neighbours, or no farther from them than the edge's own way. The surface is searched only where it does not |
| A copy was made of cubic pieces with matching slopes, about 250 for a turn | every curved edge on a curved face | The pieces are of the fifth degree and match the bend too, so a turn takes a few dozen. A copy is as near to its edge as before |
| For a place near the border of a face all its borders were drawn 8, 64 and 512 times finer | every face that is asked whether a place is on it | Only the sides near the place are drawn finer |
| The corners of a box about the part were searched for on every offset surface, and only a surface without ends used them | every offset of a spline or of a swept or turned curve | They are looked for where they are used |
| All places along the edges of a face were searched for, and the first clear one says which side is out | every face whose surface is fitted | One place is looked for at a time |
| The shares of a spline's controls were copied four times for each place | every spline | They are worked out where they are used. No digit of the result changes |

Processor seconds to open a file and weigh every body in it, before the one model, with it as it first was, and now:

| File | Before | At first | Now |
| --- | --- | --- | --- |
| A bottle of offset splines | 7.1 | 14.3 | 5.9 |
| A bend from a rectangle to a circle | 0.7 | 7.5 | 0.7 |
| An assembly of 26 bodies | 1.5 | 2.2 | 2.1 |

One body of the assembly is weighed now and was refused before. Of the 34 bodies in these files and in three more, every volume and area has the same digits as before the change. The stated error of five of them moved, to between 0.89 and 1.00004 times what it was.

## A loose corner at a seam

A vase has one closed spline face as its wall, and one corner where a rim meets the seam. With that corner 0.000003 mm or 0.003 mm off, the first version of the one model refused hollows that were made before. An edge's tolerance had covered how loose its corners are, and now says only how far the edge is off its faces. So the rim began a hair past the seam and was cut there, which left a piece as long as the corner is loose. Now a piece past the seam that lies all within the corner's tolerance is no piece of its own: the rim ends at the seam.

The first cure moved such a rim to the start of its curve instead. In two public files that start is 0.00005 mm and 0.0001 mm beside the seam, so the rim ran over the seam, and every mirror, hole, cut and rounding of those parts was refused. The seam of the face is what counts, wherever the curve starts. And a face that has one line on both sides of its seam keeps the seam there. Before, a seam that two rims miss by different hairs could be moved off that line, and one side of it was then outside the face.

| Corner off by | Left open | Wall | Before the one model | Now | Volume by OpenCASCADE |
| --- | --- | --- | --- | --- | --- |
| 0.000003 mm | the wall | 0.8 mm | made | made | 832.0 mm3 |
| 0.003 mm | the wall | 0.8 mm | invalid | made | 832.0 mm3 |
| 0.003 mm | nothing | 2 mm | made | made | 5128.6 mm3 |
| 0.003 mm | the end with the loose corner | 1 mm | made | made | 2506.9 mm3 |
| 0.003 mm | the other end | 3 mm | made | made | 5931.6 mm3 |

OpenCASCADE finds each result of this version valid, and its own mesh of each closed. The drawing is closed too, also in the single precision of an STL.

## Broken on purpose

An independent review of that version found that it passed wrong solids: a face with its side turned, a hollow counted as a second piece, shells that cross. The cause was one: the check looked at what edges say and never asked where the faces are to each other. Lines through the faces ask that.

- Of 377 public bodies the check calls 376 sound and none wrong. One comes back as not fully read.
- A hundred sound public bodies were each changed in 22 ways, 20 that break a solid and two that do not. No broken one passed and both harmless changes did. Four of the hundred have no corner, so little could be broken in them. `cargo run --release -p catallax-import --example broken_bodies` does this, and a small one of it is a test (`solid_in_turn`).
- One change no check can find: a half ball turned over is a dent, and the model then holds another sound solid.

## Planted faults and good solids that look broken

| Solid | Found as |
| --- | --- |
| Two rims 0.01 mm apart with tolerances of 0.003 mm | `topology.zones-touch`; not at 0.002 mm |
| A needle whose edge goes through a small face between two looked-at places | `topology.zones-touch` |
| Every face turned over, with copies on the faces and without | `topology.inside-out` |
| A wall without traces | `topology.missing-trace` |
| A copy drawn 2.5 mm from its edge | `topology.copy-apart` |
| Corners 0.5 mm from the ends of their edges | `topology.end-apart` |
| A face with its side turned; a hollow outside its solid; shells that cross | refused |
| A tube without an end | `topology.unbounded-face` |
| A ball with a flat, so that its face is all but what its loop goes round | sound, with its volume |
| A wall swept from a spline that closes | sound, with its volume |
| A round at the foot of a boss, its rim drawn on another turn, beside a small part on the unused half of its ring | sound, with its volume |
| A small part beside a spline face, level with it | sound |
| A piece that the file lists as a hollow | a piece |
| A hollow against a wall, an edge or a corner of its solid, from inside | a hollow |

## What it does not do yet

- Drawing an opened part and saving it still use the older solid. The edits, the weight and the search for the material side of each face do not.
- A curve or a surface of several pieces is stored as one spline fitted to it, and the error of the fit is added to the tolerances of what lies on it.
- The volume and the area have no stated error. A loop that goes round a surface both ways, and a face that goes on without end, are not read, and such a body does not pass.
- Neighbours are not compared: a hole smaller than the tolerance of its own rim passes.
- A face on a turned curve that crosses its axis without ending there, such as a whole parabola, is not measured.
