# Steps after an imported part that is not exact

Most public STEP files open with a tolerance and no exact model, and no command worked on them. A recipe now goes on from such a part: cuts, bosses, holes, fillets, chamfers, mirrors and patterns, one after another. The rules are in [RECIPE.md](../RECIPE.md#4183-steps-after-a-part-that-is-not-exact). The files below are other people's work, so none is stored here.

## Root cause and class

- **Root cause.** Every construction asked for an exact model, or for a numerical body that Catallax's own fits have and few imported parts get. An imported part's faces, edges and stored tolerances are all a construction needs.
- **Class.** Every opened solid, whatever its surfaces and however it was opened.
- **Two ways were compared** on 13 files. Numerical admission covered 2 of them, because it needs a proof for each edge and has none for most surface kinds. Constructions that read a solid with its stored tolerances worked on all 13, so that is what was built.
- **Method.** One binary64 solid with a tolerance on each corner and edge, and one Boolean on it. The Boolean follows OpenCASCADE's general fuse: corners, edges and faces within their tolerances become one shared piece first, the shared curves are cut at those corners, each face is cut along what crosses it, and each part is kept by the side it is on ([specification](https://dev.opencascade.org/doc/overview/html/specification__boolean_operations.html)).
- **What it replaces.** The fallback from this path to the numerical bore, and the bore's own construction ([holes](tolerant-holes.md)).

A review of the first version found ten faults, six of them wrong solids reported as good. They had two causes. Some steps still decided by a few samples or a fixed fraction, and some dropped what they could not use without saying so. The rules below replace both.

## Rules that hold for every shape

| Question | Rule | Source |
| --- | --- | --- |
| Where does an edge go through a face? | A distance changes no faster than the path is long, so a stretch is clear when its ends are farther off than its length reaches. What is left is halved until the distance is smooth over it, which the surface says, and a cubic through its ends also gives its middle. An edge lies in a face only where one stretch covers it. | Hart, *Sphere tracing*, 1996 |
| Where do two faces share a curve? | One surface is cut into parts inside the box where the faces can meet. The same bound clears a part. Where no normal of a part is along a normal of the other surface near it, the distance has no turning point on the part. A closed curve goes round one, and a touch is one, so every curve in such a part leaves through a side, and the sides are searched as edges are. The distance over a part is also written as a polynomial with a bound on the rest, so what the two surfaces have in common cancels before anything is bounded. A part that keeps within a touch all over is one contact, at any size. Any other part is halved, down to 0.0000005 mm, where its middle is asked for a point with one normal. A grid of readings did this before and missed what fell between them. | Sederberg and Meyers, *Loop detection in surface patch intersections*, 1988; Sederberg, Christiansen and Katz, 1989; Patrikalakis and Maekawa, chapter 5; Makino and Berz, *Taylor models and other validated functional inclusion methods*, 2003 |
| Where do shared curves cross or end? | Where both surfaces have one normal. Newton steps find that point, and the changes of sign of the height on a small circle round it say which curves leave it. It is a corner, and so are the tip of a cone and a crease. | Patrikalakis and Maekawa, *Shape Interrogation*, 2002, section 5.8 |
| Which boundaries belong to one region, and is a point in a face? | A path across the face stays in one region from one crossing to the next. Where two crossings fall in one place, what is past them tells. | the Jordan curve theorem; a torus is crossed both ways |
| What is the nearest point of a spline face? | The one all code asks ([one evaluator](one-evaluator.md)): a part of the face is left out once a bound from its Bézier control points shows it has nothing nearer than the best point found. | Chen, Xu, Yong, Wang and Paul, *Graphical Models* 71, 2009 |
| What if two walls touch? | Things that stay within 0.000002 mm of each other over a stretch have one contact there and share no curve. Edges and surfaces use the same distance. | |
| What if the edges of two faces touch? | They share one corner, at the point where they are nearest: a little beside it they would meet again with no corner. A closed edge whose only corner is the touch gets a second one. Two boundaries of a face may meet only at a corner they share. | Hoffmann, chapter 2; OpenCASCADE's `BRepCheck_Face::IntersectWires` holds files to the same rule |
| What if a body touches itself along an edge or at a corner? | Each wedge of material gets its own copy. | Hoffmann, *Geometric and Solid Modeling*, 1989, chapter 2 |
| May a fillet's strip go past other faces? | It takes the place of the part of the boundary that its curves cut off, whatever faces that has, a hollow's too ([fillets and chamfers](tolerant-blends.md)). | |
| Whose is a hollow? | It belongs to the innermost shell round it, among the shells of its own body in the file. One line says where one point of a shell is. The whole shell is there when none of its faces runs through a face of the other shell, which the search for shared curves proves or refuses. | the Jordan-Brouwer theorem |
| What if the bodies of a file run into each other? | A tool joins the bodies it meets itself, whatever their order. The others stay as they are. | |
| Which way out is a face, and what does an edge cover? | Every kind of curve and surface goes through the statement the display uses too ([opening](open-every-body.md)). | ISO 10303-42 |

## Nothing found is dropped

A shared curve that ends inside a face, or crosses an edge where no corner was found, is refused. Before, it was left out, and a cut could come back as the uncut part.

Every result is then checked, whatever built it. A line through each part of a face near the other body crosses the two bodies and the result. More lines go where the tool is and not where the search found something: through the point of each face nearest the middle of every face of the other body that can meet it. A part of a face with no point to put a line through refuses. A closed boundary that is the right way out and does not run through itself has every place one body deep or none (the Jordan-Brouwer theorem), and along a line a Boolean of bodies is one of intervals. If the result disagrees anywhere on the line it is refused with `tolerant.check`. A line that slips through a joint of a loose body says nothing, so the next direction is tried. If no line tells, the result is refused as well.

A sum of volumes cannot do this. The volume inside a boundary is a sum over its faces, and a Boolean only deals the parts of the faces out again. So the sums agree for a cut that is lost, and for a pocket that sticks out through a fillet.

## Checked along lines

The tests in [`tolerant_parts.rs`](../../crates/catallax-features/tests/tolerant_parts.rs) check parts of lines inside a union, a difference and an intersection against the parts inside each solid. No other kernel, mesh or volume is needed. Ten of them fail on the version that was reviewed, one or more for each finding.

A wider scan placed pairs of bodies at random, with the same check of 160 lines for each Boolean. Its seeds were not used while the rules were written.

| Pairs | Placed | Results | Refused | Wrong |
| --- | ---: | ---: | ---: | ---: |
| A ball, rod or ring that touches a round wall, from inside or outside | 2,000 | 6,000 | 0 | 0 |
| Two rods of one radius that cross | 2,000 | 6,000 | 0 | 0 |
| Rods, cones, balls and rings on one axis, half of one radius | 2,000 | 6,000 | 6 | 0 |
| A hollow body inside a hollow body, and a third | 2,000 | 6,000 | 0 | 0 |
| Tools that end on a face, or stand out by 2, 5 or 10% | 2,000 | 6,000 | 0 | 0 |
| A lobed wall against a rod that meets it at many places or nearly | 2,000 | 6,000 | 0 | 0 |
| Any two of seven shapes anywhere | 2,000 | 6,000 | 0 | 0 |
| An imported part with a loose corner and any shape | 2,000 | 6,000 | 6 | 0 |

Half of the pairs stand at any angle, and one in six up to 100 m from the origin along each axis. Each took a union, a cut and an intersection. The 12 refused results are four placements: two faces too close to tell apart. The slowest pair took 6.8 s for its three results.

In 2,000 more placements a fillet or chamfer ran past a pocket. 1,773 were built, none was wrong, and 227 were refused with a reason. In another 2,000 the two bodies were 0.000001 to 0.1 mm apart. None of those 6,000 results was wrong, and 2,283 were refused, as [the limits](#what-is-left) say.

## Small tools, touching walls and chains, judged from outside

The lines above come from the same code that builds the result. Three more judges do not: OpenCASCADE reads the written STEP file raw, the application's own mesher draws the body, and points are tested against the formula of each shape (a point is in a block, a rod, a ball, a cone or a ring by its coordinates). OpenCASCADE's own Boolean is listed beside them and is not the judge, since it is wrong on some of these: its volume or its count of bodies differs on 23 results where none of the points disagrees with ours.

| Family | Results | Right | Refused | Notes |
| --- | ---: | ---: | ---: | --- |
| The review's examples and their neighbours, on exact values | 109 | 109 | 0 | a ball, cone, rod or ring of radius 0.05 to 5 mm on walls of radius 25 and 50 mm, cut and added |
| The same on parts OpenCASCADE wrote, one corner moved by 0.0017 mm | 57 | 42 | 14 | the 14 are a loose part against its own shifted copy, see [the limits](#what-is-left); one result is built and the judge cannot build its reference |
| Small tools on large walls: a block, rod, bore, cone, ball and ring as the wall, each tool on each, sizes 0.05, 0.15, 0.5, 1.5, 5, 15 and 50 mm against 50 mm, cut and added | 504 | 504 | 0 | |
| Touching: holes that touch each other, a wall, the part's bore or along the first hole's seam, rows of holes, a boss on a rim, a ball in a bore, a drill tip on a wall, a ring on a face, mirror images and rows whose bores touch | 228 | 212 | 16 | the 16 are rows of the loose part against its own copy; the same rows of a part with no loose corner are right |
| Chains of five to eight random steps on one part | 120 | 118 | 0 | two files are invalid in OpenCASCADE, and so are its own results for the same chains after its own STEP writer and reader: two arcs that touch at their common corner |

Right means all of: a valid body in OpenCASCADE's check, no open edge and no face left out in the mesh, the mesh's volume within 0.3% of the body's, and no point on the wrong side. 955,358 points were tested and none was wrong. The median step took 0.10 s, nine in ten under 0.31 s, the slowest 1.7 s.

On the version that was reviewed, 18 of the 82 results of the first family that were judged are wrong bodies and 4 are refused. In the second family 10 results have faces left out of the picture, 3 files are no valid solid in OpenCASCADE, and the same 14 are refused.

## The 422 public files

Each file took two cuts, a slot through the whole part, a boss, a mirrored copy, a row of three, and up to five fillets and five chamfers, at the default allowance of 20 million. Only fillets and chamfers that OpenCASCADE completes were tried. 386 files open with a tolerance, and 36 open exact and take the exact steps as before. The rows for fillets and chamfers are the count before [strips became sheets](tolerant-blends.md). That document's table starts from 761 fillets and not 776: its first run died on two exact parts, whose 23 steps gave no answer, and 15 of those are fillets built here and 8 are steps refused here.

| Step | Tried | Built | Refused | Files that take it | Built before the review |
| --- | ---: | ---: | ---: | ---: | ---: |
| Cut a pocket | 832 | 828 | 4 | 420 | 828 |
| Cut a slot through the part | 422 | 420 | 2 | 420 | 413 |
| Add a boss | 422 | 417 | 5 | 417 | 417 |
| Mirror | 422 | 418 | 4 | 418 | 416 |
| Row of three | 422 | 413 | 9 | 413 | 409 |
| Fillet | 1,092 | 776 | 316 | 311 | 766 |
| Chamfer | 1,014 | 654 | 360 | 269 | 649 |

**420 of the 422 files take a cut.** The other two run out of work: nir-071 opens exact and its exact cut costs too much, and tur-001 costs more than the allowance to cut and write.

No step that was built before the review is lost, and 28 more are built. Nine of the 28 used to run out of work or meet a curve that could not be followed, 4 more are rows of three, and 15 are fillets and chamfers whose strip was wrongly said to pass through the part or run off a face.

Results on tolerant parts were read by OpenCASCADE 8.0.1.1 and compared with its own result for the same step. All are valid there, and all but 40 have a volume within 1 part in 10,000. The 40 were looked at one by one:

- **28 fillets and chamfers** differ. 27 run along less of the outline than OpenCASCADE's. In each, the outline turns by 0.6 to 4.9 degrees at a corner. OpenCASCADE carries on over it, and this stops there. The last is a fillet on nir-247, where OpenCASCADE's own result is invalid.
- **7 cuts and slots on threads** (nir-029, tur-004, tur-005 and tur-006) differ because OpenCASCADE's result is wrong. It gets up to 480 of 1,500 points on the wrong side. This result had at most 3 such points. Four of them were tried again with 41 rays each, and the rays gave the same answer for the source and for this result.
- **4 mirrored threads** (tur-004, tur-005, tur-006 and tur-009). OpenCASCADE's integral gives different volumes for a thread and its mirror image. On tur-005, the one measured along lines as well, both copies are equal.
- **One boss** (nir-053). OpenCASCADE adds a seam that runs along an edge of the part, and reads faces that do not close. The mirror image of the same part, nir-052, reads well.

**After the search for shared curves was made complete**, every step was run again on the version that was reviewed and on this one, with one probe, and each result was read by OpenCASCADE and drawn by the mesher. The table above is the earlier count and is not redone. Sixteen steps that were right were refused then, because faces that keep within a touch over a strip or a band could not be told apart from faces that cross.

**With contacts taken by their distance as a whole**, every step was run once more on that version and on this one. Of 4,604 steps, 3,560 are right on both, 676 are refused on both, 265 are exact on both, and 32 are built on both with faces left out of the drawing. None that was right is refused or wrong now. 35 more are right: the sixteen, two rows of three (nir-219, nir-220), two slots (nir-173, nir-174), and 15 results that were built before and drawn with faces missing. All the steps tried by both take 7,650 s where they took 8,640 s.

Random pairs of a body and its own copy, 0 to 0.01 mm apart, were run on both versions: 1,316 with one wall of the copy near a wall of the body, and 656 of whole bodies. 291 pairs are right that were not before. Nine that were right are refused, all at 0.000001 to 0.000002 mm, which is the size of a touch itself: the part of a face between the two is too thin to place. About half of all pairs are refused on this version too, most of them from 0.000002 to 0.0001 mm.

One slot on a thread (nir-029) is built where it was refused. Its volume is 27% under OpenCASCADE's, whose own result is larger than the part before the cut. Of 2,500 points, 2,495 agree with the part and the tool, one was on a face, and four are in this result and not in the source by OpenCASCADE's point test. Lines through three of the four put them in the source as well. For the fourth 14 of 24 lines do.

Four or five files run out of memory at the 5 GB the probe allows, in exact steps, on both versions.

Volumes are taken body by body. OpenCASCADE measures a shape about one centre, and a boundary with a gap measures more the farther that centre is.

The files come from 13 projects. In 12 of them at least one file takes all seven steps. The thirteenth has one file, lou-001, 34 bodies that run into each other. It takes everything except the row of three, which runs out of work.

The two blocks with a loose corner take every step and agree.

## Work

A result is written as STEP and read from those bytes. The writer hands the reader the ranges, points and u/v values it has just written, so the reader does not place each edge on its curve again. The median step takes 0.5 million units and 0.14 s, and nine in ten take under 3.5 million and 2.9 s. These times were taken with the station busy.

The complete search costs more again. On 254 of the public files, run on both versions on one machine that was busy both times, the 2,179 steps both build take 6,003 s where they took 5,063 s, and the median step 0.37 s where it took 0.29 s. Steps that took under 0.1 s are the most changed: their median is 0.027 s where it was 0.019 s, and one in ten takes over 0.11 s. The tests in `tolerant_parts.rs` take 70 to 95 s where they took 50 s; two of them, on spline walls, take 30 to 45 s and 20 to 29 s where they took 11 s and 6 s.

The new rules and checks cost time on small parts. Run side by side with the earlier version on 47 files, the median step takes 0.21 s where it took 0.12 s, and all the steps together take the same time. On 19 files the median hole takes 0.13 s where it took 0.02 s, all holes together 325 s where they took 200 s, and the slowest 4.1 s where it took 12.4 s.

## The written file is judged, and faces are written closed

Two rounds of review found results that this kernel read as right and OpenCASCADE read as another shape. Two causes:

- **Faces on closed surfaces had no seam.** A face that goes round a cylinder, ball, ring, turned face or closed spline, or holds a pole, is now cut open along a line of constant parameter before it is written, so its boundaries close in the surface's own parameters and one goes round the face. A spline ball with a rod cut out was written as 33 mm3 inside out. It is now 523564.1 against OpenCASCADE's 523567.3, valid, with 0 of 960 points wrong.
- **One contact was read three ways.** A bore that breaks through a wall by 0.000001 mm got two corners from the edge search and no curve from the surface search. One depth now decides both: what the two bodies are known to, and no less than 0.00000005 mm.

Every Boolean's result, and every pattern as a whole, is then written, opened from the bytes as any result is, and judged against its bodies (`tolerant.gate`, rules in RECIPE.md 4.18.3). A step is judged on the faces it made: a face written exactly as its input's face is written is not read again.

On the review's 976 cases, judged by OpenCASCADE on the written file and by 960 points each:

| | Right | Refused | Flagged |
|---|---:|---:|---:|
| Before | 608 | 111 | 257 |
| After, as shipped | 793 | 157 | 26 |
| With seams as [another reader takes them](#a-seam-as-another-reader-takes-it) | 853 | 97 | 26 |
| With no seam at a ball's pole, the second view on every face that goes round, and no boundary that meets itself again beside a corner | 855 | 98 | 23 |

Of the 26, 10 are turned parts that OpenCASCADE reads differently as they come, 9 are spline balls where our own line reader disagrees with itself or reads too few lines, 2 are domes drawn with a face left out, 2 are dents where the reference has the same point, and 3 are open: two domes that OpenCASCADE calls invalid, and one chain of seven steps that it reads 20 mm3 short of 30814 with a valid file.

The judgement refuses 10 results on these cases that OpenCASCADE reads as right: 4 faces in two parts, 3 pairs of boundaries that touch away from a shared corner, and 3 edges that end up to 1 mm from their corner.

On the 4,600 cuts, slots, bosses, mirrors and patterns of the 422 public files, with the judgement and before the [strips](tolerant-blends.md) came in, against the code before:

| Change | Steps |
|---|---:|
| right, still right | 3,553 |
| drawn with a face missing or with a volume that differed, now right | 32 |
| right, now out of work | 26 |
| right, now refused: no seam line clear of the boundaries | 1 |
| right, now a volume OpenCASCADE measures 0.012 to 0.30 percent short | 15 |

With the strips, 4,112 of the 4,600 steps are right, 20 that were right run out of work, and no rule of the judgement refuses a step that was right. Fillets and chamfers are judged too: of 2,083 the judgement refuses one, which was drawn with a face left out.

The steps out of work are patterns whose copies touch over whole faces, where the judgement places thousands of lines, and steps on parts that used half or more of a step's work before. A step's work rises by 20 percent at the median and 27 percent at the ninetieth percentile from the judgement alone.

The 15 are on five turned files. They are not another shape: OpenCASCADE's own volume of one such file moves by 0.2 to 13 percent with its precision setting, on the old files as on the new, and at each of 25 points where its solid classifier put the old and the new file on different sides, nine lines counted through the faces gave the same answer in both.

With the seam cut turned off, OpenCASCADE reads 20 of the 976 cases wrong that it reads right with it, and 12 right that it reads wrong with it. The 12 are the first item below.

## A seam as another reader takes it

A third review found steps as plain as a ball-shaped boss on the edge of a block written so that OpenCASCADE read another solid, down to a negative volume, called it valid, and the judgement passed it. The solid was right. The file's listing of a ball face's seam was not what that reader needs.

**Cause.** A seam is one edge used twice by its face, with two curves in the surface's parameters. A file does not say which curve is for which use. OpenCASCADE's reader decides it in two steps (`StepToTopoDS_TranslateEdgeLoop`, `ShapeAnalysis_Curve::SelectForwardSeam`):

- It tells the two curves apart by the direction of the first and by where the two start. It asks whether the first part of the direction is above or below nothing before it looks at the second. Seam lines were written with directions like (-9.3e-15, 1.0), which sent it down the wrong branch, where the choice falls to the order of the two in the file.
- It sets the two curves again at each use of the seam, one way round at a use that goes the seam's way and the other way round at one that goes against it. What the use listed last sets is what stands. Its repair then puts each curve of a boundary after the one before it, and does nothing at a pole.

So whether a face reads right depends on where the file starts to list its boundary. OpenCASCADE's own files have the fault: its union of a block of 20 x 20 x 10 and a ball, written and read by itself.

| Ball | Made | Written and read | By formula |
|---|---:|---:|---:|
| r2 at (10, 0, 11) | 4030.8923 | 3997.3820, valid | 4030.892 |
| r3 at (10, 0, 10) | 4084.8230 | 3971.7257, valid | 4084.823 |
| r4 at (0, 0, 10) | 4234.5723 | 3966.4897, valid | 4234.572 |
| r3 at (10, 10, 10.5), on a face | 4070.5549 | 4070.5549 | |

**What is written now.** A line along one parameter is written exactly along it. A seam's second curve is its first moved by one turn and nothing else. A boundary is traced in the parameters from a corner that is not a pole, and an edge that comes back from a pole goes exactly one turn on. Each boundary is then listed from the use that puts every seam's two uses in the order the reader needs.

That order was measured with OpenCASCADE 8.0.1.1, each boundary listed from every one of its uses in turn and the seam's two curves in both orders, read without that reader's repair, as the STEP regressions read a file, and with it:

| Face | Read without repair | Read with repair |
|---|---|---|
| cylinder, cone and ring, faces of both senses (7 boundaries) | valid only where the use that goes the seam's way is listed last, counting a face that looks against its surface. On two of the seven, not from every start of the list | valid for every listing |
| turned face with one seam (6 boundaries) | invalid for every listing: the opened parts are | valid only where the use against the seam is listed last |
| closed spline face with one seam (83 written files, listed again as a cylinder is) | valid in 32, where none was before | valid in 82 as before, but one of them, a ball whose seam ends at its pole, read as another part |

The order of the seam's two curves in the file changes nothing. The first row is what the reader's source says: the two curves are set rightly at the use that goes the seam's way and the other way round at the other, the last use stands, and the repair (`ShapeFix_Wire::FixSeam`) asks the same question again and swaps a pair that is the wrong way round. So on a cylinder, a cone, a ball or a ring the use that goes the seam's way is listed last. An earlier state of this change listed the other use last everywhere, and a drilled hole that the STEP regressions read without repair came back invalid.

The two lower rows had a second cause. That reader adds the edge of no length that a face has at a pole only between two uses that follow each other in the list, and not from the last to the first. So where a seam ends at a pole, the use listed last has to start at the pole. The seam starts there for a face that looks the way its surface does, and ends there for one that looks against it. Written so, turned faces and spline faces follow the same rule as a cylinder, with a pole or without one. Of 1,146 opened solids 982 read valid without repair; the writer that this one replaced gave 569.

**A ball keeps its poles off its face where it can.** The wrong files above all had a ball's face with a seam that ended at a pole. Read from such a file, half of a ball that was written over 3.873 to 7.014 in the angle came back over -1.571 to 3.873: the reader moved the line at 7.014, which lies outside the surface's own turn, to 0.731, put the next curve after it, and left the line at 3.873, since nothing joins two curves across a pole. A ball has no axis of its own, so its poles need not be on a face at all:

- A ball's face is written on the ball with its poles where the face is not, 17 degrees or more from its edges, and its first line opposite the middle of the face. It then has no seam and no pole, and lies inside the surface's own turn. A cap smaller than half a ball is one plain face.
- A face that leaves no two opposite points free that far from its edges is written with one seam, from a pole on it to a corner that it has. The poles are put on the axis of a circle that bounds the face, on the ball's own axis, or on the middle of a boundary, in that order and so that one of the two is off the face where that can be. The seam is listed from its pole on, which is what the reader needs there (above), so the ball bosses that read wrong before read right with no repair, and a body that is saved, opened and saved again keeps its faces and edges.
- Only a face that no such line opens is cut in three, along lines a third of a turn apart. Each part lies inside half the ball and has no seam. Two parts would not do: one of them holds half the ball or more.
- A face whose one boundary has to come to both poles reads valid only with that reader's repair: without it the reader adds the edge of no length at neither pole. Its volume is right either way.
- Opened again, the parts of one ball are one face with the names of all of them: an edge with one ball on both hands, looking one way, bounds nothing. So is a ball's face that another program wrote in halves or with a seam.

With the poles only 3 degrees from an edge, five results of the ball set read a little off in OpenCASCADE (1 to 9 of 960 points, a volume of 4431.50 for 4432.04), which is why the limit is 17 degrees: the limit this kernel already kept between a ball's poles and a face's edges.

The tip of a cone and the end of a turned curve on its axis are where their surfaces have them. Such a face keeps one seam to the pole. Written as two faces with a corner at the tip, this kernel's own reader measured a drilled hole of 6.91 mm3 as 18.65. Two things are done for these faces: the seam is the line that crosses the fewest boundaries, and the surface is written turned about its axis so that the seam is its own first line. A turned dome whose own seam met a notch 0.001 mm below the pole read as another shape in OpenCASCADE for 8 of its 10 listings. Its face is now cut along a line clear of the notch.

**What the judgement adds.**

- A seam whose curves or listing that reader would take the other way round is refused.
- A face that goes round a cylinder, cone, ball, ring, turned or drawn surface is read a second time from the file's own curves in the parameters. Each curve is first put on the turn of the one before it, as that reader's repair puts it, and nothing is moved after a pole. Then each boundary goes on unbroken, a face with a seam lies within one turn between the seam's two copies, none crosses, the face is on their left, and a point on either hand of every curve is inside by the curves where it is inside by the edges. The point is put beside the curve's own reading, on an outline of 96 readings to a curve: put beside the chord between two of 12, it was on the wrong side of the curve at the end of a slot 0.7 mm wide, and 8 right results were refused. A face with no seam that winds up a cylinder over a little more than a turn in all was refused too, and is not now. The point also stays within a thirty-second of a turn of its curve: beside a 755 mm edge of a round of radius 0.5 mm a quarter of the span between two readings is many turns away, and 9 right steps on four large public parts were refused. And a line in the parameters is read at the values inside its closed curve's own turn: on the corner piece of a round, a surface turned from an arc, an edge that starts where its circle does was read a turn of the circle on, where that surface has no turn, and 2 right fillets were refused.
- Two boundaries of a face that leave one corner nearly along one line may not come together again beside it. OpenCASCADE's check of a boundary (`BRepCheck_Wire::SelfIntersect`, read in its source and run on the files) takes two curves to lie on each other within 1e-10 in the parameters. It accepts such a stretch only where it starts at the corner, within 1.1 times the corner's tolerance. It accepts a place where they cross where both run straight from the corner to it, within twice an edge's tolerance. Two lines or conics it works out in closed form and reports the stretch, other curves it reports as a place. Five results passed here with every point right while that check called the file invalid. In one, two bores touch with their circles 1e-9 mm into each other, and the circles cross 0.00004 mm either side of the one corner written for them. In four, a ball meets two bores that touch, and the two fitted curves on the ball touch to the fourth order: they lie on each other for 0.05 mm, part by what the fit leaves, and lie on each other again. Nothing this kernel states of an edge tells such curves apart, so the rule reads the file's numbers as that check does: the edges on a plane, the curves in the parameters on a surface that goes round.
- Lines go through every face the step made, every face of the two bodies that the result does not keep, and one face of every shell.
- Every file given out is judged. A body that is nothing but judged or opened bodies, each moved and set beside the others, is judged by its motion and its numbers: every corner and three places of every edge of each body, moved, are in the file, with a face there that looks the same way, and a line goes through every shell. A mirror or a pattern of a large part was read face by face before, and nine on the public files ran out of work.

**Measured**, by OpenCASCADE 8.0.1.1 on the written file and by 960 points each:

| Set | Cases | Right before | Wrong and passed before | Right now | Wrong and passed now |
|---|---:|---:|---:|---:|---:|
| balls on a block's edge, corner and face, and tools on a ball | 196 | 166 | 24 | 194 | 0 |
| the review's 66 smallest cases | 66 | 50 | 16 | 64 | 0 |
| the review's 240 everyday cuts and bosses | 240 | 237 | 3 | 239 | 0 |
| the review's 7 files moved, mirrored, copied and drilled | 35 | 0 of the 15 on the first three parts above | | 35 | 0 |

Two of the ball cases are refused by the Boolean, as before, and no file of the set has a seam on a ball. The two smallest cases not counted right are one hollow spline ball, with OpenCASCADE's volume to 15 digits and one of 960 points on the other side. The one everyday case not counted right has one point of 960 that OpenCASCADE's classifier calls inside, in the air 0.49 mm above a dent: six points 0.001 mm from it on every side are outside, the file is valid with and without repair, and its volume agrees to 8 digits.

On the 976 cases of the earlier reviews 855 are right, 98 refused and 23 flagged: against the code before the reviews' fixes, 62 more are right. Against the 853 of the state before the balls were written without seams, two more are right and none is lost. The 23 flagged are 9 spline balls and 2 dents where the points disagree by one or none, and 12 turned parts whose reference is broken. No result passes that OpenCASCADE calls invalid with its points right: the two domes, the chain with two bores that touch and the four balls at the end of a line of touch are refused now. Those five steps give a right body. They are refused for the file, which that reader's check does not accept and this kernel cannot write otherwise yet ([what is left](#what-is-left)).

The wall pairs at 0 to 0.01 mm give 497 right of 1,320, against 495, and 61 of a wrong kind, against 62. Fifty-two of the 61 are thin rings whose drawn mesh has 7 % less volume than the body, which OpenCASCADE reads valid and at the right volume.

The review's table of moved files took OpenCASCADE's reading of its own file as the right volume for the first three parts above. By the formulas the 15 results it flags are right now, and "4023.04 for 3989.53 after a drill far from the boss" was right before: it is 4030.89 less the drill.

## What the second review found

An independent review of the whole change found no wrong cut, hole or join in 2,700 steps, and four faults beside them. Each was a fault of a class, and each fix is the rule for the class.

| Fault | Root cause | Class | Rule now | Test on a sibling |
|---|---|---|---|---|
| A round or a bevel on an edge written in pieces left the part as it was, or rounded one arc of a rim, and reported success. | The step named its edges by the address of their curve and the place of their middle, and then rewrote the edges: joining two pieces keeps the first piece's curve over both stretches. | An identity that does not survive a rewrite. | Pieces are joined before any edge is chosen. A chosen edge is found again by the points of its curve. An edge that no lump has refuses, and the result is asked for every chosen edge at three places. | The block's top edge in pieces of 4.8 and 11.2 mm, and its bore rim in arcs of 100, 50 and 210 degrees, loose and exact, against the formula of the rounded block along 400 lines each. |
| The judgement passed a body that had lost a ball hollow, a ring hollow or a whole ball. | A face was read at a point beside one of its edges. A whole ball or ring has no edge but its seams, so it had no point, and a face or a shell without a point was passed over. | A missing reading taken for a pass. | A face that only seams cut is read at points inside it by its parameters. A shell that no line reads refuses, and so does a face the step made or lost that has a point and no telling line. | A ball hollow, a ring hollow and a second lump far from the tool: the cut that lost each is refused, and so is the body that has each as a cut of the part without. |
| A thin tube with its inner rim in two arcs refused every step. | Which way a file's loops run was read from areas by 12 chords an edge, so a rim in two arcs measured larger than the same rim in one, by more than the tube's wall. | A sum or a comparison of areas that depends on how a boundary is cut into edges. | Each edge gives its share of the area by its own curve: a line and a conic in closed form, a spline by Gauss's rule between its knots. The loop round the outside of a written face is found the same way. | Tubes of 10 / 9.9, 30 / 29.5 and 10 / 9 mm with the inner rim in 1, 2, 3 and 4 arcs: a cut, a join and a hole against the formula along lines, and a mirror image. |
| A bevel with its two distances given both ways round was built for one order of the references. | An edge already chosen was skipped without a look at which face took the first distance. | An answer that depends on the order of a list. | The second reference refuses with `chamfer.conflicting-distances`, as the exact builders do. | Both orders, on the loose and on the exact block. |

The same review read the code for what else could give a wrong answer. Each of these is fixed where the answer is made, and has a test of its own:

- **Pairs that pass for parallel** were measured at their surfaces' origins, which can be far from where the faces meet. A wall tilted by 5e-8 from a rod's axis is 0.00005 mm nearer it a metre on, 25 times the distance at which two surfaces touch. The offset is taken where the place is, for a plane beside a cylinder, two cylinders, and every pair read as profiles about one axis.
- **A plane through a cone's tip** was a touch or two lines by its angle alone. A wall drawn tangent to a cone, its normal off by 1e-10, gave two lines 0.0005 mm apart for a depth of 0.000000002 mm. It is now held to the rule of every pair that can touch, read at the far end of the place.
- **Whether a stretch of an edge is clear of a face** was decided by a length taken from the curve's speed at three points, with a tenth more. A curve of degree five can run faster in between: one that dips 0.05 mm under a wall between two readings was passed as clear. The length is now bounded from above, by the hull of the curve's derivative, or of its controls for a spline with weights.
- **The written sheet of a face** was accepted where each use was smooth in itself, though one use ended a whole turn from where the next began.
- **A mitre given up half way** left the edges it had marked as lying on the body's faces, whose numbers the next edges took.
- **Where a body touches itself after a round** was copied from the body before.
- **The second construction's refusal** of a round or bevel on an opened exact part was thrown away, also where it had run out of work, so the step was reported as impossible by the exact builders alone.
- **An import that no step changed** gave no bodies and no edge names where its file opened numerical, and no face name for a ball the opening had joined from its parts.
- **Loops that grow with the square of a part** ran outside the work limit: every place of a moved copy against every corner and face of its file, every pair of stretches of a face's outline, and every chord of a face's boundary for every point asked of the face.

**The trade-offs.**

- **More is refused by the judgement, on purpose.** A result with a shell or a new face that no line could read was passed before. On the 976 review cases, the 1,320 wall pairs and the 422 public files, no result that was right is refused by this.
- **Work is higher for the same result.** Reading where a point is on a face was not charged, and now is, at 256 chords to a unit. On the review cases the work of a step is 1.6 % higher in all (half of them by less than 1.9 %, one by 31 %). On the steps of the 422 public files that were right before and after it is 5.0 % higher: 11 % on fillets, 10 % on chamfers, 6 % on slots through the part, 2 % on cuts and rows, 1.3 % on bosses and mirrors. Fillets rise most because they read faces most: they took up to ten times the run time of a cut for one unit of work. A step that stood within that of the limit of 20 million units runs out now: ten of the 4,124 right steps on the 422 public files, which stood at 91 to 99.5 % of the limit (aut-001 cut0, gas-003 pattern, nir-008 fillet and chamfer, the patterns of nir-012, nir-017, nir-018 and nir-160, and the slots of nir-215 and nir-216). Two real savings went in against this and did not bring those ten back: the judgement makes its tables of the written body once where it made them three times, and a place of a moved copy is looked up among the file's edges where every edge of every face near it was searched. None of the ten is lost to a rule: each still builds with more allowance.

**Measured** with OpenCASCADE 8.0.1.1, as before:

| Set | Before the review's fixes | Now |
|---|---|---|
| 976 review cases | 855 right, 98 refused, 23 flagged | the same, case by case |
| wall pairs at 0 to 0.01 mm, 1,320 | 497 right, 61 flagged | 499 right, 61 flagged: two tools that opened as "not closed" open now, since their loops are told by their areas; none lost |
| 7 files moved, mirrored, copied, drilled (35 rows) | 35 valid | 35 valid |
| 422 public files, 4,626 steps | 4,124 right | 4,114 right: 10 out of work as above, none lost to the judgement |

The sets and the pairs were run one commit before the two savings and the merge of main at batch 966, none of which changes an answer. The moved table and the 422 public files were run at the last state.

Each new test was also run against the code before the fixes, where all of them fail: the edge in pieces comes back with the wrong shape in all eight cases, the body that lost its hollow passes, every step on the tubes with two and three arcs refuses, one edge takes two bevels, a touch on a wall that is gone is still listed, and the cone's tip is not in the IGES file.


## What the second check found

A second check of the fixes above found no wrong shape, and three places where a fix had stopped short of its class. Each is put right at its cause, with a test on siblings that fails on the code before.

**An edge is its curve, its stretch and its two faces.** The first fix found a chosen edge again by the points of its curve. Those are not one edge: a second lump that stands along the chosen edge, a plug on a bore's rim or a block along a top edge, has an edge on the same points, and that edge was rounded too and the step then refused. A chosen edge is now the one on that curve, over that stretch, between the same two faces, each face being its surface and the side of it the body is on. No two edges of a valid body share all of that, since the material behind them would be the same wedge twice. The two faces are compared by their surfaces, not by where the surface is stored, so a face that a join keeps under another copy of its surface is still found.

**A boundary's area is summed from its curves, in every place.** The loop areas were made exact where a file is read and where a face's outer boundary is chosen. A third place summed chords: the reading of a written face in the parameters of its surface, which asks whether the face is on the left of its boundaries. A thin ring on a ball was refused there whenever its rims were cut differently, and with it every mirror and row of a thin tube that ends on a ball. Each curve that the file writes in the parameters now gives what it sweeps itself: a line in closed form, a spline by Gauss's rule between its knots, which is exact for the polynomial that the integrand is. The rule is one function, the one the areas in space use.

Two more sums of the same class were found on the way and put right with it. In a plane, the sum left out the straight way across a corner where two edges end a little apart; about a plane's origin twenty metres away, a corner loose by a hundredth of a millimetre cost a hundred times what a thin strip holds. And the kernel's own reading of an edge's path in the parameters of a curved surface, which picks the boundary that goes round a face, summed chords too. On a plane that reading now takes the area from the edges' curves. On a curved surface the path has no form to sum, so the readings already taken are summed by Romberg's rule from four even steps, which leaves less than a thousand-millionth of the area round a whole circle where the chords left a two-thousandth. That is not exact, and it is the one place where it cannot be: a face would have to be thinner than a thousand-millionth of its size for the rest to decide.

**A run of edges has one bevel.** A reference with two distances named which face takes the first, and an edge that was not named took its side from the named edge it goes on from. Where the run came to an edge that another reference had named the other way round, it went by without looking, so the same three references gave two shapes in their two orders. A run now asks every chosen edge it comes to for the same side, and refuses with `chamfer.conflicting-distances` in either order. The same rule settles a closed rim, which stays two edges after joining.

**A bevel's wedge takes its distances as the strip does.** Found while reproducing the stadium the check lists as seen: the wedge that a bevel may change took its two distances in the order the edge's faces are stored in, and the strip in the order the reference names them. With the stored order the other way round, a bevel of two distances was built right and then refused. Both take the named order now. No wrong shape could pass this way, only a right one be refused.

**Smaller.** A point that picks an edge at the place where the file cuts it in two picks the edge on a part that opens exact too, where the exact builder sees two edges: the step goes on within a tolerance, which joins before it chooses. A row of an edge proof says which body of an opened file its edge is in. The test of touches after a round must build in both of its cases. The crate has one box tree.

Measured with OpenCASCADE 8.0.1.1 on a shared Linux machine, against the state before these changes:

| Set | Before | Now |
|---|---|---|
| 976 review cases | 855 right, 98 refused, 23 flagged | the same, case by case |
| wall pairs at 0 to 0.01 mm, 1,320 | 499 right | 500 right: one tool that was refused with "no boundary of a face goes round it" builds, since a boundary's area in a plane is its curves' own; none lost |
| 7 files moved, mirrored, copied, drilled (35 rows) | 35 valid | 35 valid |
| 422 public files, 4,626 steps | 4,114 right, 151 refused | the same step by step, each refusal with the words it had; work the same to a part in 100,000 |

The public files hold none of the inputs that these changes are for, so they show only that nothing else moved. The inputs are in the tests: a lump along a chosen edge, a thin ring on a ball mirrored, a run between two references in both orders and both ways round, a stadium bevelled both ways round, a point at a cut of an edge. Each of these five fails on the code before.


## Reading a face made cheaper

Charging the reading of faces cost ten right steps on the public files, all within a few percent of the work limit. The charge was right and stays as it is. What it showed is that the reading itself was wasteful: a profile of those steps found 650 to 2,100 chords read for every path across a face, and up to 12,000 for the distance of one point from a boundary. One pattern alone sent 585,000 paths over 561 million chords.

**Root cause.** A path in the parameters of a face was held against every chord of every edge of the face, and so was a point, although a path can only be crossed by what its line comes near and a point is only near a few edges.

**Method.** The chords of an edge are kept in boxes of eight.

- A path reads the stretches whose box its line comes near. A stretch farther to one side of the line than eight times what its chords may be off cannot cross the path. The only other thing a stretch gives a path is a doubt, how clearly the path is told beside it, and from that far it would say the path is told at least eight times over. Every reader of a path takes four times for as good as any, so leaving the stretch out changes no answer. This is an argument about the code, and it is tested: 200 paths on every face of a drilled disc, with and without the curves' own refinement, give the same crossings to the last digit and the same clearness below four, read near and read whole, from less than half the chords.
- The distance of a point from the chords skips a box that is farther off than the nearest chord so far, which cannot change the least.
- A point on a face is held against the boxes of the face's edges, and the edges are read from the nearest box on until the next box alone is farther than the edges that count. The edges kept are the ones kept before, in the order they had.

**What it replaces.** Three loops over all chords. Not the charge: a chord or a box read costs what it did, 256 to a unit.

**Proof beyond the ten steps.** On the 422 public files every one of the 4,114 right steps is right as before, each of the 140 steps refused before is refused (five that run out of work run out at another place), and 11 steps that ran out of work are right: the ten that the charge had cost, and aut-001 cut1, which never built. That is 4,125 right of 4,626, one more than before reading was charged. The work of the right steps is 4.1 % lower: 8.1 % on fillets, 7.4 % on chamfers, 5.5 % on slots, 2.2 % on cuts, and 1.1 to 1.7 % on mirrors, rows and bosses. Against the state before reading was charged it is 0.7 % higher, where the charge had made it 5.0 % higher.

The 976 review cases and the 1,320 wall pairs are the same case by case, the review cases with 1.4 % less work, and the moved table is 35 of 35.

| Step regained | Work, of 20 million |
|---|---|
| aut-001 cut0 | 19,510,279 |
| aut-001 cut1 | 19,978,954 |
| gas-003 pattern | 19,943,315 |
| nir-008 fillet | 19,946,395 |
| nir-008 chamfer | 19,881,580 |
| nir-012 pattern | 18,398,307 |
| nir-017 pattern | 19,714,479 |
| nir-018 pattern | 19,506,731 |
| nir-160 pattern | 19,800,430 |
| nir-215 slot | 19,670,208 |
| nir-216 slot | 19,774,091 |

They stand where they stood before the charge, within a few percent of the limit, so they are regained and not safe: any work added to such a step can lose it again.


## An exact body handed to a step

A step within a tolerance may start from a body that is exact: a part that the exact import took, or the result of exact steps. The body is handed over edge by edge. An edge that is no line or conic but the meeting of two surfaces has to be found again as a curve on both. One cut on one public part showed that this could refuse ("a tool edge runs against its surfaces"), where the same cut from the opened file worked. A review of the first repair then showed that the same reading could also give a wrong body with nothing said.

**What was wrong.** The curve was looked for inside a box, and what was found of it ended at the box. The box was a guess from loose points: the vertices read so far, one point of each edge's curve, grown by its own size and a millimetre. Three faults came from that one guess.

- An edge between two vertices was taken from whatever piece of the curve passed both. A piece cut off at the box can pass both by the wrong side of the loop, and the edge was then read as the arc it is not. The body still counts as closed, since that is a count of faces at edges. Whether it happened depended on things that have nothing to do with the edge, such as the length of a rod whose ends the loop never reaches.
- An edge from a corner back to the same corner, as each lobe of a figure of eight, was followed whole and then refused, because a curve that ends at a corner is not "closed".
- A loop wider than the box grown three times was refused, so the same body was read at one size and refused at another.

Apart from these, an edge whose curve happened to run against the edge's own direction was refused; that was the first report.

**How an edge is read now.** By what it is. An edge where two surfaces meet runs the way the cross product of their normals points, or against it, from its start vertex to its end vertex. A pair of surfaces with a line or a conic between them gives that curve whole, and the ends say where on it the edge lies. Any other edge is walked: from its start vertex, the way it runs, until the walk comes to its end vertex. With one vertex or none it is walked all the way round to where it started. A vertex where the two surfaces have one normal, or where one of them ends, gives no direction to leave it in; such an edge is walked from its other end, or from a point of its own both ways to its two ends. There is no box and no count of tries. The length of a step comes from how tightly the two surfaces bend where the edge starts and how far apart the edge's own points are, and the closeness of the fitted curve from the box of the walked curve itself. An edge that does not come to its end is refused in words.

**One walk.** Rounds followed the edge between a strip and the face beside it with a walk of their own: from one end to the other, with its own steps and without the checks for a second branch close by or a corner of the curve. It is the same task, and it now uses the same walk. The rounds give the two ends and a point between, which says which way the curve leaves the first end and how long the way may be. The 875 tests of the opened parts, the rounds and the import pass with it as without it.

**Class.** Every exact body that reaches a step within a tolerance: a tool of a recipe, an exact import, the result of exact steps.

**Proof.** The tests build exact bodies and hold what a step reads against a formula along 400 lines each:

| Bodies | Cases | The code before | Now |
|---|---|---|---|
| The common part of two rods with its top cut off, so that the loop is one edge between two vertices: two sizes, four rod lengths, three cut heights, both orders | 48 | 34 wrong, with nothing said; 14 right | all right |
| A rod that touches a ball from inside, joined and common part: three sizes, three rods, both orders | 36 | all refused | all right |
| The common part of two rods at seven sizes from a tenth to forty times, both orders | 14 | 6 refused: twice, four times and forty times the size | all right |
| Rods across each other with radii that differ by much and by little, a rod in a ball a hair inside and outside the touching place, a rod through a ring: joined, cut, common part | 18 | the same | each right or not built by the exact steps |
| The cut body as a tool on an opened part, joined and taken out, at six places | 12 | all refused at the join or cut | all right |
| Two rods across each other, a rod through a ball off its middle and through its side, a ball on a rod | 10 | all right | all right |
| A rod leaning through a rod by the angle of a three, four, five triangle, through its axis and beside it, at the origin and far from it: joined, cut, common part | 12 | not run | all right |

The exact import gives 137 exact bodies from the 422 public files. Before the first repair 133 were handed over and four refused (aet-002, aet-004, aet-005, aet-006). Now all 137 are handed over, and each is the body that the opened file gives along 300 lines. That the other 133 were read right before says something about these files and nothing about the old method: vertices do not protect an arc, as the first row of the table shows.

## Opening a plate drawn from one spline face

A tool opened from a file stopped being read: a plate that OpenCASCADE draws from one dented spline face, used to cut or to join. The opening spent the whole allowance of the operation and still handed back a body, so nothing was left to read it with. It began with the change that sent every pair of spline patches of a solid to the search for the curves the two share.

**What was wrong.** Three things, each of its own.

- The proof that two patches do not meet read a patch as one net of controls and gave up on a patch of more than one knot span. The plate's two faces are 21 spans by 21 each, five millimetres apart, and nothing was proved of them.
- The search for shared curves does not certify a meeting along a patch border and refuses it. Where the border has several spans it has no end of its own before it does. A wall of the plate and the face it is drawn from share a whole border; the search ran out in a cell on that border after nine splits, at any allowance.
- The check of a solid's faces is work an opening can do without, and may spend all the opening has left. Every other costly proof in it had a cap of its own. This one had none.

**What is done.** A patch of several spans is proved apart span by span, halved between its spans first. Two patches written with one border curve are refused at once, with the search's own refusal. A pair of patches in the check of a solid's faces has the cap an edge has there, a twentieth of the operation's target, and what an undecided pair spent goes back.

| Opening the plate of 24 by 24 controls | Work units | Time |
|---|---|---|
| Before patches were searched | 3,238,801 | 0.78 s |
| After, at any allowance | all of it (2,000 million given) | 20 s |
| Now | 3,238,801 | 0.72 s |

The 36 cases with such a plate as tool or as part are as they were before: 27 right, 7 refused and 2 flagged, the same cases. On the code before, the 24 cases with the plate as tool stopped with no work left.

**What is left.** The search itself still has no end of its own on a border of several spans that two patches share without being written with one curve, as where one of them has the border in another degree. Such a pair now stops at its cap in the check of a solid's faces, and the opening goes on. Outside that check nothing bounds the search but the operation's allowance, as before.

## An edge on a seam, beside a pole

A hollow that a spline ball leaves in a block stopped being built: "an edge does not follow its face closely enough", at a point on the ball's seam near its equator. The ball is one spline face, closed round its seam and collapsed to a point at each pole, as OpenCASCADE writes a ball when asked for splines.

**What was wrong.** Where a body is written, each edge is followed in the parameters of its faces. On a closed face a point of the seam has two names, an angle of nothing and a whole turn, and the follower keeps the name of the point before by moving a foot whole turns towards it. On a spline patch it did so only if that brought the foot within a billionth of a turn of the border, and otherwise let the foot keep its own name. A foot is not known that closely. Beside a pole the angle moves the point by nothing: at the end of the ball's seam edge it changes the place by 1e-14 mm, and the foot's angle came out 6.5e-9 past the seam, where the slack was 6.28e-9. The path then had one end named nothing and the other a whole turn, the curve between the two ran half-way round the ball, 14 mm off, and no halving cures that. The place reported, near the equator, is only where the halving stopped. Every foot of the edge was on the seam to 1e-14 mm; the path did not step onto the back of the face. The nearest-point search has returned such angles since it takes Newton steps; before, they happened to stay inside the slack.

**What is done.** Two values of a parameter name one place where they move the point by less than the path is held to the face, a thousandth of a micron: on a seam, at the start of a path on one, and where a whole turn brings a foot past a border. Where turns are counted round a pole a path can be finer than that in space, and there only what the point's own digits leave of the angle is taken for nothing.

**Proof.** The test builds the hollow of a spline ball in a block, alone and with a ball, a rod or a ring joined inside it or a boss far from it, and holds each against its formula along 400 lines. All five are refused on the code before, with the reported words to the digit.

## What is left

- **Some written faces read valid only with OpenCASCADE's repair.** Among 200 balls cut by a flat whose rim passes through a pole or beside it, 15 are such, all on spline surfaces: a rim that goes by a pole within about 0.1 mm, a rim of one edge from the pole round to it, and a seam of two uses beside a rim. With the repair all are valid and have the right volume.
- **An elliptic wall is written as a rational spline surface, and OpenCASCADE measures it 1 % off by default.** The shape is right: its mesh and its integral with an error bound give the volume to 1e-8. The integral with a fixed number of places does not, and more knots do not change it. Written as an ellipse swept along a line the same wall measures right.
- **Five steps that give a right body are refused for their file.** Two bores that touch within 1e-9 mm get one corner where their circles cross twice, 0.00008 mm apart, and a ball at the end of a line of touch has two edges that touch to the fourth order and are fitted separately. To write them as OpenCASCADE accepts, the corner of the first would have to stand for both crossings in the file as it does in this kernel, and the two edges of the second would have to be fitted as one curve up to where they part. The rule that refuses them takes the least tolerance that reader gives a corner and an edge, so it may refuse a crossing that reader forgives on an edge it holds looser. None of the 976 cases and none of the 1,320 wall pairs is refused so.
- **A notch beside the pole of a dome is refused**: the hole it leaves is taken to lie outside the face's boundary. Four cases.
- **Faces on spline surfaces are not read a second time**, and neither are planes or surfaces drawn from a curve that does not close. Read, with spline surfaces that close left out, they changed none of the 976 cases and refused 5 right wall pairs of 1,320 and 4 right results of a test: boundaries were found to cross on the spline end faces of a rod, a cone and a turned part, two edges were found to meet again on a wavy wall, and a boundary was found not to go on over a surface drawn from a parabola. None of the three is understood yet, so the reading is not in. A closed spline's border is not told as OpenCASCADE's reader tells it.
- **A face on a ball is written whole only with its poles 17 degrees off its edges.** A face that could be written whole with less is cut in three.
- **A step on an opened part leaves the corners of the lines its ball faces were cut along on the edges they crossed**, where the opened face is not joined again, as on a face that is not a ball's.

- **A boundary that passes a corner twice.** Where a ball or a ring meets a bore at its seam, or two boundaries of a face already touch and the seam cut joins them, the written face has a boundary that comes back to a corner. OpenCASCADE calls 40 such results of the review's cases broken and none right, so all are refused. Two recipe tests state the seven results this refuses.
- **A face in two parts** is written as a face for each part, each with one boundary round it and both with the face's name. It is no longer refused.
- **A rim circle that dips into a bore** by less than 0.000002 mm is refused. The rule above is built for straight edges and for shared curves that are lines or circles.
- **Steps at the work limit.** The eleven steps regained stand at 92 to 99.9 % of the limit. What the large parts spend their work on, now that it is not the reading of faces, is not measured here.
- **Fillets and chamfers.** 99 are refused on the public files ([what is left](tolerant-blends.md#what-is-left)).
- **Work.** Rows and mirrors of the largest parts run out.
- **Faces that keep within a touch of each other** over a strip, a band or an area are one contact at any size. What is still refused is a pair whose curves leave or cross each other at so small an angle that their corners cannot be told apart.
- **A line along which two walls touch is no edge** unless it is already an edge of one of them, as a seam is. The rims get their shared corners, OpenCASCADE reads the body as valid, and the mesh is closed. OpenCASCADE's own cut splits both walls along such a line.
- **Faces a hair apart.** Faces are exact surfaces here and only edges and corners carry a tolerance. Two faces that lie farther apart than 0.000002 mm but within a loose part's tolerance are not joined, and such a pair is refused: a loose block against its own copy shifted by up to 0.009 mm, and rods on one axis whose radii differ by 0.000001 to 0.0003 mm.
- **The gap from a spline or turned face is measured and not proved.** It is read at four points in every smooth piece of an edge. From the other surfaces it is a [bound over the whole edge](tolerant-holes.md#method). The fit of a shared curve is read at three points between two of its nodes, with nodes added until they agree.

## Next steps

- **`boolean_tolerant` can go.** It cuts Catallax's own fitted bodies and is about 9,300 lines with its fillets. It refuses intersections, numerical tools and unions with a tool of several lumps, and this Boolean takes all three. Two things have to move first. Its results carry a gap proved over each whole edge, so [`edge_proof`](../../crates/catallax-topology/src/numerical/edge_proof.rs) has to read an `EditSolid`. And bend, twist and the numerical STEP writer read a `NumericalBody`, which this one does not make. `catallax-boolean/src/numerical.rs` would go with it.
- **One binary64 geometry.** The [reader that opens every body](open-every-body.md) states every curve and surface, and this one takes them from it. Both still evaluate them and find nearest points, by the same method.
- **Split** is this Boolean with a half space, keeping either side.
- **Draft** needs each face turned and its edges found again where the turned faces meet. `boolean::arrange` cuts any set of faces along each other, as [walls](walls.md) do.
