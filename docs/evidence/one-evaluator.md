# One way to work out a point of a curve or surface

Measured on 28 December 2026 on GitHub's Linux runners, release builds. The 422 public files were compared with main at batch 67 (`15d7d8530`).

- **Root cause.** A point of a spline was worked out in ten places, each with its own search for the knot span, its own basis functions and its own way to look for a nearest point. Most of those searches began from a grid of starts, so a narrow part between two starts stayed unseen. Two places could also give one point different last digits.
- **Class.** Every curve and surface that ordinary binary64 numbers are asked about: opening, edits, drawing, hidden lines, the skin the feature finder reads, fits and measured gaps. Exact and interval evaluation, which proofs use, is unchanged.
- **Method.** [`catallax_shapes::binary64`](../../crates/catallax-shapes/src/binary64.rs), about 2,900 lines:
  - Basis functions by the Cox-de Boor recurrence, and derivatives of a quotient (Piegl and Tiller, *The NURBS Book*, 1997, algorithms A2.2 and A4.4). A knot keeps what its rounding left out, so a very narrow span keeps its width.
  - A nearest point by branch and bound over Bézier pieces. A piece is left out once a bound from its control points shows it has nothing nearer (Chen, Xu, Yong, Wang and Paul, *Graphical Models* 71, 2009). The piece round the point itself is closed by a bound on how its slopes turn. A search that meets its limit says by how much another point could still be nearer.
  - Closed forms for the plane, the round surfaces and the conics.
- **What it replaces.** The importer's native, chart and compiled evaluators and their seeds; the point and foot code of the edit, the opening, the fits and the measured gaps; the Boolean's and the deformation's own spline code; the display's and the hidden lines' evaluators. The source is about 5,000 lines shorter. [`test_one_evaluator.py`](../../tools/checks/test_one_evaluator.py) runs with `ci/run fmt` and fails when a replaced file comes back or other code works out a spline from its knots.

## Against exact arithmetic

[`crates/catallax-shapes/tests/binary64.rs`](../../crates/catallax-shapes/tests/binary64.rs) compares every kind with the exact evaluator at random places.

| Kind | Compared with | Held to |
| --- | --- | --- |
| Plane, cylinder, elliptic cylinder, cone, sphere, ring, ring over its own axis, in turned and far positions | exact points and slopes | twice the rounding it states for the point, 1e-13 for slopes |
| Spline surfaces of degree 1 to 30, with and without weights | exact points and slopes | the rounding it states for the point, 1e-12 for slopes |
| Lines, circles, ellipses, and spline curves of degree 1 to 40 | exact points | a few units in the last place, or the rounding it states |
| Any part of an ellipse, hyperbola or parabola as a spline, 12,000 random parts | the conic's own form, and its ends bit for bit | 1e-12 |
| Nearest points of all of these, and of a curve swept or turned | the least distance over a grid of up to 57,600 places | no grid place is nearer |

## The 422 public files

Every file was opened, drawn, saved, opened again and edited in up to a dozen ways by both builds. OpenCASCADE 8.0 measured each written body.

| | Main | Now |
| --- | ---: | ---: |
| Files that open | 422 | 422 |
| Time to open them all | 950 s | 936 s |
| Work to open them all | 3.622 billion | 3.500 billion |
| Files that do not save, or do not open again | the same | the same |
| Time to draw them all | 300 s | 33 s |
| Work to draw them all | 1.40 billion | 0.59 billion |
| Edits built | 4,382 | 4,501 |
| Edits refused with a reason | 190 | 87 |
| Edits that run out of allowance | 54 | 38 |
| Time for the 4,381 edits both build | 4,691 s | 3,531 s |
| Work for them | 8.10 billion | 6.26 billion |

Main refuses 102 edits here that it built at batch 66, all with "an edge of the written file leaves its faces". They are built again, with volumes within 1e-7 of those at batch 66. Of the 4,189 volumes measured both here and with main at batch 66, 9 differ by more than 1e-6. The largest difference is 1.7e-4, a chamfer of `nir-143`.

Drawing takes about a ninth of the time, and the edits together a quarter less. Of the 4,381 edits none takes twice as long as with main, and two take more than half as long again, by 14 and 45 milliseconds. An earlier state took up to seven times as long for edits of turned parts: 25 s for a slot in `fin-014` that takes main 3 s. The recorded work was lower all the while, so it does not show such a thing.

Freeform solids are cut, drilled, rounded and joined in [`form_edits.rs`](../../crates/catallax-features/tests/form_edits.rs) and built in [`forms.rs`](../../crates/catallax-features/tests/forms.rs). Their volumes are worked out another way in the tests, and all agree.

The display check compares 338 meshes of the project's own parts with main's. 337 are the same and one has other points of the same surface. Every other recorded answer, replay and STEP regression is unchanged. The recorded work of two tests went down: a blend by 29 units of 7.5 million, and the opening of a face with a rim between two arcs from 9,998 to 9,896.

## Every changed answer, by cause

| Answer | Files | Cause | Judged |
| --- | --- | --- | --- |
| 16 edits that ran out of allowance are built | `aut-001`, `fen-004`, `fen-016` (5), `gas-002`, `gas-003`, `nir-008`, `nir-150`, `nir-151`, `nir-156`, `nir-157`, `pri-001`, `tur-009` | The nearest point costs less work | Better. Six are within 1e-7 of OpenCASCADE's volume. Nine are on assemblies, where that number does not decide. `tur-009` reads 3e-4 off, inside OpenCASCADE's own scatter for this turned part |
| 102 edits that main refuses since batch 67 are built | `az9-001`, `fen-004`, `fin-020`, `lou-001`, `nir-023`, `nir-024`, `pri-001`, `pri-002` and 15 more | Main writes an edge that leaves its face. It fits the seam fault shown below on closed faces, but was not traced on these parts | Better. Same volumes as at batch 66 |
| Two fillets are built that were refused | `nir-029`, `nir-176` | Both turn on last digits at a corner | `nir-176` is right. `nir-029` is 2.5e-4 off OpenCASCADE's volume, which is not judged |
| One fillet is refused that was built | `nir-186` | It turns on last digits at a corner: "two boundaries of a face touch where they share no corner". `nir-176`, the same fillet on the mirrored part, is refused by main at batch 66 and built here | A loss |
| One body of seven is approximate that was exact | `tur-009` | The search for an exact solid leaves room to read the file now, and ends sooner | A loss for that body. With main nothing could be read of this file after it was opened |
| One more body is drawn | `az9-001` | Drawing it ran out of allowance before | Better |
| Two parts are drawn 1.5 % larger, two 0.04 % larger | `nir-215`, `nir-216`, `tur-004`, `tur-009` | The old drawing used nearly all its allowance and has fewer triangles | Better, nearer to the solid |
| One part is drawn 0.006 % smaller | `nir-030` | Other points of the same surface, inside the drawing tolerance | Neither better nor worse |

## Faults that a review and the merge with the rounds found

| Fault | Root cause | Class it covers | Now |
| --- | --- | --- | --- |
| The nearest point of an ellipse was wrong within 1e-12 of its long axis | The unknown of its equation lies close to -1 there, and the difference that says where was lost | Every ellipse, thin or nearly round, tiny or huge | The unknown is that difference itself, between bounds that hold |
| A nearest point of a turned curve could be missed with the axis far away | The bound took one large number from another | Every turned profile | The bound is formed about the target and leaves out what rounding may cost |
| A ring set off past the middle of its tube had its foot on the far side | A tube with a negative size was read as one of the same size | Rings, their inner and outer parts | The sign turns the tube by half a turn |
| A spline ball was refused with "an edge does not follow its face", also on main since batch 66 | At a pole the angle moves the point by less than rounding, so a step on noise gave any angle. A place on the seam has two names, and a step a hair below 0 came back as a whole turn | Every spline face with a pole or a seam: balls, domes, turned splines, rings | Such a direction keeps the angle of the start, and a place on the seam takes the name on the side of the start |
| A rolling ball's foot could be on the back of a face | A bent face carried on straight passes through its axis and folds over. Main steps over the fold too | Every bent face that is carried on | The face ends at the fold. The foot is on its border, and the ball goes on to the next face |
| Each question built the search of its spline again | It was not kept | Edits, hidden lines, deformations | It is kept beside the spline. A copy starts without it |
| A foot could stop 0.00001 mm short, where a ball is about as large as the bend it rolls on | After one step that came no nearer, steps no longer used the bend of the surface, and steps of the slopes alone never end there | Every point about as far off as the surface bends, or farther | The bends are damped and never dropped. A step ends where the move that is left says nothing, not where the pull does |
| A hollowed bottle was refused | The proof that two sheets keep apart measured from the chords of their shared edge, which leave it by more than the parts it judges | Sheets that share a bent edge | It measures from the edge |
| An edit of a turned part took up to seven times as long as with main | Only one dear bound could close the part of a profile round the foot, so it was halved many times for every question | Every turned face | A profile that is flat with its axis is laid into its half plane once and searched as the plain curve it is |
| A file could be opened and then not be read, also on main | The search for an exact solid could spend all of the allowance | Every file whose search runs out: 115 of 628 measured, public ones among them | The search leaves what building the solid had cost. Reading took at most 0.84 of that |
| A cut beside a pole was refused | A search from the pole had the angle it came with. With the point on another side nothing pulled on, and it ended at the pole, 1.5e-6 mm short. The outline was then unrolled the long way round | Every search that comes to a pole | It looks along eight angles for the one that leads nearer and goes on |
| Hollows with an edge into a pole were refused | At a pole the foot of a point has any angle, and so the normal had | Every edge that ends at a pole: moved, joined or with a pipe round it | The normal is the one that those along the edge go to |
| A gentle edge counted as folded | The turn of its direction was divided by the speed at one place, and the curve comes to a stand at its end | Edges whose curve slows to a stand | It is divided by the way the edge goes |
| The join of two faces was read three quarters of a turn off | At such an end what is left of the derivative is rounding, and was taken for the direction. Main read the edge 1e-10 earlier and passed | Every spline that slows to a stand | There the direction is that of the short way the curve goes |
| Solids of 19 census files opened as surfaces, up to 100 times the work | A point a hair off a surface that is set off by a length is just that length from a whole ring of the surface it is set off from. The distance alone closed no part of the ring, and the search halved up to its limit | Every curve and surface set off from a spline: swept, turned or free | The normals of a part say where its points are set off to. Along the line to the target such a part takes its size squared, so it closes while it is large. Of 857 census files none loses a solid, one gains four, and that stage takes a third less work than before |

[`binary64.rs`](../../crates/catallax-shapes/tests/binary64.rs) holds the nearest points against a search by force: points on both axes of a conic and from 1e-300 to 0.3 beside them, axes up to ten kilometres away, rings of every kind, groups of spans, steps along a seam into a pole, and closed faces up to 100,000 times as long as wide. Faults put back on purpose make a test fail. The fold is tested on a ring, a dome and a turned spline in `strip.rs`.

## Turned and closed faces

Spline faces made with OpenCASCADE: balls from 0.05 to 100 mm, ellipsoids, rings, domes, a vase and a pointed form, straight and leaning. Each is mirrored, cut, joined or rounded. For the ellipsoids and balls the right volume is an integral over the body and the block, without OpenCASCADE.

| | Main at batch 65 | Main at batch 66 or 67 | Now |
| --- | ---: | ---: | ---: |
| 294 steps on seven kinds of form, refused | 57 | 43 | 20 |
| 66 cases with spline balls from another review, refused | 0 | 14 | 0 |
| 117 steps on ellipsoids and balls: right, wrong, refused | not measured | 78, 11, 28 | 108, 0, 9 |

Right means that the integral over the faces of the written file is right. OpenCASCADE's mesh of four of the 108 is not: the first item under "Left" that names a mesh says why. The balls of 0.05 mm were too small for the mesh that was taken and are not judged by it.

Main builds wrong bodies there without a refusal. With the rule for the seam switched off this branch does too: 78, 15, 24. So that rule decides.

A right volume does not prove a file right, since a reader may repair it. So the seams were also read in the text of the files. The two uses of a seam have to lie on the two borders, a full turn apart. Nothing in a file says which of the two curves is for which use: OpenCASCADE's reader has a rule for it, and each use has to get its own curve by that rule.

| Seams written | Main | Now |
| --- | ---: | ---: |
| On the 117 steps: both uses on one border | 6 of 73 | 0 of 92 |
| On the 294 steps: the same | 13 of 289 | 0 of 315 |
| Uses that get the other one's curve | 0 | 0 |

An earlier state of this page counted seams that were inside out, two of them here. The count took the curve that is listed first for that of the use going the seam's way, which no reader does. The two files have the right volume by integral, mesh and lines.

These three sets were run before the last two changes, the search of flat profiles and the room for reading. After them 105 steps on 14 parts and the 422 public files were run again, and no volume moved.

**Left.**

- Joins and cuts of an ellipsoid with the corner of a block hold the right solid, and OpenCASCADE's mesh of the file fills the wrong side: four of the 117 steps, and two of the guard's parts. Two paths of the hole miss each other by a last digit at a corner. The lane that owns the writer has the cause and a fix.
- One hollow of a ball with its pole beside the opening is wrong: the file holds 233,211 mm3, the drawing is open, and about 233,934 would be right. Main refuses it.
- One fillet is refused, of `nir-186`. Two edges leave a corner at a small angle and meet again 0.000101 mm out, and the corner is 0.000093 mm large. A corner should be as large as to hold the place where its edges meet last. That belongs to the writer and its check.
- The 9 and 20 refusals above are rounds too large for their face, cuts whose curve passes a pole closely, and joins that no line can judge.

A public part, census 00004544, is mirrored again. It was refused since batch 66, because the search went down once from each long box of a swept ellipse and ended on its far side.

## The list of public parts

[`tools/guard/list.jsonl`](../../tools/guard/list.jsonl) has 1,467 steps on 212 parts. OpenCASCADE reads every saved file. Against main's recorded answers 201 lines are better. Three steps are refused that main builds. Three build and are marked as faults: one of them main has wrong too, and two main refuses. Each has its reason on the line. One more line changes because main's figure came from an open drawing.

| | Main | Now |
| --- | ---: | ---: |
| Steps that build | 1,127 | 1,184 |
| Steps whose saved file opens again and can be used | 1,000 | 1,183 |
| Lines marked as a known fault | 62 | 13 |

Of the 60 steps that build now and did not, 48 have the volume worked out for them from outside. The other 12 have none and are judged by whether the drawing and the saved file agree. One of those is the wrong hollow named above. The lost fillet of `nir-186` is on no line, since that part is not in the list.

With the steps through a pole cured, nine hollows of the pole parts build that were refused, and none is worse. Their volume comes from one integral over the height of each part's turned profile, worked out with no mesh from the part geometry for the wall that [section 4.7 of the recipe](../RECIPE.md) defines. The four `t60` caps include the inner rim of the wall rolled round the opened edge. All nine agree within 0.00002 %, which is less than the kernel says it may be off. The same integral gives the parts' own volumes within 0.000001 % of OpenCASCADE.

The first outside volumes came from half spaces of a meshed part and were up to 0.1 % too large. The kernel states its volumes 100 to 1,000 times closer since it was merged with main, and the check then failed on seven right hollows.

## What stays

| Code | Why |
| --- | --- |
| Exact and interval evaluation | Proofs use it. |
| `catallax-trace` | Ported from SMLib and checked against it step by step. |
| `catallax-topology/src/numerical/surface/skin/carrier.rs` | Its foot is part of a bound with stated widths, from four starts on a Bernstein form. |
| `catallax-field/src/patch_distance.rs` | A distance bound with intervals. |
| Bernstein forms that bound or solve an equation | They place no point. |
| The middle of a rolling ball beside a rim, a saddle or a seam, and of one on an offset | It is on no curve or surface that has an evaluator. The first three share one search. |
| Where two edges or three surfaces meet | Steps from a known start on points of the one evaluator. No nearest point is looked for. |

The check lists each one with its reason.
