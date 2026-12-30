# One weight for every closed solid

Measured on 28 December 2026: the recipes of this repository on GitHub's Linux runners, the 422 public files on a shared work machine. Release builds, one thread.

## Causes

- **A weight needed an exact solid.** Fitted, opened, edited and freeform solids had none in the kernel, so SolidDraft weighed them from the triangles of a drawing.
- **A number near zero was asked for against itself.** The default accuracy is relative, with a floor of 1e-30. A coordinate of the centre or a product of inertia that is exactly zero had to be enclosed to 1e-30 whatever the size of the part.
- **Second moments of a cut spline wall took the slow way.** Where the weight of a patch is a product, its volume and centre are integrals along the edges alone. Its second moments have the same form with a higher power of the weight, but were summed over the whole face.

The last two together are why the properties of a small part with a round on a spline wall took 100 million units and more than a minute. Its volume alone took 1.2 million.

## Class

Every closed solid, whatever made it: exact, fitted, freeform, opened or edited, with hollows and several lumps. For the proofs: every centre and tensor, and every trimmed patch whose weight is a product.

## Method

- **The material side of every face, from where the faces lie.** A file says it by the sense of a face, the order of its loops and the flags of their bounds, and gets each of them wrong at times. None is asked. The loops, whatever way they are written, part the surface in two (Jordan), and the face is the part without an outside in it, or the one its seam lies in. Neighbours go along a shared edge opposite ways. And along any line the boundary goes in and out in turn: a line through each face says which way it looks. This is done once, where a file is read, so exact, fitted and opened bodies all start from the same marks.
- **Where the faces leave a choice.** A ball cut by a plane has the same edge as its cap. Then the marks of the file choose, if every mark of the body is right for that choice. In a file with a wrong mark, a ball or ring face counts only if its own marks and a smooth run from the face beside it say the same. Else there is no weight, and the face is named.
- **Over a pole.** The box round a face on a spline surface reaches over a pole that no edge goes to. It ended at the edges before, and lines missed the rest of such a face.
- **Followed edges.** An edge where two surfaces meet is followed in steps that start from the size of all other edges and from how the surfaces bend. Where the surfaces touch at both ends of it, it is followed from a point between. Every step is charged.
- **Faces to edges.** By the divergence theorem every property is a sum over the faces. By Green's theorem the share of a face is an integral along its edges, in the parameters of its surface (Gonzalez-Ochoa, McCammon and Peters 1998; Gunderman, Weiss and Evans 2021). Whole stretches between knots are summed once and read by interpolation in Chebyshev points.
- **Edges by their nearest points.** The place of an edge on a face, and how fast it moves, come from the shared evaluator. A boundary that goes round a pole, a tip or a ring is put together from its turns.
- **Beside a pole.** The parameter that goes round a pole says nothing of where a point is, so an edge that misses the pole by a rounding goes half round it. Such an edge is followed only to where the surface is many times wider than the miss. From there the boundary goes to the pole with that parameter standing still, and the strip between this way and the edge is summed too. All of an edge that stays at a pole counts as one visit. Which way round a pole a face lies can stay open there by one turn. A face is no less than nothing and no more than its whole surface, and that tells.
- **Adaptive quadrature.** Gauss and Kronrod with 7 and 15 points, with QUADPACK's estimate. Of all stretches of an edge the worst is halved first, until the edge as a whole is good enough (Piessens and others, QUADPACK, 1983, routine QAG). A stretch that is down to its rounding is left alone, since halving makes it no better. A stretch ends where an edge crosses a knot.
- **Loose edges.** Where an edge is off its faces, the strip from each face to the edge is summed too. The boundary then closes, and the result does not depend on where the part stands.
- **The stated error** is what two rules of different order differ by, plus what the tolerance of a face or its edges allows. The volume moves by the area times the tolerance. The area moves along the rim, and by the curvature all over the face (Steiner's formula). A fitted face counts the distance of its fit.
- **Against the whole.** A centre is one vector and an inertia one tensor. Each number is asked for against the size of the whole, which a turn keeps.

The papers are cited from knowledge and were not reread. [`weigh`](../../crates/catallax-measure/src/weigh.rs) takes faces and edges through two small traits, so the one solid needs an adapter and no new method.

## What it replaces

The second, sharper measurement of a turned copy whose numbers came out near zero. The test's own weight of freeform parts from their triangles. In SolidDraft: the weight from the drawing and from samples of it.

## Proof

### Recipes with a proof

Every recipe in `parts/` and `crates/catallax-features/tests` was built and weighed both ways: 179 exact solids, all weighed, 173 of them with a proof.

- Volume, area and inertia agree on all 173 within the two stated errors.
- Weighing all of them takes 1.0 s. The proofs take 378 s. Six have none; one of those ran out after 105 s and 100 million units.
- 181 solids written to STEP and opened again weigh the same.

[`tests/weigh.rs`](../../crates/catallax-features/tests/weigh.rs) keeps three of these parts, four rounds on a spline wall in two million units each, the freeform forms, and a hollow. [`tests/form_edits.rs`](../../crates/catallax-features/tests/form_edits.rs) weighs cut, joined and rounded forms over their faces now. It used triangles before. The bent plate of 900 mm³ is found to 5e-7 mm³.

### 422 public files against OpenCASCADE

1,285 solids in 422 files, opened from STEP with 20 million units for each file.

- All have a weight but two loose bodies of `tur-001`. The 137 files that also open as exact solids weigh the same both ways.
- Weighing takes 50 s in all and 0.04 s for the middle file, where opening them took 1,333 s. The dearest file takes 6.1 million units.
- The stated error is 1.7e-7 of the volume for the middle file, under 1.1e-6 for 95 of 100, and 2.4e-3 at most.
- Of 558 comparisons with OpenCASCADE 8.0.1.1, 552 agree within the stated error and one part in a million.

| File | We differ by | Why |
| --- | ---: | --- |
| `tur-004`, `-005`, `-006`, `-009` | 4e-4 to 3e-3 | OpenCASCADE's two ways to integrate differ by 8e-4 to 9e-3 from each other. Its triangles come to our value as they get finer |
| `nir-029`, `nir-139` | 8e-5, 2e-6 | OpenCASCADE leaves slits between the faces open, so its volume depends on the point it measures from. Moving that point moves `nir-029` between 920 and 982 mm³. Its triangles give 951.105, as we do |

### The FreeCAD library

1,740 files of the [FreeCAD library](https://github.com/FreeCAD/FreeCAD-library), none used before, opened with 20 million units each: 4,048 solids.

- 3,833 have a weight. 213 open as loose surfaces, most of them in a few files. One is a thin shell whose gaps could hold more than it does. In the last one, a drawing pin, the file gives the wall of a hole no edge at one end.
- The stated error is 3.2e-8 of the volume for the middle file, under 3.0e-7 for 95 of 100, and 1.0e-4 at most.
- Of 2,725 comparisons with OpenCASCADE all but six agreed. In four of those its own two ways to integrate differ by more than we do from it, by 2e-5 to 5e-2.
- **The other two were wrong here.** A medical part and a profile have hollows whose shells their files mark the other way round, and they were counted as material. A shell is now read by where it lies: outward in the open or in a hollow, inward in material. The drawing goes by the same. Both parts agree since, and so do all parts with hollows that were run again. No solid of the 422 files changed.

### Flags, mirrors and blind holes

A review found three faults that none of the sets above show, and two errors stated too small. All five are cured.

- **Rounded rims read as the rest of their ring.** OpenCASCADE gives the bound of some ring faces the wrong flag. The repair of the shell saw that neighbours were at odds and turned the whole face, its right normal too. A cylinder of 2,454.63 mm³ with both rims rounded weighed 2,077.12 mm³, with an error of 5e-12 stated.
- **A blind hole across a round body never ended.** Its rim is an edge with no vertex. One point was all that was known of the solid, so its size was zero, and so was the step.
- **One shell alone was not turned outward.** Only two and more were.
- **The area of a loose bent face** was given the change along its rim and not the change all over it.
- **A fitted face** that was opened or edited stated no distance of its fit.

| Set | Before | Now |
| --- | --- | --- |
| 147 files from OpenCASCADE: rounds on convex and concave rims, grooves, rings, balls, each also mirrored, tilted and with every normal turned, some as splines | 78 wrong or refused | all agree with OpenCASCADE within the stated error |
| 9 pairs of blind holes and bosses across balls, shafts and a ring, tiny, thin and far from the origin | the same shapes hung | cut and joined bodies differ by the tool to 1e-9 mm³, in under 10 ms |
| 1,279 public files, 3,732 solids | | no volume and no refusal changed. One body each of `tur-009` and `00001513` opens one grade lower, which comes with the [evaluator](one-evaluator.md) |

[`tests/weigh.rs`](../../crates/catallax-features/tests/weigh.rs) keeps six of the files, each as written and with its normals turned, and four of the pairs.

### Files with wrong marks

A second review turned single flags of flat faces and found wrong weights stated as sure. The rule of that time compared signed areas and let most faces decide. Lines replaced it.

5,589 files of 39 kinds of part from OpenCASCADE: bosses, blind holes, rounded rims, feet and corners, grooves, rings, caps, hollows in hollows, turned splines, spline copies and rings written as turned circles, most also mirrored or tilted. Every sense and every bound flag is turned alone on the plain parts, and in groups and at random on all. A part of the files has no seams.

| Files | Right | No sure weight | Wrong |
| --- | ---: | ---: | ---: |
| With seams, as written | 151 | 0 | 0 |
| With seams, marks turned | 2,877 | 298 | 0 |
| Without seams, flags right | 62 | 0 | 0 |
| Without seams, flags as OpenCASCADE wrote them for the seams | 35 | 15 | 0 |
| Without seams, marks turned | 1,024 | 1,125 | 2 |

The two are a groove whose ring face is turned alone, and half a ring with both marks of its flat face turned. Every mark is then right for a bead in place of the groove, and for the other half. OpenCASCADE reads the same volume, area and centre from them.

The exact import reads the same marks. Of the 5,589 files it gives 3,175 the right volume and refuses 2,413, for their marks or for a shape it does not take. The one it gives another volume is the groove above.

1,279 public files with 3,732 solids: no volume changed and no weight is lost. One body more has a weight, since its edge is followed from the middle. Looking at the marks may take 500,000 units for a file, a fortieth of what a request has by default. A body past that is looked at when it is weighed or proved, and before an exact import, an assembly reader or a note on a face takes it.

After main at `3d8a779e6` was merged, the marked files gave the same table, and all 1,279 public files were weighed again. No volume changed and no weight is lost.

- 2,293 of the 3,732 bodies open one or more grades higher. One body each of `pri-001` and `pri-002` opens one grade lower with the same volume. Both take 18.3 of the 20 million units that opening may use.
- 877 bodies state a wider error, by at most their area times 1e-7 mm. That is the least tolerance the reader gives an edge of a file. Before the merge most of these bodies were read as a numerical solid without a tolerance. Now they are proved exact and weighed over the faces of the file. The widest is 2.1e-6 of the volume.
- 22 bodies more have a weight. They were refused as not closed. OpenCASCADE closes ten of them, and its fixed rule agrees with nine within the stated error. The tenth is the mirror image of one of the nine. For seven of the nine its two adaptive results differ from each other by more than that error. In the other twelve OpenCASCADE leaves faces out, such as those set off from a swept surface. With patches in the openings `00009509` and `00009511` agree within the stated error, and `00005860` within 2.4 %. The other nine have no second source. Five of them are in `00009206` and state an error of 1 to 6 %.
- 12 bodies more open as a solid and are still not weighed: nine take more work than a request has, and three are refused with the face or surface that is the reason.

The saved copy of `nir-237`, a thin part of 289 faces, is exact on request, as every part is whose proof takes much. The volume is the same.

[`tests/weigh.rs`](../../crates/catallax-features/tests/weigh.rs) keeps six of the parts with every mark turned alone, and three holes that graze a ball or a ring.

### Edges beside a pole

A third review turned parts in space and wrote their axes with fewer digits. An edge drawn through the pole of a ball then passes beside it, by 1e-10 to 1e-4 mm. The weigher took the edge as going through the pole and still summed its half turn round it. A slice of the ball was counted wrong, or the faces did not close and there was no weight. A corner just beside a pole had a second fault: both its edges pass near the pole, each took the other's side as its own, and a whole ball was added.

| Part | Right | Before |
| --- | ---: | ---: |
| Slice of a ball, axis with 10 digits | 2,933.33 mm³ | 3,719 mm³ |
| The same, turned, with 8 digits | 2,933.33 mm³ | 4,791.7 mm³, give or take 1,434.6 |
| Block of 30 x 20 x 12 mm, all edges rounded by 2 mm, turned, with 5 digits | 6,997.83 mm³ | 7,031.34 mm³ |
| Ball with a bore beside its middle, turned | 3,716.94 mm³ | no weight |
| The same, 50 times smaller | 0.0297355 mm³ | no weight |

All five weigh right now within the error they state. [`tests/weigh.rs`](../../crates/catallax-features/tests/weigh.rs) keeps them. Two tests beside the weigher move the pole of a ball, the tip of a cone and the point where a ring touches its axis by 1e-12 to 0.1 mm, and lay corners of 90 degrees down to a third of a degree beside a pole.

110,000 corners of a ball with random angles and a pole at a random place near them were weighed as well. None is a turn out. One is out by 7e-9 mm³ where 4e-9 was stated. 31 thin slivers have no weight, since their tolerance could hold more than they do.

### Edges along the border of a surface

An edge often runs along the border of its surface and passes it many times by a rounding, 1e-10 to 1e-6 mm to either side. The face ends at the border, so the sums have a corner at every pass. When each stretch had its own share of the allowed error, the share got smaller with every halving, and near such a corner it got smaller as fast as the error. Each corner was halved to the end, and five public solids ran out of the 20 million units that a request has. Now the error of the whole edge counts.

| File | Volume, mm³ | Units of work |
| --- | ---: | ---: |
| `00000023` | 3,786.49 | 3.4 million |
| `00000225` | 392,010.66 | 7.1 million |
| `00004544` | 37,799.49 | 3.4 million |
| `00009509` | 66,985.10 | 11.9 million |
| `00009511` | 59,906.27 | 12.1 million |

The volumes are those of an earlier version of the weigher that summed these five. Of all 3,732 public solids 3,680 have a weight, no volume changed and no stated error is wider.

A test beside the weigher keeps a cube whose edges weave over the borders of its sides. With 5e-8 mm it ran out of 20 million units, and it takes 153,000 now.

### Careless files

An app that asked this weigher in place of its own drawing lost the weight of parts that it had before. In 1,527 public files from the ABC set, none of them used for the weigher so far, solids were refused that OpenCASCADE and the drawing agree on. Each file is careless in one way, and each way had its own cause.

| What the file does | What went wrong | What is done now |
| --- | --- | --- |
| It writes a whole ring or a ball as one face round a single point or seam | the face was not known to be all of its surface, so it had no side | a point on such a face says which part of it is meant |
| Its curves miss their corners, or cross near them by less than their tolerance | the path round a face had a gap, or crossed itself, and no side could be told | the gap is closed by a chord. A crossing nearer than the tolerance tells nothing |
| Its surface closes, but does not say so | one parameter was followed over the joint as if the surface ended there | there is one definition of which parameter closes, for every reader |
| An axis or a plane is written from a point kilometres away | the sums started at that point and lost their digits | the sums start at the face |
| An edge goes over the end of its surface, or its nearest place jumps between two sheets | a strip as wide as the face was left | each stretch of an edge is held to where it does end. What that corrects counts as error |
| A slit between a face and its edge is wider than the check allowed | "the faces do not close" | they have to close as well as their area is known. What is open counts in the error of the volume |
| Its knots lie closer than the digits it writes | the same knot stood more often than the degree allows, and the spline was refused | the two sides are joined, and half of what they were apart counts as error. More than 0.01 mm apart it is a tear and still refused |
| The body is the engine's own, with a band that a ball left along a slanted rim or a loop | the stored sense of such a band says nothing of its parameters, and the weigher took it for the outward side | the loops tell, and the faces must still close |
| An offset surface comes to a point | no cubic follows it there, so the whole body was refused | only what lies round the face is fitted |

A rim is known no better than its edges are loose. So it is summed to a hundredth of that, and a stretch of an edge that is a tenth as long as the edge is loose is halved no more. This is most of the saved time. The rest: knots of like spacing are taken four at a time, a spline is read a whole line at a time, its size is worked out once, and the nearest place on a face is looked for within the tolerance of the edge.

| Part, in [`fixtures/careless`](../../crates/catallax-import/tests/fixtures/careless) | By formula, mm³ | Before | Now |
| --- | ---: | --- | ---: |
| Ring of one face | 72π = 226.194671 | refused | 226.194671 |
| Frustum on a line that starts 20 km away | 76π/3 = 79.587014 | refused | 79.587014 |
| Rod with a horn, a ring whose tube touches its axis | 128π(4/3 − π/4) = 220.337805 | refused | 220.337805 |
| Half a ring that meets itself in a point | 64π² = 631.654682 | 631.654682 | 631.654682 |
| Frame with a slit of 5e-6 mm | 13.875023 | refused | 13.875023 |
| Slab with a groove, and a point that says which part of its ring the face is | 191.507415 | refused | 191.507415 |
| The same without the point: only the marks tell a groove from a bead | - | refused | refused |

In the 1,527 files are about 5,850 solids. The 1,455 files of one part that both have a volume for agree with the older engine within 1e-4. Three more differ, `00004453`, `00004456` and `00004679`: OpenCASCADE gives 6,247.4618 mm³ and 11,692.5775 mm³ for them, as we do.

### Proofs

Whole mass properties of rounds on a spline wall, on one GitHub runner, before and after. The volume alone was never slow: 1.2 to 9.8 million units, unchanged.

| Part | Before | Now |
| --- | ---: | ---: |
| Boss under a sloped roof | 336.1M, 184 s | 26.6M, 19 s |
| The same, joined | 242.2M, 140 s | 26.1M, 18 s |
| The same, turned in space | 550.1M, 389 s | 58.4M, 41 s |
| Boss under an uneven roof | 642.0M, 437 s | 76.4M, 61 s |
| The same, joined | 551.0M, 379 s | 74.6M, 59 s |
| The same, turned in space | 991.2M, 768 s | 160.5M, 127 s |
| Three bosses | 747.3M, 528 s | 127.4M, 77 s |
| Pocket | 439.2M, 258 s | 49.5M, 34 s |

The threaded boss of P8 takes 35.2M instead of 64.4M. The [whole P8 part](p15-trimmed-patch-properties.md#the-limit-is-gone) had no centre at this accuracy in 450.4M. It has one in 269.4M, and in [94.2M](p15-trimmed-patch-properties.md#the-whole-part-fits-100m) since 29 December 2026.

What is left in this table is the area of the trimmed spline faces, 16 to 90 million units. It has a square root and does not separate exactly. A [sum of products with a proved rest](p15-trimmed-patch-properties.md#the-whole-part-fits-100m) now stands in for it on sweeps; the parts above have not been measured again. The weigher needs under two million units for any of these parts, so only a proof waits.

## Answers that changed

- **Same accuracy, other digits:** 92 of the 477 recorded answers, all in the centre. It is summed until it is good for the size of the part, not further.
- **Closer:** one, which missed the accuracy before.
- **Worse:** one centre is known to 2.5e-11 mm instead of 1e-21 mm on a part of 100 mm. That is what is asked for.
- **Opened solids:** hollows that a file marks the other way round are empty now. They were material. A solid whose file turns every normal inwards opens as the solid it is. Rounds on a ring face with a wrong flag are the round and not the rest of the ring, also in what is built on them and saved. A file that wrote a face the wrong way round is not given out as a result.

## Limits

- The stated error is an estimate and no proof.
- A file with a wrong mark, and with a ball or ring face that has no seam and no smooth neighbour, has no sure weight. One whose marks are all right for another solid is that solid.
- An opened solid with a surface left loose has no weight. Two of the 161 bodies of `tur-001` open so at the limit of 20 million units.
- An error of a body from a loose file is as large as the file is loose. A battery holder of thin walls with gaps of 0.015 mm states 2 %.

For later: the middle of one face, the middle of an edge and the boxes still ask for a zero coordinate to 1e-30. The area of a trimmed spline face needs a faster proof. The coarse volume check in `crates/catallax-features/src/sized.rs` could use the weigher.
