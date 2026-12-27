# Evidence: smooth forms from a cage

Roadmap step 8.9, the kernel's part: the recipe step `form` ([RECIPE.md section 4.28](../RECIPE.md#428-form)), its quick surface for drawing, the check that a form does not run through itself, and the proof of its faces.

## Why it is built this way

### The surface

- **Root cause.** Fitting a spline to each cage face alone loses what the faces share. The fitted faces then meet at a small angle where three, five or more faces come together, and an edge has two curves with a gap between them.
- **Class covered.** Every closed cage of four-sided faces with three to eight faces at each point, up to 2,000 faces.
- **Method and source.** Catmull and Clark's refinement (1978), then Peters' construction of one bicubic spline for each face (2000). Every control point is a rational combination of the cage's points, so nothing is fitted.
- **What it replaces.** Nothing. There was no cage before. Drawing and the solid run the same steps, so there is no second surface to keep in line.

### The proof of a face, and the crossing check

- **Root cause.** A spline face was proved span by span, from a box round its derivatives and a projection fixed at the middle of each cell. That depends on the lengths of the derivatives, and near a thin rim one of them is as short as the rim is thin. A cell that failed was halved by its proportion in parameters, not across the turn that made it fail. So thin faces needed ever more cells, and below some thickness none was enough. The crossing check had the same fault, and also tried planes in three directions only.
- **Class covered.** Every polynomial spline face with rational controls, wherever it comes from: forms, imports, fitted rounds and bends. The crossing check takes any closed skin of bicubic faces over the unit square and knows nothing of cages.
- **Method.** Go from one point of a part to another, first along u and then along v. The way is a mean of the derivatives by u plus a mean of those by v, each times a distance. If one direction has a positive product with the cross product of every control difference along u and every one along v, those means are never parallel, so no two points of the part are one. The lengths of the derivatives do not matter. One test covers as many spans as it holds for, mostly the whole face. Where it fails, the part is halved across the direction that turns the most.
- **Two parts apart.** The nearest points of two control hulls give a separating plane whenever there is one (Gilbert, Johnson and Keerthi, 1988). Where a plane cannot follow a curved wall, a bent sheet that follows one of the parts stands between them. Halving parts until a test holds follows Grinspun and Schroder (2001).
- **What it replaces.** The derivative polynomials and boxes of every span, for polynomial splines. A chart's controls and polynomials are now written out only when they are first read. Splines with unlike weights keep the older proof.

### Long and strip-like forms

- **Root cause.** Stretching or turning a form cannot make it meet itself, and it cannot make a face fold. The searches for a separating plane and for the common direction work in binary64, though, and there it matters. Vectors stretched along one axis lie almost on top of each other, so the search for the nearest point stalls or stops short, and a good form was refused as unproven or as running through itself.
- **Class covered.** Every polynomial spline face, and every closed skin the crossing check takes, at any proportion and in any direction.
- **Method.** The search runs after a linear map that makes the vectors point every way alike: the inverse of the Cholesky factor of their second moments. The answer is then checked on the vectors as they are. The crossing check maps the exact control points the same way before it rounds them, and maps the place it names back. The common direction now comes from one complete search: if a direction exists that clears the rounding, it is found. It counts only when its least product with the unit vectors is above 1e-14, about five times the twenty roundings that form it.
- **What it replaces.** The earlier searches for a direction, which gave up after a fixed number of tries.
- **Limit.** Sums of squares keep sixteen digits, so a width is known down to about a millionth of the length. A set flatter than that is widened by a million and no more, so rounding is not taken for shape.

### Opening and writing a saved form

- **Root cause of the reading cost.** The reader searched for each edge on its surface, though in these files the edge is one side of the surface's own control net. It also read the file once for each question about models and units.
- **Method.** An edge whose control points are the first or last row of its spline surface, in either order and with the same knots, lies on that side. Equal numbers decide it, with no search and no tolerance.
- **Root cause of the writing cost.** The bound on the gap between an edge and its face rounded every control point of the face for every edge, and used a few of them.
- **Method.** A control point is rounded when a span is first looked at.
- **Pairs that are far apart.** The check for entities closer than their tolerances measured every pair whose boxes meet. A plane between two control hulls now settles most pairs first, with the same Gilbert, Johnson and Keerthi walk.
- **Class covered.** Every spline body the kernel reads or writes.

### Later steps

- **Root cause.** A Boolean or a hole after a body within a tolerance ran only if a rolling-ball round or an opened file had made the body. Every other such body was refused, a bent or twisted part as much as a form.
- **Method.** A body within a tolerance that has no way on of its own kind goes to the construction for parts within a tolerance ([RECIPE.md section 4.18.3](../RECIPE.md#4183-steps-after-a-part-that-is-not-exact)). Nothing asks what made it.

## Volumes

The expected volumes come from a separate program: Peters' construction in numpy, integrated over the faces. OpenCASCADE 8.0.1 read each STEP file normally, found it valid with one solid and the expected number of faces, and measured it. Lengths are in mm and volumes in mm³. Plates and shells are 100 by 100.

| Cage | Faces | Expected | OpenCASCADE |
| --- | ---: | ---: | ---: |
| Palm stone | 6 | 225,057.1671 | 225,057.1671 |
| Grip | 56 | 101,007.4506 | 101,007.4506 |
| Pod | 40 | 203,157.4739 | 203,157.4739 |
| Three-way joint | 18 | 160,259.7428 | 160,259.7428 |
| Mouse shell | 40 | 329,174.6538 | 329,174.6538 |
| Bottle | 56 | 730,304.5908 | 730,304.5908 |
| Seven faces at a point | 14 | 147,151.35 | 147,151.35 |
| Eight faces at a point | 16 | 156,814.5987 | 156,814.5987 |
| The same, 0.8 high | 16 | 1,568.145987 | 1,568.145987 |
| The same, 0.08 high | 16 | 156.8145987 | 156.8145987 |
| Seven at a point, 100 times as long | 14 | 14,715,135 | 14,715,135 |
| Seven at a point, 1,000 times as long | 14 | 147,151,350 | 147,151,350 |
| Box with 14 faces pulled out at random | 72 | 166,816.802 | 166,816.802 |
| Flat plate, 0.1 thick | 6 | 327.5180325 | 327.5180325 |
| Flat plate, 0.001 thick | 6 | 3.275180325 | 3.275180325 |
| Bent plate, 0.1 thick | 6 | 289.222004 | 289.222004 |
| Bent plate, 0.001 thick | 6 | 2.89222004 | 2.89222004 |
| Curved shell, 1 thick | 48 | 8,337.026518 | 8,337.026518 |
| Curved shell, 0.1 thick | 48 | 833.7026518 | 833.7026518 |
| Curved shell, 0.01 thick | 48 | 83.37026518 | 83.37026518 |
| Curved shell, 0.001 thick | 48 | 8.337026518 | 8.337026518 |
| Box of 450 faces | 450 | 490,294.8092 | 490,294.8092 |
| 480 faces, each with a hard point | 480 | 81,615.72066 | 81,615.72066 |
| Box of 2,000 faces | 2,000 | 4,478,628.143 | 4,478,628.143 |
| 2,000 faces, each with a hard point | 2,000 | 523,935.6339 | 523,935.6339 |

Eleven more cages, of the same kinds, agree as well. The drawn faces agree with the expected volumes within 1e-9 of the volume (`crates/catallax-features/tests/forms.rs`).

## Time, work and memory

Release build on a GitHub Linux machine, one process for each cage, with the default allowance of 20 million for the build and for the reading. The build includes the crossing check. Memory is the peak after the build.

| Cage | Crossing check | Build | Build work | Memory | Write STEP | Work | Open again |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Palm stone | 6 ms | 16 ms | 0.025 M | 19 MB | 60 ms | 0.057 M | 317 ms, 3.47 M |
| Grip | 5 ms | 60 ms | 0.11 M | 29 MB | 292 ms | 0.30 M | 1.6 s, 9.01 M |
| Pod | 5 ms | 52 ms | 0.097 M | 28 MB | 260 ms | 0.27 M | 1.2 s, 8.43 M |
| Three-way joint | 8 ms | 37 ms | 0.065 M | 23 MB | 172 ms | 0.17 M | 989 ms, 6.71 M |
| Mouse shell | 5 ms | 54 ms | 0.093 M | 28 MB | 270 ms | 0.27 M | 1.2 s, 8.42 M |
| Bottle | 5 ms | 58 ms | 0.11 M | 28 MB | 290 ms | 0.30 M | 1.5 s, 8.37 M |
| Seven faces at a point | 13 ms | 39 ms | 0.076 M | 23 MB | 139 ms | 0.13 M | 2.1 s, 5.63 M |
| Eight faces at a point | 19 ms | 47 ms | 0.096 M | 24 MB | 158 ms | 0.15 M | 2.7 s, 6.08 M |
| The same, 0.8 high | 19 ms | 48 ms | 0.095 M | 24 MB | 165 ms | 0.15 M | 2.7 s, 6.15 M |
| The same, 0.08 high | 19 ms | 48 ms | 0.095 M | 24 MB | 169 ms | 0.15 M | 2.9 s, 6.19 M |
| Seven at a point, 100 times as long | 13 ms | 38 ms | 0.075 M | 23 MB | 140 ms | 0.13 M | 865 ms, 5.89 M |
| Seven at a point, 1,000 times as long | 13 ms | 38 ms | 0.075 M | 23 MB | 140 ms | 0.13 M | 860 ms, 5.86 M |
| Flat plate, 0.1 thick | 6 ms | 15 ms | 0.025 M | 19 MB | 59 ms | 0.057 M | 370 ms, 3.51 M |
| Flat plate, 0.001 thick | 6 ms | 15 ms | 0.025 M | 19 MB | 66 ms | 0.058 M | 454 ms, 3.54 M |
| Bent plate, 0.1 thick | 48 ms | 82 ms | 0.43 M | 20 MB | 78 ms | 0.084 M | 819 ms, 3.53 M |
| Bent plate, 0.001 thick | 198 ms | 233 ms | 0.93 M | 19 MB | 79 ms | 0.086 M | 810 ms, 3.53 M |
| Curved shell, 1 thick | 23 ms | 77 ms | 0.41 M | 26 MB | 206 ms | 0.23 M | 2.4 s, 7.06 M |
| Curved shell, 0.1 thick | 59 ms | 158 ms | 1.69 M | 26 MB | 205 ms | 0.24 M | 2.4 s, 7.07 M |
| Curved shell, 0.01 thick | 194 ms | 319 ms | 2.20 M | 25 MB | 239 ms | 0.27 M | 2.5 s, 7.08 M |
| Curved shell, 0.001 thick | 474 ms | 605 ms | 3.14 M | 27 MB | 242 ms | 0.28 M | 2.4 s, 7.07 M |
| Curved shell of 576 faces, 1 thick | 17 ms | 275 ms | 0.81 M | 60 MB | 1.1 s | 1.42 M | 1.6 s, 20 M |
| Curved shell of 1,920 faces, 1 thick | 56 ms | 994 ms | 2.80 M | 146 MB | 3.7 s | 4.49 M | 3.0 s, 20 M |
| Box of 450 faces | 13 ms | 192 ms | 0.59 M | 52 MB | 806 ms | 1.18 M | 1.4 s, 19.2 M |
| 480 faces, each with a hard point | 760 ms | 1.6 s | 3.45 M | 210 MB | 4.9 s | 4.72 M | 9.2 s, 20 M |
| Box of 2,000 faces | 46 ms | 708 ms | 2.94 M | 145 MB | 2.7 s | 4.62 M | 2.8 s, 20 M |
| 2,000 faces, each with a hard point | 3.5 s | 7.1 s | 16.1 M | 814 MB | 23.5 s | 19.8 M | 1.2 s, 20 M |

- **Cost of one face.** About 1,500 units for a face with no hard point and 7,000 to 8,000 for a face with one. So 500 faces with a hard point each take about 4 million, and 2,000 take 16 million.
- **Length.** A form 1,000 times as long takes the same work as the form itself.
- **Thickness.** The bent plate takes about twice the work at a thousandth as at a tenth, and the curved shell about eight times the work at a thousandth as at 1. Below about a millionth of the size, rounding in the control points is as large as the wall, and the form is refused as touching itself.
- **Writing** the 2,000-face cage with hard points takes 19.8 million units, just inside the default allowance of 20 million. So such a form is the largest that can be saved and opened again.
- **Opening.** Every file here opens as a solid at the default allowance. Opening the 2,000 faces with a hard point each needs between 18 and 20 million units, 12.2 million of them to read the file. With less, only its surfaces come back. The 480-face one needs less than 5 million. Where the table says 20 M, the rest of the allowance went into an optional stricter proof, which these files do not pass yet.

## The crossing check

1,600 cages were made from ten by moving about a third of their points at random, by up to 5, 15, 30 and 60 percent of the size. Four of the ten are thin plates and shells. A separate test cut each face into 12 by 12 cells of two triangles and looked for triangles that pierce each other.

| | Count |
| --- | ---: |
| Cage not legal, not compared | 220 |
| Both say clear | 928 |
| Both say crossing | 451 |
| Only the triangles found a crossing | 0 |
| Only the kernel found a crossing | 1 |

The one that differs is a real fold: with 48 by 48 cells the triangles find it on the same face. The slowest check took 48 ms.

Each of these forms was also stretched and asked again. No answer changed. In a second test, 76 random forms of 13 kinds that build as they are were stretched in seven ways, as they lie and turned. All of them build at every stretch, for 67,000 to 79,000 units in the middle and 242,000 at most. Turned long forms took over 20 million before. A wall lowered onto another is clear 0.0001 mm short of it and refused with both faces 0.0001 mm past it. The tests also push one end of a box out through the other and require both faces by name.

## Later steps on six forms

Each part takes the steps in turn, at the default allowance. OpenCASCADE 8.0.1 found every file valid with one solid. The expected volumes of cuts and joins come from the separate program, which integrates over the faces up to the plane. Holes and rounds have no expected volume of that kind, so OpenCASCADE's volume of the file is the only one. `crates/catallax-features/tests/form_edits.rs` compares the volume inside the drawn mesh with these.

| Part | Step | Expected | OpenCASCADE |
| --- | --- | ---: | ---: |
| Palm stone | cut at 0 | 112,528.5836 | 112,528.5836 |
| | bottom edge rounded 1, 2, 3 | | 112,463.03, 112,245.36, 111,836.74 |
| Grip | cut at 6 | 98,195.1445 | 98,195.150 |
| | hole 12 wide, 80 deep | | 89,147.363 |
| | mouth of the hole and bottom edge rounded 2 | | 89,077.246 |
| Pod | cut at 0 | 101,578.7369 | 101,578.7369 |
| | joined to a plate 200 by 90 by 8 | 245,578.7369 | 245,578.7369 |
| | sunk into the plate, then cut level | 245,578.7369 | 245,578.7369 |
| | foot rounded 0.5 | | 245,597.38 |
| Three-way joint | cut at 8 | 147,520.4742 | 147,520.476 |
| | hole 12 wide, through | | 139,792.300 |
| | mouth of the hole and bottom edge rounded 2 | | 139,727.777 |
| Mouse shell | cut at 0 | 143,154.2468 | 143,154.241 |
| Bottle | cut at 5 and at 200 | 714,355.356 | 714,355.361 |

A bent plate, a twisted bar and a bar joined to a plate, none of them forms, take a cut or a join too, with the volumes worked out by hand.

These rounds are refused so far:

- the pod's foot rounded 2 and 5, `fillet.tolerant-end`;
- the mouse shell's bottom edge rounded 3, `tolerant.gate`;
- the bottle's bottom edge rounded 4, `tolerant.section`.

A round along a whole form is also slow: 6 s for 1 mm on the palm stone, 97 s for 2 mm and 79 s for 3 mm.

## Limits

- Hollowing these solids is a later step of 8.9 and is not measured here.
- Where two curved walls lie a thousandth apart, most of the work goes into telling them apart. It grows about two to four times for each ten times thinner.
