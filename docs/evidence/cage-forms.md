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
- **Method.** Go from one point of a part to another, first along u and then along v. The way is a mean of the derivatives by u plus a mean of those by v, each times a distance. If one direction has a positive product with the cross product of every control difference along u and every one along v, those means are never parallel, so no two points of the part are one. Neither the lengths nor a linear map of the part matter. One test covers as many spans as it holds for, mostly the whole face. Where it fails, the part is halved across the direction that turns the most.
- **Two parts apart.** The nearest points of two control hulls give a separating plane whenever there is one (Gilbert, Johnson and Keerthi, 1988). Where a plane cannot follow a curved wall, a bent sheet that follows one of the parts stands between them. Halving parts until a test holds follows Grinspun and Schroder (2001).
- **What it replaces.** The derivative polynomials and boxes of every span, for polynomial splines. A chart's controls and polynomials are now written out only when they are first read. Splines with unlike weights keep the older proof.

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

Release build on a GitHub Linux machine, one process for each cage, with the default allowance of 20 million for the build. The build includes the crossing check. Memory is the peak after the build. Writing and reading had a larger allowance.

| Cage | Crossing check | Build | Build work | Memory | Write STEP | Work | Read again |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Palm stone | 7 ms | 17 ms | 0.025 M | 19 MB | 66 ms | 0.071 M | 2.2 s, 11.1 M |
| Grip | 3 ms | 59 ms | 0.11 M | 28 MB | 319 ms | 0.36 M | 3.8 s, 22.0 M |
| Pod | 2 ms | 51 ms | 0.097 M | 27 MB | 285 ms | 0.32 M | 2.6 s, 17.1 M |
| Three-way joint | 8 ms | 38 ms | 0.065 M | 24 MB | 191 ms | 0.21 M | 6.1 s, 32.3 M |
| Mouse shell | 2 ms | 54 ms | 0.093 M | 27 MB | 295 ms | 0.33 M | 2.3 s, 15.2 M |
| Bottle | 3 ms | 56 ms | 0.11 M | 28 MB | 313 ms | 0.36 M | 4.6 s, 26.5 M |
| Seven faces at a point | 13 ms | 40 ms | 0.080 M | 23 MB | 156 ms | 0.17 M | 33 s, 185.2 M |
| Eight faces at a point | 19 ms | 49 ms | 0.10 M | 23 MB | 176 ms | 0.19 M | 36 s, 206.4 M |
| The same, 0.8 high | 22 ms | 62 ms | 0.32 M | 23 MB | 183 ms | 0.19 M | 13 s, 73.5 M |
| The same, 0.08 high | 23 ms | 81 ms | 0.70 M | 23 MB | 189 ms | 0.19 M | 13 s, 72.1 M |
| Seven at a point, 100 times as long | 47 ms | 418 ms | 0.72 M | 27 MB | 626 ms | 0.38 M | 61 s, 325.7 M |
| Box with 14 faces pulled out at random | 52 ms | 206 ms | 0.34 M | 46 MB | 833 ms | 0.87 M | 29 s, 164.4 M |
| Flat plate, 0.1 thick | 7 ms | 17 ms | 0.025 M | 18 MB | 67 ms | 0.071 M | 2.2 s, 11.1 M |
| Flat plate, 0.001 thick | 9 ms | 19 ms | 0.029 M | 18 MB | 73 ms | 0.072 M | 2.4 s, 11.3 M |
| Bent plate, 0.1 thick | 50 ms | 89 ms | 0.45 M | 19 MB | 91 ms | 0.10 M | 1.9 s, 9.99 M |
| Bent plate, 0.001 thick | 206 ms | 249 ms | 0.96 M | 19 MB | 96 ms | 0.11 M | 1.8 s, 10.0 M |
| Curved shell, 1 thick | 25 ms | 135 ms | 1.76 M | 26 MB | 229 ms | 0.27 M | 1.2 s, 7.87 M |
| Curved shell, 0.1 thick | 55 ms | 179 ms | 2.04 M | 26 MB | 241 ms | 0.29 M | 1.2 s, 7.89 M |
| Curved shell, 0.01 thick | 164 ms | 308 ms | 2.47 M | 26 MB | 262 ms | 0.32 M | 1.2 s, 7.90 M |
| Curved shell, 0.001 thick | 328 ms | 474 ms | 3.01 M | 26 MB | 267 ms | 0.32 M | 1.2 s, 7.89 M |
| Box of 450 faces | 7 ms | 187 ms | 0.59 M | 52 MB | 858 ms | 1.24 M | 2.1 s, 22.5 M |
| 480 faces, each with a hard point | 796 ms | 1.7 s | 3.44 M | 211 MB | 5.7 s | 5.84 M | 374 s, 2125.0 M |
| Box of 2,000 faces | 31 ms | 707 ms | 2.94 M | 144 MB | 2.9 s | 4.69 M | 5.4 s, 75.5 M |
| 2,000 faces, each with a hard point | 3.7 s | 7.5 s | 16.1 M | 819 MB | 28 s | 24.5 M | not finished in 20 min |

- **Cost of one face.** About 1,500 units for a face with no hard point and 7,000 to 8,000 for a face with one. So 500 faces with a hard point each take about 4 million, and 2,000 take 16 million.
- **Thickness.** The bent plate takes about twice the work at a thousandth as at a tenth. Below about a millionth of the size, rounding in the control points is as large as the wall, and the form is refused as touching itself.
- **Against the first version.** The 72-face cages took 48 million units and 7 s, the 2,000-face cage with hard points 1,380 million, 250 s and 10 GB. A flat plate of 0.1 did not build at any allowance.
- **Writing** the 2,000-face cage with hard points takes 24.5 million, more than the default allowance.
- **Reading** a saved form with hard points often takes more than the default allowance too: up to 326 million for the small cages here and 2,125 million for the 480-face one. The reader proves again where every trim lies on its face. It treats these files as any other spline solid.

## The crossing check

1,600 cages were made from ten by moving about a third of their points at random, by up to 5, 15, 30 and 60 percent of the size. Four of the ten are thin plates and shells. A separate test cut each face into 12 by 12 cells of two triangles and looked for triangles that pierce each other.

| | Count |
| --- | ---: |
| Cage not legal, not compared | 220 |
| Both say clear | 928 |
| Both say crossing | 451 |
| Only the triangles found a crossing | 0 |
| Only the kernel found a crossing | 1 |

The one that differs is a real fold: with 48 by 48 cells the triangles find it on the same face. The slowest check took 41 ms. A wall lowered onto another is clear 0.0001 mm short of it and refused with both faces 0.0001 mm past it. The tests also push one end of a box out through the other and require both faces by name.

## Limits

- Cuts and rounds of these solids are measured on [their own page](rounds-over-many-faces.md). Hollowing them is a later step of 8.9.
- Where two curved walls lie a thousandth apart, most of the work goes into telling them apart. It grows about two to four times for each ten times thinner.
