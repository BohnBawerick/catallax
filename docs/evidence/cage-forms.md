# Evidence: smooth forms from a cage

Roadmap step 8.9, the kernel's part: the recipe step `form` ([RECIPE.md section 4.28](../RECIPE.md#428-form)), its quick surface for drawing, and the check that a form does not run through itself.

## Why it is built this way

- **Root cause.** Fitting a spline to each cage face alone loses what the faces share. The fitted faces then meet at a small angle where three, five or more faces come together, and an edge has two curves with a gap between them.
- **Class covered.** Every closed cage of four-sided faces with three to eight faces at each point, up to 2,000 faces. The crossing check takes any closed skin of bicubic faces over the unit square and knows nothing of cages. The change to spline charts, which keeps a rational control point as a number instead of the sums that gave it, serves every spline face.
- **Method and source.** Catmull and Clark's refinement (1978), then Peters' construction of one bicubic spline for each face (2000). Every control point is a rational combination of the cage's points, so nothing is fitted. The crossing check halves the faces until a test on control points holds for each pair of parts, after Grinspun and Schroder (2001).
- **What it replaces.** Nothing. There was no cage before. Drawing and the solid run the same steps, so there is no second surface to keep in line.

## Volumes

The expected volumes come from a separate program: Peters' construction in numpy, integrated over the faces. OpenCASCADE 8.0.1 read each STEP file normally, found it valid with one solid and the expected number of faces, and measured it. Lengths are in mm and volumes in mm³.

| Cage | Faces | Expected | OpenCASCADE |
| --- | ---: | ---: | ---: |
| Palm stone | 6 | 225,057.1671 | 225,057.1671 |
| Grip | 56 | 101,007.4506 | 101,007.4506 |
| Pod | 40 | 203,157.4739 | 203,157.4739 |
| Three-way joint | 18 | 160,259.7428 | 160,259.7428 |
| Mouse shell | 40 | 329,174.6538 | 329,174.6538 |
| Bottle | 56 | 730,304.5908 | 730,304.5908 |
| Seven faces at a point | 14 | 147,151.3500 | 147,151.3500 |
| Eight faces at a point | 16 | 156,814.5987 | 156,814.5987 |
| Eight at a point, 100 wide and 0.8 high at the points | 16 | 1,568.1460 | 1,568.1460 |
| Seven at a point, 100 times as long | 14 | 14,715,135.0 | 14,715,134.9966 |
| Joint in inches | 18 | 138,490.3123 | 138,490.3123 |
| Box of 2,000 faces | 2,000 | 4,478,628.143 | 4,478,628.1425 |

The drawn faces of these cages, and of a 2,000-face cage with a hard point on every face, agree with the expected volumes within 1e-9 of the volume (`crates/catallax-features/tests/forms.rs`).

## Time, work and memory

Release build on a GitHub Linux machine, one process for each cage. The work limit was raised so that every cage ran to its end; the default allowance is 20 million. "Surface" is one new picture's control points after a drag. Memory is the peak after the build.

| Cage | Surface | Crossing check | Build | Build work | Memory | Write STEP | Read again |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Palm stone | 0.2 ms | 5 ms | 0.5 s | 3.5 M | 44 MB | 0.7 s | 2.2 s |
| Grip | 0.5 ms | 10 ms | 1.9 s | 14.5 M | 114 MB | 2.5 s | 3.9 s |
| Pod | 0.6 ms | 19 ms | 2.0 s | 14.7 M | 120 MB | 2.7 s | 2.7 s |
| Three-way joint | 0.4 ms | 14 ms | 1.3 s | 10.4 M | 83 MB | 1.7 s | 6.2 s |
| Mouse shell | 0.6 ms | 14 ms | 1.9 s | 14.4 M | 112 MB | 2.5 s | 2.4 s |
| Bottle | 0.5 ms | 16 ms | 1.9 s | 14.4 M | 111 MB | 2.5 s | 4.6 s |
| Seven faces at a point | 0.3 ms | 17 ms | 1.6 s | 9.8 M | 96 MB | 2.0 s | 34 s |
| Eight faces at a point | 0.4 ms | 20 ms | 1.9 s | 11.4 M | 105 MB | 2.2 s | 37 s |
| Eight at a point, 4 high | 0.4 ms | 30 ms | 3.2 s | 13.5 M | 211 MB | 4.3 s | 11 s |
| Eight at a point, 0.8 high | 0.4 ms | 59 ms | 41 s | **134 M** | 2.5 GB | 83 s | 14 s |
| Seven at a point, 100 times as long | 0.4 ms | 79 ms | 2.2 s | 11.3 M | 129 MB | 2.9 s | 62 s |
| Joint in inches | 0.4 ms | 14 ms | 1.3 s | 10.4 M | 83 MB | 1.6 s | 6.2 s |
| Box of 2,000 faces | 2.4 ms | 17 ms | 2.6 s | 18.0 M | 264 MB | 5.2 s | 5.2 s |
| 480 faces, each with a hard point | 10 ms | 576 ms | 57 s | **332 M** | 2.4 GB | 65 s | 379 s |
| 2,000 faces, each with a hard point | 43 ms | 2.4 s | 250 s | **1,380 M** | 10 GB | stopped | not run |

- The bold rows need more than the default allowance, so under it they stop for lack of work.
- The last row built. Writing it to STEP then ran out of the 14 GB the run was given, so its file and its volume in OpenCASCADE are not known.
- Reading the seven and eight-sided cages, the long one and the 480-face one again needs more than the default allowance too: 185 to 2,125 million. The reader treats them as any other spline solid.

## The crossing check

960 cages were made from six by moving about a third of their points at random, by up to 5, 15, 30 and 60 percent of the size. A separate test cut each face into 12 by 12 cells of two triangles and looked for triangles that pierce each other.

| | Count |
| --- | ---: |
| Cage not legal, not compared | 3 |
| Both say clear | 760 |
| Both say crossing | 196 |
| Only the triangles found a crossing | 0 |
| Only the kernel found a crossing | 1 |

The one that differs is a real fold: with 48 by 48 cells the triangles find it on the same face. The slowest check took 0.7 s. The tests also push one end of a box out through the other and require both faces by name.

## Limits

- A face with a hard point costs most of the work: its spline has 64 cells where an easy face has one, and each is proved on its own.
- Very thin rims need more parts for the same proof.
- Cuts, rounds and hollowing of these solids are later steps of 8.9 and are not measured here.
