# Parts with many like walls

Building, drawing, measuring, writing and placing gears, belts, pulleys, knurled parts and drilled plates. The first complaint was a gear of 100 teeth that took 30 seconds to build and 20 to export, and a belt that took 107 seconds to place. The counted work fitted the allowance of 20 million. The time did not.

## Causes

- **Every wall was compared with every other.** The segments of an outline, the edges, loops and points of a cut, the tools of a drilling step, and the faces a test ray may cross.
- **A cap was built again for every wall beside it.** The mesher stopped at the first wall that needed finer edges, split that edge and started again.
- **A cap's fast triangulation gave up on one point.** A coordinate of 4e-58 where 0 was meant, or two samples that round to one place, sent the whole cap to a method that grows with the square of its corners. Half rounds make such points, because their ends are rounded and they turn a hair more or less than half way.
- **The same sums were done again.** Pi was summed for every angle. Each arc's equations were set up for each of eleven properties. Fractions with large powers of two went through a general divisor search. The nodes of an integration rule were found and proved again for each face whose area was asked on its own.
- **A moved copy was worked out from its own numbers.** A turn fills every coordinate with long fractions, and a turn by an angle with roots.
- **A step of hardware arithmetic was charged like an exact one.** The rims of 400 holes took 36 of the 46 million units that a plate's display cost.
- **A saved part held what follows from it.** Saving proves nothing again. It wrote six tables for each spline wall, all made from its controls, and the same numbers and names again for each like wall. A gear of 200 teeth took 56 MB. Each byte was also charged about seven times, at the price of a step of exact arithmetic.

## Class

Every part whose number of walls, edges, loops or holes is large, whatever made it. Every copy that a rigid motion or a mirror placed. No step asks what kind of part it has.

## Method

- **Neighbours only.** Boxes are sorted along the axis on which they overlap least, and only boxes that share a stretch of it are compared. This is sweep and prune (Shamos and Hoey 1976, Baraff 1992). A box in hardware intervals also keeps a ray, a path or a point from faces that it does not meet.
- **Windings from hulls.** How often a loop winds round a point follows from the control hulls of its edges, with no exact decision. An edge in an open half-plane at the point crosses a ray from it as the chord between its ends does. Only loops too near the point are walked exactly.
- **A cap in one pass.** All faces name the edges they need finer, and all are split at once. The triangulation is proposed in binary64 and proved exactly: every triangle turns the right way and the edges match the outline once each. The boundary of the triangles then is the outline, so they cover its inside once.
- **Closed forms.** Integrals along a Bezier wall are integrals of polynomials with one common denominator. No quotient is reduced where only an enclosure is read.
- **A copy is its source, moved.** Mesh, every mass question and the structure behind a bounding box are read from the body that the copy was made from. A root in the turn is read only as sharply as the answer needs. A tensor is turned without the part that all its moments share, which no turn changes.
- **A box takes its outermost vertices exactly.** A wall that is nowhere past them is not read, and stands for the stretch between them. That stretch is rounded inward, so the vertices themselves always go into the box. It holds the body whatever the turn was read to. The rounding of moved corners is added to the stated bound. A tensor entry that comes out near zero needs its source sharper, and gets it.
- **A record holds what defines the part, once.** A number, a list or a name that comes again is a reference to the first (hash consing, Ershov 1958). Tables that follow from the record are made when they are first needed. Counts and references take one to three bytes instead of four or eight. Copying or hashing eight bytes costs one unit.

The papers are cited from knowledge and were not reread.

## What it replaces

The searches over all pairs in outlines, edge reuse and hole tools. The restart at the first coarse edge. The test of a cap against its convex hull. Separate meshing and measuring of turned copies. The rule that only the caps of a screw thread may keep a face without a cut. Every format of a saved part before the present one: a part saved in one of them is refused.

## Proof

Main and this change ran on the same machine, one after the other, twice. Each number is the faster of the two. Counted work is in millions of units. "Out" means that 400 million units, 20 times the allowance, did not suffice.

### Time in seconds, main to now

| Part | Build | Display | Mass | Box | STEP | Open STEP |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Gear, 20 teeth | 0.62 to 0.21 | 0.38 to 0.33 | 1.6 to 0.36 | 0.39 to 0.01 | 0.23 to 0.21 | 1.1 to 1.1 |
| Gear, 50 | 2.6 to 0.79 | 1.1 to 0.88 | 6.1 to 1.1 | 0.98 to 0.03 | 0.84 to 0.78 | 2.1 to 2.1 |
| Gear, 100 | 5.2 to 1.5 | 2.0 to 1.6 | 11.2 to 2.3 | 1.8 to 0.06 | 1.7 to 1.5 | 2.9 to 2.8 |
| Gear, 200 | 16.0 to 4.4 | 4.5 to 3.6 | 27.9 to 5.8 | 4.1 to 0.16 | 4.2 to 4.0 | 6.2 to 6.1 |
| Belt, 150 spline teeth | 0.03 to 0.03 | 1.6 to 1.0 | 0.88 to 0.48 | 0.36 to 0.01 | 0.20 to 0.19 | 0.42 to 0.41 |
| Belt, 150 round teeth | 0.09 to 0.07 | 1.6 to 0.92 | 0.75 to 0.33 | 0.04 to 0.04 | 0.44 to 0.43 | 2.8 to 1.2 |
| Pulley, 20 | 0.37 to 0.10 | 0.24 to 0.22 | 0.70 to 0.21 | 0.01 to 0.00 | 0.18 to 0.17 | 0.91 to 0.35 |
| Pulley, 50 | 0.68 to 0.18 | 2.5 to 0.35 | 1.2 to 0.36 | 0.01 to 0.01 | 0.30 to 0.28 | 1.5 to 0.57 |
| Pulley, 100 | 2.4 to 0.60 | 14.8 to 1.2 | 4.0 to 1.3 | 0.03 to 0.03 | 1.1 to 1.1 | 5.4 to 2.0 |
| Pulley, 200 | 5.4 to 1.3 | out to 2.3 | 8.5 to 2.5 | 0.07 to 0.05 | 2.5 to 2.3 | 10.8 to 4.0 |
| Knurled part, 100 flutes | 1.1 to 0.31 | 0.16 to 0.16 | 2.2 to 0.67 | 0.01 to 0.01 | 0.53 to 0.49 | 2.4 to 0.94 |
| Plate, 400 holes in the sketch | 0.09 to 0.01 | 13.1 to 4.0 | 0.24 to 0.25 | 0.02 to 0.02 | 0.07 to 0.07 | 0.09 to 0.09 |
| Plate, 400 drilled holes | 79.8 to 2.7 | 23.1 to 6.2 | 0.55 to 0.47 | 0.04 to 0.03 | 0.17 to 0.12 | 0.20 to 0.14 |

### Counted work in millions, main to now

| Part | Build | Display | Preview | Mass | Box | STEP |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Gear, 20 teeth | 0.51 to 0.06 | 2.9 to 2.4 | 2.9 to 2.4 | 0.57 to 0.54 | 1.1 to 0.01 | 1.6 to 1.6 |
| Gear, 50 | 1.3 to 0.15 | 5.1 to 4.3 | 5.1 to 4.3 | 1.0 to 0.96 | 2.0 to 0.01 | 4.0 to 4.0 |
| Gear, 100 | 2.6 to 0.28 | 11.0 to 9.7 | 11.0 to 9.7 | 2.3 to 2.1 | 3.8 to 0.01 | 7.9 to 7.9 |
| Gear, 200 | 5.4 to 0.56 | 18.7 to 16.5 | 18.7 to 16.5 | 4.8 to 4.5 | 7.0 to 0.02 | 15.9 to 15.9 |
| Belt, 150 spline teeth | 0.01 to 0.01 | 12.3 to 7.2 | 12.3 to 7.2 | 1.2 to 1.2 | 0.75 to 0.02 | 0.73 to 0.73 |
| Belt, 150 round teeth | 0.88 to 0.88 | 14.1 to 3.8 | 0.18 to 0.18 | 0.14 to 0.13 | 2.5 to 1.1 | 1.5 to 1.5 |
| Pulley, 20 | 0.88 to 0.51 | 1.6 to 0.61 | 0.02 to 0.02 | 0.07 to 0.06 | 0.26 to 0.12 | 1.3 to 1.3 |
| Pulley, 50 | 2.0 to 1.2 | 37.2 to 1.4 | 0.06 to 0.06 | 0.18 to 0.15 | 0.55 to 0.25 | 3.1 to 3.1 |
| Pulley, 100 | 3.9 to 2.3 | 133.3 to 2.7 | 0.12 to 0.12 | 0.35 to 0.31 | 1.1 to 0.49 | 6.0 to 6.0 |
| Pulley, 200 | 7.6 to 4.4 | over 400 to 5.1 | 0.24 to 0.24 | 0.66 to 0.58 | 2.1 to 0.96 | 11.8 to 11.8 |
| Knurled part, 100 flutes | 1.9 to 1.2 | 1.1 to 0.95 | 0.76 to 0.60 | 0.20 to 0.18 | 0.04 to 0.01 | 3.2 to 3.2 |
| Plate, 400 holes in the sketch | 0.07 to 0.01 | 257.4 to 16.0 | 25.7 to 3.6 | 0.31 to 0.31 | 7.6 to 2.2 | 0.14 to 0.14 |
| Plate, 400 drilled holes | 28.7 to 1.7 | 255.9 to 16.0 | 25.7 to 3.7 | 0.33 to 0.33 | 7.6 to 2.2 | 0.15 to 0.15 |

### A copy placed elsewhere, seconds, main to now

| Part | Display, turned in space | Mass, turned in space | Display, turned 17 degrees | Box, turned 17 degrees | Mass, turned 17 degrees |
| --- | ---: | ---: | ---: | ---: | ---: |
| Gear, 20 teeth | 1.3 to 0.32 | 7.3 to 0.44 | 1.2 to 0.32 | 1.8 to 0.02 | out to 0.79 |
| Gear, 50 | 4.5 to 0.88 | 29.4 to 1.2 | 4.1 to 0.91 | 6.4 to 0.04 | out to 2.3 |
| Gear, 100 | 13.5 to 1.6 | 71.5 to 2.3 | 8.2 to 1.6 | 16.1 to 0.08 | out to 4.6 |
| Gear, 200 | 37.0 to 3.4 | 159.9 to 6.1 | out to 3.6 | out to 0.20 | out to 11.2 |
| Belt, 150 spline teeth | 1.4 to 1.1 | 4.2 to 0.52 | out to 1.1 | 3.5 to 0.02 | out to 0.52 |
| Belt, 150 round teeth | out to 0.93 | 4.3 to 0.35 | out to 0.95 | 0.13 to 0.05 | out to 0.35 |
| Pulley, 20 | out to 0.22 | 2.1 to 0.21 | 0.48 to 0.22 | 0.02 to 0.01 | out to 0.52 |
| Pulley, 50 | out to 0.36 | 4.1 to 0.39 | out to 0.36 | 0.04 to 0.01 | out to 0.94 |
| Pulley, 100 | out to 1.2 | 13.1 to 1.3 | out to 1.2 | 0.12 to 0.05 | out to 3.2 |
| Pulley, 200 | out to 2.4 | 26.3 to 2.6 | out to 2.4 | 0.25 to 0.09 | out to 6.2 |
| Knurled part, 100 flutes | 0.23 to 0.15 | 6.3 to 0.67 | 0.69 to 0.16 | 0.06 to 0.02 | 8.9 to 1.6 |
| Plate, 400 holes in the sketch | out to 3.9 | 0.86 to 0.26 | out to 4.0 | 0.09 to 0.03 | out to 0.25 |
| Plate, 400 drilled holes | 24.9 to 6.0 | 2.0 to 0.46 | 11.5 to 6.0 | 0.17 to 0.05 | out to 0.46 |

### Saving a part and reading it back, main to now

| Part | Size in MB | Save, seconds | Save, millions of units | Read, seconds | Read, millions of units |
| --- | ---: | ---: | ---: | ---: | ---: |
| Gear, 20 teeth | 5.5 to 0.52 | 0.15 to 0.02 | 41 to 1.46 | 0.07 to 0.01 | 18 to 0.23 |
| Gear, 50 | 14 to 1.4 | 0.34 to 0.04 | 98 to 3.82 | 0.15 to 0.03 | 45 to 0.64 |
| Gear, 100 | 28 to 2.6 | 1.0 to 0.13 | 197 to 7.47 | 0.38 to 0.09 | 90 to 1.19 |
| Gear, 200 | 56 to 5.4 | 1.7 to 0.22 | 395 to 15 | 0.76 to 0.14 | 180 to 2.44 |
| Belt, 150 spline teeth | 3.0 to 0.28 | 0.06 to 0.01 | 22 to 0.92 | 0.03 to 0.01 | 9.58 to 0.12 |
| Belt, 150 round teeth | 2.2 to 0.54 | 0.03 to 0.01 | 16 to 1.34 | 0.02 to 0.01 | 7.25 to 0.23 |
| Pulley, 20 | 0.70 to 0.15 | 0.01 to 0.00 | 4.99 to 0.29 | 0.01 to 0.00 | 2.57 to 0.07 |
| Pulley, 50 | 1.7 to 0.37 | 0.03 to 0.01 | 12 to 0.71 | 0.03 to 0.01 | 6.13 to 0.18 |
| Pulley, 100 | 3.3 to 0.72 | 0.04 to 0.01 | 23 to 1.41 | 0.05 to 0.02 | 12 to 0.36 |
| Pulley, 200 | 6.7 to 1.4 | 0.11 to 0.04 | 46 to 2.80 | 0.11 to 0.04 | 24 to 0.68 |
| Knurled part, 100 flutes | 2.4 to 0.52 | 0.04 to 0.01 | 18 to 1.00 | 0.04 to 0.01 | 8.89 to 0.25 |
| Plate, 400 holes in the sketch | 1.1 to 0.21 | 0.01 to 0.01 | 7.90 to 0.64 | 0.01 to 0.00 | 3.51 to 0.09 |
| Plate, 400 drilled holes | - to 1.8 | out to 0.10 | over 400 to 5.51 | - to 0.05 | - to 0.77 |

Drawing or weighing a part that was read back costs what it does for a part just built.

- `crates/catallax-app/tests/like_walls.rs` measures a gear, a pulley and a plate at 4 and 16 times the walls. No stage may cost more than twice as much for each wall. It keeps the plate of 400 holes inside the allowance, and the saving and reading of a gear of 200 teeth. It draws, measures and boxes a pulley turned in space, turned by 17 degrees and mirrored, and compares volume, centre and moments with formulas.
- `crates/catallax-app/tests/moved_bounds.rs` boxes ten parts where they were built and after turns by fractions, turns by degrees, mirrors, and as copies of copies. Every vertex is inside its box and no box has a mark. A longer run made 1,500 such copies and compared every vertex exactly. Three copies turned by three angles are boxed for 0.7 million units together. Volume, area, centre and moments of each copy are asked one by one and agree with its source.
- A block, a part with a spline wall, a curve and a surface are saved, opened and saved again: the same bytes, and the same answers, measures and STEP bytes. Only the present format is read, since no part was ever saved in an older one.
- The recorded answers of the 477 frozen requests and the rebuild corpus are unchanged, byte for byte. The capability tier passes.
- The STEP files and the volumes of all 13 parts in the tables are the same as main's, to the last byte and digit.
- The baseline of 26 builds has the same shapes and the same STEP files. 20 of the 26 cost less work and none costs more. The gates for edit speed and for changed displays pass.

## Changed answers

- **Better.** Displays that ran out now finish: plates of 400 holes, pulleys of 50 teeth and more, and their turned copies. A circle of 500 m radius draws inside the allowance. A box of a part with walls inside its corners holds the corners to the last digit, and a plate on a foot has lost a needless accuracy mark. Volume and centre of a turned gear are answered, where they ran out. Saved drilled plates are a fifteenth of their size, because the repeated cap builds and probes left their points in the model.
- **Neutral.** The caps of pulleys have more triangles, because they now get the Delaunay triangulation and not the fallback. Faces that a cut leaves whole take other internal numbers. Three STEP test files and two display digests change by those numbers alone. Saved bytes differ, and a version with another format refuses them by name.
- **Worse.** None found.

## Limits

- An application that makes a moved copy of a body should call `moved` on the mesh and the mass it has. Asking again costs a mesh of the source.
- Writing the STEP file of a gear is hardly faster, 1.5 seconds for 100 teeth. Most of it is fitting a curve for each edge on each wall.
- A saved part still holds what each step built, not only the result. Saving grows evenly with the walls: a gear reaches the allowance at about 260 teeth of 14 walls each.
- The display of 400 holes takes four to six seconds and has 206,000 triangles.
- The times in the tables are those of the kernel on a GitHub runner. In the application, placing the first belt of 130 teeth in an assembly went from 17 to 10 seconds, and placing it again or moving it takes no kernel time. What is left there is mostly the application asking twice.
- From 150,000 edge samples on, each one is charged for the memory it takes, so that a circle of kilometres still stops in time.
