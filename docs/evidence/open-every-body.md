# Every body opens

`open_step` could end a readable file as loose surfaces. It now gives each body a tolerant solid first and tries proofs with the work that is left. The files below are other people's work, so none is stored here.

## Root cause and class

- **Root cause.** The opening tried its dearest answers first. A proof or a measured pass can cost any amount of work, and one that ran out took the plain answer with it. The class is every STEP body, not the files that showed it.
- **Method.** One reader takes the source's own forms in binary64 and needs only points and nearest points: the basis functions of Piegl and Tiller, *The NURBS Book* (A2.1 to A2.3), and Newton's method for the nearest point (section 6.1). On a spline the method starts in each span whose box of control points could hold a nearer point, so none is left out. Its cost grows with the edges. It runs before any proof.
- **What it replaces.** The as-written measured pass, its repair pass inside an opening, the work counts they shared for each edge, and the work an earlier version of this change kept back for a last pass. `admission::import_step` keeps the one measured pass, with repairs.

## Result

Both revisions ran `open_step` and `apply_source` at the default allowance of 20 million, one thread a file. "Whole" means every body the file declares solid came in as one. "Before" is `20c846907`. The census files are the 822 that pass the [phase 6 check](../research/step-census-phase-6/README.md). The parts library is the [FreeCAD library](https://github.com/FreeCAD/FreeCAD-library) at `abe9eaf52`, 2,899 distinct files under 12 MB. It was fetched after the reader was written, as a check on files that did not lead to it. On its first run 2,823 of the 2,830 files that could be read opened whole, against 2,214 before. What was left led to the last five cures [below](#other-causes-found-on-the-way), so the figures in the table are not blind.

| | 422 public files | 822 census files | Parts library, 2,893 files with a solid |
| --- | ---: | ---: | ---: |
| Open whole, before | 246 | 781 | 2,214 |
| Open whole, now | 422 | 822 | 2,888 |
| Did not open at all, before and now | 0 and 0 | 0 and 0 | 64 and 0 |
| Import exact (`apply_source`), before and now | 137 and 137 | 538 and 538 | not run |
| Bodies in a lower tier than before | 0 | 0 | 0 |
| Openings that ran out of work, before and now | 185 and 0 | 41 and 0 | 622 and 0 |

No file that imported exactly is lost, and no body dropped a tier. Work is down 14% over the first two sets and 30% on the library.

## Every kind the standard defines

[`step_kinds.rs`](../../crates/catallax-import/tests/step_kinds.rs) makes one part for each curve and surface kind of ISO 10303-42 and opens it on an allowance no proof fits in.

- **Curves read:** line, circle, ellipse, hyperbola, parabola, polyline, B-spline with written, uniform, quasi-uniform and Bézier knots, rational B-spline, trimmed, composite, boundary, replica, 3D offset, and surface, intersection, seam and bounded surface curves.
- **Surfaces read:** plane, cylinder, cone, sphere, torus, both parts of a degenerate torus, linear extrusion, revolution, B-spline in the same five forms, rectangular trimmed, curve bounded, rectangular composite, offset and replica.
- **Not read, and named in the refusal:** clothoid, circular involute, 2D offset, and the two surfaces swept along a guide curve. A u/v curve standing alone as an edge is refused too. The solids of AP203, AP214 and AP242 may not use them for an edge or a face, and OpenCASCADE's `StepToGeom` has no reader for them.

## One statement of each form

The first version of the binary64 reader had rules of its own for the forms that hold, trim or turn others, beside those of the exact charts and of the recogniser. A review found files where they disagreed: an arc over the start of its circle read as the other arc, a closed rim read as a point, two forms refused that had opened, and a surface that holds itself ended the process. None of the files above has such an arc, so their counts could not show it.

- **Root cause.** Each reader stated the rules again, and each left some out. The exact charts ignored a trim's sense too, so an edge on a curve trimmed backwards, an offset of one, and a face on a surface trimmed backwards were wrong in both.
- **Class.** Every curve and surface that holds another, every trim, and every closed curve that an edge or a trim passes the start of.
- **Method.** [`rules.rs`](../../crates/catallax-import/src/geometry_source/rules.rs) says each rule of ISO 10303-42 once: how deep forms may nest, which way a trimmed curve runs and a trimmed surface faces, which way of writing a trim's end counts, how a run passes the start of a closed curve, what an edge's vertices say, which values have a point, how a replica is moved, scaled and mirrored, and which part of a ring a surface is. The binary64 reader, the exact charts, their carriers, the recogniser and the passes over them ask there.
- **What it replaces.** Two copies of the edge range, two of the trim, seven loops with their own nesting limits, and the refusals of a zero semi-angle, a negative focal distance and a `VECTOR` of no length.
- **Replicas.** Both readers divided by the scale of a replica's operator, where the standard multiplies, and dropped a mirror. No file of the sets has one.
- **Offsets of offsets.** A surface and its offsets share their normals, so a stack of them is read as one offset by their sum. Read one inside the other, each cost three times the one under it.
- **Closed curves that do not repeat.** An edge or trim over the start of a closed spline, polyline or composite keeps its side. The display and the written file follow it.

[`step_ways.rs`](../../crates/catallax-import/tests/common/step_ways.rs) writes 168 solids: each form in both senses, over the start and clear of it, trimmed by parameters, by points and by both, a whole turn away and a digit short, with zero and negative values where the standard has them, and one in another. The edges of each are compared with the true ones, and its drawn volume with the true volume. OpenCASCADE 8.0.1.1 read the same files. It gives the true volume for 99 and no solid for 53: composites, replicas, closed polylines, negative focal distances and vectors of no length, which it does not read. The other 16 are forms it reads by a rule of its own:

| Written | OpenCASCADE |
| --- | --- |
| `RECTANGULAR_TRIMMED_SURFACE` with senses that differ, 5 files | keeps the normal of the basis. The standard turns it with the parameters |
| Closed rational spline used over its start, 9 files | volume short by 0.2%, and by 17% for one rim |
| A part of a self-crossing ring without edges, 2 files | the whole ring |

Curves trimmed backwards, and the surfaces swept from them, agree in both senses.

## Broken files

[`step_damage.rs`](../../crates/catallax-import/tests/step_damage.rs) breaks real files and the generated ones at random and opens what is left: another number, reference, flag or name in the place of one, a value past what binary64 holds, or a stretch of the text gone. The test runs 16,000 files. Two runs of 220,000 more, 20,000 in each at the full allowance, ended with no panic, no spent stack and no file over two minutes. On the way it found four faults, each cured for its class:

- The recogniser followed a curve inside a curve without a limit.
- The Part 21 parser followed lists inside lists without a limit. Sixty-four is the limit now.
- An exact arc whose ends run against its line or conic ended the process. It is refused, as one on a spline was.
- Holding a number between limits ended the process where a limit had run over. It has an answer now, in every reader.

A point is paid for before it is worked out, so an allowance also holds for a form whose one point costs more than all of it.

## The gap that is stated

Seventeen fixed stations did not see an edge that left its face between two of them. Both the opening and `import_step` stated 0.0000001 mm for an edge 0.2 mm off. The number of places now follows from the forms: a curve piece of degree p on a surface of degree k is settled by kp + 1 places, and each further piece by its own freedoms (de Boor, *A Practical Guide to Splines*, chapter XIII). A swept or spline surface has no small degree and counts as a quadric, with each patch the edge crosses a piece of its own. The widest gap found is then climbed to its top. A search that starts from the point beside it is taken as nearest only where it ends on the edge. Taken wherever it ended nearly as close as the one before, each could be a little farther than the last, and a gap of 0.06 mm was stated as 0.24. The same part now states 0.2 mm in both.

This is a measurement and not a proof, and the evidence says so: "the widest gaps measured, at N points of the body's edges. Nothing is proved between the points." `numerical::edge_proof` bounds a whole edge, but it reads a numerical definition with a u/v curve for each use, which a body has only after the later proofs.

A gap has no upper limit here, as before. A part whose edge is half a millimetre off its face opens and says so.

## Other causes found on the way

| Cause | Class | Cure |
| --- | --- | --- |
| A placement's missing or parallel reference direction was refused, or read in two ways | every placement | one rule for all readers, as `StepToGeom::MakeAxis2Placement3d` falls back |
| The two parts of a self-crossing ring were told apart by refusing one | degenerate tori | one carrier, which keeps the part the file asks for |
| A unit factor written without its type was refused | files in inches from some older writers, 44 in the library | the unit beside it says what it is |
| Text outside UTF-8 was refused | names in Latin-1, 20 files in the library | such a file is read as Latin-1 |
| Splines over degree 15 had no form | every degree OpenCASCADE writes | up to 25, its limit |
| The nearest-point search started from samples, and missed the right turn of a thread | carriers that pass a point more than once | spans searched by the boxes of their control points, nearest first |
| Near a pole the angle is known only to rounding over the distance from the axis, so a straight meridian came out askew and OpenCASCADE rejected the face | faces that reach the axis they turn about | the best-known angle is carried along the edge where the stations agree within that |

## Every edge beside OpenCASCADE

After the rules became one statement, both sets ran again on the version before it and on this one. Whole and exact counts, tiers and stated tolerances are the same for every body, and work is up by 0.01%. All 1,244 files were written back, and OpenCASCADE finds every solid in them valid, as many as in the source, with volumes that agree within 1e-5 on all but four turbine files (tur-004, tur-005, tur-006 and tur-009). Those four differed before too.

Five points of each of the 307,572 edges were compared with OpenCASCADE's edges. All but 269 are the same within 0.001 mm. Those 269 lie on its edges, which it had cut in pieces or started elsewhere. For the files that hold them, 16,459 circles and ellipses were worked out again from the text by the standard's formula, and all agree. **No file in either set used a wrong arc**, before or after: only 13 of their curves are trimmed.

## Work and memory

Measured in pairs, the least CPU time of three runs a file, on the Oracle station with ten files at once:

| | Before | Now |
| --- | ---: | ---: |
| CPU time, 1,244 files | 1,168 s | 1,001 s |
| CPU time, the 1,027 files that opened whole before | 720 s | 591 s |
| Sum of peak memory, 1,244 files | 33.2 GB | 34.9 GB |
| Largest peak | 340 MB | 439 MB |

Time is down 14%. The median file that opened whole before takes 3% longer, because its tolerant solid is made before the proof that replaces it.

Peak memory is up 5%. Thirteen public files account for 1.4 of the 1.8 GB. Their proofs used to be cut off when the measured pass had spent the work, and now run to their own end. The median file is unchanged. Giving those proofs less work would win the memory back and lose proofs, so they keep it.

Reading a file charges a unit for four bytes. It charged one a byte, which made tur-001's reading 14.2 million. Parsing takes about 20 ns a byte, and a unit of other work took about 75 ns.

## Shapes

Bodies were written back to STEP and read by OpenCASCADE 8.0.1.1 beside their source.

| | Files written | Solids OpenCASCADE rejects |
| --- | ---: | ---: |
| Public, census and assembly files with a tolerant body | 394 | 0 |
| Every third library file with a tolerant body | 419 | 1 |

The one it rejects, `lib-0397`, has a corner 0.52 mm from its edge in the file. Every file has at least as many solids as OpenCASCADE finds in its source. The volumes agree within 1e-4 of their value on all but four: tur-006 (8.1e-4), tur-005 (1.2e-4), `lib-0397` (3.8e-3) and `lib-0130` (4.1e-3), where OpenCASCADE finds six of the ten solids the file declares. Twenty more files opened but were not written as a whole document. In 15 the file ties a part to no product, and in five another body of the file has no solid.

The widest tolerances were compared with OpenCASCADE's own for the same solids. That found the sampled search, which had stated millimetres that were not there. The figures now agree: 16.8248 mm in `lib-0408`, 1.1484 mm for its second body, 0.52 mm in `lib-0397` and 0.0596 mm in `lib-0175`. Those gaps are in the files.

## Public assemblies

The 17 AP214 files of STEPcode's AS1 family (`data/ap214e3` at `24783b448`) ran the same way. OpenCASCADE finds a solid in 12, and all 12 open whole; six did before. The other five hold no body, and neither reader finds one.

## What is left

- Five library files still hold a body that comes in as surfaces: `battery-holder-4-AAA`, `battery-holder-8-AAA`, `Yellow_wheel_65mm`, `DCMotorEncoder` and `CatNozzle`. The first two write shells with free edges and call them solids. In the others four or more faces meet in one edge, where the solid touches itself. The checks want two faces at every edge. The general cure gives each pair of faces an edge of its own, paired by the angle at which the faces leave it. That is a change to what every solid here may be, so it is not patched in.
- The display of some tolerant bodies leaves out a face or encloses too little. Measured openings of the same bodies draw the same, so this is the display's fault.
- With no allowance set, tur-001 opened in 170 s and 1.5 GB before this change and on its first version. The 32 GB that SolidDraft was seen to use for it is not spent in this path.
