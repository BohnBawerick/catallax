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

## The gap that is stated

Seventeen fixed stations did not see an edge that left its face between two of them. Both the opening and `import_step` stated 0.0000001 mm for an edge 0.2 mm off. The number of places now follows from the forms: a curve piece of degree p on a surface of degree k is settled by kp + 1 places, and each further piece by its own freedoms (de Boor, *A Practical Guide to Splines*, chapter XIII). A swept or spline surface has no small degree and counts as a quadric, with each patch the edge crosses a piece of its own. The widest gap found is then climbed to its top. The same part now states 0.2 mm in both.

This is a measurement and not a proof, and the evidence says so: "the widest gaps measured, at N points of the body's edges. Nothing is proved between the points." `numerical::edge_proof` bounds a whole edge, but it reads a numerical definition with a u/v curve for each use, which a body has only after the later proofs.

A gap has no upper limit here, as before. A part whose edge is half a millimetre off its face opens and says so.

## Other causes found on the way

| Cause | Class | Cure |
| --- | --- | --- |
| A placement's missing or parallel reference direction was refused, or read in two ways | every placement | one rule for all readers, as `StepToGeom::MakeAxis2Placement3d` falls back |
| The two parts of a self-crossing ring were told apart by refusing one | degenerate tori | one carrier, and the edges say which part |
| A unit factor written without its type was refused | files in inches from some older writers, 44 in the library | the unit beside it says what it is |
| Text outside UTF-8 was refused | names in Latin-1, 20 files in the library | such a file is read as Latin-1 |
| Splines over degree 15 had no form | every degree OpenCASCADE writes | up to 25, its limit |
| The nearest-point search started from samples, and missed the right turn of a thread | carriers that pass a point more than once | spans searched by the boxes of their control points, nearest first |
| Near a pole the angle is known only to rounding over the distance from the axis, so a straight meridian came out askew and OpenCASCADE rejected the face | faces that reach the axis they turn about | the best-known angle is carried along the edge where the stations agree within that |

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
