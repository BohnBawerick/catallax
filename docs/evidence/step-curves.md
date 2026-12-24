# More STEP curves and surfaces

A plain M3 hex nut from Claude 3D Builds did not open exact, because the reader refused the hyperbolas where its chamfers meet its flats. An investigation of 422 public files listed the other curves and surfaces the reader lacked and the kernel already had. This change reads them. The files are other people's work, so none is stored here.

## Result

Both revisions ran `apply_source` and `open_step` on every file at the default allowance of 20 million, one thread per file. "Exact" means `apply_source` returned a part within the allowance. This change includes the [rounding repair](public-part-rounding.md), whose own count is given beside it. The census files are the 822 that pass the [phase 6 check](../research/step-census-phase-6/README.md).

| Files | Exact on `123d6a38b` | With the rounding repair | With this change too | Lost |
| --- | ---: | ---: | ---: | ---: |
| 422 public files | 40 | 72 | 94 | 0 |
| 822 census files | 277 | 464 | 500 | 0 |

- The nut (nir-071) opens exact with a volume of 43.899402826 mm³. It has 11 faces and takes 10.4 million units of work.
- Main has the rounding repair since 8c7e31f95. This change was measured on top of it.
- No public file that was exact on `123d6a38b` has another volume or repair record.
- No file opens worse than before. Ten open better: nine with one more certified solid, and one as a solid where it was loose surfaces.
- At the default allowance, `open_step` still leaves loose surfaces in 176 of the 422 files. 24 of those import exactly, and the other 152 run out of work. With the limit off, every body of all 422 files opens as a solid. The slowest, an assembly of 34 bodies, takes 458 seconds on one thread.
- The needle valve body (tur-004) now draws whole. Its display left out a sphere with six round openings, because the seam it was cut along ran through one of them.

The volumes of the 54 newly exact public files and of 222 of the 223 newly exact census files agree with OpenCASCADE 8.0.1.1 to within 5e-9 of their value, except on two. (Measuring census file 00004229 needs more than the default allowance.) Where the usual integration was off, on aut-014 and the four aet files, its adaptive one was used. The nut differs by 8e-9 and umb-017 by 3.3e-8. OpenCASCADE records the nut's edges as loose by up to 1e-5 mm and umb-017's by up to 4.6e-4 mm, which is enough to explain both. The tests compare a nut and a bar cut on the slant with volumes worked out by hand, to 1e-9.

## Faces that reach a ring's axis

Review found one face this change read as exact with the wrong volume: the outer part of a ring of radii 3 and 5, from a rim down to the ring's axis, measured 923.55 mm³ for 211.98. The ring surface has no smooth point on the axis, so such a face is now refused and opens approximate. No file of either set has one. After the fix every answer on the 1,244 files is the one before it.

Against main at 8c7e31f95, exact files go from 72 to 94 of the public files and from 464 to 500 of the census files, and `open_step` leaves no loose surfaces in 246 public files where it was 245, and in 781 census files both times. All 594 files that import exactly, 1,117 bodies, agree with OpenCASCADE 8.0.1.1 to within one part in a million. Census file 00004229 was measured with a larger allowance.

With the [extruded walls](../../crates/catallax-import/src/prism.rs) proof merged in, 137 public and 538 census files import exactly, none is lost, the counts that open whole stay at 246 and 781, and all 675 exact files agree with OpenCASCADE within the same bound.

## What still opens approximate

- **Pointed domes** (nir-020, nir-077, nir-084 and nir-085). Each revolved arc has its centre 0.015 to 0.034 mm past the axis, so it sweeps a pointed shape and not a sphere. The kernel has no surface for that.
- **The hex socket of tur-003.** Four faces meet at each corner of the socket, and no four planes with the written directions pass through one point.
- **Threads and other splines** (tur-002, tur-004, tur-006, nir-013, nir-014 and aar-003). The hyperbolas are read, but nothing in a solid with a spline face or edge is rebuilt where its faces meet.
- **Tilted cones beside cylinders** (nir-034 and nir-035). Their edges are built, but one pair of faces needs a proof that the kernel lacks. nir-005 also stops on a face pair.

## Tests

[`step_curves.rs`](../../crates/catallax-import/tests/step_curves.rs) generates a hex nut, a bar cut on the slant, discs rounded by a ring that touches or crosses itself, revolved arcs, hollow blocks and a turned block with a bore. Each volume is compared with a hand formula. The refusals cover a hyperbola off its cone, the inner part of a ring, and hollows that leave the solid or each other.
