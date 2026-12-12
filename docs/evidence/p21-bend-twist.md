# P21 evidence: general bend and twist with an enclosed refit error

P21 widens bend and twist ([RECIPE.md section 4.20](../RECIPE.md#420-bend-and-twist)) from planar faces with straight edges to the bodies the numerical embedding accepts, and to bodies that are already numerical. It also replaces the sampled fit check with a proof. Every refitted face and edge carries an upper bound on its distance from the true warped geometry over its whole range, and every edge tolerance of the result is a proved bound. This is the kernel half; the SolidDraft half is a separate task.

The design section was written before the code. Where the build ended up different, the section says so.

## Design

### What is bounded

A warp is a map `W` of space. A source face has a surface `S(u, v)` and a source edge has a curve `C(t)`. The warped face is `W(S(u, v))` and the warped edge is `W(C(t))`. Neither is a spline, so each is replaced by a B-spline over the source's own parameters, `F(u, v)` and `G(t)`. The refit error of a face is the largest `|F(u, v) - W(S(u, v))|` over the face's fitted parameter box, and that of an edge the largest `|G(t) - W(C(t))|` over its range. These two numbers are what the build encloses. They are parametric distances, so each also bounds the distance between the two point sets.

`W` is the recipe's map, not its binary64 copy. The axis, the direction across it, the angle and the radius enter the proof as intervals round their exact values.

### What is refitted, and what is kept

Topology, keys, face origins and every face's u/v chart carry over, as in the first build. A face keeps its trims because `F` is fitted over the source's parameters. For each use of an edge on a face the face copy is the u/v curve of the source at the edge's parameter:

- the source's retained u/v curve, unchanged, where it has one;
- the straight u/v segment between the trim's ends for a line on a plane, a ring or a seam on an analytic face, where the source's copy is that segment;
- for a circle or a spline on a plane, the curve's plane coordinates. A spline keeps its knots and weights and has its control points projected. A circle is fitted as a quintic over its angle.

The fitted parameter box of a face is the box round its trim ends and the control points of its u/v curves, cut back to the source's knot domain for a spline source.

### The fit

Fits interpolate, as before. A source without interior knots (a plane, a cylinder, a cone, a sphere, a torus, an elliptic cylinder, a line, a circle) gets the first build's fit: not-a-knot interpolation at equally spaced nodes, the spans doubled from four until the fit passes. The first build's two cases keep their span counts.

A spline source adds its own knots. The warp of a piecewise polynomial is only as smooth across a knot as the source is, and a cubic that is smoother than its target there loses its fourth-order convergence. So:

- every distinct interior knot of the source inside the box is a node of the fit;
- where the source is C2 or better the fit has a single knot;
- where the source is C1 the fit has a double knot and interpolates the first derivative there as well, so it is C1 by construction;
- where a source surface is only C0 inside one face the build refuses (`deform.unsupported-face`). A logical spline face must be G1 across its knots, and a fit with a triple knot is not, so admission would split the face. A source curve that is C0 at a knot is fitted in pieces joined C0, as the embedding joins traced pieces.

Two things changed while building.

**Circles are quintic, faces stay cubic.** A turn of a circle of radius 3 needs about 200 cubic spans at the fit target and 32 quintic ones. Circular edges and the u/v copies of circles are therefore quintic. Faces were tried as quintics too and went back to cubics: the atlas admission and the STEP writer cost about forty times more for a quintic cell than for a cubic one, more than the cells saved. The hole wall of the drilled plate below took 28.7M work to build and 40.9M to export as a quintic, and 10.7M and 12.9M as a cubic.

**Fine fits grow by their order.** Past 64 spans a fit without source knots grows by the factor its order of convergence asks for, with a tenth to spare, in place of doubling. A full turn then takes 200 spans, not 256.

### The enclosure

Take one cell of a face: a rectangle of the box between neighbouring nodes in both directions, or a quarter of one after subdivision. On it `F` is one polynomial and the source is one smooth piece. Write `T = W(S)`, `m` for the cell's middle, `hu` and `hv` for its half widths, and `d` for the fit's degree.

1. **Taylor polynomial of the target.** Interval arithmetic on truncated power series (jets) gives enclosures `t_ij` of `T`'s normalised derivatives at `m`, for `i, j <= d`. The same arithmetic seeded with the whole cell gives enclosures of the next ones over the cell: `R_u` of the derivative of order `d + 1` in `u`, and `R_i` of the one of order `i` in `u` and `d + 1` in `v`.
2. **Remainder.** Taylor's theorem in `u` and then in `v` gives, for every point `(m_u + a, m_v + b)` of the cell, `T = sum_{i,j<=d} t_ij a^i b^j + r` with `|r| <= hu^(d+1) |R_u| + sum_{i<=d} hu^i hv^(d+1) |R_i|`, component by component.
3. **The fit's part.** `F`'s own coefficients `f_ij` at `m` come from de Boor's recurrence. They are complete, because `F` has degree `d` on the cell. The difference `sum (f_ij - t_ij) a^i b^j` is a polynomial with interval coefficients. Its range over the cell lies in the hull of its Bernstein coefficients.
4. **Bound.** The cell's bound is the norm of the three component bounds, each the largest Bernstein magnitude plus the remainder, rounded up. The face's bound is the largest over its cells.

The remainder is a term of the fit's own order, the size of the fit error itself. Interval overestimation multiplies it by a small factor. It does not add a term that only a much finer subdivision removes, which is what a mean-value form does at a nanometre target. A cell that fails is quartered up to two times before the fit is refined.

The jets are bivariate, to the sixth power of each variable, with double-precision interval coefficients rounded outward. An edge uses them with one variable.

A fit is accepted when its sampled error is within a quarter of rule T2's target, as before, and its proved bound is within half of it.

Two details were settled while building.

**Sines and cosines.** The design took them from the kernel's ball arithmetic. That was correct and slow: a curved face asked for several per cell, each a multi-precision series. They are now enclosed in outward-rounded binary64: the argument is reduced by quarter turns, with pi over two as the two neighbouring binary64 values that hold it, and each function is its Taylor polynomial with Lagrange's remainder. A test holds the result against the ball arithmetic.

**Spline sources.** De Boor's recurrence on a parameter that is a whole cell loses the cancellation between neighbouring control points, and the lost width grows with each derivative. The second derivative of a smooth fitted face came out as plus or minus 0.8 where it is under 0.001. A spline piece is therefore expanded at the cell's middle, where only rounding enters, and moved to the cell by a Taylor shift. Its coefficients then spread by the cell's width times the next derivative.

### Tolerances

The stored tolerance of an edge is a bound on the gap between the edge's 3D curve and its face copies. The design proved it on the result with the kernel's whole-range edge prover. That prover is a mean-value form. It took 12 s of a 14 s build on the twisted bar, proved 9.0e-6 mm against a cap of 1e-5 mm where the gap is about 2e-7 mm, and did not finish inside 100M work on a cylinder wall.

The build now derives the bound. For a use, `|G(t) - F(c(t))| <= e_edge + e_face + L g`, where `e_edge` and `e_face` are the two refit bounds, `g` is the gap of the source use and `L` bounds the warp's stretch along the edge. A twist has stretch `1 + rate x distance from the axis` at most, and a bend `max(1, u / R)`; both are enclosed over the source edge. Each use of the result is a derived copy under a new rule, `CopyRule::WarpRefit`, so admission stores the bound without rule T4's margin and does not measure the use.

The source gap `g` is proved one of three ways:

- a numerical source states it, where the use's record is a whole-range proof or a derived copy's bound, and the face copy is the source's own;
- on an analytic face it is enclosed as a fit is: the gap `C(t) - S(c(t))` is expanded to the fifth power on each cell between the knots of the curve and of its copy, with the sixth as remainder;
- on a spline face it comes from the kernel's edge prover, within rule T2's target for an exact source.

A use whose gap cannot be proved refuses the build. The kernel's own gap search, `audit_derived_copies`, then finds no use of the tested bodies outside its stated bound.

### The bend's domain

The first build read the bend's two domain rules (the body stays on the neutral plane's side of the axis, and spans less than a turn) off the vertices, which is exact for a polyhedron and still used for one. On a curved body the vertices do not bound the faces. There the rules are decided on interval enclosures of the source surface over cells of each face's box, quartered where an enclosure is undecided. A box that reaches the axis refuses even where the trimmed face would not.

### What refuses

- A source the numerical embedding does not take: more than one shell, a whole sphere or torus, a face with no boundary.
- A spline face that is only C0 across a knot inside the face, as above.
- A face whose warped chart is not regular over its whole box, such as a cone with its apex. The atlas admission refuses it.
- A fit that needs more than 256 spans a side.
- An edge use whose source gap is not proved.

### What comes from solidcore

The loop that refits until a certificate holds, and the certificate's work stack of cells that are cut where a bound fails, are adapted from solidcore's `deform_brep` ([attribution](../THIRD-PARTY.md#solidcore-deformation-refit)). So are the rules that each fit takes a fraction of the tolerance and that a tolerance grows only to a proved bound. The certificate differs. solidcore encloses the error with a mean-value form and a second-order Taylor form, at a default tolerance of 0.01 mm. At rule T2's 1e-6 mm that needs cells a small fraction of a span wide. The remainder above certifies a whole span or a quarter of one. solidcore's positive-volume check is replaced by the warp's own Jacobian: the twist's determinant is one and the bend's is `u / R`, positive on the domain the build checks.

## Results

Measured on a cloud build host at the final revision. Work is the kernel's deterministic count; it does not depend on the host.

### The first step: a box bent by a small angle

`every_refitted_face_of_a_gently_bent_box_stays_within_its_enclosed_bound` bends a 30 by 2 by 20 plate round a 400 mm radius, a turn of 4.3 degrees. It was written first and failed on the first build, which stated no bound. Its judge reads each fitted spline through the kernel's evaluator at 961 locations a face and 201 an edge that the fits never saw, and compares it with the bend's closed form on the box's own planes and lines.

| Face | Proved bound (mm) | Largest sampled error (mm) |
| --- | ---: | ---: |
| The two faces that stay planar | 7.5e-11 | 1.1e-13 |
| The four bent faces | 1.79e-7 to 1.80e-7 | 8.5e-8 to 8.7e-8 |

Every edge passes the same check. The bounds are about twice the largest error found.

### The first build's two cases

| Case | Build work at main | Build work now | Export work at main | Export work now | Largest tolerance at main (mm) | Now (mm) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Bar 10 by 10 by 100, twisted 90 degrees | 4,060,120 | 4,036,612 | 4,038,912 | 4,038,912 | 1.0e-7 | 3.0e-7 |
| The same, twisted 120 degrees | 4,388,893 | 4,366,425 | 4,064,485 | 4,064,485 | 1.0e-7 | 9.5e-7 |
| Plate 30 by 2 by 20, bent round 20 mm | 2,955,580 | 2,932,072 | 2,767,052 | 2,767,052 | 1.0e-7 | 7.4e-7 |

The work falls by under one percent: the proofs cost less than the gap search admission no longer runs on these uses. The span counts are the same. The tolerances at main were rule T1's floor, over a gap that was measured at samples. They are now proved bounds: the two refit bounds of each use added.

### General input

| Case | Faces | Spans of the largest face | Build work | Export work | Largest tolerance (mm) |
| --- | ---: | --- | ---: | ---: | ---: |
| Plate with a hole through it, bent across the hole | 7 | 208 by 4 | 10,650,488 | 12,884,823 | 4.1e-7 |
| Rod of radius 3 beside the axis, twisted 15 degrees | 3 | 200 by 16 | 43,642,361 | 66,243,894 | 3.7e-7 |
| The same, twisted 60 degrees | 3 | 200 by 64 | 190,925,270 | 287,625,943 | 3.9e-7 |
| Prism under a Bezier arch, twisted 30 degrees | 4 | 16 by 4 | 3,891,751 | 636,051 | 1.9e-6 |
| The same prism, bent | 4 | 104 by 4 | 7,015,354 | 4,711,382 | 1.4e-6 |
| The twisted bar, then bent (both steps) | 6 | 124 by 4 | 14,859,097 | 10,221,785 | 1.2e-6 |
| Pocket with its rim rounded by the rolling ball (19 faces), twisted 10 degrees | 19 | 64 by 64 | 270,856,028 | 326,602,244 | 8.9e-7 |

Every result is inside rule T2's cap of 1e-5 mm, and all but the three with spline sources are inside its 1e-6 mm target. The two prism rows carry the kernel prover's bound for the arch's uses, 9.96e-7 mm against its limit of 1e-6 mm, which is why they sit just above the target. The twisted bar that is then bent took its source gaps from what the twist stated and proved none again.

The 60 degree rod and the rounded pocket need more than the 100M work an ordinary build is given. Almost all of it is the atlas admission of the fitted faces, which proves a regular chart cover in exact arithmetic for each of about 12,800 cells of the rod's wall. On the rod the refits and their proofs took a twelfth of the elapsed time and the atlas admission the rest. Both cases are ignored tests that state their work.

### OpenCASCADE

OpenCASCADE has no bend or twist to compare with. It reads the results. `tools/step-regressions/test_bend_twist.py` reads seven of the files raw, with healing off, through OpenCASCADE 8.0.1: the first build's three, the rod, the drilled plate, the twisted bar that is bent, and the twisted prism. Each is one valid solid with its face count. Its volume is the source's within 1e-3 mm^3, since a twist keeps volume and each bend here has the body's mid-plane as its neutral plane. Probe points inside and outside the warped shape classify as they should.

| File | Volume read (mm^3) | Expected |
| --- | ---: | ---: |
| twisted.step | 9999.999993 | 10000 |
| bent.step | 1199.999999 | 1200 |
| twisted-rod.step | 1130.973353 | 1130.973355 |
| bent-drilled.step | 1143.451332 | 1143.451332 |
| twisted-bent.step | 9999.999987 | 10000 |
| twisted-arch.step | 38.400000 | 38.4 |

The rod found a fault in the STEP writer. A closed spline face has a seam, and OpenCASCADE reads a seam's two parameter curves by the orientation of the seam's last use in its loop. The writer already rotated the loop for analytic cylinders, spheres and tori. It now does so for a spline face whose loop uses an edge twice, and for no other, so no earlier export changes.

### Live runs at main and at this branch

Both revisions were built in release mode on a cloud build host and given the same six scenarios. Main is `f9b61a1a9`.

**The verification CLI.** `catallax-verify` was built at both revisions and given the six recipes through the driver's `run --source recipe`, and the second scenario again inside a `catallax-numerical-step/1` wrapper. Every request is refused with `deform.requires-numerical-evaluation` at both revisions. The CLI builds a recipe through the exact evaluator and has no route to the numerical outcome that bend and twist build through. This change does not add one.

**The application's build.** The scenarios were therefore driven through `catallax_app::build_incremental_with_files_without_display`, the entry the application calls, then through the numerical STEP writer and its check of the written bytes. The driver is a scratch program of about sixty lines. It reads a recipe file, makes those calls under a 100M allowance each and prints the outcome. It is not part of the change.

| Scenario | At main | At this branch |
| --- | --- | --- |
| 1. Plate 30 by 2 by 20 bent round 400 mm, a turn of 4.3 degrees | Builds in 389,109 work. 24 edge uses, each measured at samples. Largest tolerance 1.0e-7 mm. | Builds in 386,881 work. 24 edge uses, each with a proved bound. Largest tolerance 3.6e-7 mm. |
| 2. Bar 10 by 10 by 100 twisted 90 degrees | Builds in 4,060,120 work. 24 uses measured. 1.0e-7 mm. | Builds in 4,036,612 work. 24 uses proved. 3.0e-7 mm. |
| 3a. Rod of radius 3, 8 mm off the axis, twisted 15 degrees | Refuses `deform.unsupported-edge`. | Builds in 43,642,361 work, exports in 66,243,918. 6 uses proved. 3.7e-7 mm. |
| 3b. Plate 30 by 20 by 2 with a hole of radius 3, bent round 20 mm across the hole | Refuses `deform.unsupported-edge`. | Builds in 10,650,488 work, exports in 12,884,840. 30 uses proved. 4.1e-7 mm. |
| 4. The bar of scenario 2, then bent round 60 mm | Refuses `features.tolerant-input`. | Builds in 14,859,097 work for both steps, exports in 10,221,790. 24 uses proved. 1.2e-6 mm. |
| 6. Rod standing on the bend axis, bent | Refuses `deform.bend-axis` after 959 work. | The same refusal after the same work. |

For scenario 1 the closed-form judge ran at this branch and gave the table under "The first step" above. The test does not exist at main; its first commit, on main's build, fails with "a bend states what its refit proved".

For scenarios 1 and 2 the STEP files of the two revisions have the same length and differ in one line, the tolerance the file records: 1.0e-7 mm at main, and 3.6e-7 mm and 3.0e-7 mm at this branch. The export work is the same at both, 388,187 and 4,038,923.

Scenario 5 is OpenCASCADE 8.0.1 reading each written file raw, with healing off. A probe is a point that must classify inside or outside.

| File | Valid | Solids | Faces | Volume read (mm^3) | Expected | Probes right |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Scenario 1, main | yes | 1 | 6 | 1200.00000004 | 1200 | 5 of 5 |
| Scenario 1, this branch | yes | 1 | 6 | 1200.00000004 | 1200 | 5 of 5 |
| Scenario 2, main | yes | 1 | 6 | 9999.999993 | 10000 | 5 of 5 |
| Scenario 2, this branch | yes | 1 | 6 | 9999.999993 | 10000 | 5 of 5 |
| Scenario 3a, this branch | yes | 1 | 3 | 1130.973353 | 1130.973355 | 5 of 5 |
| Scenario 3b, this branch | yes | 1 | 7 | 1143.451332 | 1143.451332 | 6 of 6 |
| Scenario 4, this branch | yes | 1 | 6 | 9999.999987 | 10000 | 4 of 4 |

## Limits

- A full turn of a curved wall takes about 200 cubic spans, and its admission is expensive. A 60 degree twist of a rod is outside the ordinary 100M allowance.
- A use on an exact spline face gets the kernel prover's bound, which is loose (just under its limit) and slow on long curved uses.
- A Boolean, a fillet and a chamfer cannot read a bent or twisted body yet; a later bend or twist can.
- The bend's domain rules are decided on a face's parameter box, so a face whose box reaches the axis refuses even where the trimmed face stays clear.
- At the revisions measured above, `catallax-verify` refused bend and twist with `deform.requires-numerical-evaluation`. The live runs used the application's build. For the verifier's current numerical route, see [Numerical STEP output](../VERIFY-INTERFACE.md#numerical-step-output).

## Verification CLI numerical route

The bend integration test first failed at `"status": "answered"` with
`deform.requires-numerical-evaluation`. It now checks admission, a proved upper
bound for each of the six faces and twelve edges, and the hash and seams of
the actual STEP file. It also checks a twist, the explicit numerical
wrapper, and that a tight tolerance, a bend across the axis, a spent work
allowance and a bent lattice envelope leave no STEP artifact.

```sh
cargo test -p catallax-cli --test numerical_step bend_recipe_builds_through_catallax_verify
```

### Revisions measured

Every number in this section compares two source trees on one build host.
The base is main at `fec6609e`, whose `crates/` tree is `dd8388bce08f`.
The candidate is the `crates/` tree `30908ef96eb6`, which
`git rev-parse HEAD:crates` prints at the commit that recorded this section.
A later commit that changes only documents keeps that tree, so the numbers
still describe it.

### Builds through the verifier

A `catallax-verify stream` run of the candidate's release binary built the
recipes below at the default 100M allowance. The exact evaluation runs first
and stops at the step that needs the numerical evaluator. That costs no
measurable work for the three deformations and 281,146 units for the pocket,
whose six rim edges then use the rolling-ball construction without a
deformation step. Replaying the bend's `question.json` reproduced its manifest
and STEP bytes, and the seamed wrapper wrote the same bytes.

| Recipe | Recipe work | STEP and reread work | Refunded work | STEP bytes |
| --- | ---: | ---: | ---: | ---: |
| Plate bent round 400 mm | 203,395 | 217,941 | 0 | 38,967 |
| Bar twisted 90 degrees | 4,036,612 | 4,125,155 | 0 | 162,565 |
| Twisted bar then bent round 60 mm | 14,859,097 | 10,422,743 | 0 | 330,856 |
| Rounded pocket rim | 2,722,317 | 331,990 | 911 | 98,138 |

The deformation bound covers the last refit against the warp of the geometry
supplied to that step. An exact body's embedding can replace traced edges
with fitted cubics before the warp. The reported bound excludes the earlier
embedding error.

## Consolidated route compatibility

The verifier runs the evaluation main ran first, charged in full. One
decision, `route` in `crates/catallax-cli/src/numerical_step.rs`, then opens a
numerical route from what that evaluation refused. Plain, seamed and explicit
requests and the loft cut preflight all ask it. A request main answered, or
refused for a reason of its own, never reaches a numerical evaluator.

A scratch test sent the same 45 requests through `verification::answer` on
both trees, base `fec6609e` and candidate `crates/` tree `30908ef96eb6`: 42
verifier requests and three application sweep builds. For
each verifier request it recorded the following.

- the manifest, with `kernel.commit` removed.
- the SHA-256 of the STEP file on disk, or its absence.
- the operation log, with the measured `wall_ms` of each operation removed.
- the whole work record of the response.

Nothing else was removed. The response's own `wall_ms` was not compared. For
an application build it recorded the outcome, the face count and the charged
work. "Identical" and "same" below mean equal under this comparison. Debug
and release builds gave the same records.

### Requests with an identical response

27 of the 45 requests are identical. They include eight of the nine
requests main answers and every refusal main gives for a reason of its own.

| Request | Forms | Outcome on both trees | Charged work | Requests |
| --- | --- | --- | ---: | ---: |
| Exact block | plain | answered, exact | 645 | 1 |
| Exact block beside a lattice the result does not read | plain, seamed, explicit | `field.stand-in-export` | 0 | 3 |
| Lattice over a block, selected | plain, explicit | `field.stand-in-export` | 0 | 2 |
| Quarter helix sweep | explicit | answered, numerical | 610,904 | 1 |
| Quarter helix sweep beside a lattice the result does not read | explicit | answered, numerical | 610,904 | 1 |
| Quarter helix sweep | application build | built, 10 faces | 406,992 | 1 |
| Quarter helix sweep beside a lattice the result does not read | application build | built, 10 faces | 406,992 | 1 |
| Lattice over the quarter helix sweep, selected | application build | built, 10 faces | 406,992 | 1 |
| Standalone sweep envelope | explicit | answered, numerical | 95,369 | 1 |
| Standalone sweep envelope with an extra key | explicit | answered, numerical | 95,369 | 1 |
| Fillet of radius 50 on a block, recipe/5 | plain | answered, exact | 45,210 | 1 |
| Fillet of radius 50 on a block, recipe/5 | explicit | `numerical.unsupported-carrier` | 43,603 | 1 |
| Fillet of radius 1 on a block | plain | answered, exact | 3,877 | 1 |
| Hole of zero diameter on the collar at 100M | plain, explicit | `hole.non-positive-diameter` | 1,345 | 2 |
| Hole of zero diameter on the collar at 1.5 times its charge | plain | `hole.non-positive-diameter` | 1,345 | 1 |
| Hole of zero diameter on the collar at its charge plus 2 | plain | `hole.non-positive-diameter` | 1,345 | 1 |
| Skew through Hole on the collar at 20M | explicit | answered, numerical | 6,468,432 | 1 |
| Skew through Hole beside a lattice the result does not read | plain | `intersect.trace-native-cover` | 60,089 | 1 |
| Skew through Hole beside a lattice the result does not read | explicit | `field.stand-in-export` | 1,345 | 1 |
| Bend after a Hole of zero diameter | plain | `hole.non-positive-diameter` | 0 | 1 |
| Bend the selected exact plate does not read | plain | `deform.requires-numerical-evaluation` | 0 | 1 |
| Fillet with incompatible setbacks | plain, explicit | `fillet.incompatible-setbacks` | 20 | 2 |

### Requests whose response changed

The other 18 changed. Main refused 17 of them for lack of a numerical route,
or refused a fillet or a Hole that a fitted construction may still build.
The 18th is the deliberate change below.

| Request | Forms | Main | Candidate | Charged work, main to candidate | Refunded work, main to candidate | Requests |
| --- | --- | --- | --- | ---: | ---: | ---: |
| Quarter helix sweep | plain | `sweep.requires-numerical-evaluation` | answered, numerical | 355 to 611,259 | 0 to 0 | 1 |
| Quarter helix sweep beside a lattice the result does not read | plain, seamed | `sweep.requires-numerical-evaluation` | answered, numerical | 355 to 611,259 | 0 to 0 | 2 |
| Lattice over the quarter helix sweep, selected | plain, seamed | `sweep.requires-numerical-evaluation` | `field.stand-in-export`, numerical manifest | 355 to 146,296 | 0 to 0 | 2 |
| Lattice over the quarter helix sweep, selected | explicit | answered, numerical | `field.stand-in-export` | 610,904 to 145,941 | 0 to 0 | 1 |
| Standalone sweep envelope | plain | `cli.invalid-recipe` | answered, numerical | 0 to 95,369 | 0 to 0 | 1 |
| Fillet of radius 50 on a block, recipe/3 | plain | `fillet.radius-too-large` | `fillet.radius-too-large` | 6,285 to 6,285 | 0 to 16,150 | 1 |
| Fillet of radius 50 on a block, recipe/3 | explicit | `fillet.radius-too-large` | `fillet.radius-too-large` | 6,285 to 6,285 | 0 to 16,150 | 1 |
| Rounded pocket rim at 1M | plain, explicit | `fillet.unsupported-topology` | `numbers.operation-budget`, numerical manifest | 281,146 to 1,000,000 | 0 to 911 | 2 |
| Rounded pocket rim at 100M | plain | `fillet.unsupported-topology` | answered, numerical | 281,146 to 3,054,307 | 0 to 911 | 1 |
| Skew through Hole on the collar at 20M | plain | `intersect.trace-native-cover` | answered, numerical | 60,089 to 6,572,926 | 0 to 0 | 1 |
| Skew through Hole on the collar at 1M | plain | `intersect.trace-native-cover` | `numbers.operation-budget`, numerical manifest | 60,089 to 999,985 | 0 to 0 | 1 |
| Bent plate | plain | `deform.requires-numerical-evaluation` | answered, numerical | 0 to 421,304 | 0 to 0 | 1 |
| Bent plate beside a lattice the result does not read | plain, explicit | `deform.requires-numerical-evaluation` | answered, numerical | 0 to 421,304 | 0 to 0 | 2 |
| Bend of the selected lattice | plain | `deform.requires-numerical-evaluation` | `field.stand-in-export`, numerical manifest | 0 to 203,395 | 0 to 0 | 1 |

The explicit sweep wrapper now refuses a selected lattice because the swept
solid is only its envelope. Exporting that solid would publish different
geometry from what the recipe selected. Application builds still admit the
envelope, as the three application rows above show.

The radius 50 fillet keeps main's refusal, manifest format, step and charged
work. Its operation log gains the two operations of the fitted retry, and
the work record shows the 16,150 units the retry returned. Every increase of
charged work above 10% is on a request that enters a numerical route or
spends its allowance in a retry. No request with an identical response
changed its work.

### Main's nine answers

| Request | Proof | STEP bytes | Manifest | Operation log | Charged work, main to candidate |
| --- | --- | --- | --- | --- | ---: |
| Exact block, plain | exact | same | same | same | 645 to 645 |
| Quarter helix sweep, explicit | numerical | same | same | same | 610,904 to 610,904 |
| Quarter helix sweep beside a lattice the result does not read, explicit | numerical | same | same | same | 610,904 to 610,904 |
| Lattice over the quarter helix sweep, selected, explicit | numerical | refused | refused | refused | 610,904 to 145,941 |
| Standalone sweep envelope, explicit | numerical | same | same | same | 95,369 to 95,369 |
| Standalone sweep envelope with an extra key, explicit | numerical | same | same | same | 95,369 to 95,369 |
| Fillet of radius 50 on a block, recipe/5, plain | exact | same | same | same | 45,210 to 45,210 |
| Fillet of radius 1 on a block, plain | exact | same | same | same | 3,877 to 3,877 |
| Skew through Hole on the collar at 20M, explicit | numerical | same | same | same | 6,468,432 to 6,468,432 |

Under the comparison above, the three exact answers keep their STEP bytes,
manifests, operation logs and whole work records. So do the five numerical
answers of the explicit wrapper that still answer, whose manifests gain no
field.

### Regressions for the review findings

`crates/catallax-cli/tests/numerical_step.rs` holds one regression for each
review finding. The fillet refusal matrix runs at 100M and again at exactly
the work each refusal charged, in all three request forms. An unnecessary
retry would spend that allowance and change the refusal.

- Six refusals of the fillet selection or its radius laws, two of them also
  ahead of a bend, keep their code, step, format and work. Behind a selected
  bend the same laws refuse without a fitted attempt. A law with a zero
  endpoint gets its fitted-control refusal before the fitter reads geometry.
  A smooth corner is still named beside a lost edge.
- A pocket rim the selected result does not read, and one rounded over a
  lattice envelope, keep `fillet.unsupported-topology` with nothing refunded.
  With a bend on a separate plate selected, the replay fits the rim and
  answers with the bend.
- An unread bend across its axis keeps the exact refusal when the exact
  evaluation stops at it, even with a later bend selected. With the selected
  bend first, the request is a numerical one and reports the unread bend's
  `deform.bend-axis`. Two valid bends answer with the selected body, checked
  at a corner only that bend makes. The loft preflight still reports an
  unrelated bend in `catallax-manifest/5`, with or without a later helix
  path.
- A helix path after the selected bend gets the same
  `sweep.requires-numerical-evaluation` refusal in all three forms. A sweep
  ahead of the selected bend gets sweep preparation's
  `deform.requires-numerical-evaluation` at the bend in all three. The
  explicit form starts no replay for it: the 145,941 units preparation
  charges are allowance enough, and the log holds one pass over the sketch.
  A rail of no length ahead of the bend, for a loft after it, is the same
  case. The exact evaluator would refuse the rail first, so the explicit
  form keeps preparation's refusal at the bend.
- A sweep in a recipe that reads an embedded source keeps its refusal, in the
  numerical manifest, in all three forms.
- A cut of a loft guided by a rail answers in all three forms with the
  loft's own corner in the file.
- The refused tolerance check of a fitted rim and the refused export of a
  bent lattice envelope are in the operation log.
- A saved recipe keeps its declared tolerance under a looser wrapper.
- A Hole of zero diameter or zero direction keeps its refusal and work
  with an allowance two units above the exact charge.
- A skew Hole in a collar with one bevel is stock the numerical Hole does
  not build. The retry logs `hole.numerical-stock` and the exact refusal
  stands with 825 units refunded. It also stands at the 59,597 units the
  exact evaluation charges, where the retry cannot start on the stock. On
  the collar with two bevels the exact refusal stands at 61,000 units, short
  of the work to build the stock again, and 1,000,000 units give
  `numbers.operation-budget` as before. So the budget refusal of a Hole
  retry now needs a stock the construction has taken.

### Open

Two review warnings are left for the owner to decide.

- The STEP tolerance of a retained body. An answer with a bend, a twist or
  a fitted fillet is written under the tolerance its body declares, which is
  the kernel's T2 tolerance. An explicit wrapper tolerance only tightens it.
  Main's `catallax-step/1` numerical route stores the T2 cap in the same
  way. The warning asked for the numerical builder's default of 0.01 mm
  where the request states no tolerance, with the kernel's tolerance kept in
  the source evidence. That would loosen the tolerance of every bend and
  twist file and change the files and numbers recorded above. This branch
  keeps the rule the interface documents.
- The uncharged count of an explicit sweep request whose preparation stops
  at a bend. Before the wrapper asks the retained evaluator, it checks
  whether the exact evaluator would have refused a path that preparation
  left to its sweep. That check runs the path's own construction, and the
  meter counts its rational arithmetic in `work.uncharged`. Where the check
  keeps preparation's refusal, the verdict, step, format, charged and
  refunded work and operation log are main's, and `work.uncharged` is higher
  by that arithmetic. The warning asked for main's whole work record there.
  That needs arithmetic the meter leaves out, and the meter counts every
  operation by design.

A sweep beside an embedded source is a roadmap follow-up of P21.

### Parts scoreboard at 1M

Release builds of the same two trees, base `fec6609e` and candidate
`crates/` tree `30908ef96eb6`, ran the parts scoreboard at 1,000,000 units with
the recipe, field and comparison columns:
`control-catallax.py parts parts --max-work 1000000 --compare`. All 18 parts
completed on both, with no crash and no comparison disagreement.

The comparison covers 77 rows. They are the 54 adapter responses, the 18
STEP rows and the five configured name-edit checks. For an adapter response
it compares the status, refusal code, comparison verdict, charged work,
refunded work, exhaustion and operation count. No row differs. The nine
exported STEP files have the same hashes on both trees, and no adapter row
refunded work on either.

The OpenCASCADE Python binding was not installed on the build host, so the
scoreboard recorded the independent STEP import checks as not run.

## Rerunning

```
cargo test --release -p catallax-features --lib deform
cargo test --release -p catallax-features --test bend_twist -- --nocapture
cargo test --release -p catallax-features --test bend_twist -- --ignored --nocapture
python -m unittest tools/step-regressions/test_bend_twist.py
```

The second line prints the bounds of the first step and the work of each case. The third runs the two cases outside the allowance. The last needs `cadquery-ocp` 8.0.1.1.0.
