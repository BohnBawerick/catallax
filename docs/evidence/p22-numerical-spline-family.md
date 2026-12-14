# P22 evidence: the numerical spline face family

These measurements cover the files [P8](p8-swept-offset-census.md) studied. See the [opened STEP retry contract](../pieces/08-step-import-repair.md#spline-retries-in-opened-step) and the [numerical STEP export contract](../pieces/07-step-export.md#numerical-curved-body-export) for current behavior.

## Batch 1 results against P1

Batch 1 compared spline face and offset admission with the [phase 6 census baseline](../research/step-census-phase-6/README.md). The results below describe batch 1.

### Batch 1 admission

- A `B_SPLINE_SURFACE` face keeps its exact source carrier as one rational atlas. So does a swept face the exact reader reads as a spline: an extrusion or revolution of a B-spline curve.
- An `OFFSET_SURFACE` whose basis is one of those is read as the certified bicubic offset net of the exactly read basis (`certified_offset`, from PR 798). The fit targets a quarter of the 0.01 mm import tolerance. The net's proved whole-face error bound is recorded as the face's deviation in `face_tolerances`, as a fitted cone's is. Net controls are rounded to 15 significant digits and split points are short decimals, so the writer's 17-digit output keeps the net's charts.
- A B-spline edge keeps its source curve. Every edge use on a spline face gets a u/v curve at the edge's own parameter. Edge points are dropped onto the carrier in binary64 and fitted by least squares at their parameters with `approximate_within_at`, the parameter-given form of P12's fitter. Every use ends at its vertices' shared u/v points, and a vertex on a closed carrier's seam takes the side of the face's other vertices. Numerical admission then measures every edge use again under the stated tolerance.
- The family is the last thing an opened file tries for a body. It runs after the analytic family, the native admission and every exact source repair, and takes only a body still kept as its source or as a native tolerant body. A spline face whose file gives its edges u/v curves is left to the native admission, which reads them and any tolerance the file records.
- The exact chart covers are built last, once every u/v curve fits. Each offset fit may charge 100M work units and each chart cover 20M. A face or edge kind outside both families is refused before any carrier is built. A refused attempt gives its work back (`refund_on_refusal`).

[The fixture](../../crates/catallax-import/tests/numerical_spline_family.rs) is a block whose top face offsets a rational ridge by 1 mm. It admits with a proved deviation of 0.00249 mm (the test limit is 0.0025 mm) and writes the face with pcurves.

### Offset faces, one at a time

A scratch probe admitted and exported each offset face of the 23 offset files as a one-face body, with no work cap. It reached 421 faces in 20 files. In 00002449, 00008543 and 00009991 a body's source did not read into a definition. 00001868 did not finish within the probe's 25 minutes.

| Outcome | Faces |
| --- | ---: |
| Admitted and exported, deviation proved | 295 |
| Offset fit stopped at its 100M work cap | 109 |
| Offset fit refused: the surface normal may vanish | 6 |
| u/v fit off by more than its share | 8 |
| Writer refused: the written atlas loses its charts | 2 |
| Edge sampling over its work allowance | 1 |

The proved deviations of the 295 run from 0.00017 mm to 0.0025 mm, median 0.0020 mm. 239 are extrusion offsets and 56 offset B-spline surfaces. No offset of a revolution admits: 18 of their 20 fits reach the work cap. The probe ran before the chart-cover cap existed; its slowest admitted cover took 0.37 s.

### Whole files against P1

The census observer ran at main `f9b61a1a9` and at the P22 head on the 35 P8 files: 23 with first blocker `unsupported:OFFSET_SURFACE` and 12 with `unsupported:SURFACE_OF_LINEAR_EXTRUSION`. It used the P1 settings: no work cap, 600 s per file, one thread, then the OpenCASCADE 8.0.1.1 raw builder check. The offset files also ran at the default 20M allowance. Both revisions ran side by side on the same shared build station.

- No body that built at main is refused, and no body drops a tier, at either allowance.
- No file newly reaches the 600 s deadline.
- Where no body changes, the charged work is the same as at main.
- Bodies that gain, all without a work cap:

| File | Body | Main | P22 | Raw builder check at P22 |
| --- | --- | --- | --- | --- |
| 00003341 | 1 | retained surfaces | numerical | invalid |
| 00003636 | 9 | native sampled | numerical | invalid, as at main |
| 00005510 | 0 | native sampled | numerical | valid solid |

- At the default 20M allowance no body changes. The native admission runs first and leaves the family too little allowance.
- 0 of the 35 files gain a checked solid export. The census counts a file only when every body is a valid solid. 00005510 also holds surface models, and the other two files keep bodies outside the family.
- Times match main within a few seconds, except where a new body builds (00003341: 1 s to 21 s) and in 00009391 (17 s to 22 s) and 00009712 (22 s to 36 s). There offset fits run to their cap and refuse.
- None of the 12 extrusion files changes. The family refuses their bodies before any work: they carry `ELLIPSE` edges, or spheres and 45-degree cones, which neither family admits yet.

An earlier revision ran the family before the native admission. That admitted 00005510 at the default allowance too, and opened 00001881 in 217 s where main reaches the deadline. It also took bodies that an exact source repair builds as certified solids, so it does not ship.

### Work increase over 10%

Two untouched files take more than 10% longer. 00009391 goes from 17 s to 22 s and 00009712 from 22 s to 36 s. No body changes in either file. Their offset fits run to the 100M cap and refuse. The refused attempt runs inside `refund_on_refusal`, so the charged work does not change. Only the machine time rises. Bounding the cost of a failed fit is a follow-up.

### The builder check

P8 found that native sampled bodies fail the census builder check. This family clears it only for some bodies. 00005510 body 0 passes as a valid solid. 00003341 body 1 and 00003636 body 9 fail.

On 00003341 every edge of the 28 fitted faces is written with a pcurve on its face. OpenCASCADE's raw read keeps the pcurve on only a few of those edges, and the wires no longer close in u/v. Its edge-loop translator runs a pcurve check (`XSAlgo_ShapeProcessor::CheckPCurve`) at the reader's precision, which the census fixes at 1e-7 mm. The fitted faces sit up to 0.0025 mm from their source surfaces, so a pcurve drawn on the fitted face can be that far from the source edge. A fit that clears the check would need a deviation under 1e-7 mm or edges rewritten on the fitted faces.

### Census controls

The 822 P1 passes were checked at both revisions with the same settings. 816 of them contain no `B_SPLINE_SURFACE`, `B_SPLINE_CURVE`, `OFFSET_SURFACE` or swept surface, so they never reach the changed code. The 6 that do, and 34 untouched passes taken at even steps through the list, were rerun:

- 39 keep every body, tier, proof, raw outcome and work figure.
- 00009779 moves from native sampled to numerical and stays valid. Its work rises from 20.4M to 22.4M, the cost of the new admission.

### Open after batch 1

- `ELLIPSE` extrusions as elliptic cylinders, the other half of the P22 roadmap line. The ellipse frames are rounded decimal unit vectors, so an exact rational conic needs an explicit frame deviation and must stay out of the exact reader.
- Offsets of revolutions and the most curved offsets, which reach the fit's work cap.
- Edges that cross a closed carrier's seam, which miss their u/v fit by up to a full period.

### Rerunning batch 1

The whole-file runs use `crates/catallax-import/examples/opened_import.rs` and `tools/research/opened_import_census.py` as the [P1 protocol](../research/step-census-phase-6/README.md#rerun-procedure) describes, at main and at the P22 head. The face table came from a scratch probe that does not ship: for each offset face it built a one-face definition through the family, admitted it with `build_surface_with_native_trims`, and wrote it with the numerical STEP writer.

## Batch 2: bounded spline and meridian offsets

On `00009391` face `#149`, the global fitter paid 661,394 work units to
interpolate its initial grid, then exhausted the 100M allowance proving
that grid. At some authored knots the basis is C1 but its offset has
different one-sided derivatives. The local fitter puts narrow strips next
to those knots and averages the one-sided offset jets. Sampled error guides
refinement; outward-rounded Bernstein bounds prove every rectangle. Exact
control comparison ties each proof to the assembled net, and a control
rounding bound is added to the largest rectangle bound.

### Single faces on the final measured revision

The face, whole-file and timing runs used batch 2 `crates/` tree
`ad377b7fd98373143997311fb1692ca8f7586f3e` (build snapshot
`7c017045d23b5ffa2fdab765ae3d970edc825e5a`, before adding these measurements).
Each legacy fit below stopped at its 100M cap. Extended work covers the
face definition, trim admission and export attempt, not just the fit.
These six witnesses are not a complete face census.

| File | Face | Extended work | Deviation upper bound (mm) | Result |
| --- | --- | ---: | ---: | --- |
| `00009391` | `#149` | 15,268,036 | 0.002345804 | Exported |
| `00009712` | `#78` | 22,380,507 | 0.002267083 | Trim refused |
| `00009712` | `#104` | 37,422,691 | 0.001917325 | Exported |
| `00002449` | `#96` | 6,358,216 | 0.002428172 | Exported |
| `00009509` | `#1008` | 8,884,332 | 0.002172393 | Revolution offset exported |
| `00004060` | `#49` | 62,754,165 | 0.002308287 | Revolution offset fit; trim refused |

A second face of `00009509` reused the strip certificate, kept the same
position bound and built its own exact sweep for 1,948 work units.
The regression `p22_offset_carrier_replays_legacy_revolution_once` checks
replay and billing when the profile has no meridian strip.

Full circular trims in `00004060` still need a rational-chart winding proof. Edge `#3088`
has one 3D vertex at both ends and needs distinct chart parameters there.
Moving the seam did not solve the winding problem. `00008292`
still needs B-spline pcurves on cylindrical neighbors for checked whole-body
admission. Its earlier 13 individual face exports are not whole-file proof.
Four other `00009391` bases have an exact collapsed first control row and
need a proof of the one-sided normal limit.

### Whole files and work

The paired observer ran on main `fec6609e0675f531935dddd1c4d94acf46c86bb1`
and the batch 2 revision above, on the 35 frozen P22 inputs and the first
40 P1 checked passes by model ID outside that set. Both revisions used the
default 20M and uncapped allowances, one solver thread and a 600 s observer
deadline per file. Export checks used the independent raw STEP builder
(OCP 8.0.1.1).

| Allowance | Cohort | Completed pairs | Checked whole files on main | Checked whole files on batch 2 |
| --- | --- | ---: | ---: | ---: |
| Default | P22 inputs | 35 | 0 | 0 |
| Uncapped | P22 inputs | 32 | 0 | 0 |
| Default | Controls | 40 | 36 | 36 |
| Uncapped | Controls | 40 | 40 | 40 |

The same three uncapped inputs stopped at the deadline on both revisions:
`00000449`, `00001881` and `00002449`. The 147 completed pairs had identical
open outcomes, body tiers and refusals, charged work, STEP digests and raw
builder outcomes. No completed case gained or lost a checked whole-file
export. There was no charged-work increase on a completed untouched case.
The parallel batch 2 run also stopped on uncapped `00000773`. Running that
input alone with the same deadline matched main on all 109 body outcomes,
106 raw captures and 19,465,478,163 charged work units.

At the earlier checkpoint described below, an interval control run kept
the two old non-certificate outcomes and changed nothing else. The 147
matched rows, including that checkpoint's serial replay, had the same
answers and charged work. The final code retains the simpler outcome.

The counts below are the same on both revisions for the completed pairs.
Raw captures count individual builder results separately from the
whole-file totals above.

| Allowance | Cohort | Valid solid | Repaired solid | Tolerant solid | Surface body | Valid raw captures | Invalid raw captures |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Default | P22 inputs | 0 | 5 | 1 | 267 | 5 | 1 |
| Uncapped | P22 inputs | 29 | 52 | 101 | 75 | 77 | 107 |
| Default | Controls | 11 | 69 | 3 | 67 | 36 | 0 |
| Uncapped | Controls | 11 | 136 | 3 | 0 | 40 | 0 |

The named files ran separately on one machine, in release mode with one
thread, outside the census. The table shows the mean of two interleaved
elapsed-time samples per revision at the uncapped allowance.

| File | Main (s) | Batch 2 (s) | Charged open work, both revisions |
| --- | ---: | ---: | ---: |
| `00009391` | 18.255 | 19.220 | 1,037,453,218 |
| `00009712` | 30.975 | 41.190 | 183,673,050 |

`00009391` stayed within the 10% band. **`00009712` measured 33.0% slower**
at unchanged charged work, outside the band. Its main samples were 32.35
and 29.60 s; the two batch 2 samples were 41.11 and 41.27 s. The
earlier speedups did not hold after removing the crease shortcut and
restoring main's legacy trim work.
Connectivity is decided by the usual atlas check in both passes. The two
timing cases kept their body tiers: `00009391` emitted identical STEP bytes
and `00009712` emitted no body on either revision.

Historical checkpoints, all compared against the same main revision:

- `41c72d37910176b50b70d8f8fd55c890f61c3206` matched 147 completed
  pairs, three deadline stops and the six face rows above. Its elapsed-time
  means were 17.310 to 16.310 s on `00009391` and 40.595 to 47.745 s on
  `00009712`.

- `9f51542215f77164aae4a059860f156996e43698` matched 147 completed
  pairs, three deadline stops and the six face rows above. Its elapsed-time
  means were 16.945 to 16.620 s on `00009391` and 32.385 to 36.820 s on
  `00009712`.

- `028317fd6954fbdd1ecc7705b8d84433e644fae3` matched 147 census pairs,
  including a serial replay of uncapped `00000773`, with the same three
  deadline stops. The six face rows matched those reported above. Its
  elapsed-time means, main to batch 2, were 14.825 to 14.715 s on `00009391`
  and 26.360 to 33.715 s on `00009712`.
- `866aedfa3bf78da9d15b6f4006a96bdc63f384fb` also matched 147 completed
  pairs with the same three stops. Its elapsed-time means were 14.895 to
  14.850 s on `00009391` and 26.120 to 33.145 s on `00009712`.

### Deferred

Axial ellipse extrusion remains open. The review found nested-hole and
open-arc clearance gaps, ellipse admission outside the axial use in shared
topology, a risk to the work allowance for existing admissions, and a
conical-plus-elliptic body that could admit but not export. This batch adds no
ellipse admission or export path. The pre-existing circular nested-hole
issue is separate.

## Batch 3: periodic trims and axial ellipse extrusions

The circular-trim check distinguishes winding from distance. Each lifted rim traverses one chart period. Its positive-weight Bézier controls progress in one direction, with the other chart coordinate fixed. The two rims traverse opposite ways. The patch's end rows represent the same seam, which the export uses twice in opposite directions. The atlas writer refuses if repartitioning the rounded carrier changes the rounded chart layout.

On `00004060`, face `#61` admitted with both source rims and both uses of the derived seam. The face exported as a 21,201-byte surface STEP. On `00008292`, faces `#63`, `#67`, `#93` and `#109` exported with 2, 8, 8 and 2 retained cylinder pcurves respectively. On `#93` and `#109` the elementary and spline edges originally met one turn apart on the written chart. Starting the loop on the elementary cylinder's sheet closed both wires without changing the 3D geometry. OpenCASCADE's raw surface builder and `BRepCheck_Analyzer` accepted all five face exports. None is a checked whole-file solid.

### Axial ellipse and a neighbouring cone

A synthetic square stock with an axial elliptic bore exercises the positive path: the importer keeps the major and minor radii, repairs the missing seam and writes the bore and its two rims. A second stock adds a conical hole to the same solid. The curved writer cannot export cones. The extended pass leaves this stock at its previous `tolerant_solid` tier with `native_sampled` proof rather than promoting it to a numerical body that cannot be written.

The mixed stock was bound to a product before export (source SHA-256 `d5938b9a17d4a11a538d22f1d2b9dcf4b5f03f7e644694debe01f9314a9e2b35`). At both allowances, main `7e8be9d97d0a9c5c88054b12266153a62a0f7763` and kernel `5536c97dc2b60caa5c16df75b4d782f8327d9605` wrote the same selected document, SHA-256 `e5019591a510ca55b2e8f64691355ab509968a25d338d7f97f4f280d3dad9d07`. The raw builder found one reachable solid with eight faces, sixteen edges and twelve vertices; it marked the prototype invalid on both revisions. Default occurrence transfer marked the shape valid on both. Neither bore was omitted, and this is not a gain in raw validity.

A conical bore beside a separate spline face that needs the earlier adaptive offset fit still builds as a numerical solid, as on main.

In a two-body input, the first body had an elliptic bore and the second needed an adaptive spline offset. At main's measured allowance of 120,144,330 units, both revisions kept the first body native sampled and admitted the second numerically. Without the cap, the kernel admitted both for 121,192,410 units. The new bore did not consume the offset's allowance.

In the compatibility check, main and the candidate kernel admitted an open unit cylinder with authored cubic controls `[u, u + 2ε, u, u]` and `[u, u + 3ε, u, u]`, with `u = 2π − ε` and `ε = 10⁻⁸`. The second curve crosses one turn. The opposite cut is at another height. A complete bore also admitted two seam uses with the same quadratic bend `[0, ε, 0]`, one translated by one turn. A fitted trim crossing its sloping cut still refused. The candidate exported the atlas winding fixture. The rational-patch annulus with two authored full circles kept main's `step.numerical-unsupported` refusal.

### Census procedure

The input set is P1's 35 first sweep/offset refusals and 822 checked-export controls, matched by source SHA-256. Nine P8 inputs contain surface models; the other 26 are the solid-only subset in P22's done-when. The observer opens and exports each unmodified input in release mode with one solver thread. The 600-second deadline includes open, export and the independent raw builder. An individual face export, an exported subset, and a document that contains an invalid solid all fail the whole-file test.

At kernel revision `5536c97dc2b60caa5c16df75b4d782f8327d9605`, no P8 file gained a checked whole-file export against P1 (`7a86b7ccac26b0c7a116451ec05747c9a5dd89cd`), including the 26 solid-only files. On uncapped `00003119`, body 4 moved from `tolerant_solid` with native sampled proof on main to `repaired_solid` with numerical proof. The raw builder still rejected that solid. Both revisions exported six bodies, two valid and four invalid.

| Cohort | Work allowance | Files | P1 checked | Integrated main checked | Batch 3 checked |
| --- | --- | ---: | ---: | ---: | ---: |
| P8 | 20M | 35 | 0 | 0 | 0 |
| P8 | Uncapped | 35 | 0 | 0 | 0 |
| Controls | 20M | 822 | 772 | 772 | 772 |
| Controls | Uncapped | 822 | 822 | 822 | 822 |

The full census compared P1, integrated main `7e8be9d97d0a9c5c88054b12266153a62a0f7763` and the kernel above. No file newly hit the deadline against main. Uncapped `00000449` and `00002449` timed out on both main and batch 3; both had finished on P1. Uncapped `00001881` finished in 588.553 seconds on main and 581.587 seconds on batch 3, with an invalid raw export on both. The committed CSV covers the later [shared generator check](#shared-generator-check-full-census).

Across the 1,714 comparisons against main, no previously built body lost its tier, no exact answer changed, and no exported body disappeared. No completed input increased charged open or export work by more than 10%. Elapsed time rose by more than 10% on 161 default and 331 uncapped control observations, and on six default and seven uncapped unchanged P8 observations. The CSV records charged work separately from elapsed seconds, which include scheduling four single-threaded observers concurrently.

**Done-when:** all 35 P8 files, including all 26 without surface models, were remeasured against P1 at both allowances. All 822 controls retained their results. No file newly hit the deadline relative to main; two P8 files still hit the uncapped deadline relative to P1.

**Final compatibility check.** For the narrowing to fitted cylinder trims and atlas-only full-turn export, a targeted rerun was accepted in place of repeating the full census. Kernel `60b1c0859ef171907cdb81e0ec44255b016a302a` ran all 35 P8 files and 586 controls at both allowances. The selection included the first 40 controls by ID; it excluded only 236 other controls whose face carriers all resolved directly to planes and whose STEP contained no curved-surface or pcurve candidate. All 1,242 observations matched full-census kernel `5536c97dc2b60caa5c16df75b4d782f8327d9605` on body tiers and proofs, export bytes and validity, charged work, and deadline status. No new deadline or charged-work increase over 10% appeared against integrated main.

The documentation-only delivery head `2dcaebbfe451f8ea97bbbc1b0826f17678d40029` matched on 1,241 of those 1,242 observations. Uncapped `00001881` timed out during open at 600.022 seconds; the integrated main run completed in 588.553 seconds. We kept the timeout and reran that input four times on the same host in head–main–head–main order, with one observer and a 1,200-second limit.

| Revision | First run (s) | Second run (s) | Median (s) |
| --- | ---: | ---: | ---: |
| Delivery head | 531.303 | 529.387 | 530.345 |
| Integrated main | 528.524 | 586.892 | 557.708 |

All four runs used 71,159,753,941 open units and 166,313,516 export units and produced the same invalid raw export. The head median was 4.91% lower than main's, within the 5% acceptance band. The delivery replay therefore had one extra observed timeout, classified as near-limit timing noise rather than a reproducible slowdown.

**Review integration.** Main `2a0b0d87e9ffb8523d40bb24a35d73de3c4e1eea` changed the run-ahead wait loop when the solver drops to one thread. On the reviewed integration `061f180666d7c4586562f4fc96f7bb48b556e984`, the first 40 P1 controls by ID plus `00004060` and `00008292` ran again at 20M. All 42 matched the measured kernel `d69d70f0ab6c3691445ff25469ba68d87480de76` on bodies, tiers, proofs, selected STEP digests, raw-builder results, and charged open and export work. The earlier full measurements were accepted for that integration only.

The 42-file check also matched on `6c605082eb17c977db669ad1d2ce4e859cf71777` after the writer scope and cone fallback changes. The raw builder accepted face `#61` again with both rims using descending `EDGE_CURVE` parameters and the coedges preserving the physical traversal. An unclamped quadratic regression on each parameter axis has equal source end controls but distinct active boundaries; the extracted carrier correctly refuses their identification as a seam.

### Final kernel: written trim intervals and offset work

After the mixed-rim refusal and spline seam ordering fixes, kernel `b39b70a8fedd807d9e9cd5f65e6ddb92f31f677d` ran against main `0d6795408682971a92db04d16463c818831ea584`. That check covered all 35 P8 files and 586 controls at 20M and uncapped: the first 40 controls and every candidate for adaptive offsets or full-turn export. It excluded 236 exclusively planar controls. The later [generator check](#shared-generator-check-full-census) includes them.

| Cohort | Allowance | Main checked | Seam-order kernel checked |
| --- | --- | ---: | ---: |
| P8 (35) | 20M | 0 | 0 |
| P8 (35) | Uncapped | 0 | 0 |
| Controls (586) | 20M | 544 | 544 |
| Controls (586) | Uncapped | 586 | 586 |

Against main, no exact answer, previously built body or checked export was lost. No completed input used over 10% more charged work. Elapsed time rose by over 10% on 260 default and 576 uncapped unchanged controls, and on 34 default and four uncapped unchanged P8 files. The only changed body was uncapped `00003119` body 4: native sampled proof on main, numerical proof on the kernel. Both exported six bodies, two valid and four invalid. Neither produced a checked whole file.

**Deadlines:** uncapped `00000449`, `00001881` and `00002449` timed out on both main and the seam-order kernel; all three had finished on P1. No file newly reached the deadline against main. Relative to the earlier full-census kernel `5536c97dc2b60caa5c16df75b4d782f8327d9605`, 1,241 of 1,242 observations matched on tiers, proofs, export bytes, raw results, charged work and deadline status. The exception, `00001881`, finished in 581.587 s on that earlier kernel but timed out during open at 600.040 s on the seam-order kernel and 600.038 s on main.

Four interleaved runs of uncapped `00001881` with a 1,200 s cutoff completed head–main–head–main. All four consumed 71,159,753,941 open units and 166,313,516 export units and produced identical body results, export bytes and raw-builder observations.

| Revision | First run (s) | Second run (s) | Median (s) |
| --- | ---: | ---: | ---: |
| Seam-order kernel | 546.501 | 631.871 | 589.186 |
| Main | 594.061 | 519.696 | 556.879 |

The kernel median was 5.80% higher, outside the 5% timing band. The kernel was 8.01% faster in the first pair and 21.58% slower in the second. Open accounted for 515.699–626.591 s per run; export and raw readback together took under 5.2 s each time. The cutoff result stands; the four trials establish neither timing equivalence nor a consistent slowdown.

The post-commit full replay paired delivery `1bf577d4d28130421ecc87a264dec8a9182ac6ed` with main `b2d0802a408d38db902c3a2816efd713536d7268`. Uncapped `00001881` timed out during open at **600.030 s** on delivery. Main finished in **580.759 s** and exported three bodies; none passed raw validation. This was the only new deadline in 1,714 pairs. All 1,714 delivery observations matched the measured generator-fix kernel below on outcomes, body tiers, export bytes, raw results, charged work and deadline status. The pairing was accepted as station timing noise at the 600 s cutoff: the unclipped trials above straddled the cutoff with identical work and outputs. The timeout remains recorded; no valid build was lost.

The first finite-selector run of uncapped `00009206` hit the open deadline at **600.384 s** on `f93f81a5`. Main `b2d0802a` finished in **448.449 s** with zero raw-valid solids. In reverse order both revisions timed out during open. The later one-core replay finished in 344.157 s on the kernel and 394.214 s on main. Both charged 5,306,370,054 open units and 70,987,367 export units and produced identical selected STEP bytes and raw results. Both revisions spend time on an existing native off-surface projection fit. The observed timeout was accepted for this file at the uncapped allowance. The completed pair showed no work increase or loss of a raw-valid build.

**Independent STEP geometry check.** OpenCASCADE built the 16-significant-digit bore from its handover export on each chart axis. Its spline wall carried two closed unit circles at heights 0 and 1 mm. The finite selectors equalled the written basis end knots, each rim spanned chart coordinates 0 to 4, and its endpoints coincided in 3D within 10⁻¹² mm. A planar atlas annulus without winding kept main's writer refusal. An elliptic wall with one complete ellipse and two semicircles on the opposite rim was refused.

Main and the seam-order kernel emitted the same six oriented edge uses for the split-bore fixture, including both seam uses. OpenCASCADE's raw builder accepted the P21 twisted rod (three faces, 1130.973353 mm³) and bent drilled plate (seven faces, 1143.451332 mm³). All five rod and six plate inside/outside probes agreed with the authored geometry.

The raw builder accepted all seven separate face exports. On `00004060` face `#61`, both circular rims closed with zero measured gap in the original, descending and handover exports. Sampling each edge and its written pcurve at 33 corresponding parameters gave a maximum separation of 0.000593 mm. On `00008292` faces `#63`, `#67`, `#93` and `#109`, all 20 cylindrical pcurve uses were sampled the same way; their largest separation was 0.000242 mm. These samples check the emitted geometry independently; they do not replace the importer's deviation bounds.

### Shared generator check: full census

Kernel `862f0ffd8b260a21b3800cbf4cff5dea3f1f8fe7` applies the same anchor check to authored and derived elliptic seams. The first 40 controls and every candidate for adaptive offsets or full-turn export ran first; the remaining 236 planar controls then ran under both allowances. The 1,714 [historical CSV rows](p22-batch3-census.csv) record this kernel and main `0d6795408682971a92db04d16463c818831ea584`. P1 is `7a86b7ccac26b0c7a116451ec05747c9a5dd89cd`.

| Cohort | Allowance | P1 checked | Main checked | Kernel checked |
| --- | --- | ---: | ---: | ---: |
| P8 (35) | 20M | 0 | 0 | 0 |
| P8 (35) | Uncapped | 0 | 0 | 0 |
| Controls (822) | 20M | 772 | 772 | 772 |
| Controls (822) | Uncapped | 822 | 822 | 822 |

**Done-when:** all 26 P8 files without surface models were remeasured against P1. No file that built on the measured main `0d679540` was refused, no checked control was lost, and no file newly reached the 600-second deadline against that revision. Uncapped `00000449`, `00001881` and `00002449` timed out on both the generator-fix kernel and its measured main; all three finished on P1. No other input timed out. The later delivery pairing against `b2d0802a` recorded the one timing exception above.

No exact answer changed. The only changed observation or work count was uncapped `00003119`, where body 4 gained numerical proof but still failed raw readback. Open work rose from 367,246,804 to 370,485,146 units and export work fell from 27,448,754 to 21,943,495. On unchanged cases, elapsed time rose by over 10% on nine uncapped controls, two default P8 files and 24 uncapped P8 files; charged work did not increase.

**Authored seam.** `p22_staggered_complete_ellipses_refuse_the_authored_generator` uses a 1-by-0.5 mm elliptic wall with its upper anchor shifted about 0.002 radians. Its finite straight seam reaches both anchors. The same wall built before the shared check; it now returns `numerical.invalid-trim`, as does the derived-seam fixture. An aligned wall still builds. For a complete STEP input with the stagger, import retained main's tier at both allowances: source surfaces at 20M, a native sampled solid uncapped.

**Independent STEP readback on this kernel.** OpenCASCADE built the 16-digit authored bore on both chart axes and found two closed unit rims at the authored heights. All seven raw face exports were valid. Both `00004060` face `#61` rims had zero measured seam gap in the original, descending and handover exports. Across 33 samples per edge, the largest edge-to-pcurve distance was 0.000593 mm there and 0.000242 mm over the 20 cylindrical pcurve uses on `00008292` faces `#63`, `#67`, `#93` and `#109`. The P21 twisted rod and bent drilled plate also passed raw validity, volume and point-classification checks.

**Product-bound mixed stock.** The same stock with an elliptic bore and a conical bore (source SHA-256 `d5938b9a17d4a11a538d22f1d2b9dcf4b5f03f7e644694debe01f9314a9e2b35`) ran at 20M and uncapped on main `b2d0802a408d38db902c3a2816efd713536d7268`, kernel `862f0ffd8b260a21b3800cbf4cff5dea3f1f8fe7` and documentation head `c3c190c2b7704fb6d64b80f24b7b43c6117e589a`. All six runs retained body 0 as `tolerant_solid` with `native_sampled` proof and wrote the same `selected_document` (SHA-256 `e5019591a510ca55b2e8f64691355ab509968a25d338d7f97f4f280d3dad9d07`). Raw STEP readback found one reachable prototype solid with 8 faces, 16 edges and 12 vertices. OpenCASCADE marked the raw prototype invalid and the default occurrence transfer valid on every run. The fallback preserved selected export on all three revisions.

### Finite elliptic rim selectors

Kernel `f93f81a54f8ab8c20b925c4ad264c93caed7e216` added [finite pcurve intervals for elliptic rims](../pieces/07-step-export.md#numerical-curved-body-export). Before that fix, the aligned elliptic-only solid passed raw readback on main. The numerical export produced a raw-invalid extrusion wall at both allowances even though default occurrence transfer was valid. With finite selectors, the selected numerical export passed independent raw readback at 20M and uncapped. It contained one valid solid with three faces and measured 4.712388980384688 mm³, matching the authored volume of 1.5π mm³. The fixture is covered by `test_elliptical_extrusion.py`.

**Product-bound mixed stock.** The replay verified source SHA-256 `d5938b9a17d4a11a538d22f1d2b9dcf4b5f03f7e644694debe01f9314a9e2b35`. Main `b2d0802a408d38db902c3a2816efd713536d7268` and the finite-selector kernel both retained body 0 as `tolerant_solid` with `native_sampled` proof at 20M and uncapped. All four runs used normal product-selected export and wrote the same `selected_document`, SHA-256 `e5019591a510ca55b2e8f64691355ab509968a25d338d7f97f4f280d3dad9d07`. Independent OpenCASCADE readback found one occurrence-reachable raw prototype solid with 8 faces, 16 edges and 12 vertices. The raw builder marked it invalid in all four runs. Default occurrence transfer marked it valid in all four.

**Delivery census.** The finite-selector kernel ran all 1,714 pairs against that same main and the frozen P1 results at `7a86b7ccac26b0c7a116451ec05747c9a5dd89cd`. The cohort comprised 35 P8 files (26 solid-only and 9 with surface models) and 822 controls, each at 20M and uncapped. The replay used one solver thread and a 600 s total deadline. All 772 of 822 checked controls at 20M and all 822 uncapped were retained. Neither P8 subset gained a checked whole-file export at either allowance. No main-built case was newly refused. The final replay had no target-only deadline and no charged-work increase above 10% against main. The earlier `00009206` timeout remains recorded above. Uncapped `00000449`, `00001881` and `00002449` hit the deadline on both revisions in the final replay. All three finished on P1.

Uncapped `00003119` was the only body-tier and STEP-byte change. Body 4 moved from `tolerant_solid` with `native_sampled` proof to `repaired_solid` with `numerical` proof. It failed raw readback on both revisions. Both revisions exported six bodies, two raw-valid and four raw-invalid. Open work increased from 367,246,804 to 370,485,146 units and export work decreased from 27,448,754 to 21,943,495 units. On uncapped `00008292`, elapsed time rose from **0.956 s on main to 128.998 s on the kernel**. Both charged 21,829,370 open units and retained the same surface body.

**Readback on the delivery kernel.** All seven individual P8 face exports passed raw validity. Their written pcurves reproduced the gaps in the earlier readback above. OpenCASCADE found both closed unit rims on the authored 16-digit bore's spline wall on each chart axis. Its split-bore export retained main's six coedge uses in the same order. The P21 twisted rod and bent drilled plate again passed raw validity, volume and point-classification checks.

### Integrated kernel: selected STEP records

Main `0f8e82ee94911cb01f7089e8c9bbbc7052dd5008` and kernel `caa8bff1ae824bd951226b69a462fbad6ce6eaf2` opened the same two files uncapped. In each, one body gained numerical proof instead of native sampled proof. The extra open work was accepted for those two gains only. Neither file gained a raw-valid solid: both revisions exported 30 bodies from `00000449` and seven from `00003119`.

| File | Body gaining proof | Main open work | Kernel open work | Increase | Main export work | Kernel export work |
|---|---:|---:|---:|---:|---:|---:|
| `00000449` | 28 | 1,000,324,183 | 1,157,897,585 | 15.75% | 137,881,820 | 146,936,823 |
| `00003119` | 4 | 25,471,606 | 28,709,948 | 12.71% | 14,903,990 | 14,735,231 |

**Only body 28 changed in the selected `00000449` document.** Its source SHA-256 was `24a10f92cf1bdea4014dd9abbdd647d8eed1209e6c9a361dacec6ca641e5e53c`. The full-file export digests were `bb5055d9db95f4394e45e982420deeaf6889d38adafb36ee9034ae71e359274d` on main and `44139ae539a6f52d8dcb6e14c4e4e8366694cee98829ae4d20d5cd028fd33734` on the kernel. A whole-document hash cannot identify which body changed.

The [per-body record comparison](p22-batch3-00000449-records.csv) starts at each source `MAPPED_ITEM` and follows every STEP reference, including the representation, transformation, units and geometry. The 30 sets of reachable records were disjoint. Comparison used the serialized lines in instance-number order, including the identifiers, references and line endings; nothing was renumbered or rounded for comparison. The other 29 bodies retained all 110,722 records byte-for-byte, including all 167 records of certified body 7 and all 173 of certified body 22. All 105,265 source records outside the 30 sets also matched. Joining the writer’s report-comment chunks revealed only body 28’s metadata had changed; all other report bytes and the non-report header and footer matched.

Before the numbering fix, body 28 displaced body 29’s root from `#229006` to `#261352`. The same comparison flagged **both** bodies. The kernel now preserves the native instance range before writing later unchanged prototypes. Body 29 keeps `#229006` and all 2,124 of its original records; body 28 alone grows from 13,886 to 46,232 records.

**Full paired census.** The [1,714 integrated-kernel rows](p22-batch3-integrated-census.csv) compare both allowances with that main and frozen P1 `7a86b7ccac26b0c7a116451ec05747c9a5dd89cd`. At 20M, P1 had 772 checked controls; main and the kernel both had 779. Uncapped, all three had 822. None of the 35 P8 files (26 solid-only, nine with surface models) produced a checked whole-file export at either allowance. The kernel lost no main-built case and introduced no deadline against main. Uncapped `00009206` was the only timeout: main reached 600.291 s and the kernel 600.222 s; P1 finished. The two historical timing exceptions above remain recorded.

Only the two uncapped observations in the table changed tier, STEP bytes or charged work. The whole-document digest flagged certified bodies 7 and 22 because they share `00000449`’s export; the literal record comparison above rules out a change to either. Six uncapped controls and three uncapped P8 files with unchanged observations took over 10% longer. This includes `00008292` at 47.170 s against 12.318 s on main, with the same 63,527,674 units of open work. No unchanged case increased charged work.

**Geometry on this kernel.** At 20M and uncapped the selected aligned elliptic bore rebuilt as one raw-valid three-face solid on both revisions. The product-bound mixed stock retained main’s native sampled tier and `e5019591a510ca55b2e8f64691355ab509968a25d338d7f97f4f280d3dad9d07` selected document; its eight-face raw prototype remained invalid, its occurrence valid. All seven isolated P8 face exports passed readback. The three `00004060` face `#61` exports had zero measured seam gap; maximum sampled pcurve distances remained 0.000593 mm there and 0.000242 mm on the four `00008292` faces. The twisted rod and bent drilled plate passed all eleven point classifications and retained their earlier measured volumes.

### Selected export at the native work boundary

The intermediate kernel `d819a816ee0391b1d8078a794bbccd0c0b8ec10f` was replayed against `0f8e82ee94911cb01f7089e8c9bbbc7052dd5008`. Each replay opened `00000449` uncapped, then exported the complete selected document under a **separate** work allowance. Body 28 had numerical proof in the opened model in all three runs.

| Export allowance | Main work | Intermediate work | Written body 28 | Changed body closures vs main |
|---|---:|---:|---|---|
| 137,881,820 | 137,881,820 | 137,881,820 | `tolerant_solid`, `native_sampled` | None |
| 140,000,000 | 137,881,820 | 137,881,820 | `tolerant_solid`, `native_sampled` | None |
| Uncapped | 137,881,820 | 146,936,823 | `repaired_solid`, `numerical` | 28 only |

At both finite limits, body 28 alone fell back. All 30 bodies were written without exhaustion. The complete STEP file, including its report, matched main’s SHA-256 `bb5055d9db95f4394e45e982420deeaf6889d38adafb36ee9034ae71e359274d`. Uncapped, no body fell back: the file matched `44139ae539a6f52d8dcb6e14c4e4e8366694cee98829ae4d20d5cd028fd33734` and the [30 record comparisons](p22-batch3-00000449-records.csv). The non-body records, report and header/footer outside body 28 were unchanged in all three comparisons.

All eight independent raw STEP readbacks (two stocks, two revisions, two allowances) also passed their expected checks. For the aligned elliptic bore, main wrote a native sampled solid and the intermediate kernel a numerically repaired solid; each had three faces, three edges, two vertices and a valid raw solid and occurrence. Mixed stock stayed native sampled and byte-identical at `e5019591a510ca55b2e8f64691355ab509968a25d338d7f97f4f280d3dad9d07`. Its eight-face, sixteen-edge, twelve-vertex prototype was raw-invalid on both revisions; the occurrence was valid. These are intermediate observations, not a substitute for the delivery replay.

**What the two-ellipse writer test proves.** The fixture has two aligned elliptic prototypes followed by a certified box. The test makes one named prototype exhaust its promotion attempt and gives the document enough work to finish. It follows each source mapping in the emitted STEP file for both choices. The designated body's wall rims use native spline pcurves, its sibling uses lines with finite parameter selectors, and the box keeps its certified root. The fixture exercises prototype-local fallback under a designated exhaustion.

On this unchanged geometry, preparing and inserting the numerical prototypes cost 22,467 and 22,470 units. The whole-document results explain why a limit between those two prices cannot test the selection:

| First prototype | Second prototype | Whole-document work |
|---|---|---:|
| Numerical | Numerical | 133,402 |
| Native | Numerical | 173,092 |
| Numerical | Native | 173,218 |
| Native | Native | 212,908 |

The mixed rows price the two choices independently, not outcomes of the normal allowance sweep. Both intervening limits (22,468 and 22,469) refused after 22,463 units. A normal export refused at 133,401; at 133,402 it wrote both numerical bodies. An all-or-nothing fallback can discard an affordable sibling when another promotion costs more than its native representation. Body 28 in `00000449` shows that cost direction: 146,936,823 units for the promoted document versus 137,881,820 for the native one. A real multi-promotion specimen that selects a mixed document under its normal allowance would be a useful follow-up; it is not evidence claimed here.

### Spring-junction comparison

The upstream replay compared prior main `0f8e82ee94911cb01f7089e8c9bbbc7052dd5008` with spring-junction main `45c130f83f52ce3f69007d15e886772e8bcb40d3`. Across all 1,714 pairs, census observations and charged work were identical, with no new stop signals. Uncapped `00009206` was the only timeout on either revision, at 600.291 s on prior main and 600.158 s on spring-junction main. [Upstream paired census](p22-batch3-spring-upstream-census.csv).

The batch replay paired spring-junction main `45c130f83f52ce3f69007d15e886772e8bcb40d3` with batch kernel `9cd74399ba32fa7a8756d0686589efa467607e22`. Both checked 779 of 822 controls at 20M and 822 of 822 uncapped. Both checked zero of 35 P8 files at either allowance. Only uncapped `00000449` and `00003119` changed. Only uncapped `00009206` timed out, at 600.158 s on both revisions. At the exact native export boundary and at 140M, the complete `00000449` document and all 30 prototype closures matched main byte for byte. Uncapped, only the closure for body 28 differed. [Batch paired census](p22-batch3-spring-batch-census.csv).

### Delivery replay on current main

This historical delivery replay paired kernel `42b576e863b6670ac612b75d6247c23aacac279e` with its main revision `3ffb77c2023775ab29d19c0deec79fbb532fa5ad`. This later pair includes the exact-number storage change and retained the spring-junction census observations and charged-work figures.

Both revisions opened the same `00000449` bytes (`24a10f92cf1bdea4014dd9abbdd647d8eed1209e6c9a361dacec6ca641e5e53c`) uncapped, then exported the selected document under each allowance below. Main opened body 28 as native sampled; the delivery kernel opened it as `repaired_solid` with numerical proof in 1,157,897,585 units. The export decision did not change the opened model.

| Export allowance | Main work | Delivery work | Body 28 actually written | Bodies falling back | Closures differing from main |
|---|---:|---:|---|---|---|
| 137,881,820 | 137,881,820 | 137,881,820 | `tolerant_solid`, `native_sampled` | 28 | None |
| 140,000,000 | 137,881,820 | 137,881,820 | `tolerant_solid`, `native_sampled` | 28 | None |
| Uncapped | 137,881,820 | 146,936,823 | `repaired_solid`, `numerical` | None | 28 only |

All six exports finished with 30 bodies. The [90 historical record comparisons](p22-batch3-42b576e8-00000449.csv) cover every prototype at every allowance, without changing STEP instance numbers. At both finite limits the complete files matched SHA-256 `bb5055d9db95f4394e45e982420deeaf6889d38adafb36ee9034ae71e359274d`. The uncapped kernel file was `44139ae539a6f52d8dcb6e14c4e4e8366694cee98829ae4d20d5cd028fd33734`; body 28 alone changed. Certified bodies 7 and 22 retained all 167 and 173 records respectively, and body 29 retained all 2,124. In each comparison all 105,265 records outside the prototypes matched byte-for-byte, as did the non-body report, header and footer.

The aligned and mixed stocks were also exported on **both** of these revisions at 20M and uncapped. All eight selected documents passed their expected independent readbacks. The aligned stock went from `tolerant_solid`/`native_sampled` on main to `repaired_solid`/`numerical` on the delivery kernel (document `565222dc77b92f5b4d23d3b1480a323778089fe4dc0999213aa1ad0ff0ba4ce7`). Each had one raw-valid three-face solid and a valid occurrence. The mixed stock stayed `tolerant_solid`/`native_sampled`; all four files had digest `e5019591a510ca55b2e8f64691355ab509968a25d338d7f97f4f280d3dad9d07`, a raw-invalid eight-face prototype and a valid occurrence.

**Historical census.** These [1,714 paired rows](p22-batch3-42b576e8-census.csv) cover all 35 P8 files (including all 26 without surface models) and 822 controls at both allowances, against main and frozen P1 `7a86b7ccac26b0c7a116451ec05747c9a5dd89cd`.

| Checked whole-file exports | P1 | Main | Delivery |
|---|---:|---:|---:|
| 822 controls, 20M | 772 | 779 | 779 |
| 822 controls, uncapped | 822 | 822 | 822 |
| 35 P8 files, 20M | 0 | 0 | 0 |
| 35 P8 files, uncapped | 0 | 0 | 0 |

No main-built file was newly refused, no control lost a checked export, and no file newly reached the deadline against main. Uncapped `00009206` was the sole timeout on both (600.152 s on main; 600.166 s on delivery). P1 finished that file; the previously accepted deadline exception remains visible. Uncapped open work increased only on the two bodies gaining numerical proof: `00000449` body 28, 1,000,324,183 to 1,157,897,585 (+15.75%), and `00003119` body 4, 25,471,606 to 28,709,948 (+12.71%). Neither file gained a raw-valid whole solid. The two apparent exact-body differences from `00000449`’s shared file hash are resolved by the literal closure comparisons above.

No unchanged observation increased charged work. Elapsed time nevertheless increased by over 10% on 30 default and 281 uncapped controls, and on one default and five uncapped P8 observations. For example, uncapped `00005860` took 23.670 s instead of 3.512 s, and `00008292` took 43.702 s instead of 7.212 s. The paired CSV records these times separately from work units. All seven isolated P8 exports passed raw readback; the two P21 probes retained their volumes and passed all eleven point classifications.

### Final production replay

**Historical replay, before the winding and selector fixes.** These [1,714 paired census results](p22-batch3-37c984e1-census.csv) compare kernel `37c984e168aabe27996040c721358aa006555496` with main `3ffb77c2023775ab29d19c0deec79fbb532fa5ad` and frozen P1 `7a86b7ccac26b0c7a116451ec05747c9a5dd89cd`. The [P8 source inventory](p8-swept-offset-census.md) distinguishes solid-only files from files containing surface models. The [next replay](#winding-and-selector-replay) supersedes these results.

| Checked whole-file exports | Files | P1 20M | Main 20M | Kernel 20M | P1 uncapped | Main uncapped | Kernel uncapped |
|---|---:|---:|---:|---:|---:|---:|---:|
| P8, solid-only | 26 | 0 | 0 | 0 | 0 | 0 | 0 |
| P8, with surface models | 9 | 0 | 0 | 0 | 0 | 0 | 0 |
| Controls | 822 | 772 | 779 | 779 | 822 | 822 | 822 |

No file newly refused or reached the deadline against main, and no control lost a checked export. Uncapped `00009206` was the only timeout: 600.152 s on main and 600.135 s on the kernel. P1 finished in 79.5 s with a partial opening; the deadline exception against P1 remains. Of the 35 P8 files, none gained a checked whole-file export.

Only two uncapped files changed charged work. On `00000449`, body 28 gained numerical proof: open work went from 1,000,324,183 to 1,157,897,585 (+15.75%). On `00003119`, body 4 gained numerical proof: open work went from 25,471,606 to 28,709,948 (+12.71%) and export work fell from 14,903,990 to 14,735,231. The raw builder judged **body 4 itself** `invalid_after_builder` despite its `repaired_solid`/`numerical` opening. None of the seven exported prototypes was raw-valid.

No unchanged case increased charged work. Elapsed time on unchanged controls exceeded main by over 10% on one default and 14 uncapped cases. For the solid-only P8 files the counts were two and three; for the surface-model P8 files, one and zero. Uncapped `00008292`, for example, went from 7.212 s to 42.088 s with 63,527,674 open units on both revisions.

**Selected `00000449` document.** Both revisions opened the same source uncapped; each of the three limits below applies to export only. The [90 literal record comparisons](p22-batch3-37c984e1-00000449.csv) follow all 30 source occurrences to their respective prototype closures at each limit. All six exports completed without exhaustion.

| Export allowance | Main work | Kernel work | Body 28 written | Fallbacks | Closures differing from main |
|---|---:|---:|---|---|---|
| 137,881,820 | 137,881,820 | 137,881,820 | `tolerant_solid` / `native_sampled` | 28 | None |
| 140,000,000 | 137,881,820 | 137,881,820 | `tolerant_solid` / `native_sampled` | 28 | None |
| Uncapped | 137,881,820 | 146,936,823 | `repaired_solid` / `numerical` | None | 28 only |

Both finite outputs matched main’s complete file, SHA-256 `bb5055d9db95f4394e45e982420deeaf6889d38adafb36ee9034ae71e359274d`. The uncapped kernel wrote `44139ae539a6f52d8dcb6e14c4e4e8366694cee98829ae4d20d5cd028fd33734`. The other 29 closures retained all 110,722 records, including 167 for certified body 7, 173 for certified body 22 and 2,124 for body 29. All 105,265 surrounding source records, the non-body report and the header/footer matched at each allowance.

**Elliptic stock.** Eight independent readbacks cover two stocks, two allowances and both revisions. On aligned stock, main wrote `native_sampled` (`d15fcb285412ffdccd27b2fda071896f6f7958b7fb65fe9532e3bddb96a78665`); the kernel wrote `numerical` (`565222dc77b92f5b4d23d3b1480a323778089fe4dc0999213aa1ad0ff0ba4ce7`). Each raw solid and occurrence was valid, with three faces, three edges and two vertices. All four mixed-stock documents matched `e5019591a510ca55b2e8f64691355ab509968a25d338d7f97f4f280d3dad9d07`: native sampled, eight faces, 16 edges, 12 vertices, raw-invalid solid and valid occurrence. On the shifted bore, swapping the seam’s associated references left the reader’s four endpoint joins unchanged. Rotating the wall loop by two uses changed which pcurve the reader attached to each oriented use; all four joins then missed by one full turn.

**Winding-face regression.** Passing the whole-file census comparison does not establish that every admitted face still exports. In `00004060`, solid `#78`, shell `#148`, original face `#61` admitted four pcurves but STEP export refused `step.numerical-rounding-topology`: the rounded atlas no longer had the original charts. The descending-trim witness refused at the same point, before handover. Both exported in the historical `42b576e8` replay. This is an isolated-face export regression, not a change in that file’s census result. In `00008292`, all four original cylindrical neighbours (`#63`, `#67`, `#93`, `#109`) still exported and passed independent raw face readback.

**Selection limit.** Document order can leave a cheaper later promotion unused when earlier expensive promotions exhaust the allowance. Selected export preserves STEP numbering before a promotion, and in the A / certified box / B case, B may get new STEP numbers if A is promoted and B falls back to its native geometry.

### Winding and selector replay

**Historical, before the selector refund.** Kernel `d1194775754800f89d9591e0c0e5e78de325f6b2`, main `3ffb77c2023775ab29d19c0deec79fbb532fa5ad`, P1 `7a86b7ccac26b0c7a116451ec05747c9a5dd89cd`. The [1,714 census rows](p22-batch3-d1194775-census.csv) cover both allowances. No control lost a checked whole-file export. No file newly refused or reached the deadline against main. Neither P8 group gained a checked whole-file export against P1:

| Cohort | Files | Checked at 20M (P1 / main / kernel) | Checked uncapped (P1 / main / kernel) |
|---|---:|---:|---:|
| P8 without surface models | 26 | 0 / 0 / 0 | 0 / 0 / 0 |
| P8 with surface models | 9 | 0 / 0 / 0 | 0 / 0 / 0 |
| Controls | 822 | 772 / 779 / 779 | 822 / 822 / 822 |

The no-new-deadline condition holds against main, **not against P1**. Uncapped `00009206` was the only timeout: 600.152 s on main and 600.143 s on the kernel. P1 returned a partial opening in 79.5 s.

**What exported.** In `00004060`, solid `#78`, shell `#148`, face `#61` exported with four fitted pcurves in its original and descending orientations. On both 55.8695242 mm and 60.0146717 mm rims the written selectors matched the active end knots. The reader measured zero seam gap in the original, descending and handover files. The largest edge-to-surface gap at 33 samples per rim was 0.000593 mm. On `00008292` the four cylindrical neighbours `#63`, `#67`, `#93` and `#109` exported 20 pcurve uses; the largest sampled gap was 0.000242 mm. These are face results, not whole-file admissions.

Eight stock readbacks covered both allowances on both revisions. The aligned ellipse rebuilt as a valid three-face solid and occurrence: native sampled on main, numerical on the kernel. The mixed cone-and-ellipse stock kept main’s native document byte for byte: eight faces, 16 edges, 12 vertices; the raw solid was invalid and the occurrence valid. Separately, at one significant digit the written upper selector on the zero-phase unit-major-radius ellipse is `6`, not a full turn. Selected export kept the native prototypes and the certified sibling. With one unit left at the winding proof, only the exhausted prototype fell back.

**Work and selection.** No unchanged case increased charged work. Elapsed time rose by over 10% on two solid-only P8 files, one surface-model P8 file and no controls at 20M; uncapped, the counts were three, zero and 16. Two uncapped openings changed: `00000449` rose from 1,000,324,183 to 1,157,897,585 units (+15.75%); `00003119` rose from 25,471,606 to 28,709,948 (+12.71%). Export of `00003119` fell from 14,903,990 to 14,735,231 units. Body 4 gained numerical proof, but its own raw root was `invalid_after_builder`; none of the seven exported prototypes was raw-valid.

The [90 prototype comparisons](p22-batch3-d1194775-00000449.csv) follow every `00000449` occurrence at each export allowance. At 137,881,820 and 140,000,000 units, all 30 closures and the complete document matched main (`bb5055d9db95f4394e45e982420deeaf6889d38adafb36ee9034ae71e359274d`). Body 28 kept its native geometry. Uncapped, only body 28 changed to numerical; export cost 146,936,823 units against main’s 137,881,820, and the kernel document hash was `44139ae539a6f52d8dcb6e14c4e4e8366694cee98829ae4d20d5cd028fd33734`. The other 29 closures kept all 110,722 records (including certified bodies 7 and 22). All 105,265 surrounding records, the non-body report and the header/footer matched at every allowance.

### Native-budget replay

**Exact native cost: 212,065 work units.** The reference document contains two zero-phase 1-by-0.5 mm elliptic prototypes and a certified box. Writing both ellipses directly with their native representations established the price. At exactly that allowance and one significant digit, the numerical writer declined both rim intervals. Selected export returned the discarded work, kept the box certified and produced the same bytes at the same cost without exhaustion. The public export API is unchanged.

**Historical, before near-circular ellipse fallback.** The [1,714 paired census rows](p22-batch3-9185a5bd-census.csv) compare kernel `9185a5bd7cde6a88cf9804f913c480dc34e36df7` with main `3ffb77c2023775ab29d19c0deec79fbb532fa5ad` and P1 `7a86b7ccac26b0c7a116451ec05747c9a5dd89cd`. No file newly refused or reached the deadline against main. No control lost a checked whole-file export:

| Cohort | Files | Checked at 20M (P1 / main / kernel) | Checked uncapped (P1 / main / kernel) |
|---|---:|---:|---:|
| P8 without surface models | 26 | 0 / 0 / 0 | 0 / 0 / 0 |
| P8 with surface models | 9 | 0 / 0 / 0 | 0 / 0 / 0 |
| Controls | 822 | 772 / 779 / 779 | 822 / 822 / 822 |

The no-new-deadline condition holds against main, not P1. Uncapped `00009206` reached 600.152 s on main and 600.138 s on the kernel; P1 returned a partial opening in 79.5 s. No unchanged case increased charged work. Elapsed time rose by over 10% on two solid-only P8 files, one surface-model P8 file and no controls at 20M; uncapped, the counts were three, zero and seven.

Only two uncapped openings changed charged work: `00000449` rose from 1,000,324,183 to 1,157,897,585 units (+15.75%) and `00003119` from 25,471,606 to 28,709,948 (+12.71%). On `00003119`, export cost fell from 14,903,990 to 14,735,231 units. Body 4 opened as `repaired_solid` / `numerical`, but its own raw root was `invalid_after_builder`. No raw-valid solid among the seven exported prototypes.

The [90 literal closure comparisons](p22-batch3-9185a5bd-00000449.csv) track all 30 `00000449` occurrences at 137,881,820 units, 140,000,000 units and uncapped. Both finite documents were byte-identical to main (`bb5055d9db95f4394e45e982420deeaf6889d38adafb36ee9034ae71e359274d`): body 28 fell back, and export used 137,881,820 units. Uncapped, only body 28 changed to numerical (`44139ae539a6f52d8dcb6e14c4e4e8366694cee98829ae4d20d5cd028fd33734` for the complete document); export used 146,936,823 units. The other 29 closures retained 110,722 records, including the certified bodies 7 and 22. All 105,265 surrounding records, non-body metadata, header and footer matched at all three allowances.

`00004060` solid `#78`, shell `#148`, face `#61` exported with four fitted pcurves. Both circular rims closed with zero measured seam gap in the original, descending and handover files; the largest gap to the 3D edge across 33 samples per rim was 0.000593 mm. All four `00008292` cylindrical neighbours (`#63`, `#67`, `#93`, `#109`) exported; the largest gap on their 20 pcurve uses was 0.000242 mm. Neither result admits the whole file.

Eight stock readbacks covered both revisions at both allowances. The aligned ellipse was a valid raw solid and occurrence, with three faces, three edges and two vertices: native sampled on main, numerical on the kernel. The mixed cone-and-ellipse stock retained main’s native document: eight faces, 16 edges, 12 vertices, an invalid raw solid and a valid occurrence.

The measurements on production revision `9185a5bd7cde6a88cf9804f913c480dc34e36df7` still apply at `4d3f62c8d46c59d7f5207489656928176c7681c0` because the only kernel differences are tests in `crates/catallax-step/src/numerical/curved.rs` and `crates/catallax-step/tests/numerical_periodic.rs`.

### Near-circular ellipse replay

At 17 significant digits, the exact semi-axes 1 mm and 0.999999999999999999 mm both write as `1`. Standalone numerical export refused with `step.numerical-rounding-topology`. Selected export kept the native three-face prototype; its ordinary elliptic sibling remained numerical and the box remained certified. In the separate one-digit test, the two zero-phase elliptic prototypes and their certified box still exported byte for byte at the native-only cost of **212,065** units.

The [1,714 historical census pairs](p22-batch3-47e9fb45-census.csv) compare kernel `47e9fb45b0862f086797819abf04715dcbcdc233` with main `3ffb77c2023775ab29d19c0deec79fbb532fa5ad` and P1 `7a86b7ccac26b0c7a116451ec05747c9a5dd89cd`.

| Checked whole-file exports | Files | At 20M: P1 / main / kernel | Uncapped: P1 / main / kernel |
|---|---:|---:|---:|
| P8 without surface models | 26 | 0 / 0 / 0 | 0 / 0 / 0 |
| P8 with surface models | 9 | 0 / 0 / 0 | 0 / 0 / 0 |
| Controls | 822 | 772 / 779 / 779 | 822 / 822 / 822 |

No control lost a checked export, and no file newly refused or reached the deadline against main. The deadline condition still fails against P1: uncapped `00009206` timed out at 600.152 s on main and 600.147 s on the kernel; P1 returned a partial opening in 79.5 s. No unchanged case increased charged work. Elapsed time rose by over 10% on two solid-only P8 files, one surface-model P8 file and two controls at 20M; uncapped the counts were three, zero and seven.

Only the uncapped openings of `00000449` and `00003119` increased charged work: 1,000,324,183 to 1,157,897,585 units (+15.75%) and 25,471,606 to 28,709,948 (+12.71%), respectively. `00003119` export fell from 14,903,990 to 14,735,231 units. Body 4 was numerically admitted as a repaired solid but its own exported root was `invalid_after_builder`; none of the seven exported prototypes was raw-valid.

The [90 prototype comparisons](p22-batch3-47e9fb45-00000449.csv) cover all 30 `00000449` occurrences at three export allowances. At 137,881,820 and 140,000,000 units the complete file matched main (`bb5055d9db95f4394e45e982420deeaf6889d38adafb36ee9034ae71e359274d`), body 28 retained native geometry, and export used 137,881,820 units. Uncapped, only body 28 changed to numerical; export used 146,936,823 units and produced `44139ae539a6f52d8dcb6e14c4e4e8366694cee98829ae4d20d5cd028fd33734`. All three comparisons preserved the 110,722 records in the other 29 closures (including certified bodies 7 and 22), the 105,265 surrounding records and the non-body metadata and header/footer.

**Face and stock readbacks.** At 16 digits, `00004060` solid `#78`, shell `#148`, face `#61` exported in original and descending orientations, and both handovers reproduced the corresponding bytes. The reader checked the written selectors against the active knots of each rim. The separate original, descending and handover face readbacks measured zero seam gap and at most 0.000593 mm to the 3D edge. All 20 cylindrical pcurve uses on `00008292` faces `#63`, `#67`, `#93` and `#109` exported; their largest sampled gap was 0.000242 mm. These isolated results do not admit either whole file.

Eight stock readbacks covered the two revisions at both allowances. The aligned stock rebuilt as one valid three-face solid and occurrence: native sampled on main, numerical on the kernel. For the mixed cone-and-ellipse stock, the kernel retained main’s native document byte for byte: eight faces, 16 edges, 12 vertices, an invalid raw solid and a valid occurrence.

### Decimal representability replay

**The 35 P8 files were remeasured. No control lost a checked export. No new file reached the deadline against main.** Against P1, the existing uncapped `00009206` exception remains: P1 returned a partial opening in 79.5 s; main and this kernel timed out at 600.152 s and 600.136 s. Neither P8 group gained a checked whole-file export.

The [1,714 historical census pairs](p22-batch3-d2db99dd-census.csv) record kernel `d2db99dd8124032c945955c552c1c7c58f9a0cf7`, main `3ffb77c2023775ab29d19c0deec79fbb532fa5ad` and P1 `7a86b7ccac26b0c7a116451ec05747c9a5dd89cd`.

| Checked whole-file exports | Files | At 20M: P1 / main / kernel | Uncapped: P1 / main / kernel |
|---|---:|---:|---:|
| P8 without surface models | 26 | 0 / 0 / 0 | 0 / 0 / 0 |
| P8 with surface models | 9 | 0 / 0 / 0 | 0 / 0 / 0 |
| Controls | 822 | 772 / 779 / 779 | 822 / 822 / 822 |

**Translation and rim width.** Translating the aligned bore along Z by exactly 10000000000.0000004 mm exposes two separate limits. At the default opening tolerance, main rejected the native self-loop `#20` before export; there is no native prototype for the selector to recover. With an explicit 0.001 mm initial opening tolerance, the native body exists. The 17-digit numerical writer still refused the vertex’s 0.0000004 mm rounding error against its 0.0000001 mm limit, but selected export emitted the native three-face prototype. For the 0.02 × 0.01 mm zero-phase bore, `[0,6]` at one digit misses about 0.283 radians even though the displacement fits within 0.01 mm. The writer rejected each rim in both directions on this bore and the 1 × 0.5 mm bore. The larger two-bore document with its certified box still matched the native-only bytes and cost of **212,065** units.

**Cylinder and winding readbacks.** On the nearly full cylinder, replacing the fitted straight pcurve at `u = 2π − ε` with the authored cubic `[u, u + 3ε, u, u]` (`ε = 1e−8`) rebuilt the patch as an independent trim. At 16 digits, face `#61` of `00004060` and its descending witness each exported and reproduced the same bytes after handover. Independent readbacks measured zero seam gap and at most 0.000593 mm from the 3D rim. All 20 pcurve uses on faces `#63`, `#67`, `#93` and `#109` of `00008292` exported, with at most 0.000242 mm sampled gap. Eight stock readbacks covered main and kernel at both allowances: the aligned stock had a valid raw solid and occurrence on both; the mixed cone and ellipse kept the same native bytes, invalid raw solid and valid occurrence.

**Work and prototype identity.** No unchanged case increased charged work. Among otherwise unchanged observations, elapsed time rose over 10% on four solid-only P8 files, one surface-model P8 file and three controls at 20M; uncapped the counts were three, zero and six. The two changed openings were uncapped: `00000449` rose from 1,000,324,183 to 1,157,897,585 units (+15.75%); `00003119` rose from 25,471,606 to 28,709,948 (+12.71%). The latter’s export fell from 14,903,990 to 14,735,231 units. Its numerical body 4 was `invalid_after_builder` at its own exported root; none of the seven raw solids was valid.

The [90 literal prototype comparisons](p22-batch3-d2db99dd-00000449.csv) cover every `00000449` body at three allowances. At 137,881,820 and 140,000,000 units body 28 fell back, export cost 137,881,820 units, and the entire document matched main (`bb5055d9db95f4394e45e982420deeaf6889d38adafb36ee9034ae71e359274d`). Uncapped, only body 28 changed: export cost 146,936,823 units (`44139ae539a6f52d8dcb6e14c4e4e8366694cee98829ae4d20d5cd028fd33734`). The other 29 closures kept all 110,722 records, including certified bodies 7 and 22. The 105,265 surrounding records, non-body metadata, header and footer matched at all three allowances.

### Written-form proof replay

**The 35 P8 files were remeasured. No control lost a checked whole-file export, and no file newly reached the deadline against main.** Uncapped `00009206` remains the exception against P1: P1 partially opened it in 79.5 s, while main and the kernel timed out at 600.152 s and 600.136 s. Neither P8 group gained a checked whole-file export.

The [1,714 historical census pairs](p22-batch3-e8406ed6-census.csv) compare kernel `e8406ed63eccc474d34dcf041afeef07c87e7821`, main `3ffb77c2023775ab29d19c0deec79fbb532fa5ad` and P1 `7a86b7ccac26b0c7a116451ec05747c9a5dd89cd`. The [exact-source replay](#exact-source-winding-replay) below supersedes this revision’s handling of a broken source seam.

| Checked whole-file exports | Files | At 20M: P1 / main / kernel | Uncapped: P1 / main / kernel |
|---|---:|---:|---:|
| P8 without surface models | 26 | 0 / 0 / 0 | 0 / 0 / 0 |
| P8 with surface models | 9 | 0 / 0 / 0 | 0 / 0 / 0 |
| Controls | 822 | 772 / 779 / 779 | 822 / 822 / 822 |

**Rational seam witness.** With `r = 1.00000000000000004`, the opposing end rows `[1,r]` and `[r,r²]` have exactly proportional weights. At 17 digits they become `[1,1]` and `[1,1.0000000000000001]`, which no longer define the same seam parameterization. Standalone export refused. Selected export rechecked the original selectors, controls, poles and weights and emitted the retained seven-face native solid. Increasing the last exact weight by `1e−34` yielded the same decimal rows but broke source proportionality: selected export then returned the original refusal. Both outcomes were tested on both chart axes with ascending and descending rims.

#### Written-form checks and selection

The producer marks a representability refusal without changing its original diagnostic. Selection reads that mark; it does not infer the cause from the text. Private writer exhaustion retains its existing fallback. Caller exhaustion, deadlines and undecided arithmetic do not authorize fallback.

| Check in the numerical writer | Classification |
|---|---|
| Length and scalar tokens | A written enclosure exceeding the scalar limit is a format failure for vertices, line magnitudes, axes and placements. The writer does not enlarge the limit. |
| Lines and planes | Collapse of distinct parameters, a formerly nonzero direction or magnitude, or a valid plane frame is a written-form failure. So is a written reversal of a retained finite line. The planar inverse and order checks run in the full written audit; malformed source directions and unsupported source geometry are separate refusals. |
| Cone, sphere and ring-torus geometry | A cone angle that fails after rounding is compared with its unrounded acute-angle enclosure. Loss of the written cone slope or frame is a representation failure. Sphere and torus constructors repeat the radius and frame predicates, including the strict major/minor inequality. Wrong-carrier and rational-radius requirements are not rounding failures. |
| Analytic inverses and circular arcs | Failed axial or polar projection, branch selection, anchored positive ray, zero-phase limit or positive sub-turn interval is compared with the corresponding unrounded projection or anchored interval. The complete-circle span has a source-span witness. A failed cylinder-cell normalization is checked at the source minimum. |
| Ellipses and finite affine pcurves | Collapsed written axes, a failed phase whose source projection passes, coincident rim selectors, or missed angular or physical rim coverage can decline a promotion. So can a collapsed edge interval or loss of direction when the source UV endpoints differ. An already constant UV copy is not rescued. The [generator replay](#elliptic-generator-replay) also covers admitted rim anchors whose written displacement is no longer parallel to the written extrusion axis. |
| Spline components | The source has ordered knots and positive weights. Merged distinct knots, vanished weights, a reversed or collapsed mapped parameter interval, or invalid rounded knot/weight data concern the encoding. An empty exact clipping interval, missing rational source data and missing stable edge binding do not. |
| Rational patches and atlases | On failure, selection checks the projection or repartition against the exact carrier under the same reconstruction method. A changed written chart layout can decline a promotion; a reconstruction that also fails on the exact source cannot. Standalone ordinary bisected-atlas and unsupported RationalPatch winding refusals keep their diagnostics. |
| Rational winding | Check finite selectors against active knots, monotone full-turn controls at constant height, coincident poles and proportional homogeneous end weights. A failed decimal proof permits fallback only when the corresponding source proof passes; the atlas or copy tag alone proves none of these. |

Unsupported carrier families, unsupported fitted closed-ellipse pcurves, distant source charts, token parse errors, changed reread bytes, nonfinite binary64 rounding bounds and output-graph errors are not losses of source proofs. An impossible square-root sign in a sum of squares is an arithmetic check. Receiver refits and full audit readmission have their own tolerances; source admission does not guarantee either will pass.

#### Regression measurements

- The 16-digit `00004060` face `#61` and descending witness exported and round-tripped through handover. Independent reads of original, descending and handover files found two closed rims each, zero seam gap and a maximum sampled distance of 0.000593 mm. All 20 pcurve uses on `00008292` faces `#63`, `#67`, `#93` and `#109` exported (maximum 0.000242 mm). Neither isolated result admits the whole file.
- Eight stock readbacks covered both allowances on main and kernel. The aligned stock had a valid raw solid and occurrence on both. The mixed cone-and-ellipse stock kept main’s native bytes, invalid raw solid and valid occurrence. The coarse two-ellipse and certified-box file still matched its native-only export byte for byte at **212,065** units.
- No unchanged case increased charged work. Among otherwise unchanged observations, wall time rose over 10% at 20M on two solid-only P8 files, one surface-model P8 file and two controls; uncapped the counts were three, zero and three. Uncapped opening work increased on `00000449` (+15.75%, 1,000,324,183 to 1,157,897,585) and `00003119` (+12.71%, 25,471,606 to 28,709,948). The latter’s export fell from 14,903,990 to 14,735,231. Its numerical body 4 remained `invalid_after_builder` at its own raw root; none of seven raw solids was valid.
- The [90 historical prototype comparisons](p22-batch3-e8406ed6-00000449.csv) cover all 30 `00000449` bodies. At 137,881,820 and 140,000,000 units the complete file matched main (`bb5055d9db95f4394e45e982420deeaf6889d38adafb36ee9034ae71e359274d`); only body 28 fell back and export used 137,881,820 units. Uncapped, only body 28 changed; export used 146,936,823 units (`44139ae539a6f52d8dcb6e14c4e4e8366694cee98829ae4d20d5cd028fd33734`). The other 29 closures retained 110,722 records including certified bodies 7 and 22. All 105,265 surrounding records, non-body metadata, header and footer matched.

### Exact-source winding replay

**Selected export requires two winding proofs.** It checks the finite pcurve and seam on the original rational atlas before rounding or repartition. Only a qualifying source reaches the written proof. If the original seam is broken, the prototype stays native; if rounding breaks a proved seam, the format refusal also keeps it native. Neither outcome relaxes standalone STEP admission. The source and written checks share the rim’s 100,000-unit proof allowance.

The regression compared the complete selected STEP bytes with a native-only export and followed the occurrence to its seven-face solid. Each row was exercised on both chart axes with ascending and descending rims. All three standalone writes returned `step.numerical-unsupported`.

| Opposing weight rows | Exact seam | At 17 digits | Selected export |
|---|---|---|---|
| `[1,r]`, `[r,r²]`, `r=1.00000000000000004` | Proportional | Not proportional | Native: decimal refusal |
| Same rows with `1e−34` added to `r²` | Not proportional | Not proportional | Native: source does not qualify |
| `[1,s]`, `[s,1.00000000000000003]`, `s=1.00000000000000001` | Not proportional | All four weights are `1` | Native: source does not qualify |

The [1,714 historical census pairs](p22-batch3-fcfe1113-census.csv) compare kernel `fcfe1113f9802b8c2ae14d5fc2d972d7330d99ce`, main `3ffb77c2023775ab29d19c0deec79fbb532fa5ad` and P1 `7a86b7ccac26b0c7a116451ec05747c9a5dd89cd`.

| Checked whole-file exports | Files | At 20M: P1 / main / kernel | Uncapped: P1 / main / kernel |
|---|---:|---:|---:|
| P8 without surface models | 26 | 0 / 0 / 0 | 0 / 0 / 0 |
| P8 with surface models | 9 | 0 / 0 / 0 | 0 / 0 / 0 |
| Controls | 822 | 772 / 779 / 779 | 822 / 822 / 822 |

No control lost a checked export. No file newly timed out against main. Against P1 the uncapped exception remains `00009206`: P1 partially opened it in 79.5 s; main and the kernel timed out at 600.152 s and 600.141 s. No unchanged case used more charged work. For unchanged observations, elapsed time rose over 10% at 20M on three solid-only P8 files, one surface-model file and one control; uncapped the counts were three, zero and four.

Uncapped, opening work rose on `00000449` (1,000,324,183 to 1,157,897,585; +15.75%) and `00003119` (25,471,606 to 28,709,948; +12.71%). `00003119` export fell from 14,903,990 to 14,735,231 units. Its numerical body 4 was still invalid at the raw root; none of its seven raw solids was valid.

The [90 historical closure comparisons](p22-batch3-fcfe1113-00000449.csv) cover every `00000449` body at three allowances. At 137,881,820 and 140,000,000 units only body 28 fell back; the document matched main byte for byte and cost 137,881,820 units. Uncapped export used 146,936,823 units; only body 28 changed. The other 29 closures (110,722 records), all 105,265 surrounding records, occurrence metadata, header and footer matched.

Independent reads of `00004060` face `#61`, its descending witness and its handover each found two closed rims with zero seam gap and at most 0.000593 mm sampled deviation. The four named `00008292` faces retained all 20 uses, at most 0.000242 mm from the edges. The aligned elliptic stock had a valid raw solid and valid occurrence. The mixed cone-and-ellipse stock kept main’s native bytes, invalid raw solid and valid occurrence at both allowances. The two coarse elliptic prototypes and certified box still matched the native-only export at **212,065** units.

### Elliptic generator replay

**The 5-12-13 bore kept its native STEP solid.** Its two exact input anchors differ by a positive multiple of `(5,0,12)`. At 17 digits their written displacement is no longer parallel to the written extrusion direction. Standalone export and audit both returned `numerical.invalid-trim` (“elliptic rim anchors must share one generatrix”). Selected export followed the occurrence to the native elliptic wall and matched the native-only file byte for byte. A genuine invalid source or an undecided calculation does not acquire this precision classification.

The winding resource regression left one work unit at the **written** proof, after the exact source passed. Only the first prototype fell back; its sibling remained numerical. The coarse two-ellipse and certified-box export still matched its native-only file at **212,065** units.

For the [1,714 census comparisons](p22-batch3-delivery-census.csv), P1 `7a86b7ccac26b0c7a116451ec05747c9a5dd89cd`, main `afd1f3a81b21aac48720f442d0d10b6d3f09699f` and kernel `6ee35aba239ab43c095314e135f4296e5ac5965e` each had a separate release build and target directory. All 5,142 observations used the same 857 hash-verified files, platform, independent reader and 600-second deadline. Timings and charged work below are from this replay, not from the earlier platform.

| Checked whole-file exports | Files | At 20M: P1 / main / kernel | Uncapped: P1 / main / kernel |
|---|---:|---:|---:|
| P8 without surface models | 26 | 0 / 0 / 0 | 0 / 0 / 0 |
| P8 with surface models | 9 | 0 / 0 / 0 | 0 / 0 / 0 |
| Controls | 822 | 772 / 779 / 779 | 822 / 822 / 822 |

No control lost a checked export. No file newly reached the deadline against main. Uncapped `00009206` remains the exception against P1: P1 partially opened it in 78.144 s; main and the kernel timed out at 600.116 and 600.103 s. Neither P8 group gained a checked whole-file export.

No unchanged observation used more charged work. At 20M, wall time rose over 10% on one unchanged solid-only P8 file, two surface-model files and 60 controls; uncapped, the counts were three, zero and 51. Two uncapped P8 openings used more work: `00000449` rose from 1,000,327,826 to 1,157,900,864 units (+15.75%), and `00003119` from 25,460,058 to 28,698,400 (+12.72%). `00003119` export fell from 14,903,976 to 14,735,217 units. Its numerical body 4 was still invalid at its raw root; none of the seven raw solids was valid.

The [90 literal prototype comparisons](p22-batch3-delivery-00000449.csv) start at each `00000449` occurrence, including its mapping, context, placement and solid records. At 137,881,820 and 140,000,000 units only body 28 fell back: the document matched main byte for byte and cost 137,881,598 units. Uncapped, body 28 was numerical and export used 146,936,615 units. The other 29 closures retained all 110,722 records and their metadata, including certified bodies 7 and 22. All 105,265 surrounding records, non-body report fields, header and footer matched.

Seven independent STEP sheet reads passed the raw builder. For `00004060` face `#61`, its descending witness and its handover, both rims closed with zero sampled seam gap and at most 0.000593 mm deviation. The four named `00008292` faces retained all 20 uses, at most 0.000242 mm from the edges. Eight whole-stock reads covered main and kernel at both allowances: the aligned elliptic stock had a valid solid and occurrence; the mixed cone-and-ellipse stock kept main’s native bytes, invalid raw solid and valid occurrence.

Receiver refits on elliptic walls remain a follow-up: a refit can propose a spline where the wall requires elementary rim and seam copies. This change does not modify those paths.

### Handover fix: output equivalence

The delivery measurements above are from `6ee35aba239ab43c095314e135f4296e5ac5965e`. We compared that revision with `128704f5eec53f389efe79e578f9ad780cccf0c9`, which checks native trim bindings before the winding proof. The stale-edge and stale-face tests returned typed refusals on the fixed kernel.

- **P22 census:** Both revisions ran the same 35 P8 files and 822 controls at 20M and uncapped. All 1,714 pairs had the same terminal outcome and identical emitted bytes, including 1,689 STEP files, export metadata and refusal records. On uncapped `00009206`, neither revision emitted a result before the 600-second deadline. The two additional `00000449` exports at 137,881,820 and 140,000,000 units also matched byte for byte.
- **477-case replay:** Both revisions passed all four families against the accepted answers. The two runs had identical comparable manifests, charged work and all 409 emitted files (44,119,210 bytes).

The measured delivery outcomes therefore carry to the fixed kernel. Elapsed times remain measurements of the earlier revision; the comparison did not remeasure them.

### Winding and selector replay

**Historical, before the selector refund.** Kernel `d1194775754800f89d9591e0c0e5e78de325f6b2`, main `3ffb77c2023775ab29d19c0deec79fbb532fa5ad`, P1 `7a86b7ccac26b0c7a116451ec05747c9a5dd89cd`. The [1,714 census rows](p22-batch3-d1194775-census.csv) cover both allowances. No control lost a checked whole-file export. No file newly refused or reached the deadline against main. Neither P8 group gained a checked whole-file export against P1:

| Cohort | Files | Checked at 20M (P1 / main / kernel) | Checked uncapped (P1 / main / kernel) |
|---|---:|---:|---:|
| P8 without surface models | 26 | 0 / 0 / 0 | 0 / 0 / 0 |
| P8 with surface models | 9 | 0 / 0 / 0 | 0 / 0 / 0 |
| Controls | 822 | 772 / 779 / 779 | 822 / 822 / 822 |

The no-new-deadline condition holds against main, **not against P1**. Uncapped `00009206` was the only timeout: 600.152 s on main and 600.143 s on the kernel. P1 returned a partial opening in 79.5 s.

**What exported.** In `00004060`, solid `#78`, shell `#148`, face `#61` exported with four fitted pcurves in its original and descending orientations. On both 55.8695242 mm and 60.0146717 mm rims the written selectors matched the active end knots. The reader measured zero seam gap in the original, descending and handover files. The largest edge-to-surface gap at 33 samples per rim was 0.000593 mm. On `00008292` the four cylindrical neighbours `#63`, `#67`, `#93` and `#109` exported 20 pcurve uses; the largest sampled gap was 0.000242 mm. These are face results, not whole-file admissions.

Eight stock readbacks covered both allowances on both revisions. The aligned ellipse rebuilt as a valid three-face solid and occurrence: native sampled on main, numerical on the kernel. The mixed cone-and-ellipse stock kept main’s native document byte for byte: eight faces, 16 edges, 12 vertices; the raw solid was invalid and the occurrence valid. Separately, at one significant digit the written upper selector on the zero-phase unit-major-radius ellipse is `6`, not a full turn. Selected export kept the native prototypes and the certified sibling. With one unit left at the winding proof, only the exhausted prototype fell back.

**Work and selection.** No unchanged case increased charged work. Elapsed time rose by over 10% on two solid-only P8 files, one surface-model P8 file and no controls at 20M; uncapped, the counts were three, zero and 16. Two uncapped openings changed: `00000449` rose from 1,000,324,183 to 1,157,897,585 units (+15.75%); `00003119` rose from 25,471,606 to 28,709,948 (+12.71%). Export of `00003119` fell from 14,903,990 to 14,735,231 units. Body 4 gained numerical proof, but its own raw root was `invalid_after_builder`; none of the seven exported prototypes was raw-valid.

The [90 prototype comparisons](p22-batch3-d1194775-00000449.csv) follow every `00000449` occurrence at each export allowance. At 137,881,820 and 140,000,000 units, all 30 closures and the complete document matched main (`bb5055d9db95f4394e45e982420deeaf6889d38adafb36ee9034ae71e359274d`). Body 28 kept its native geometry. Uncapped, only body 28 changed to numerical; export cost 146,936,823 units against main’s 137,881,820, and the kernel document hash was `44139ae539a6f52d8dcb6e14c4e4e8366694cee98829ae4d20d5cd028fd33734`. The other 29 closures kept all 110,722 records (including certified bodies 7 and 22). All 105,265 surrounding records, the non-body report and the header/footer matched at every allowance.

### Native-budget replay

**Exact native cost: 212,065 work units.** The reference document contains two zero-phase 1-by-0.5 mm elliptic prototypes and a certified box. Writing both ellipses directly with their native representations established the price. At exactly that allowance and one significant digit, the numerical writer declined both rim intervals. Selected export returned the discarded work, kept the box certified and produced the same bytes at the same cost without exhaustion. The public export API is unchanged.

The [1,714 paired census rows](p22-batch3-delivery-census.csv) compare kernel `9185a5bd7cde6a88cf9804f913c480dc34e36df7` with main `3ffb77c2023775ab29d19c0deec79fbb532fa5ad` and P1 `7a86b7ccac26b0c7a116451ec05747c9a5dd89cd`. No file newly refused or reached the deadline against main. No control lost a checked whole-file export:

| Cohort | Files | Checked at 20M (P1 / main / kernel) | Checked uncapped (P1 / main / kernel) |
|---|---:|---:|---:|
| P8 without surface models | 26 | 0 / 0 / 0 | 0 / 0 / 0 |
| P8 with surface models | 9 | 0 / 0 / 0 | 0 / 0 / 0 |
| Controls | 822 | 772 / 779 / 779 | 822 / 822 / 822 |

The no-new-deadline condition holds against main, not P1. Uncapped `00009206` reached 600.152 s on main and 600.138 s on the kernel; P1 returned a partial opening in 79.5 s. No unchanged case increased charged work. Elapsed time rose by over 10% on two solid-only P8 files, one surface-model P8 file and no controls at 20M; uncapped, the counts were three, zero and seven.

Only two uncapped openings changed charged work: `00000449` rose from 1,000,324,183 to 1,157,897,585 units (+15.75%) and `00003119` from 25,471,606 to 28,709,948 (+12.71%). On `00003119`, export cost fell from 14,903,990 to 14,735,231 units. Body 4 opened as `repaired_solid` / `numerical`, but its own raw root was `invalid_after_builder`. No raw-valid solid among the seven exported prototypes.

The [90 literal closure comparisons](p22-batch3-delivery-00000449.csv) track all 30 `00000449` occurrences at 137,881,820 units, 140,000,000 units and uncapped. Both finite documents were byte-identical to main (`bb5055d9db95f4394e45e982420deeaf6889d38adafb36ee9034ae71e359274d`): body 28 fell back, and export used 137,881,820 units. Uncapped, only body 28 changed to numerical (`44139ae539a6f52d8dcb6e14c4e4e8366694cee98829ae4d20d5cd028fd33734` for the complete document); export used 146,936,823 units. The other 29 closures retained 110,722 records, including the certified bodies 7 and 22. All 105,265 surrounding records, non-body metadata, header and footer matched at all three allowances.

`00004060` solid `#78`, shell `#148`, face `#61` exported with four fitted pcurves. Both circular rims closed with zero measured seam gap in the original, descending and handover files; the largest gap to the 3D edge across 33 samples per rim was 0.000593 mm. All four `00008292` cylindrical neighbours (`#63`, `#67`, `#93`, `#109`) exported; the largest gap on their 20 pcurve uses was 0.000242 mm. Neither result admits the whole file.

Eight stock readbacks covered both revisions at both allowances. The aligned ellipse was a valid raw solid and occurrence, with three faces, three edges and two vertices: native sampled on main, numerical on the kernel. The mixed cone-and-ellipse stock retained main’s native document: eight faces, 16 edges, 12 vertices, an invalid raw solid and a valid occurrence.

The measurements on production revision `9185a5bd7cde6a88cf9804f913c480dc34e36df7` still apply at `763ba1b4bebf9cfe24898a7b008d4f6ce949f038` because the only kernel differences are tests in `crates/catallax-step/src/numerical/curved.rs` and `crates/catallax-step/tests/numerical_periodic.rs`.

### Deferred geometry

See the [admission limits](../pieces/08-step-import-repair.md#spline-retries-in-opened-step) for deferred elliptic rims and cylindrical cutouts. One cap-clearance example is a centered ellipse with semiaxes 4 and 0.5 mm in a 10 × 2 mm cap. The ellipse clears the long sides by 0.5 mm, while its enclosing disk crosses them. The disk check also limits coverage of disjoint elongated bores and elliptic tubes.

- `00004060`, face `#49`: edge `#3089` failed the distance check, not the winding check. On the first span of its full turn, at edge parameter 0.00153398, the proposed lift was at `(3.99923300946, 0.04249510773)` on the fitted offset. The 3D gap was 0.000785241 mm; the signed normal component was −0.000785241 mm. Dropping that edge point again gave a closest-point gap of 0.000785241 mm. Refining the angular interpolation did not remove the normal discrepancy. The lift limit remains 0.000625 mm.
- `00008292`, face `#69`: the spline's three smooth components cover `u` from −0.017234274 to 0, 0 to 1, and 1 to 1.01. Its fitted trim controls span 0 to 1.000000000000438. The middle component does not contain the full control hull. That does not prove the trim crosses the join, but selecting that component or rounding the last control to 1 would not prove containment either. This face needs a tighter parameter-image bound or new checked trims.
