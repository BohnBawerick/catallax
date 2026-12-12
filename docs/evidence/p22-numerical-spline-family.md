# P22 evidence: the numerical spline face family

These measurements cover the files [P8](p8-swept-offset-census.md) studied. See the [opened STEP offset contract](../pieces/08-step-import-repair.md#certified-spline-offsets-in-opened-step) for current admission behavior.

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

The circular-trim check distinguishes winding from distance. Each lifted rim traverses one chart period; its positive-weight Bézier controls progress in one direction, with the other chart coordinate fixed. The two rims traverse opposite ways. The patch's end rows represent the same seam, which the export uses twice in opposite directions. When writing rounded STEP knots, the writer compares internal chart cuts as subdivisions of the written knot spans and checks all four neighbour identities. Those cuts are not independently rounded STEP tokens.

On `00004060`, face `#61` admitted with both source rims and both uses of the derived seam. The face exported as a 21,201-byte surface STEP. On `00008292`, faces `#63`, `#67`, `#93` and `#109` exported with 2, 8, 8 and 2 retained cylinder pcurves respectively. On `#93` and `#109` the elementary and spline edges originally met one turn apart on the written chart. Starting the loop on the elementary cylinder's sheet closed both wires without changing the 3D geometry. OpenCASCADE's raw surface builder and `BRepCheck_Analyzer` accepted all five face exports. None is a checked whole-file solid.

### Axial ellipse and a neighbouring cone

A synthetic square stock with an axial elliptic bore exercises the positive path: the importer keeps the major and minor radii, repairs the missing seam and writes the bore and its two rims. A second stock adds a conical hole to the same solid. The curved writer cannot export cones. The extended pass leaves this stock at its previous `tolerant_solid` tier with `native_sampled` proof rather than promoting it to a numerical body that cannot be written.

The mixed stock was bound to a product before export (source SHA-256 `d5938b9a17d4a11a538d22f1d2b9dcf4b5f03f7e644694debe01f9314a9e2b35`). At both allowances, main `7e8be9d97d0a9c5c88054b12266153a62a0f7763` and kernel `5536c97dc2b60caa5c16df75b4d782f8327d9605` wrote the same selected document, SHA-256 `e5019591a510ca55b2e8f64691355ab509968a25d338d7f97f4f280d3dad9d07`. The raw builder found one reachable solid with eight faces, sixteen edges and twelve vertices; it marked the prototype invalid on both revisions. Default occurrence transfer marked the shape valid on both. Neither bore was omitted, and this is not a gain in raw validity.

The fallback applies only when the new representation is used. A conical bore beside a separate spline face that needs the earlier adaptive offset fit still builds as a numerical solid, as on main.

In a two-body input, the first body had an elliptic bore and the second needed an adaptive spline offset. At main's measured allowance of 120,144,330 units, both revisions kept the first body native sampled and admitted the second numerically. Without the cap, the kernel admitted both for 121,192,410 units. The new bore did not consume the offset's allowance.

On main and the final kernel, the open unit cylinder admits both authored cubic controls `[u, u + 2ε, u, u]` and `[u, u + 3ε, u, u]`, with `u = 2π − ε` and `ε = 10⁻⁸`. The second curve crosses one turn, but the opposite cut is at another height. A complete bore also admits two seam uses with the same quadratic bend `[0, ε, 0]`, one translated by one turn. The angular-width and paired-cell checks apply only to trims fitted by cylindrical projection. A fitted trim that crosses its sloping cut still refuses. At export, the atlas winding case writes; the existing rational-patch annulus with two authored full circles still refuses with `step.numerical-unsupported`, as on main.

### Census procedure

The input set is P1's 35 first sweep/offset refusals and 822 checked-export controls, matched by source SHA-256. Nine P8 inputs contain surface models; the other 26 are the solid-only subset in P22's done-when. The observer opens and exports each unmodified input in release mode with one solver thread. The 600-second deadline includes open, export and the independent raw builder. An individual face export, an exported subset, and a document that contains an invalid solid all fail the whole-file test.

At kernel revision `5536c97dc2b60caa5c16df75b4d782f8327d9605`, no P8 file gained a checked whole-file export against P1 (`7a86b7ccac26b0c7a116451ec05747c9a5dd89cd`), including the 26 solid-only files. On uncapped `00003119`, body 4 moved from `tolerant_solid` with native sampled proof on main to `repaired_solid` with numerical proof. The raw builder still rejected that solid. Both revisions exported six bodies, two valid and four invalid.

| Cohort | Work allowance | Files | P1 checked | Integrated main checked | Batch 3 checked |
| --- | --- | ---: | ---: | ---: | ---: |
| P8 | 20M | 35 | 0 | 0 | 0 |
| P8 | Uncapped | 35 | 0 | 0 | 0 |
| Controls | 20M | 822 | 772 | 772 | 772 |
| Controls | Uncapped | 822 | 822 | 822 | 822 |

The [per-file results](p22-batch3-census.csv) compare P1, integrated main `7e8be9d97d0a9c5c88054b12266153a62a0f7763` and the kernel above. No file newly hit the deadline against main. Uncapped `00000449` and `00002449` timed out on both main and batch 3; both had finished on P1. Uncapped `00001881` finished in 588.553 seconds on main and 581.587 seconds on batch 3, with an invalid raw export on both.

Across the 1,714 comparisons against main, no previously built body lost its tier, no exact answer changed, and no exported body disappeared. No completed input increased charged open or export work by more than 10%. Elapsed time rose by more than 10% on 161 default and 331 uncapped control observations, and on six default and seven uncapped unchanged P8 observations. The CSV records charged work separately from elapsed seconds, which include scheduling four single-threaded observers concurrently.

**Done-when:** all 35 P8 files, including all 26 without surface models, were remeasured against P1 at both allowances. All 822 controls retained their results. No file newly hit the deadline relative to main; two P8 files still hit the uncapped deadline relative to P1.

**Final compatibility check.** For the narrowing to fitted cylinder trims and atlas-only full-turn export, a targeted rerun was accepted in place of repeating the full census. Kernel `60b1c0859ef171907cdb81e0ec44255b016a302a` ran all 35 P8 files and 586 controls at both allowances. The selection included the first 40 controls by ID; it excluded only 236 other controls whose face carriers all resolved directly to planes and whose STEP contained no curved-surface or pcurve candidate. All 1,242 observations matched full-census kernel `5536c97dc2b60caa5c16df75b4d782f8327d9605` on body tiers and proofs, export bytes and validity, charged work, and deadline status. No new deadline or charged-work increase over 10% appeared against integrated main.

The documentation-only delivery head `2dcaebbfe451f8ea97bbbc1b0826f17678d40029` matched on 1,241 of those 1,242 observations. Uncapped `00001881` timed out during open at 600.022 seconds; the integrated main run completed in 588.553 seconds. We kept the timeout and reran that input four times on the same host in head–main–head–main order, with one observer and a 1,200-second limit.

| Revision | First run (s) | Second run (s) | Median (s) |
| --- | ---: | ---: | ---: |
| Delivery head | 531.303 | 529.387 | 530.345 |
| Integrated main | 528.524 | 586.892 | 557.708 |

All four runs used 71,159,753,941 open units and 166,313,516 export units and produced the same invalid raw export. The head median was 4.91% lower than main's, within the 5% acceptance band. The delivery replay therefore had one extra observed timeout, classified as near-limit timing noise rather than a reproducible slowdown.

**Review integration.** Main `2a0b0d87e9ffb8523d40bb24a35d73de3c4e1eea` changed the run-ahead wait loop when the solver drops to one thread. On the reviewed integration `061f180666d7c4586562f4fc96f7bb48b556e984`, the first 40 P1 controls by ID plus `00004060` and `00008292` ran again at 20M. All 42 matched the measured kernel `d69d70f0ab6c3691445ff25469ba68d87480de76` on bodies, tiers, proofs, selected STEP digests, raw-builder results, and charged open and export work. The earlier full measurements were accepted for that integration only. The table and CSV above use the later full paired run, not this spot check.

The 42-file check also matched on `6c605082eb17c977db669ad1d2ce4e859cf71777` after the writer scope and cone fallback changes. The raw builder accepted face `#61` again with both rims using descending `EDGE_CURVE` parameters and the coedges preserving the physical traversal. An unclamped quadratic regression on each parameter axis has equal source end controls but distinct active boundaries; the extracted carrier correctly refuses their identification as a seam.

### Deferred geometry

Axial elliptic extrusions in this batch require each rim to be one closed `EDGE_CURVE`. A rim split into two half-ellipse edges needs a clearance check over each arc and a seam construction that preserves their shared vertices. It remains next-batch work.

The two single-edge rims must also start on the same side of the bore, on one line parallel to its axis. If their vertices have different angular coordinates, the importer refuses the derived seam and leaves the prior tier alone. A slanted seam between those vertices is not a generator of the elliptic cylinder.

For cap clearance, the checker bounds a complete ellipse by disks. A centered bore with semiaxes 4 and 0.5 mm clears the long sides of a 10 × 2 mm cap by 0.5 mm, but its enclosing disk crosses both sides; the checker refuses it. The same bounds can refuse disjoint elongated bores or an elliptic tube. An exterior made of a circular arc and a chord (a D-shaped cap) also remains outside the check. Main does not admit these cases.

A fitted cylinder cutout must already be on the outer wire's angular sheet. If its independently lifted loop lands one turn away, the containment check refuses the face. Moving the whole cutout to the outer wire's sheet is deferred.

- `00004060`, face `#49`: edge `#3089` failed the distance check, not the winding check. On the first span of its full turn, at edge parameter 0.00153398, the proposed lift was at `(3.99923300946, 0.04249510773)` on the fitted offset. The 3D gap was 0.000785241 mm; the signed normal component was −0.000785241 mm. Dropping that edge point again gave a closest-point gap of 0.000785241 mm. Refining the angular interpolation did not remove the normal discrepancy. The lift limit remains 0.000625 mm.
- `00008292`, face `#69`: the spline's three smooth components cover `u` from −0.017234274 to 0, 0 to 1, and 1 to 1.01. Its fitted trim controls span 0 to 1.000000000000438. The middle component does not contain the full control hull. That does not prove the trim crosses the join, but selecting that component or rounding the last control to 1 would not prove containment either. This face needs a tighter parameter-image bound or new checked trims.
