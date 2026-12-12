# P22 evidence: the numerical spline face family

P22 admits spline faces, and `OFFSET_SURFACE` faces of spline surfaces, through numerical admission. It exports them through the numerical STEP writer with pcurves. This note measures the change against the [phase 6 census baseline](../research/step-census-phase-6/README.md) (P1) on the files [P8](p8-swept-offset-census.md) studied.

This is P22 batch 1. The P22 done-when stays open. What is done: 295 of the 421 probed offset faces admit with a proved deviation. What is not done:

- 109 offset faces stop at the 100M fit cap.
- Offsets of revolutions do not admit.
- In the probe, 3 files were not reached and 1 did not finish.
- 0 of the 35 files gain a checked solid export.
- Axial `ELLIPSE` extrusions are not built as elliptic cylinders.

## What the family does

- A `B_SPLINE_SURFACE` face keeps its exact source carrier as one rational atlas. So does a swept face the exact reader reads as a spline: an extrusion or revolution of a B-spline curve.
- An `OFFSET_SURFACE` whose basis is one of those is read as the certified bicubic offset net of the exactly read basis (`certified_offset`, from PR 798). The fit targets a quarter of the 0.01 mm import tolerance. The net's proved whole-face error bound is recorded as the face's deviation in `face_tolerances`, as a fitted cone's is. Net controls are rounded to 15 significant digits and split points are short decimals, so the writer's 17-digit output keeps the net's charts.
- A B-spline edge keeps its source curve. Every edge use on a spline face gets a u/v curve at the edge's own parameter. Edge points are dropped onto the carrier in binary64 and fitted by least squares at their parameters with `approximate_within_at`, the parameter-given form of P12's fitter. Every use ends at its vertices' shared u/v points, and a vertex on a closed carrier's seam takes the side of the face's other vertices. Numerical admission then measures every edge use again under the stated tolerance.
- The family is the last thing an opened file tries for a body. It runs after the analytic family, the native admission and every exact source repair, and takes only a body still kept as its source or as a native tolerant body. A spline face whose file gives its edges u/v curves is left to the native admission, which reads them and any tolerance the file records.
- The exact chart covers are built last, once every u/v curve fits. Each offset fit may charge 100M work units and each chart cover 20M. A face or edge kind outside both families is refused before any carrier is built. A refused attempt gives its work back (`refund_on_refusal`).

[The fixture](../../crates/catallax-import/tests/numerical_spline_family.rs) is a block whose top face offsets a rational ridge by 1 mm. It admits with a proved deviation of 0.00249 mm (the test limit is 0.0025 mm) and writes the face with pcurves.

## Offset faces, one at a time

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

## Whole files against P1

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

## Work increase over 10%

Two untouched files take more than 10% longer. 00009391 goes from 17 s to 22 s and 00009712 from 22 s to 36 s. No body changes in either file. Their offset fits run to the 100M cap and refuse. The refused attempt runs inside `refund_on_refusal`, so the charged work does not change. Only the machine time rises. Bounding the cost of a failed fit is a follow-up.

## The builder check

P8 found that native sampled bodies fail the census builder check. This family clears it only for some bodies. 00005510 body 0 passes as a valid solid. 00003341 body 1 and 00003636 body 9 fail.

On 00003341 every edge of the 28 fitted faces is written with a pcurve on its face. OpenCASCADE's raw read keeps the pcurve on only a few of those edges, and the wires no longer close in u/v. Its edge-loop translator runs a pcurve check (`XSAlgo_ShapeProcessor::CheckPCurve`) at the reader's precision, which the census fixes at 1e-7 mm. The fitted faces sit up to 0.0025 mm from their source surfaces, so a pcurve drawn on the fitted face can be that far from the source edge. A fit that clears the check would need a deviation under 1e-7 mm or edges rewritten on the fitted faces.

## Census controls

The 822 P1 passes were checked at both revisions with the same settings. 816 of them contain no `B_SPLINE_SURFACE`, `B_SPLINE_CURVE`, `OFFSET_SURFACE` or swept surface, so they never reach the changed code. The 6 that do, and 34 untouched passes taken at even steps through the list, were rerun:

- 39 keep every body, tier, proof, raw outcome and work figure.
- 00009779 moves from native sampled to numerical and stays valid. Its work rises from 20.4M to 22.4M, the cost of the new admission.

## Still open

- `ELLIPSE` extrusions as elliptic cylinders, the other half of the P22 roadmap line. The ellipse frames are rounded decimal unit vectors, so an exact rational conic needs an explicit frame deviation and must stay out of the exact reader.
- Offsets of revolutions and the most curved offsets, which reach the fit's work cap.
- Edges that cross a closed carrier's seam, which miss their u/v fit by up to a full period.

## Rerunning

The whole-file runs use `crates/catallax-import/examples/opened_import.rs` and `tools/research/opened_import_census.py` as the [P1 protocol](../research/step-census-phase-6/README.md#rerun-procedure) describes, at main and at the P22 head. The face table came from a scratch probe that does not ship: for each offset face it built a one-face definition through the family, admitted it with `build_surface_with_native_trims`, and wrote it with the numerical STEP writer.

## Batch 2: bounded spline and meridian offsets

The existing admission pass runs first for every body. The extended pass
tries unresolved bodies with an offset fit refusal. It does not redo a
failed global solve for the same face. Legacy fit work is kept as before;
a declined extended attempt refunds its work.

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

For revolution offsets the same exact rotations act on the original and
fitted meridians, preserving the strip's proved position bound. The extended
pass rejects a zero signed distance. Reusing the same strip certificate on
a second face of `00009509` charged 1,948 work units and kept the same bound;
the face still got its exact sweep. An authored strip and a meridian with
identical fit inputs share one certificate. A separate regression covers
replaying a legacy revolution certificate when the profile has no meridian
strip, and restoring its refunded fit charge only once. A direct spline
with an exactly zero normal does not enter the adaptive solver. Full circular
trims in `00004060` still need a rational-chart winding proof. Edge `#3088`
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
