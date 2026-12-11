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

## Batch 2 checkpoints

On `00009391` face `#149`, the original fitter paid 661,394 work units to interpolate
its initial grid, then exhausted the 100M allowance while proving that grid.
At some authored knots the basis is C1 but its normal offset has different
one-sided derivatives. A global smooth fit spreads the resulting error while
the proof subdivides to try to separate it from the tolerance.

The local fitter uses the mean of the one-sided offset jets and narrow strips
beside those knots. A sampled error chooses candidates, never certifies them.
Outward-rounded Bernstein bounds certify the whole of each rectangle. The
fitter extracts the corresponding patch from the assembled net and compares
its controls exactly. A bound on the final control rounding is added to the
largest patch bound.

At the kink-fit checkpoint, the direct face probe reached 22 of the 23 offset
files. Across those files 435 faces had a deviation bound and 395 also exported
as individual faces. Of the 49 remaining cap refusals, 37 had a degree-one
direction or an extrusion basis. The probe timed out in `00001868` and
`00009206`, so these are partial counts, not a complete census. In previously
unreached `00008543`, 107 faces exported, 12 more obtained a bound, and 6 did
not read as individual definitions. The seven offsets examined in
`00002449` still hit the cap at this checkpoint.

With the ruled-spline proof, all seven `00002449` carriers fit within
0.002429 mm. Six of those faces exported; `#116` missed its u/v fit by
145.7 mm. The third formerly unreached file, `00009991`, obtained a
0.002348 mm bound on `#253`, but its u/v fit was 25.4 mm off.
On `00009391`, the four remaining refused surfaces have a collapsed exact
control row at `u = 0`: their normal vanishes there. A fit needs a proof of
the one-sided normal limit, not a larger work cap.

The fitted revolution uses a meridian strip. The exact same rotations act on
the original and fitted meridian, so they preserve the strip's proved position
bound. In `00004060` face `#49`, the full circular trim `#3088` has one
3D vertex at both ends but needs two distinct chart parameters there.
It still needs a winding proof on the rational chart. Moving the angular
seam alone cannot unwrap the loop.

Axial ellipse extrusions are deferred to a later P22 batch. The review found
nested-hole and open-arc clearance gaps, ellipse acceptance outside the axial
import in shared topology, and a risk that new fallbacks could spend work
needed by earlier imports. A body combining an elliptic bore and a conical face
could also pass admission and then fail STEP export. Batch 2 keeps the
legacy-first order and leaves ellipse behavior as on main.

Batch 2 has no new checked whole-file export established by the census.

The whole-body probe for `00008292` did not export a solid even though all
13 offset faces exported individually. Sending the original verified
definition to the optional checked builder reaches a different refusal:
its cylindrical faces have 20 B-spline edge uses. The checked family
has no u/v reconstruction for those edges on analytic curved neighbors.
The same restriction blocks `00005860` and `00003148`.

### Work on previously unchanged files

Profiling `00009391` showed that its failed optional attempt did not reach
an offset fit. Instead it built multiple exact chart covers before finding
an authored crease on `#117` that disconnects that carrier. The preflight
checks for a complete nonsmooth knot line before the body fits any trims.
A partial nonsmooth line does not prove disconnection.

Two interleaved release runs per revision on one machine, one thread, with
the P1 uncapped allowance. Values are the mean elapsed seconds of each pair.

| File | Pre-batch-1 main | Batch-1 main | With crease preflight |
| --- | ---: | ---: | ---: |
| `00009391` | 12.25 | 15.92 | 11.70 |
| `00009712` | 17.05 | 28.32 | 16.91 |

Work and body tiers were unchanged in both files. The one STEP body exported
by `00009391` was byte-identical; `00009712` exported no body at either head.

An interleaved repeat after the ruled-fit change measured 11.56 s against
11.98 s on `00009391`, and 15.81 s against 15.92 s on `00009712`, with
the same tiers, work and output. Before the crease preflight, the
`00009391` candidate took 56.90 s against 14.69 s at the same charged
work in a separate paired run.

These Batch 2 measurements predate the final retry and fit reuse changes.
The earlier counts and timings describe partial checkpoints. Acceptance
still requires the paired 35-file census and 40 controls at both allowances,
work comparisons for untouched cases, and interleaved timings for
`00009391` and `00009712` against main. The timing target is within 10%.
Individual face exports do not establish checked whole-file export.
