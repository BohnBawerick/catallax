# P22 evidence: the numerical spline face family

P22 admits spline faces, and `OFFSET_SURFACE` faces of spline surfaces, through numerical admission. It exports them through the numerical STEP writer with pcurves. This note measures the change against the [phase 6 census baseline](../research/step-census-phase-6/README.md) (P1) on the files [P8](p8-swept-offset-census.md) studied.

## What the family does

- A `B_SPLINE_SURFACE` face keeps its exact source carrier as one rational atlas. So does a swept face the exact reader reads as a spline: an extrusion or revolution of a B-spline curve.
- An `OFFSET_SURFACE` whose basis is one of those is read as the certified bicubic offset net of the exactly read basis (`certified_offset`, from PR 798). The fit targets a quarter of the 0.01 mm import tolerance. The net's proved whole-face error bound is recorded as the face's deviation in `face_tolerances`, as a fitted cone's is. Net controls are rounded to 15 significant digits and split points are short decimals, so the writer's 17-digit output keeps the net's charts.
- A B-spline edge keeps its source curve. Every edge use on a spline face gets a u/v curve at the edge's own parameter. Edge points are dropped onto the carrier in binary64 and fitted by least squares at their parameters with `approximate_within_at`, the parameter-given form of P12's fitter. Every use ends at its vertices' shared u/v points, and a vertex on a closed carrier's seam takes the side of the face's other vertices. Numerical admission then measures every edge use again under the stated tolerance.
- The exact chart covers are built last, once every u/v curve fits. Each offset fit may charge 100M work units and each chart cover 20M. A face or edge kind outside both families is refused before any carrier is built. A refused attempt gives its work back (`refund_on_refusal`), so the native admission that follows starts with the allowance it had before.

[The fixture](../../crates/catallax-import/tests/numerical_spline_family.rs) is a block whose top face offsets a rational ridge by 1 mm. It admits with a proved deviation of 0.0000945 mm and writes the face with pcurves.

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
- No file newly reaches the 600 s deadline. 00001881 reached it at main and now opens in 217 s.
- Bodies that gain:

| File | Body | Main | P22 | Raw builder check at P22 |
| --- | --- | --- | --- | --- |
| 00001881 | 0, 2 | deadline | numerical | invalid |
| 00003341 | 1 | retained surfaces | numerical | invalid |
| 00003636 | 9 | native sampled | numerical | invalid, as at main |
| 00005510 | 0 | native sampled | numerical | valid solid |

00005510 body 0 also admits at the default allowance, where main kept it as retained surfaces. Without a cap it now opens in 1 s and 11M work, against 252 s and 29.6G at main.

- 0 of the 35 files gain a checked solid export. The census counts a file only when every body is a valid solid. 00005510 also holds surface models, and every other gaining file keeps bodies outside the family.
- Times match main within a few seconds, except where a new body builds (00003341: 1 s to 21 s) and in 00009391 (17 s to 27 s) and 00009712 (22 s to 35 s). There offset fits run to their cap and refuse. At the default allowance no offset file takes over 6 s.
- None of the 12 extrusion files changes. The family refuses their bodies before any work: they carry `ELLIPSE` edges, or spheres and 45-degree cones, which neither family admits yet.

## The builder check

P8 found that native sampled bodies fail the census builder check. This family clears it only for some bodies. 00005510 body 0 passes as a valid solid. 00003341 body 1, 00003636 body 9 and the 00001881 document fail.

On 00003341 every edge of the 28 fitted faces is written with a pcurve on its face. OpenCASCADE's raw read keeps the pcurve on only a few of those edges, and the wires no longer close in u/v. Its edge-loop translator runs a pcurve check (`XSAlgo_ShapeProcessor::CheckPCurve`) at the reader's precision, which the census fixes at 1e-7 mm. The fitted faces sit up to 0.0025 mm from their source surfaces, so a pcurve drawn on the fitted face can be that far from the source edge. A fit that clears the check would need a deviation under 1e-7 mm or edges rewritten on the fitted faces.

## Census controls

The 822 P1 passes were checked at both revisions with the same settings. 816 of them contain no `B_SPLINE_SURFACE`, `B_SPLINE_CURVE`, `OFFSET_SURFACE` or swept surface, so they never reach the changed code. The 6 that do, and 34 untouched passes taken at even steps through the list, were rerun:

- 38 keep every body, tier, proof, raw outcome and work figure.
- 00009779 moves from native sampled to numerical and stays valid.
- 00005387 keeps its body and raw outcome. Its charged work falls from 20.2M to 18.2M because the refused family attempt is refunded.

## Still open

- `ELLIPSE` extrusions as elliptic cylinders, the other half of the P22 roadmap line. The ellipse frames are rounded decimal unit vectors, so an exact rational conic needs an explicit frame deviation and must stay out of the exact reader.
- Offsets of revolutions and the most curved offsets, which reach the fit's work cap.
- Edges that cross a closed carrier's seam, which miss their u/v fit by up to a full period.

## Rerunning

The whole-file runs use `crates/catallax-import/examples/opened_import.rs` and `tools/research/opened_import_census.py` as the [P1 protocol](../research/step-census-phase-6/README.md#rerun-procedure) describes, at main and at the P22 head. The face table came from a scratch probe that does not ship: for each offset face it built a one-face definition through the family, admitted it with `build_surface_with_native_trims`, and wrote it with the numerical STEP writer.
