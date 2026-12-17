# Phase 6 normal-read parity with OpenCASCADE

OpenCASCADE's normal read accepted 2,655 of the 2,706 frozen P1 reference files from Catallax at `e554b7f`, against 2,688 OpenCASCADE self-exports ([STEP exports](../CAPABILITIES.md#step-exports)). This note records the same census after five changes for the 51 misses:

- #884 keeps a body's native geometry when its selected writer refuses.
- #885 counts source pairs that face boxes, refused faces or a spent proof allowance settle, instead of listing each one.
- #887 reuses an exact pair-check verdict within one opening.
- #891 keeps a sound box for cylinder faces whose rims are not square to the axis.
- #892 orders diamond phases by a scaled floor before their cross products.

The census ran on `bfa0dd8935894db6fe7fbc47ca4e11bf2a73b022`: main at `75de0c8a9`, which includes #884 and #887, merged with #885, #891 and #892.

## Method

The P1 profile ran unchanged: the `opened_import` observer, unlimited work, a 600 s deadline covering opening, export and the raw check, the 6,144 MiB guard and one kernel thread. The normal read is OpenCASCADE 8.0.1's default STEP transfer through OCP 8.0.1.1, with no explicit fix. It needs a valid whole, at least one solid, every solid valid and no free shell, face, wire, edge or vertex. Strict raw is the collector's raw builder check. The OpenCASCADE columns are the frozen self-export results of the published comparison, whose inputs this work does not touch.

Fourteen observers ran on a shared 64-thread build host, beside other work at load 30 to 120. The deadline is wall time, so files close to 600 s can move either way between runs.

## Results

| Check and input set | Catallax | OpenCASCADE self-export |
| --- | ---: | ---: |
| Normal read, paired (2,686) | 2,657 (98.92%) | 2,669 (99.37%) |
| Normal read, frozen reference positives | 2,657/2,706 (98.19%) | 2,688/2,706 (99.33%) |
| Normal read, entire P1 selection | 2,666/3,000 | 2,694/3,000 |
| Strict raw, frozen reference positives | 1,090/2,706 (40.28%) | 830/2,706 (30.67%) |

The paired set is the reference files for which both writers produced a document.

Against the published comparison there are 32 gains and 30 losses. Every one of the 30 misses the five changes targeted now passes:

| Change | Files gained |
| --- | --- |
| #884 | 00003258, 00005533, 00006957, 00007371, 00007372, 00007373, 00008014, 00008494, 00008600, 00009705 |
| #885 | 00000360, 00001940, 00002912, 00003577, 00004262, 00007010, 00008033 |
| #887 | 00000579, 00000602, 00002390, 00003137, 00005241, 00006991, 00006992, 00007139, 00008046, 00008048, 00008049 |
| #891 | 00002311 |
| #892 | 00007240 |

00000187 and 00006746 already passed on main when this work started. Strict raw has 244 gains and no losses.

## The 30 losses

Twenty-nine losses come from `df0b39e15` (#866, "Fit STEP face copies in edge parameters and retain pole traces"), which merged after the published comparison. Its native writer now closes a periodic band between two rims with one cut, written as a seam. On these files one such band face fails OpenCASCADE's face check, so its solid is invalid:

00000084, 00000095, 00000155, 00000156, 00000595, 00001118, 00001325, 00001839, 00001852, 00001853, 00001903, 00002080, 00003216, 00003437, 00004508, 00005835, 00006477, 00007420, 00007477, 00007578, 00008147, 00008578, 00008631, 00008833, 00009152, 00009193, 00009392, 00009713, 00009983.

- Six of them pass the normal read on `b234d25fe`, the commit before #866, and fail on `df0b39e15`.
- Building the lane head with the band closure turned off brings back 25 of the 29.
- The same build loses 155 of the 244 strict raw gains, so turning it off is not a fix.

OpenCASCADE reports a self-intersecting 2D wire on the cone and torus bands, and a wire not closed in 2D on the sphere bands. On 00003216 and 00006477 the cut's seam trace ends 1.5e-8 to 1.8e-8 rad in v away from the end of the rim trace it joins. It therefore crosses the rim just short of the shared vertex, outside that vertex's 1e-7 mm tolerance. The rim trace and the cut take their end points from different samples of the same closed rim. The writer needs to join the cut to the rim traces' written ends.

The 30th loss, 00008058, now reaches the memory guard while opening. Its cause is not bisected.

## Remaining misses on the reference set

Besides the 30 losses, 19 files miss:

- **Open or export timeouts, 14:** 00000118, 00000604, 00001054, 00002042, 00002176, 00002446, 00002784, 00005235, 00005604, 00007846, 00008265, 00009442, 00009757, 00009787. With an 1,800 s diagnostic deadline, before #891 and #892, 00009787 finished in 854 s, 00002042 and 00002176 in about 915 s, 00009757 in 952 s and 00005235 in 1,219 s. The rest ran past 1,800 s. Profiles put the time in exact work that ends without an answer:
  - pair proofs that stop unverified, for example `intersect.traced-pair-required` on skew cylinder and torus pairs;
  - region builds and phase boxes;
  - Groebner bases;
  - resultant separation bounds (00008265);
  - symbolic de Boor spans in the native fit check (00002042, 00002176).

  Each needs a faster exact algorithm, not a limit.
- **Memory stops, 3:**
  - 00004485 holds 5.0 GB of numerical atlas patches after opening, and its export passes the guard.
  - 00005427 (108 MB source) and 00009272 (329 MB source) exceed it while opening. 00009272 takes 2.5 GB to parse.
- **Surface-only, 2:**
  - 00005201 has ten B-spline curves whose knot vectors decrease, by up to 8.5e-15 against a first span of 1.8e-6. Snapping the knots would make a multiplicity of 7 on a cubic.
  - 00007177 has a closed edge whose line segment runs 3.8 µm from its own vertex.

## Files

[p6-normal-read-parity-p1.csv](p6-normal-read-parity-p1.csv) has one row per P1 file: Catallax's document, normal read, strict raw, first blocker, open outcome and work, beside the frozen OpenCASCADE self-export results. Its SHA-256 is `b21030eb961c8405b7e179441ddc4a532c05c2695c96a0b377d88e81af3dfaf5`.
