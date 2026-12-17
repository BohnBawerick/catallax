# Phase 6 normal-read parity with OpenCASCADE

OpenCASCADE's normal read accepted 2,655 of the 2,706 frozen P1 reference files from Catallax at `e554b7f`, against 2,688 OpenCASCADE self-exports ([STEP exports](../CAPABILITIES.md#step-exports)). This note records the same census after the changes made for those 51 misses and for the losses found on the way:

- #884 keeps a body's native geometry when its selected writer refuses.
- #885 counts source pairs that face boxes, refused faces or a spent proof allowance settle, instead of listing each one.
- #887 reuses an exact pair-check verdict within one opening.
- #891 keeps a sound box for cylinder faces whose rims are not square to the axis.
- #892 orders diamond phases by a scaled floor before their cross products.
- #907 joins a band's cut to its rims on the foot point's latitude.
- #908 leaves traces at a collapsed surface point to the reader.
- #909 keeps only whole-solid verdicts within one opening.
- #914 admits a native backup at export for a body admitted without one.

The census ran on `acfabdda4f64cd42b176937bb3bb52e5e5aa1937`: main at `20084a004`, which includes #884, #885, #887, #891 and #892, merged with #907, #908, #909 and #914. The lane head adds to it only a comment and a test correction from #909, and this note.

## Method

The P1 profile ran unchanged: the `opened_import` observer, unlimited work, a 600 s deadline covering opening, export and the raw check, the 6,144 MiB guard and one kernel thread. The normal read is OpenCASCADE 8.0.1's default STEP transfer through OCP 8.0.1.1, with no explicit fix. It needs a valid whole, at least one solid, every solid valid and no free shell, face, wire, edge or vertex. Strict raw is the collector's raw builder check. The OpenCASCADE columns are the frozen self-export results of the published comparison, whose inputs this work does not touch.

Fourteen observers ran on a shared 64-thread build host, beside other work at load 18 to 55. The deadline is wall time, so files close to 600 s can move either way between runs.

## Results

| Check and input set | Catallax | OpenCASCADE self-export |
| --- | ---: | ---: |
| Normal read, paired (2,689) | 2,688 (99.96%) | 2,672 (99.37%) |
| Normal read, frozen reference positives | 2,688/2,706 (99.33%) | 2,688/2,706 (99.33%) |
| Normal read, entire P1 selection | 2,697/3,000 | 2,694/3,000 |
| Strict raw, frozen reference positives | 1,124/2,706 (41.54%) | 830/2,706 (30.67%) |

The paired set is the reference files for which both writers produced a document.

None of the 822 Phase 6 census controls loses its strict raw check.

## Against the published comparison

There are 34 gains and 1 loss in the normal read:

| Change | Files gained |
| --- | --- |
| #884 | 00003258, 00005533, 00006957, 00007371, 00007372, 00007373, 00008014, 00008494, 00008600, 00009705 |
| #885 | 00000360, 00001940, 00002912, 00003577, 00004262, 00007010, 00008033 |
| #887 | 00000579, 00000602, 00002390, 00003137, 00005241, 00006991, 00006992, 00007139, 00008046, 00008048, 00008049 |
| #891 | 00002311 |
| #892 | 00007240 |
| #895, on main | 00005201 |
| Already on main when this work started | 00000187, 00006746 |
| Deadline | 00009787 |

00009787 finished in 583.5 s, under the deadline this time; with an 1,800 s diagnostic deadline it took 854 s before. It can miss again on a busier host.

- 00009392: one band-related face in each of two solids, described below.

Strict raw has 278 gains and no losses.

## Losses found on the way and their fixes

Twenty-nine files read in the published comparison and failed after `df0b39e15` (#866), whose native writer closes a periodic band between two rims with one cut. Its seam trace ended up to 1.8e-8 rad in latitude away from the rim trace it joins, so OpenCASCADE's projection crossed the rim beside the shared vertex. #907 moves both written ends of each rim trace onto the latitude of the foot point of the rim's start. With it, 25 of the 29 read again. #908 brings back three more, 00001325, 00001839 and 00008833, where a trace passes through or leaves a point at which the surface collapses, such as a sphere's pole. #866's 244 strict raw gains stay, except 00001119 and three files that #890 costs on main, below. 00001119's normal read passes, but the raw builder rejects a torus and a cone face once their rim latitudes move 2.6e-9 rad onto the foot point.

The last of the 29, 00009392, still fails, for two separate reasons:

- In one solid a plane's hole is a single closed circle that touches the outer loop at its own vertex. With the band cut, OpenCASCADE no longer splits that circle into two edges as it does for the source. Leaving the band open there fixes this plane but costs four files their strict raw check.
- In another solid a cylinder face's closed circle has a trace whose two ends are 2e-14 apart in v, and the two fitted traces of its V-shaped boundary meet it at the seam. Writing the circle's trace with equal ends makes that face valid. The file still fails on the first solid.

00008058 reached the 6,144 MiB guard while opening. #887 kept a copy of the faces of every exact two-face check for the rest of the opening, which raised its peak from 4.14 GB to 11.07 GB. #909 keeps only whole-solid verdicts and brings it to 2.56 GB.

00004710 lost its document on main at #890, which admits two of its bodies numerically that the numerical writer then refuses, with no native backup. #914 admits that backup at export.

#890 also costs the strict raw check of 00001070, 00002332 and 00009696. All three still pass the normal read.

## Work

Against the previous census on `bfa0dd893`, total open work over the 3,000 files moved by less than 0.01% and total export work fell by 0.4%. Seventeen file and stage pairs rose by more than 10%. Runs of main and of each change alone put seven of them on main. #907 raises export work on seven files, by up to 2.44 times on 00000406. #909 raises open work on 00009709 by 54%, and on 00001844 by 9.9% over main, where an opening checks a face pair again. #914 adds a native admission to the export of 00004710: 15,792,637 against 11,857,792, while its open work fell from 47,477,071 to 12,508,749 with #890. The pull requests list each file.

## Remaining misses on the reference set

18 reference files miss:

- **Open or export timeouts, 14:** 00000118, 00000604, 00001054, 00002042, 00002176, 00002446, 00002784, 00005235, 00005427, 00005604, 00007846, 00008265, 00009442, 00009757. Profiles put the time in exact work that ends without an answer:
  - pair proofs that stop unverified, for example `intersect.traced-pair-required` on skew cylinder and torus pairs;
  - region builds and phase boxes;
  - Groebner bases;
  - resultant separation bounds (00008265);
  - symbolic de Boor spans in the native fit check (00002042, 00002176).

  Each needs a faster exact algorithm, not a limit.
- **Memory stops, 2:** 00004485, 00009272. 00004485 holds 5.0 GB of numerical atlas patches after opening and reaches the guard in export. 00009272 (329 MB source) takes 2.5 GB to parse and exceeds the guard while opening.
- **00007177:** stays a surface model. Spline support admission cannot prove a positive projected Jacobian bound over one rational patch.
- **00009392:** one band-related face in each of two solids, described above.

## Files

[p6-normal-read-parity-p1.csv](p6-normal-read-parity-p1.csv) has one row per P1 file: Catallax's document, normal read, strict raw, first blocker, open outcome and work, beside the frozen OpenCASCADE self-export results. Its SHA-256 is `1c8d2b637ee4101301a88f7c7261385a496b86ecd49e8710ec7f418aabb3e923`.
