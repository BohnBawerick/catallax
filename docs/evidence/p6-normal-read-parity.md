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
- In another solid a cylinder face's closed circle has a trace whose two ends are 2e-14 apart in v, and the two fitted traces of its V-shaped boundary meet it at the seam. Writing the circle's trace with equal ends makes that face valid, which #929 does. The file still fails on the first solid.

00008058 reached the 6,144 MiB guard while opening. #887 kept a copy of the faces of every exact two-face check for the rest of the opening, which raised its peak from 4.14 GB to 11.07 GB. #909 keeps only whole-solid verdicts and brings it to 2.56 GB.

00004710 lost its document on main at #890, which admits two of its bodies numerically that the numerical writer then refuses, with no native backup. #914 admits that backup at export.

#890 also costs the strict raw check of 00001070, 00002332 and 00009696. All three still pass the normal read.

## Work

Against the previous census on `bfa0dd893`, total open work over the 3,000 files moved by less than 0.01% and total export work fell by 0.4%. Seventeen file and stage pairs rose by more than 10%. Runs of main and of each change alone put seven of them on main. #907 raises export work on seven files, by up to 2.44 times on 00000406. #909 raises open work on 00009709 by 54%, and on 00001844 by 9.9% over main, where an opening checks a face pair again. #914 adds a native admission to the export of 00004710: 15,792,637 against 11,857,792, while its open work fell from 47,477,071 to 12,508,749 with #890. The pull requests list each file.

## After #929 and #932

#929 writes a closed whole-turn trace with both ends on one latitude. That makes 00009392's two cylinder faces valid, and no census result changes. #932 makes a spline surface's derivative nets on first use. That brings 00004485's peak from 6,284 MiB to 5,977 MiB, under the guard.

A full census of `b567000ca` with #932's change gave these results:

- Normal read: 2,689 of the 2,706 reference files, against 2,688 for OpenCASCADE.
- All 3,000 files: 2,698, against 2,694.
- Strict raw stays at 1,124, and no control loses its check.
- Every file that finishes on both sides does the same work.

#932 has the comparison.

## Remaining misses: phase 7 items

17 reference files miss. A diagnostic run of main at `2d453f918`, with a 3,600 s deadline and a 16 GiB guard, sorted them.

- **Slow exact work, 9.** Eight read valid given more time:

  | File | Time |
  | --- | ---: |
  | 00002176 | 773 s |
  | 00002042 | 775 s |
  | 00009757 | 788 s |
  | 00005235 | 1,020 s |
  | 00000118 | 1,552 s |
  | 00002784 | 1,602 s |
  | 00000604 | 1,603 s |
  | 00009442 | 1,923 s |

  00001054 reads valid too, but its raw check then runs to the hour.

  A profile of 00002042 puts 57% of its time in compiling exact surface charts for the native fit check. That is symbolic de Boor spans over rational coefficients, where reducing each sum by its gcd costs the most. Earlier profiles of other files put the time in exact work that ends without an answer:
  - pair proofs that stop unverified, such as `intersect.traced-pair-required` on skew cylinder and torus pairs;
  - region builds and phase boxes;
  - Groebner bases.

  The phase 7 item is faster exact chart compilation and pair work, so these files finish inside 600 s.
- **One-hour timeouts, 5:** 00002446, 00005427, 00005604, 00007846, 00008265. Their opening does not finish in 3,600 s. 00008265 spends its time on resultant separation bounds.
- **Memory, 1:** 00009272 (329 MB source) takes 2.5 GB to parse and exceeds the 6,144 MiB guard while opening. With 16 GiB it opens and then reaches that guard in export.
- **00007177:** stays a surface model. Spline support admission cannot prove a positive projected Jacobian bound over one rational patch.
- **00009392:** the plane face of its first solid, described above. OpenCASCADE reads the source face only because its healing splits the hole's circle into two edges. Leaving the band open there fixes the face but costs four files their strict raw check. The phase 7 item is to split the circle only where the source loop needs it.

## The 17 files on 29 December 2026

The 17 files ran again on base `c86ce7ccd` with the census profile: 600 s over
opening, export and raw check, a 6,144 MiB guard and one kernel thread. An
export is saved before its raw check starts, so the normal read has an answer
where that check runs out of time.

All 17 open. 15 pass the normal read on that base, so changes between the census
above and the base cured them. The raw check of 00005427,
00001054 and 00009442 runs past 600 s there. The other two are cured here:

| File | Base | Now | Cause |
| --- | --- | --- | --- |
| 00009392 | 145 of 147 solids valid | 147 of 147, accepted | [A closed edge that touches its own face's boundary](closed-edge-touching-its-face.md) |
| 00009272 | guard reached, no export | 20 of 20, accepted | [Memory of a large file's export](large-file-export-memory.md) |

So all 17 pass the normal read. All 17 then ran once more, with the same
profile, on this change merged with main `eef441f97` and the
[work on large files](large-files.md) at `847f1361d`:

| File | Open work | Export work | Normal read | Strict raw |
| --- | ---: | ---: | --- | --- |
| 00002176 | 17,985,395 | 28,502,109 | accepted, 4 of 4 | refused |
| 00002042 | 17,985,395 | 28,502,109 | accepted, 4 of 4 | refused |
| 00009757 | 1,095,250 | 3,639,953 | accepted, 2 of 2 | refused |
| 00005235 | 1,355,133 | 2,920,796 | accepted, 9 of 9 | refused |
| 00000118 | 761,377 | 1,949,275 | accepted, 6 of 6 | refused |
| 00002784 | 757,075 | 1,949,274 | accepted, 6 of 6 | refused |
| 00000604 | 757,118 | 1,949,276 | accepted, 6 of 6 | refused |
| 00009392 | 5,003,319 | 16,544,851 | accepted, 147 of 147 | refused |
| 00007177 | 5,211,985 | 13,000,036 | accepted, 1 of 1 | refused |
| 00005427 | 76,021,490 | 139,580,988 | accepted, 505 of 505 | no answer in 600 s |
| 00005604 | 5,309,184 | 17,063,636 | accepted, 25 of 25 | refused |
| 00007846 | 1,511,146 | 3,800,363 | accepted, 1 of 1 | refused |
| 00008265 | 383,990 | 320,056 | accepted, 1 of 1 | refused |
| 00002446 | 3,762,901 | 11,070,867 | accepted, 14 of 14 | refused |
| 00001054 | 45,182,155 | 120,530,393 | accepted, 100 of 100 | refused |
| 00009442 | 28,770,073 | 77,996,249 | accepted, 34 of 34 | refused |
| 00009272 | 188,827,396 | not reported | accepted, 20 of 20 | no answer, guard reached |

All 17 open and pass there. 00009272 stops after its export is saved and
before its export work is reported ([where](large-file-export-memory.md#results)). The raw checks of 00001054 and 00009442 end after 503 s and 451 s,
near the limit, so a slower or busy machine may give no answer. None of the 17
has a strict raw pass.
This is not a census: the 2,689 above has not been counted again.

### Again on 30 December 2026

The same 17 files ran on main `c1ff99d88`, which holds the final form of the
[work on large files](large-files.md), with the cures above merged on top. All
17 open. 16 pass the normal read:

| File | Open work | Export work | Normal read | Strict raw |
| --- | ---: | ---: | --- | --- |
| 00002176 | 17,989,675 | 35,018,330 | accepted, 4 of 4 | refused |
| 00002042 | 17,989,675 | 35,018,330 | accepted, 4 of 4 | refused |
| 00009757 | 1,102,414 | 3,738,924 | accepted, 2 of 2 | refused |
| 00005235 | 1,359,789 | 3,449,784 | accepted, 9 of 9 | refused |
| 00000118 | 764,173 | 1,958,078 | accepted, 6 of 6 | refused |
| 00002784 | 759,871 | 1,958,077 | accepted, 6 of 6 | refused |
| 00000604 | 759,914 | 1,958,080 | accepted, 6 of 6 | refused |
| 00009392 | 5,037,146 | 16,886,246 | accepted, 147 of 147 | refused |
| 00007177 | 5,223,962 | 14,884,658 | accepted, 1 of 1 | refused |
| 00005427 | 76,215,551 | 217,675,684 | accepted, 505 of 505 | no answer in 600 s |
| 00005604 | 5,332,517 | 19,134,109 | **not accepted**, 24 of 25 | refused |
| 00007846 | 1,525,437 | 4,021,927 | accepted, 1 of 1 | refused |
| 00008265 | 385,184 | 321,352 | accepted, 1 of 1 | refused |
| 00002446 | 3,788,652 | 12,222,688 | accepted, 14 of 14 | refused |
| 00001054 | 45,329,255 | 139,904,408 | accepted, 100 of 100 | refused |
| 00009442 | 28,865,167 | 116,254,506 | accepted, 34 of 34 | refused |
| 00009272 | 190,623,676 | not reported | accepted, 20 of 20 | no answer, guard reached |

**00005604 lost one solid.** Main `c1ff99d88` without the cures gives the same
24 of 25 at the same work, so the loss came with main. The face OpenCASCADE
refuses is `#5957`, a quarter of a ball. Its edge `#48290` is an arc that
passes through the ball's pole on its way. Since #1003 the export writes a
curve in the ball's parameters for such an edge
(`admission/step/uv/fit.rs`, a file that is gone since the one writer took over).
Before, it left the edge to the reader, by the rule of #908. The angle has to
turn by half a turn at the pole, and the curve written there jumps about
instead. This cause is read from the code and the document. No run without that
change has proved it.

Main `c1ff99d88` alone also gives 145 of 147 on 00009392 and reaches the guard
on 00009272 with no document, so both cures are still needed.

The raw checks of 00009442 and 00001054 end after 478 s and 483 s, near the
limit. Main `6de993a9d` was merged after these runs. It changes one part of the
edits, and the 17 files were not run again on it.

### With the work on poles, exports and weights

The cures were then merged with the exports and weights at `b9df08260` and the
work on poles at `5dc0affca`. Two of the 17 files ran again, opening and export
under the same guard, then the normal read. The raw check did not run:

| File | Both heads without the cures | With the cures |
| --- | --- | --- |
| 00009392 | not accepted, 145 of 147 | accepted, 147 of 147 |
| 00009272 | guard reached, no document | accepted, 20 of 20 |

With the cures, 00009392 takes 5,040,789 to open and 16,984,798 to export, and
00009272 takes 190,623,676 to open.

Both ran again with the later head `009caadd3` merged, which adds work on corners
and on the weight of cones. Both are accepted as before. 00009392 takes 16,988,137
to export there, and the opening work of both is the same.

`5dc0affca` writes a ball about another axis where an edge goes through its
pole, which is the case of 00005604. The work on poles reports 25 of 25 solids
for that file. It was not run again here, and neither were the other 14.

## Files

[p6-normal-read-parity-p1.csv](p6-normal-read-parity-p1.csv) has one row per P1 file: Catallax's document, normal read, strict raw, first blocker, open outcome and work, beside the frozen OpenCASCADE self-export results. Its SHA-256 is `1c8d2b637ee4101301a88f7c7261385a496b86ecd49e8710ec7f418aabb3e923`.
