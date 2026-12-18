# Native surface fit: speed and work for the edge-sample fix

This note covers two ROADMAP 6.1 lines: fair sharing of the native admission allowance, whose done-when asks for the edge-sample fix to ship, and a native surface fit fast enough for that fix. The fix ships with this change. One exception to the second line's done-when is flagged under [files not recorded with no work cap](#files-not-recorded-with-no-work-cap); [off-surface projections](#off-surface-projections-18-dec-2026) closes it.

## What changed

P12's edge-sample fix keeps the last sample of an edge on the edge's range. With it, bodies that used to stop at the curve fit reach the native surface fit, which projects edge samples onto each face. A projection that does not land within tolerance from its seed scans every chart of the surface, and a spline surface has a chart for each knot span. Each sample of a chart walked the chart's expression tree and enclosed every constant again.

- **The scan tries only charts that can hold the nearest sample.** Binary64 polynomial models bound where a chart's samples can be. A chart, or a grid station on it, whose bound is farther than a residual already held is left out. A span that binary64 loses to cancellation is read exactly about its middle first. A projection returns the same bits as the scan of every chart.
- **A sample runs as one program.** The program runs each shared step once on constants enclosed once per working precision, and returns the balls the tree walk returns.
- **Ball sums, products and the sine and cosine series run in machine words** where the mantissas fit, to the same balls as the big-integer code.
- **A sample is charged for what it does.** A compiled sample charges one unit per attempted step, with a sine or a cosine at 64. If a reciprocal or root fails, the request pays through that step once. If the whole program cannot fit, it runs only the prefix affordable with the sample's one checkpoint. The tree walk keeps its own charge and starts with the remaining allowance. With eight units left, the singular offset sample spends seven on the attempted steps through the failed reciprocal and one on the checkpoint. The tree walk then refuses on its first charge. An analytic sample checks its per-kind tariff and checkpoint before spending work. A plane needs 20 units for arithmetic and one for the checkpoint, so a request with exactly 20 units refuses without a debit. If the deadline expires during local sampling, the sampler charges the local point and returns before placing it in the frame. The analytic and compiled paths retain constants by working precision and fill those caches outside the request's work accounting. Scan bounds are also built outside that accounting. With no deadline interruption, a new carrier and a previously sampled carrier cost the same. A deadline refusal during a constant cache fill returns directly to the caller.
- **The sharing cutoff changed.** In 00001085 the old cutoff left enough work for a later body only because earlier attempts stopped 2 to 31 units short of their shares. See the [STEP import contract](../pieces/08-step-import-repair.md#per-body-opening-tiers-and-source-replay) for the current cutoff.

## Same answers

Tests hold the projections to the old bits and the charges to one rule. The filtered scan is compared with the scan of every chart on polynomial, rational, extruded, revolved and offset surfaces and on a curve. The program is compared with the tree walk, ball for ball. The machine-word arithmetic is compared with the big-integer arithmetic on over 10,000 sums and products and on 800 sines and cosines, with the same count of uncharged work. A carrier that was never sampled is compared with one that was, at every small allowance: both spend the same and stop at the same point.

On the census controls, an earlier build of this change without the new charge wrote the same export bytes as sharing plus the clamp without the speedup. The [controls](#census-controls) section lists the changes under the new charge.

## Measurements

**Wall-deadline fix.** At `65b36a4680c3422bc71a2ed2a3894db7165ed706`, 325 tests passed, including a cold plane whose frame enclosure expired without charging the fallback. All 2,067 comparisons against `c3dcb9ecc` kept their recorded outcomes and charges: 413 survey files at 20M, 822 controls at each allowance, six uncapped exceptions, two raised-memory replays and the two singular-prefix charge cases. The independent builder accepted the 13 control exports that differ from main (17 valid solids).

| Uncapped file at `65b36a468` | Outcome | Elapsed | Peak resident |
| --- | --- | ---: | ---: |
| 00000623 | address-space limit | 80.5 s | 4,379 MiB |
| 00001125 | deadline | 300.0 s | 250 MiB |
| 00002175 | one body built | 268.6 s | 1,702 MiB |
| 00004332 | address-space limit | 81.7 s | 4,378 MiB |
| 00007512 | deadline | 300.0 s | 52 MiB |
| 00009206 | deadline | 300.3 s | 3,751 MiB |

With the address-space limit raised to 12,000,000 KiB, 00000623 and 00004332 each built nine bodies (205.1 s at 5,653 MiB and 204.3 s at 5,652 MiB).

**Spline-span integration.** Main `7e8be9d97` and head `615068df7` both ran the 413-file 20M survey, all 822 controls at 20M and the six uncapped cases below. The new main [reuses exact spline span work](p6-span-polynomial-construction.md). Against `65b36a468`, the integrated head changed no 20M body, tier, proof, refusal or export. Of the 77 survey files with different total charges, 71 used less work and six used more. The largest increase was 704 units on 00008292 (+0.00352%). Only control 00005387 changed work: 12 fewer units at both main and head. The independent builder accepted all 13 integrated control exports that differ from main: 17 valid solids.

At the preceding integration, the non-debiting analytic preflight (`c3dcb9ecc`) changed no recorded charge, body, refusal or export at 20M compared with `e1f5de20a`. The partial-budget fix against `a230d7bea` changed no body, proof, refusal or export. Twenty survey files used more work; the largest increase was 202 units on 00008043 (19,999,800 to 20,000,002 across opening and export, +0.00101%). No control charge changed.

The **full no-cap survey and controls** use the recorded main baseline `39b437804` and a complete head run at `a230d7bea`. Neither the wall-deadline fix nor the spline-span integration repeated the full uncapped survey. Each repeated the 822 uncapped controls, the two files with changed singular-prefix debits and the six exception cases. Times across revisions were not measured simultaneously. The earlier paired head `cf3f42d20` had the same 406 survey records, body outcomes and 822 control records. `39b437804..c23055a41` changed `catallax-numbers` and `catallax-shapes`; `2a0b0d87..e7cfc6d58` changed rational-patch borders in `catallax-shapes`. We repeated the 20M survey, controls, builder checks and six uncapped cases after each of those changes. Each survey used the same shared machine with 12 observers unless noted.

The measurements on `c23055a41` / `a15057f7c` are accepted for the subsequent run-ahead change `2a0b0d87`. That change affects only the wait loop when the thread count drops to one. At 20M, `ad14d6f46` matched `a15057f7c` on the first 40 P1 checked passes by model ID and on 00006985 and 00007512. All 42 observations completed. Their 153 body records, tiers, proofs, refusal details, topology counts, charged opening and export work, and 37 exported file digests were identical.

There are two earlier clamp builds. The parked P12 build (`648eccdef`) has the clamp **without** fair sharing. The [P12 comparison](p12-curve-fit.md#default-20m-allowance) records 249 bodies at 20M against 256 without the clamp on the pre-sharing baseline. The diagnostic build for this lane (`18aa76790`) adds the clamp to `a8b442777`, which already has fair sharing but no clamp. The “sharing + clamp” column, the 00006985 profile and the control comparisons against the unaccelerated fit refer to this second configuration, not the parked build.

### No work cap

The observer used `u64::MAX`, stopped after opening, and allowed 300 s per file. Its address-space limit was 4,500,000 KiB (about 4.3 GiB). Memory figures below are peak resident MiB, not address space.

| 413 files | Main | Head |
| --- | ---: | ---: |
| Files recorded | 393 | 406 |
| Bodies that build in recorded files | 2,080 | 2,727 |
| Seconds, all files | 20,551 | 9,886 |

- In the 389 files recorded at both revisions, no previously built body was refused or changed tier or proof. Head gained 282 bodies in 220 files. Broken-geometry first blockers at the curve fit fell from 286 to zero. The common files took 14,819 s on main and 7,166 s on head; 226 were faster.
- Head recorded 17 files main did not. Four files went the other way, leaving no head observation for seven bodies that built on main. They are listed below; a missing observation is not a body-level refusal.
- The [sharing-plus-clamp run](p12-curve-fit.md#no-work-cap) identified 74 files newly past 300 s. Main recorded 71 of that cohort here. Head recorded all of those except 00007512 and 00009206. The earlier parked-clamp run counted 80 files without an opening record, not 80 newly past the deadline.
- **00006985:** in the initial profile it went from 0.5 s on main to over 300 s with sharing plus the clamp; 97% of samples were in the all-charts scan. Head built both bodies in 7.22 s; main built one in 0.75 s.
- **Work flag:** 00002912 built the same numerical repaired solid with the same topology, but its opening work rose 40%, from 355,916,396 to 499,636,895 units. At 20M, both spent 11,807,727 opening units. No control had a work increase over main.

The singular-prefix debit changed two uncapped survey charges. The two files were also run on the direct parent (`b70bf0e4b`) to isolate the change. Neither changed its body outcomes, tiers or proofs. All other recorded survey charges and all 822 uncapped control charges matched the preceding full run. The partial-budget, analytic-preflight and wall-deadline builds reproduced both rows below and all 822 uncapped control observations, including their charges. These numbers isolate the prefix debit before the later spline span change. On `615068df7` the uncapped charges were 743,493,967 and 74,013,815 respectively, with the same body outcomes.

| File | Before | After | Increase |
| --- | ---: | ---: | ---: |
| 00001945 | 743,367,830 | 743,493,967 | 0.0170% |
| 00009391 | 74,016,919 | 74,021,831 | 0.0066% |

### Files not recorded with no work cap

The four files missing only at head in the full no-cap comparison were rerun on `7e8be9d97` / `615068df7`, six observers at a time. All four still missed the guard at head. At 20M their opening outcomes matched main.

| File | Main, no cap | Head, no cap | Default 20M allowance |
| --- | --- | --- | --- |
| 00007512 | 0.18 s, 21 MiB; one body refused at curve fit | stopped at 300 s, 52 MiB | same one surface body; 0.18 s on main, 4.61 s on head |
| 00009206 | 113 s, 537 MiB; 3 of 13 bodies build | stopped at 300 s, 3,754 MiB | both refused at reading with `resource_limit`; 0.03 s each |
| 00000623 | 52 s, 805 MiB; 2 of 898 build | address-space limit at 79 s, 4,379 MiB | both refused at reading with `resource_limit`; 0.05 s / 0.04 s |
| 00004332 | 51 s, 806 MiB; 2 of 898 build | address-space limit at 78 s, 4,377 MiB | both refused at reading with `resource_limit`; 0.03 s each |

**Off-surface projection.** In 00007512 and 00009206, hundreds of thousands of edge samples lie farther from their surface than the projection tolerance. A Newton run starts at the seed and a second at the scan result. Together they take 56 to 70 enclosing samples and can differ in their last digits. In earlier runs alone on another machine, main took 0.19 s at 21 MiB on 00007512 and 78 s at 544 MiB on 00009206. With the fix, 00007512 took 1,509 s at 83 MiB; 00009206 ran past 3,600 s.

**Late admission memory.** The job's address-space limit is tighter than the P1 protocol's guard of 6,144 MiB resident. With 12,000,000 KiB address space and two observers, head built 9 bodies each on 00000623 (207 s, 5,653 MiB) and 00004332 (205 s, 5,654 MiB); main built 2 each in 53 s at 808 and 807 MiB. Sharing plus the clamp also hits the tighter limit. In the full comparison, 00003986 and 00004485 hit that limit at both revisions; with more room both finished, and head built all their bodies where main built one of each.

**Two load-sensitive files.** In the six-file rerun 00002175 built at head. 00001125 missed 300 s on both sides. It finished in 299 s on `9be458028` and in 297 s on main `c23055a41`. Neither was newly missing in the full no-cap survey.

| File | Current main, no cap | Current head, no cap | Default 20M allowance |
| --- | --- | --- | --- |
| 00002175 | 3.46 s, 291 MiB; one body refused | 235 s, 1,708 MiB; body builds | both retain one surface body; 0.23 s on main, 0.22 s on head |
| 00001125 | stopped at 300 s, 250 MiB | stopped at 300 s, 258 MiB | same bodies, one builds; 0.41 s on main, 0.39 s on head |

00001125 has missed 300 s even on main. An earlier integrated head (`ee3b68d6e`) recorded it in 299.61 s with two exportable bodies. This file accounts for the change from 407 to 406 records and from 2,729 to 2,727 bodies in the subsequent full comparison.

On 00002175, 72% of 75 stack samples were in the exact span polynomials for a surface with 2,470 spans; 19% were in exact reads of spans that binary64 loses. Main stops at curve fit and never reaches that work. The roadmap tracks the span cost, off-surface projection and late admission memory separately.

### Default 20M allowance

The observer ran unchanged with 600 s per file. Neither main nor head reached the deadline.

| 413 files | Main | Sharing + clamp, no speedup | Head |
| --- | ---: | ---: | ---: |
| Bodies that build | 265 | 267 | 531 |
| Main-built bodies refused | | 1 | 0 |
| Files with a body that builds | 113 | 114 | 225 |
| Seconds, all files | 460 | 470 | 732 |

With sharing and the clamp but no surface-fit speedup, 00006407 body 1 is refused: other bodies get past the curve fit and spend the allowance first. At head all six build. Against main, 266 bodies are gained in 167 files. In 00001085 two certified surface bodies become tolerant solids, as they do at main with no cap. The slowest file took 12.0 s on head against 6.9 s on main.

00007505 body 6 built under the previous flat analytic charge at `cc39aca57`. The per-kind charge uses up its allowance at surface fit. It was already refused at curve fit on main and with sharing plus the clamp. This accounts for the change from 532 bodies to 531 since the flat-charge measurement.

### Census controls

Without a work cap all 822 controls kept their body outcomes, tiers, proofs, topology counts and first blockers; 2,156 bodies built on each revision. Integrating the spline change reduced 00005387's uncapped opening charge by 12 units (2,528,706 to 2,528,694); the other 821 control charges matched `65b36a468`. Under the default allowance **no control loses; nine gain** against sharing plus the clamp:

- 00000826, 00001233, 00001799, 00007099 and 00007433 each gain a body, from 1,618 to 1,623 in all. Each was a surface body that ran out of work at surface fit and is now a tolerant solid.
- 00009779 has work left for the exact upgrade and becomes a repaired solid.
- 00004858 and 00007518 complete their export instead of exhausting work.
- 00005387 no longer exhausts its allowance and otherwise reads the same.

The other 813 read the same and write the same export bytes as sharing plus the clamp. Compared with main, 13 exports change: six where the clamp moves a pcurve knot in its last digits, and seven from the gains above. The census OpenCASCADE builder check independently validated all 13 integrated head exports, with complete raw-root and occurrence observations.

| Control | Valid solids at main | Valid solids at head |
| --- | ---: | ---: |
| 00000157, 00000165, 00000166, 00001413, 00009779 | 1 each | 1 each |
| 00005142 | 2 | 2 |
| 00000826, 00001799 | 1 each | 2 each |
| 00001233, 00004858, 00007099, 00007433 | no export | 1 each |
| 00007518 | no export | 2 |

## Current integration

Main `0d6795408682971a92db04d16463c818831ea584` includes the later shapes and numbers changes. The reviewed kernel was `80f6c6ae6765fa21e1f30c7a18f71ff0bcf9a2d5`. Both used the same 1,235 hash-verified STEP inputs, with 12 observers for the survey and controls and six for the uncapped exceptions. The reviewed kernel passed 325 focused tests and workspace Clippy with warnings denied.

| Cohort and allowance | Bodies built, main | Bodies built, head | Main-built bodies lost | Files past deadline, main / head |
| --- | ---: | ---: | ---: | ---: |
| 413 survey files, 20M | 265 | 531 | 0 | 0 / 0 |
| 822 controls, 20M | 1,618 | 1,623 | 0 | 0 / 0 |
| 822 controls, uncapped opening | 2,156 | 2,156 | 0 | 0 / 0 |

The 266 additional survey bodies came from 167 files. All 822 uncapped controls kept their body outcomes, tiers, proofs, topology counts and first blockers. Opening used less work in 16 controls and more in none. No unchanged case in these three comparisons used over 10% more work. At 20M, 13 control exports differed from main. The independent builder checked their recorded STEP digests and validated all 17 solids, with complete root and occurrence observations.

| File | Uncapped main: outcome, time, peak RSS | Uncapped head: outcome, time, peak RSS | 20M outcome on both; time main / head |
| --- | --- | --- | --- |
| 00000623 | 2 built, 49.6 s, 808 MiB | address-space limit, 81.1 s, 4,377 MiB | reading `resource_limit`; 0.035 / 0.041 s |
| 00001125 | 2 built, 298.5 s, 250 MiB | deadline, 300.0 s, 249 MiB | 1 repaired solid, 932 surface bodies; 0.404 / 0.422 s |
| 00002175 | body refused, 2.6 s, 291 MiB | 1 built, 245.5 s, 1,706 MiB | 1 surface body; 0.223 / 0.222 s |
| 00004332 | 2 built, 49.7 s, 809 MiB | address-space limit, 82.1 s, 4,378 MiB | reading `resource_limit`; 0.034 s each |
| 00007512 | body refused, 0.18 s, 21 MiB | deadline, 300.0 s, 51 MiB | 1 surface body; 0.174 / 4.550 s |
| 00009206 | 3 built, 110.4 s, 542 MiB | deadline, 300.3 s, 3,749 MiB | reading `resource_limit`; 0.032 / 0.037 s |

With the address-space limit raised to 12,000,000 KiB, head built nine bodies in each large case: 00000623 in 202.8 s at 5,654 MiB and 00004332 in 202.2 s at 5,653 MiB. Main built two in each. Main finished the load-sensitive 00001125 just inside 300 s this time; both revisions timed out in the preceding integration.

All 2,065 head observations in this rerun matched `615068df7` apart from elapsed time and peak memory, including recorded charges and export digests. The full 413-file uncapped survey was not repeated; its historical results above are for `39b437804` and `a230d7bea`.

## Rechecking the historical stops (16 Dec 2026)

On `5963ea3bd` both 898-body files already open under `prlimit --as=4608000000`
(4,500,000 KiB), one thread per observer and `--work-limit=18446744073709551615`.
`00000623` wrote `opened.json` at 771,828,310 units, `00004332` at
771,826,621. Both observers also exited successfully. This is the opening
gate, not a claim that all 898 bodies are checked solids. Releasing chart
filters between attempts was unnecessary.

For `00002175` the [matched span experiment](p6-span-polynomial-construction.md)
already records 240.69 s for the uncapped opening against half the P1 deadline
(300 s), with identical ordered coefficients. This is not a new timing run.

## Review follow-up

**Off-surface rule (16 Dec 2026).** The [18 Dec rule](#the-rule) replaces this one. Keep the least sampled residual, including
the enclosure uncertainty. On equal residuals the incoming candidate precedes
the charts, then chart order and station order break ties. A nonconverged
sample is not interchangeable with a cheaper first estimate. It can become
the middle UV of a subdivided trim, altering later stations and the STEP
output. The witnesses are `00007512` and `00009206`. A deadline on both sides
is not evidence of matching completed exports.

Analytic sampling checks the wall deadline between trigonometric operations and between frame products. A timed-out sample pays for the completed prefix. `plane_only_charges_arithmetic_that_ran` checks interruption after the local point and at the first, eighth and final frame products. The full sample still costs the same. The compiled evaluator checks between steps, and a deadline during a cache fill does not start the fallback.

The ordered scan uses each chart's whole-patch floor once before subdivision. Comparisons still need a strict separation to discard a piece. An unordered distance does not establish that separation.

## Off-surface projections (18 Dec 2026)

This section covers the 6.1 line on off-surface projections. It also closes the exception that the speed line's [files not recorded with no work cap](#files-not-recorded-with-no-work-cap) left open: 00007512 and 00009206. Main is `fc3016d57`; the head is this change merged with it.

### The rule

A native projection stops at a foot point. Newton's method stops at a sample within the stopping width of its target (1e-7 mm plus 32 roundings of the target's largest coordinate), as before. It now also stops at a sample where the part of the target's offset along the surface is no longer than that width. The fit reads that part from the frame of finite differences at the sample, as the length of the Gauss-Newton step's move. Such a sample is within the stopping width of a point where the offset is square to the surface.

- A seeded projection returns the foot point that its seed's run reaches. A target off its surface is no longer scanned across charts for a sample a rounding nearer. The seed's run follows a step into the knot span that holds it.
- A projection with no seed, or whose seed's run reaches no foot point, keeps the scan and its least sampled residual, with ties broken as before. Each chart's run there stops at a foot point and stays in its chart, so the filtered scan still returns what the scan of every chart returns.
- The chart's binary64 enclosure, read at the points the frame takes, settles the foot test where every frame it allows agrees. The fit samples the frame only where the enclosure cannot settle it. On 00009206 the enclosure settled 1,066,287 of 1,067,015 tests.

This replaces the [16 Dec rule](#review-follow-up). A sample that does not reach the target can still become the middle of a subdivided trim. It is now the foot of its seed's run, not whichever of two runs ended a rounding nearer.

### A body reads its face surfaces first

A face whose surface cannot be read refuses its body. Native admission read each face's surface only when it reached that face, so a body fitted all the faces before it first. In 00009206, body 1 spent 9,500,872,073 of the file's 9,776,039,869 native admission units that way, then a spline with a discontinuous internal knot refused it at surface fit. Admission now reads every face's surface before it fits any face. At head the same refusal comes after 3,376,129 units. Earlier stages are unchanged. A body with an unreadable surface now reports that refusal where it reported an earlier face's refusal before.

### Same answers elsewhere

The fit reads each chart's limits as doubles once per carrier, and the scan reads each chart's whole-domain ranges once. A seeded projection and the trace rebuild keep a sample the fit has just taken instead of taking it again, and a trace interval's projection reuses its chord sample. These change no answer and charge less work. With them alone, the 822 controls opened and exported identically at 20M: the same bodies, tiers, proofs and export bytes, with less work in 14.

### Where the time went

Counters on 00009206 over the first 588 s at main `2dc0757de` counted 220,000 surface projections and 7,925,377 enclosed samples, 36 a projection. 58% of the projections ended off the surface, with residuals from 1e-7 to 1e-2 mm. The fit ran 141,649 chart scans, 64 for every 100 surface projections, and 36% of them returned a different sample from the run before them. Most projections come from trace rebuilds, which halve each interval up to eleven times to reach 1e-7 mm.

| Revision | Enclosed samples per projection | 00009206, uncapped opening |
| --- | ---: | --- |
| main `2dc0757de` | 36 | none within 3,600 s |
| foot-point stop | 9.5 | 1,840 s |
| foot test from the enclosure, scans kept in their charts | 6.0 | 1,313 s |
| surfaces read first (head) | | 99 s |

With the foot-point stop the fit ran 3.8 chart scans for every 100 surface projections. Reading the frame's enclosure for Newton's direction as well brought 00009206 to 94 s with the surfaces read first, against 98 s without, and changed 14 control exports instead of one; it is not part of this change.

### Measurements

All runs used one shared machine with one kernel thread, main and head in the same jobs.

Uncapped opening of the two files, under the no-cap survey's 4,500,000 KiB address space:

| File | Main `fc3016d57` | Head |
| --- | --- | --- |
| 00007512 | opens in 15.7 s, 53 MiB | opens in 4.0 s, 54 MiB |
| 00009206 | no opening within 900 s, 3,556 MiB | opens in 99.4 s, 3,462 MiB |

Under the P1 profile at head (unlimited work, 600 s over opening, export and the raw builder check, the 6,144 MiB guard), 00007512 finishes in 8.2 s and 00009206 in 218.9 s. 00009206 builds 12 of its 13 bodies as tolerant solids and exports them. Neither file passes the strict raw builder check, as 00007512 does not on main in the [normal-read census](p6-normal-read-parity.md); that score belongs to phase 7.

**Census controls under the P1 profile.** All 822 are checked solids at main and at head. One export changes bytes, 00005387's, and it passes the raw builder check at head. No control's opening or export work rises by more than 10%. The 822 took 1,888 s at main and 1,884 s at head.

**Default 20M allowance.** The controls keep all 1,624 bodies. Opening work falls in 14 controls and rises in 00007518 by 2,350 units (0.04%); 00005387's export work rises by 320 units (0.07%). On the 413-file survey, bodies built go from 1,101 to 1,148: 48 gained in 41 files, and one lost. 00004591 body 4 runs out of the shared allowance at curve fit because body 1 of the same file now builds first. Total opening work falls from 6,143,656,111 to 5,750,965,414 units (6.4%). The only rise over 10% is 00009261, from 13,763,479 to 19,024,848 units, where bodies 0 and 1 now build. 155 survey exports change bytes.

**No work cap.** The 413 survey files ran opening only with 300 s each and the 4,500,000 KiB address space, main and head side by side at seven observers each. Main opened 407 files and head 408: every file main opened, and 00009206 in 93.7 s. In the 407 files both opened, all 6,057 bodies that built at main build at head with the same outcome, and none is gained. Opening work falls in 372 of them and rises in 10, none by more than 10%. Main took 9,479 s in all and head 7,047 s. Five files open on neither side. 00000402 and 00001125 run past 300 s on both; 00001125 is the load-sensitive file above. 00002986, 00004485 and 00005410 stop at the address-space limit on both. 00002175 opened in 255 s at main and 227 s at head.

### Done-when

- **Off-surface projections.** Both files open within the census deadline with no work cap: 4.0 s and 99.4 s to the opening, and 8.2 s and 218.9 s for the whole P1 profile against its 600 s. The rule above states what such a projection returns. The 822 census controls lose nothing.
- **A native surface fit fast enough for the edge-sample fix.** With the edge-sample fix, which main carries since #844, every survey file that opens at main within 300 s still opens within it at head. The four files the [full no-cap comparison](#files-not-recorded-with-no-work-cap) left without a head record now open: 00007512 and 00009206 here, and 00000623 and 00004332 since [16 Dec](#rechecking-the-historical-stops-16-dec-2026), which open on both sides in this run.

## Rerunning

Use the census observer `crates/catallax-import/examples/opened_import.rs` as the [P1 protocol](../research/step-census-phase-6/README.md#rerun-procedure) and the [fair sharing evidence](p12-curve-fit.md#rerunning) describe. The no-cap runs replace the observer's allowance with `u64::MAX`, stop after the opening checkpoint and allow 300 s per file. The default runs use the observer unchanged with 600 s per file. The builder check is `tools/research/opened_import_census.py raw` on the observer's capture folder. Run main and head in one job, and note the machine's load: a file near the deadline flips with it.
