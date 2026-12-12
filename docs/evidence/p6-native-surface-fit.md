# Native surface fit: speed and work for the edge-sample fix

This note covers two ROADMAP 6.1 lines: fair sharing of the native admission allowance, whose done-when asks for the edge-sample fix to ship, and a native surface fit fast enough for that fix. The fix ships with this change. One exception to the second line's done-when is flagged under [files not recorded with no work cap](#files-not-recorded-with-no-work-cap).

## What changed

P12's edge-sample fix keeps the last sample of an edge on the edge's range. With it, bodies that used to stop at the curve fit reach the native surface fit, which projects edge samples onto each face. A projection that does not land within tolerance from its seed scans every chart of the surface, and a spline surface has a chart for each knot span. Each sample of a chart walked the chart's expression tree and enclosed every constant again.

- **The scan tries only charts that can hold the nearest sample.** Binary64 polynomial models bound where a chart's samples can be. A chart, or a grid station on it, whose bound is farther than a residual already held is left out. A span that binary64 loses to cancellation is read exactly about its middle first. A projection returns the same bits as the scan of every chart.
- **A sample runs as one program.** The program runs each shared step once on constants enclosed once per working precision, and returns the balls the tree walk returns.
- **Ball sums, products and the sine and cosine series run in machine words** where the mantissas fit, to the same balls as the big-integer code.
- **A sample is charged for what it does.** The charge is one unit a step, with a sine or a cosine at 64. The walk's charge was mostly the enclosing of constants that the program no longer does. Each chart encloses its constants once per working precision and charges them to no request, so the first sample of a chart costs what every other does. The scan's bounds are built once in the same way. A request spends the same on a carrier that was sampled before as on a new one.
- **The sharing rounds keep sharing at exactly four times the allowance.** A round stopped sharing once it had given back four times its allowance. Four bodies that never finish reach exactly that when each stops on its share, and the fourth then spent the request. Main escaped this on 00001085 only because its stops fell 2 to 31 units short of their shares. The round now stops sharing once it has given back more than four times the allowance.

## Same answers

Tests hold the projections to the old bits and the charges to one rule. The filtered scan is compared with the scan of every chart on polynomial, rational, extruded, revolved and offset surfaces and on a curve. The program is compared with the tree walk, ball for ball. The machine-word arithmetic is compared with the big-integer arithmetic on over 10,000 sums and products and on 800 sines and cosines, with the same count of uncharged work. A carrier that was never sampled is compared with one that was, at every small allowance: both spend the same and stop at the same point.

On the census controls, an earlier build of this change with every part except the charge wrote each export byte for byte as the fix alone does. The measured revision has the charge, and the [controls](#census-controls) section lists what it changes.

## Measurements

Main is `a8b442777`. Head is `cc39aca57`, the last commit of this change that touches code. It also holds main up to `fec6609e0`. The survey is the 413 P1 partial and surface files, and the controls are the 822 P1 passes. "Fix only" is main with the edge-sample fix and nothing else.

One 64-core machine ran every row, 12 observers at a time unless a table says otherwise. Other jobs shared the machine. Its load average ran from 14 to 47 during the no-cap survey, and the same observer ran a file about 12% slower there than in a quieter hour. So main's no-cap survey was run again in the same job as head's, and every no-cap figure for main below is from that job. The main and fix-only rows under the default allowance are from a job of the day before. What a file builds under a work allowance does not depend on the machine's load.

Memory figures are peak resident memory.

### No work cap

The observer ran with `u64::MAX` for its allowance, opening only, 300 s per file. The job capped each observer's address space at 4,500,000 KiB, about 4.3 GiB.

| 413 files | Main | Head |
| --- | ---: | ---: |
| Files recorded | 391 | 404 |
| Bodies that build | 2,062 | 2,700 |
| Seconds, all files | 21,484 | 11,046 |

- In the 385 files recorded at both, no body that built at main is refused, 279 bodies are gained in 217 files, and no tier or proof changes. Bodies with a curve-fit first blocker fall from 283 to 0. These files took 14,853 s at main and 7,751 s at head, and 213 of them are faster.
- 19 files that ran past 300 s at main are recorded at head.
- Of the 74 files that the fix alone moved past the deadline in the fair sharing measurement, main records 70 here. Head records all of those but 00002175, 00007512 and 00009206. 00006985, which took 0.65 s at main in that measurement, takes 10.1 s and builds both bodies.
- The slowest files recorded at both are 00004483 with 264 s against 1.0 s at main, 00004611 with 250 s against 228 s, and 00001678 with 222 s against 73 s, where both bodies now build.
- Six files that main records are not recorded at head. They are the exception below.

### Files not recorded with no work cap

This is the one exception to "no file newly past the census deadline", and it holds with no work cap only. Under the default allowance all six files read as at main.

| File | Main | Head | Head under the default allowance |
| --- | --- | --- | --- |
| 00007512 | 0.22 s, 116 MiB, one body refused at the curve fit | stopped at 300 s, 81 MiB | opens in 4.3 s with the same one surface body. Main takes 0.17 s |
| 00009206 | 112 s, 538 MiB, 3 of 13 bodies build | stopped at 300 s, 3,929 MiB | refused at reading with `resource_limit` in 0.03 s, as at main |
| 00000623 | 47 s, 803 MiB, 2 of 898 bodies build | address-space limit after 76 s, 4,379 MiB | refused at reading with `resource_limit` in 0.03 s, as at main |
| 00004332 | 47 s, 803 MiB, 2 of 898 bodies build | address-space limit after 93 s, 4,379 MiB | refused at reading with `resource_limit` in 0.03 s, as at main |
| 00002175 | 2.6 s, 291 MiB, its one body refused at the curve fit | stopped at 300 s, 1,747 MiB | opens in 0.22 s with the same one surface body, as at main |
| 00001125 | 294 s, 250 MiB, 2 of 933 bodies build | stopped at 300 s, 228 MiB | opens in 0.39 s with the same bodies, as at main |

The six files fall into three groups. Each was run again with more room.

| File | Run | Main | Head |
| --- | --- | --- | --- |
| 00007512 | alone on another machine, no deadline | 0.19 s, 21 MiB | 1,509 s, 83 MiB, one body refused at the surface fit |
| 00009206 | alone on another machine, no deadline | 78 s, 544 MiB | not run again. An earlier revision ran past 3,600 s |
| 00000623 | four at a time, address space capped at 12,000,000 KiB | 47 s, 801 MiB, 2 of 898 bodies build | 198 s, 5,677 MiB, 9 of 898 bodies build |
| 00004332 | four at a time, address space capped at 12,000,000 KiB | 48 s, 801 MiB, 2 of 898 bodies build | 198 s, 5,677 MiB, 9 of 898 bodies build |
| 00002175 | three at a time | 2.6 s, 291 MiB, its one body refused | 291 s, 1,777 MiB, the body builds |
| 00001125 | three at a time | stopped at 300 s | stopped at 300 s |

- **00007512 and 00009206 run far past the deadline.** They hold hundreds of thousands of edge samples that lie off their surface by more than the projection's tolerance. Each costs a Newton run from its seed and a second one from the scan, 56 to 70 enclosing samples, and both runs are needed to return the same bits. The files would need 7 to 12 times more speed.
- **00000623 and 00004332 are stopped by this job's address-space limit, not by the deadline.** The limit is tighter than the P1 protocol's own guard of 6,144 MiB resident. With room they finish in 198 s under that guard and build 9 bodies where main builds 2. The edge-sample fix alone stops at the same limit. This change's caches hold a few hundred MiB of the 5,677 MiB peak. 00003986 and 00004485 stop at the limit at main and at head. With the same room both finish at both revisions, and head builds all their bodies where main builds one of each.
- **00002175 sits at the deadline.** Its body builds in 291 s with three observers at a time, and the census run stopped it at 300 s. Old and new observers of this change run it in the same time. A stack profile of the run puts 72% of the time in the exact span polynomials of one surface with 2,470 spans, which this change does not touch, and 19% in the exact reads of the spans that binary64 loses. Main never reaches that work, because the body stops at the curve fit after 2.6 s.
- **00001125 sits at the deadline at main and at head.** Main took 294 s in this job and ran past 300 s in two other runs. This change does not cause it.

With no work cap these six records are lost in this run, and with them the 9 bodies that built at main in four of the files. Three ROADMAP follow-ups take up the causes.

### Default 20M allowance

The observer ran unchanged, 600 s per file.

| 413 files | Main | Fix only | Head |
| --- | ---: | ---: | ---: |
| Bodies that build | 265 | 267 | 532 |
| Bodies that built at main and are refused | | 1 | 0 |
| Files with a body that builds | 113 | | 225 |
| Seconds, all files | 433 | 473 | 715 |

The fix alone refuses 00006407 body 1. Other bodies of that file get past the curve fit and spend the allowance first. At head all six bodies of the file build. 267 bodies are gained in 167 files. In 00001085 two bodies that were certified surface bodies at main are tolerant solids at head, as they are at main with no cap. The slowest file takes 11.8 s. At main the slowest takes 6.9 s.

### Census controls

With no work cap all 822 controls open with the same bodies, tiers and proofs as at main. Work is lower in 16 and higher in none.

Under the default allowance no control loses anything and 9 gain. Against the fix alone:

- 00000826, 00001233, 00001799, 00007099 and 00007433 each gain a body, 1,618 to 1,623 in all. Each was a surface body that ran out of work at the surface fit and is now a tolerant solid.
- 00009779 has work left for the exact upgrade and becomes a repaired solid.
- 00004858 and 00007518 complete their export, which was refused for want of work.
- 00005387 no longer exhausts the allowance and reads the same otherwise.

The other 813 read the same, with the same export bytes. Work is higher in none.

Against main, 13 exports change: the 6 where the fix moves a pcurve knot in its last digits, as the fair sharing evidence lists, and the 7 that gain above. All 13 pass the census OpenCASCADE builder check at head with every observation complete.

| Control | Valid solids at main | Valid solids at head |
| --- | ---: | ---: |
| 00000157, 00000165, 00000166, 00001413, 00009779 | 1 each | 1 each |
| 00005142 | 2 | 2 |
| 00000826, 00001799 | 1 each | 2 each |
| 00001233, 00004858, 00007099, 00007433 | no export | 1 each |
| 00007518 | no export | 2 |

## Rerunning

Use the census observer `crates/catallax-import/examples/opened_import.rs` as the [P1 protocol](../research/step-census-phase-6/README.md#rerun-procedure) and the [fair sharing evidence](p12-curve-fit.md#rerunning) describe. The no-cap runs replace the observer's allowance with `u64::MAX`, stop after the opening checkpoint and allow 300 s per file. The default runs use the observer unchanged with 600 s per file. The builder check is `tools/research/opened_import_census.py raw` on the observer's capture folder. Run main and head in one job, and note the machine's load: a file near the deadline flips with it.
