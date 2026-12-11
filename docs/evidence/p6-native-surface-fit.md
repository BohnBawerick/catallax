# Native surface fit: speed and work for the edge-sample fix

This note covers two ROADMAP 6.1 lines: fair sharing of the native admission allowance, whose done-when asks for the edge-sample fix to ship, and a native surface fit fast enough for that fix. The fix ships with this change. One exception to the second line's done-when is flagged under [four files with no work cap](#four-files-with-no-work-cap).

## What changed

P12's edge-sample fix keeps the last sample of an edge on the edge's range. With it, bodies that used to stop at the curve fit reach the native surface fit, which projects edge samples onto each face. A projection that does not land within tolerance from its seed scans every chart of the surface, and a spline surface has a chart for each knot span. Each sample of a chart walked the chart's expression tree and enclosed every constant again.

- **The scan tries only charts that can hold the nearest sample.** Binary64 polynomial models bound where a chart's samples can be. A chart, or a grid station on it, whose bound is farther than a residual already held is left out. A span that binary64 loses to cancellation is read exactly about its middle first. A projection returns the same bits as the scan of every chart.
- **A sample runs as one program.** The program runs each shared step once on constants enclosed once per working precision, and returns the balls the tree walk returns.
- **Ball sums, products and the sine and cosine series run in machine words** where the mantissas fit, to the same balls as the big-integer code.
- **A sample is charged for what it does.** The charge is one unit a step, with a sine or a cosine at 64. The walk's charge was mostly the enclosing of constants that the program no longer does. Each chart encloses its constants once per working precision and charges them to no request, so the first sample of a chart costs what every other does.
- **The sharing rounds keep sharing at exactly four times the allowance.** A round stopped sharing once it had given back four times its allowance. Four bodies that never finish reach exactly that when each stops on its share, and the fourth then spent the request. Main escaped this on 00001085 only because its stops fell 2 to 31 units short of their shares. The round now stops sharing once it has given back more than four times the allowance.

## Same answers

Three tests hold the projections to the old bits. The filtered scan is compared with the scan of every chart on polynomial, rational, extruded, revolved and offset surfaces and on a curve. The program is compared with the tree walk, ball for ball. The machine-word arithmetic is compared with the big-integer arithmetic on over 10,000 sums and products and on 800 sines and cosines, with the same count of uncharged work.

On the census controls, a build with every change except the charge wrote each export byte for byte as the fix alone does.

## Measurements

Main is `a8b442777`. The survey is the 413 P1 partial and surface files, and the controls are the 822 P1 passes. One 64-core machine ran every row, 12 observers at a time. "Fix only" is main with the edge-sample fix and nothing else.

### No work cap

The observer ran with `u64::MAX` for its allowance, opening only, 300 s per file.

| 413 files | Main | Head |
| --- | ---: | ---: |
| Files recorded | 393 | 407 |
| Bodies that build | 2,080 | 2,729 |
| Seconds, all files | 22,052 | 9,942 |

- In the 389 files recorded at both, no body that built at main is refused, 282 bodies are gained in 220 files, and no tier or proof changes. Bodies with a curve-fit first blocker fall from 286 to 0. These files took 16,272 s at main and 7,225 s at head, and 246 of them are faster.
- 18 files that ran past 300 s at main are recorded at head.
- Of the 74 files that the fix alone moved past the deadline in the fair sharing measurement, main records 71 here. Head records all of them but 00007512 and 00009206. 00006985, which took 0.65 s at main in that measurement, takes 7.0 s and builds both bodies.
- The slowest files recorded at both are 00002175 with 256 s against 2.6 s at main, where its one body now builds, and 00004483 with 214 s against 1.0 s.
- Four files that main records are not recorded at head. They are the exception below.

### Four files with no work cap

This is the one exception to "no file newly past the census deadline", and it holds with no work cap only.

The census ran 12 observers at a time. Memory figures are peak resident memory. The observer capped address space at 6 GB.

| File | Main | Head | Head under the default allowance |
| --- | --- | --- | --- |
| 00007512 | 0.17 s, 23 MB, one body refused at the curve fit | stopped at 300 s, 84 MB | opens in 4.2 s with the same one surface body. Main takes 0.17 s |
| 00009206 | 111 s, 539 MB, 3 of 13 bodies build | stopped at 300 s, 3,929 MB | refused at reading with `resource_limit` in 0.03 s, as at main |
| 00000623 | 64 s, 803 MB, 2 of 898 bodies build | address-space limit after 75 s, 4,380 MB | refused at reading with `resource_limit` in 0.04 s, as at main |
| 00004332 | 63 s, 801 MB, 2 of 898 bodies build | address-space limit after 76 s, 4,379 MB | refused at reading with `resource_limit` in 0.03 s, as at main |

Separate runs used one file at a time with a 12 GB address-space limit.

| File | Main | Head |
| --- | --- | --- |
| 00007512 | 0.19 s, 22 MB | 1,431 s, 85 MB, one body refused at the surface fit |
| 00009206 | 78 s, 557 MB | an earlier revision ran past 3,600 s. The sole measured head peak is 3,929 MB at the census stop |
| 00000623 | 34 s, 822 MB, 2 of 898 bodies build | 175 s, 5,809 MB, 9 of 898 bodies build |
| 00004332 | 36 s, 822 MB, 2 of 898 bodies build | 199 s, 5,809 MB, 9 of 898 bodies build |

With no work cap these four records are lost, and with them the 7 bodies that built at main in three of the files. Under the default allowance all four read as at main.

The cause is not the surface fit's speed alone. The two slow files hold hundreds of thousands of edge samples that lie off their surface by more than the projection's tolerance. Each costs a Newton run from its seed and a second one from the scan, 56 to 70 enclosing samples, and both runs are needed to return the same bits. They would need 7 to 12 times more speed. The two memory stops happen with the fix alone as well. This change's caches hold a few hundred MB of the 5,809 MB resident peak. Both causes are filed as ROADMAP follow-ups.

### Default 20M allowance

The observer ran unchanged, 600 s per file.

| 413 files | Main | Fix only | Head |
| --- | ---: | ---: | ---: |
| Bodies that build | 265 | 267 | 530 |
| Bodies that built at main and are refused | | 1 | 0 |
| Files with a body that builds | 113 | | 224 |
| Seconds, all files | 433 | 473 | 746 |

The fix alone refuses 00006407 body 1. Other bodies of that file get past the curve fit and spend the allowance first. At head all six bodies of the file build. 265 bodies are gained in 166 files. In 00001085 two bodies that were certified surface bodies at main are tolerant solids at head, as they are at main with no cap. The slowest file takes 12.1 s. At main the slowest takes 6.9 s.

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

Use the census observer `crates/catallax-import/examples/opened_import.rs` as the [P1 protocol](../research/step-census-phase-6/README.md#rerun-procedure) and the [fair sharing evidence](p12-curve-fit.md#rerunning) describe. The no-cap runs replace the observer's allowance with `u64::MAX`, stop after the opening checkpoint and allow 300 s per file. The default runs use the observer unchanged with 600 s per file. The builder check is `tools/research/opened_import_census.py raw` on the observer's capture folder.
