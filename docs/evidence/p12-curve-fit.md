# P12 evidence: least-squares curve fitting and the curve-fit census blockers

P12 adds least-squares curve fitting to a tolerance and reads loosely written spline knots in STEP import. This note records what it changes against the [phase 6 census baseline](../research/step-census-phase-6/README.md) (P1), and the [comparison that held back the edge-sample clamp](#chart-cover-finding).

## Least-squares fitting

`BSplineCurve::approximating_curve` in `catallax-trace` ports SMLib's `SmBSplineCurve::CreateApproximatingCurve` (`N_FitCrvApproxDerivs`, `N_FitCalcKnotsEndDerivs`), adapted from solidcore's Rust port ([attribution](../THIRD-PARTY.md#solidcore-curve-fitting)). The [curve-fit gate](../../crates/catallax-trace/tests/fixtures/curve-fit/README.md) adds 377 cases from the pinned SMLib. Every output is bit-identical.

`curve_fit::approximate_within` fits points within a tolerance. It doubles the control-point count until a fit meets the tolerance, then halves the gap to the largest count that failed. Its bound is each point's distance from the curve at the point's parameter, with the rounding of the evaluation added. As many control points as points interpolate them, so a point set a curve can pass through is never refused. The test fits point sets from an arc, a helix, a wave, an involute and a corner, at 9, 50 and 300 points, degrees 2, 3 and 5, and tolerances from 1e-1 to 1e-9. Every fit meets its tolerance.

## The curve-fit blockers

P1 records the exact reader's first refusal. The native admission's first blocker per body comes from the census observer's `first_blocker`. The survey reran the observer on the 413 P1 files that opened partially or as surfaces, opening only, with no work cap and 300 s per file, at main `23e91a0a6`.

At main, 250 files had at least one body whose first blocker was the curve fit, 341 bodies in all:

| Curve-fit refusal at main | Bodies |
| --- | ---: |
| Periodic parameters are outside the source chart cover | 312 |
| Knot data: multiplicity over degree plus one, or decreasing knots | 28 |
| An open finite self-loop | 1 |

### Knot data (ships)

Some exporters write an end knot twice, as `(0., 0.)` with multiplicities `(4, 3)`. Others add rounding noise, as `(1.47E-17, 0.)`, or write every knot of a few-nanometre edge as `0.`. The spline reader now reads each as the curve it means. A doubled end knot gives control points whose basis functions vanish on the whole domain, so dropping them keeps the same curve on the same domain. Each reading applies only to knots the spline rules refuse.

On the 25 files with a knot-data blocker, at the final revision:

- 8 bodies now open as tolerant solids. No body lost a build.
- 9 bodies get past the knot data and stop at the chart-cover refusal below.
- 4 files now run past 300 s while opening.
- 14 of the 25 files still have a curve-fit blocker.

With the observer's default 20M work allowance, all 413 files open in under 7 s at both revisions. No body gains or loses a build.

### Chart cover (finding)

An edge's last sample parameter is `p0 + (p1 - p0)`. In binary64 this can land one to four roundings past the knot domain, or lose a `p1` tiny beside `p0`. For example, `0.877903269143065 + (0.122096730856935 - 0.877903269143065)` rounds to `0.12209673085693495`, below the first knot. A parameter past the knots lies outside every chart, and the body is refused. Keeping the parameter on its range removes the refusal. Parameters already in range keep their bits.

Measured with that fix:

- No work cap: files with a curve-fit blocker fall from 250 to 24. 185 bodies go from the curve fit to tolerant solids. Of the 80 files with no opening record at 300 s, 40 were rerun at the P1 deadline of 600 s, and 23 of those 40 still ran past it.
- Default 20M allowance: no body gains a build, and 7 bodies that built at main are refused in 4 files (00002768, 00006446, 00006985, 00007084).

The native admission ran bodies one after another on one shared allowance. A body that used to refuse early now spends it, and a later body ends with `request_limit`. In 00006985, body 0 used to stop at the curve fit after 4.4M units of work. With the fix it works on until the allowance runs out, and body 1, a tolerant solid at main, is never tried. That breaks the sprint rule against new refusals of cases that built before, so the fix waited for the native allowance to be shared fairly between bodies (ROADMAP 6.1). The [sharing change](#fair-sharing-of-the-native-allowance) shipped on its own. The clamp stayed parked because files still missed the uncapped census deadline.

The bodies the fix admits are native sampled. The [P8 evidence](p8-swept-offset-census.md) found that tier fails the census builder check, so the checked-solid count does not change either way.

## Generated set and the last knot data (6.10)

The roadmap's done-when line asks for two things: a generated set of point sets fits within the stated tolerance without refusing possible geometry, and curve-fit census blockers drop.

### The generated set

`a_generated_set_fits_within_each_possible_tolerance` in `catallax-trace` `tests/curve_fit.rs` draws 3,000 cases from a fixed seed. There are 11 families: random splines, arcs, helices, polygons with corners, noisy lines, closed loops, self-crossing loops, clustered samples, zigzags, collinear points and sets with repeated points. Sizes run from 2 to 500 points, scales from 1e-3 to 1e4 with offsets up to 1e5, degrees from 1 to 17, all three parameterizations, and tolerances from a tenth of the set's size down to 1e-10 of it. A case counts when its tolerance is above `2^12 (p + 2)` roundings of the largest coordinate, since a curve through the points then exists; 2,657 cases count. Each fit must report a bound within the tolerance, and the test evaluates the curve at the parameter the fit gives each point and checks the distance itself.

| Fitter | Cases that refused or missed |
|---|---:|
| SMLib's least squares, as ported | 103 |
| with a Givens-rotation retry | 19 |
| and the degree falling when no count meets the tolerance | 0 |

The 103 were clustered parameters, high degrees and large sets. SMLib solves the normal equations of the basis rows by banded LU without pivoting and refuses a pivot below 1e-9. The normal equations square the rows' condition number, so four clustered points at degree 3 could refuse outright. When no control count within the caller's limit meets the tolerance, the search now runs again on the same knots, solved by Givens rotations of the banded rows as FITPACK's `fpcurf` does. A fit that SMLib's solve accepts is unchanged, so the 377 SMLib gate cases still match. The last 19 were degree 9 and 17 interpolants whose controls grew too large to evaluate within the tolerance. The retry then lowers the degree one step at a time; degree one passes through every point, so with as many control points as points no case above the rounding floor is refused. 46 of the 2,657 cases met the tolerance at a lower degree. `ToleranceFit::parameters` gives the parameter each bound was taken at, and SMLib's rule, which leaves every interior parameter at zero for a polygon shorter than 1e-12, is spread for the retry.

### Knot data

The survey reran the observer on the 413 files with no work cap and 300 s per file, opening only, at base `a82cb6f23` and at this branch; the 822 controls ran under both allowances.

At base, 7 bodies in 7 files stopped at the curve fit, and 2 more stopped at the surface fit, all but one for knot data:

| File | Knot data as written | Reading |
|---|---|---|
| 00002811 | a one-span cubic edge, knots `(3.47E-18, 0.)` with multiplicities `(4, 4)` | knots that never increase have no span; one Bezier piece on a unit domain |
| 00005201, 00008543 | a first knot such as `(8.49E-15, 0., 1.77E-06, ...)` with multiplicities `(4, 3, ...)`: in 00005201 the drop is 2^-37 of the knot width, past the old 2^-40 rule, but 2^-28 of the narrowest span | rounding noise, now also when the drop is at most 2^-20 of the narrowest span; the three control points that then span no interval are dropped |
| 00004729, 00009590, 00009600 | two Bezier pieces with every knot `0.`, multiplicities `(4, 3, 4)` | a Bezier chain; each piece's shape does not depend on its knots, so the pieces are read on unit spans |
| 00009202 | a surface direction with an end knot written twice, `(0., 0., 1., 1.0000007)` with `(4, 3, 3, 4)` | the doubled end knot's columns are dropped, as for curves |
| 00004483 | a surface direction with eighteen equal interior knots at `0.` | the rows whose basis functions span no interval are dropped |
| 00007177 | a finite self-loop whose curve ends are not closed | not knot data; still refused |

Each reading applies only to knots the spline rules refuse, so a file that read before reads the same. The interior reading is exact: a basis function whose knots are all equal vanishes everywhere, and the others see at most `p + 1` knots of the run, so dropping the vanishing ones leaves the same spline. OpenCASCADE's STEP reader (`StepToGeom`, `MakeBSplineCurveCommon`) merges every knot that does not increase into the one before it, by any amount, and drops the extra end poles; it reads a vector with one distinct knot as no curve, and leaves an interior run past `p + 1` unread.

At this branch the curve-fit blockers fall from 7 bodies in 7 files to 1 body in 1 file, the open self-loop of 00007177. Seven bodies that stopped at knot data now open as tolerant solids: body 0 of 00002811, 00004729, 00005201, 00008543, 00009590 and 00009600, and body 6 of 00009202. 00004483 now reads its surface and stops later, at a discontinuous internal knot (`shapes.bspline-data`).

One more file changes without a work cap. 00007512 has two spline surfaces whose start knot in v is written twice, `(0., 0., ...)` with multiplicities `(4, 3, ...)`. At base it runs past 600 s; here it opens in 21 s, its one body a tolerant solid. Two files near the 300 s deadline, 00002175 and 00009193, open with the same bodies and the same work at base and here, and only their times wander across the deadline. Run side by side at 600 s, they took 281 and 347 s at base and 283 and 306 s here.

With the default 20M allowance, no body that opened at base is refused here. Three of the knot-data bodies open as tolerant solids (00005201, 00009590, 00009600). The others stop later in the allowance: 00002811 at a crossing cut, 00004729 at the surface fit's budget, and body 0 of 00008543 at the trace rebuild's limit. Body 4 of 00008543 still stops at sewing, now as a resource limit after body 0 takes more of the shared allowance. Work changes only in these files and in 00009991, which uses 943 fewer of its 20M units and stops at the same crossing cap.

### Census controls

All 822 files that passed in P1 open with the same bodies, tiers, proofs, exportability, first blockers and work at base and at this branch, under the default 20M allowance and with no work cap.

## Census controls

All 822 files that passed in P1 open with the same bodies, tiers, proofs and work at main and at the final revision. Each knot reading applies only to knots the spline rules refuse, so a file that opened before is read as before.

## Fair sharing of the native allowance

See the [STEP import contract](../pieces/08-step-import-repair.md#per-body-opening-tiers-and-source-replay) for the current sharing rule and the [native surface fit evidence](p6-native-surface-fit.md#what-changed) for the change to its give-back threshold.

Why the original sharing bound holds. A body spends at most its share, so the share of each body after it in the pass is no smaller. Every body a pass tries can spend at least what the pass started with over the number of bodies it tries. A try gives back at most what was left when it began, so a round does at most six times its allowance's work. A share of all that is left is set only to protect a later round, for a body that then gives back whatever it charged if it runs out. So a file with one body, a run with no work cap and a file where no body reaches its share read exactly as at main.

The test `a_body_that_spends_the_allowance_does_not_starve_the_next` reproduces the starvation with public fixtures: a spline-topped tube that needs more than the allowance, then a box that needs less than half of it. At main the box ends with `request_limit`. With sharing it is admitted and the tube is refused for want of work.

The [uncapped run](#no-work-cap) explains why this comparison held back the clamp. The [native surface fit evidence](p6-native-surface-fit.md) records the later build that ships it.

Measured against main `f9b61a1a9` on the same 413 files and on the 822 census controls, with sharing alone as it first shipped and with sharing and the edge-sample fix together. The sharing figures at the default allowance, and the controls at both allowances, were measured on the final code of this change, after both review fixes to the give-back that protects later rounds. With no cap no share binds and no try runs out, so sharing reads as main there. The no-cap survey of the 399 files ran on the code before those fixes, which no try reaches without a cap.

### Default 20M allowance

The observer ran unchanged, 600 s per file.

| 413 files | Main | Fix only | Sharing | Sharing and fix |
| --- | ---: | ---: | ---: | ---: |
| Bodies that build | 256 | 249 | 265 | 266 |
| Bodies that built at main and are refused | | 7 | 0 | 0 |

The fix alone refuses the 7 bodies in 00002768, 00006446, 00006985 and 00007084 that P12 found. With sharing and the fix all 7 build again. In 00006985, body 0 runs out of its share at the curve fit, and body 1 builds. In 00002768, body 1 needs 85% of the native allowance, more than its even share. Both bodies run out in the first pass. In the last pass body 0 runs out of the whole allowance and gives it back, and body 1 builds.

Sharing alone builds 9 more bodies, in 00001085, 00001224, 00004385, 00005769, 00006407, 00007478 and 00009261. Each was ended by `request_limit` at main, behind a body that spent the allowance. Every body that exported at main still exports, and the new bodies export too.

The work a body gives back is not charged, but the machine did it. The 413 files took 280 s at main and 338 s with sharing, three at a time on one machine. The slowest file took 6.0 s and 5.2 s. A file whose bodies run out can report less charged work than at main, because the work it gave back is in `OperationWork::refunded`, not in `used`. The census observer records only `used`.

### No work cap

The observer ran with `u64::MAX` for its allowance, opening only, 300 s per file. Main recorded 399 of the 413 files; 14 ran past 300 s.

With sharing alone, all 399 open with the same bodies, tiers, proofs and work as at main, and none runs past 300 s. The 14 files that ran past 300 s at main were not rerun: with no cap no share is set, so they run as at main.

With the edge-sample fix as well, the 325 files that open at both revisions refuse no body that built at main, and 201 bodies are gained. Bodies with a curve-fit first blocker fall from 326 in 238 files to 7 in 7 files. But 74 files that opened at main now run past 300 s. In 38 of them, 206 bodies built at main. 00006985 opened in 0.65 s at main. Sharing cannot prevent this: with no cap there is no allowance to share, and the census deadline stops the process, which then records nothing for the file.

A gdb sample of 00006985 after 60 s shows where the time goes. Body 0 gets past the curve fit, which used to refuse it, and spends its time in the native surface fit: `NativeSurface::project_with`, then `Carrier::sample_region` and `ParameterChart::sample_box`, which encloses deep source expressions exactly. The clamp was held back until the native surface fit could run faster (ROADMAP 6.1).

### Census controls

All 822 controls open with the same bodies, tiers, proofs and work at main and with sharing, under both allowances. At the default allowance their exports keep the same bodies, files and export work.

With the edge-sample fix as well, the controls still open identically under both allowances. In 6 of them the fix moves the last sample of a native-sampled edge back onto the edge's range, and a knot of the written line pcurve changes in its last digits, by about 1e-15 (00000157, 00000165, 00000166, 00001413, 00005142, 00009779). All 6 exports pass the census OpenCASCADE builder check at main and with the fix, with the same valid solid counts.

## Rerunning

Use the census observer `crates/catallax-import/examples/opened_import.rs` as the [P1 protocol](../research/step-census-phase-6/README.md#rerun-procedure) describes, with `u64::MAX` for its work allowance. Stop it after the opening checkpoint (`opened.json`), with 300 s per file. The default-allowance runs use the observer unchanged, with 600 s per file. The observer prints a short summary on stdout and writes the full export record, with the exported bodies, to `response.json` in its capture folder. The fair-sharing comparison counts a body as built when the opening record marks it exportable.
