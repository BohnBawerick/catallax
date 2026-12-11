# P12 evidence: least-squares curve fitting and the curve-fit census blockers

P12 adds least-squares curve fitting to a tolerance and reads loosely written spline knots in STEP import. This note records what it changes against the [phase 6 census baseline](../research/step-census-phase-6/README.md) (P1), and a measured fix that does not ship.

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

### Chart cover (finding, does not ship)

An edge's last sample parameter is `p0 + (p1 - p0)`. In binary64 this can land one to four roundings past the knot domain, or lose a `p1` tiny beside `p0`. For example, `0.877903269143065 + (0.122096730856935 - 0.877903269143065)` rounds to `0.12209673085693495`, below the first knot. A parameter past the knots lies outside every chart, and the body is refused. Keeping the parameter on its range removes the refusal. Parameters already in range keep their bits.

Measured with that fix:

- No work cap: files with a curve-fit blocker fall from 250 to 24. 185 bodies go from the curve fit to tolerant solids. Of the 80 files with no opening record at 300 s, 40 were rerun at the P1 deadline of 600 s, and 23 of those 40 still ran past it.
- Default 20M allowance: no body gains a build, and 7 bodies that built at main are refused in 4 files (00002768, 00006446, 00006985, 00007084).

The native admission ran bodies one after another on one shared allowance. A body that used to refuse early now spends it, and a later body ends with `request_limit`. In 00006985, body 0 used to stop at the curve fit after 4.4M units of work. With the fix it works on until the allowance runs out, and body 1, a tolerant solid at main, is never tried. That breaks the sprint rule against new refusals of cases that built before, so the fix waited for the native allowance to be shared fairly between bodies (ROADMAP 6.1). That sharing now ships, [below](#fair-sharing-of-the-native-allowance). The fix still waits: with no work cap it moves files past the census deadline, which sharing cannot prevent.

The bodies the fix admits are native sampled. The [P8 evidence](p8-swept-offset-census.md) found that tier fails the census builder check, so the checked-solid count does not change either way.

## Census controls

All 822 files that passed in P1 open with the same bodies, tiers, proofs and work at main and at the final revision. Each knot reading applies only to knots the spline rules refuse, so a file that opened before is read as before.

## Fair sharing of the native allowance

Native admission now shares the request's allowance between the bodies of each round (`over_rounds` in [admission.rs](../../crates/catallax-import/src/tolerant/admission.rs)). It tries the bodies in passes, in source order. In a pass each body may spend an even share of what the pass has left: what the request has left, less what earlier bodies in the pass gave back, over the bodies still to try. A body that runs out of its share gives back what it charged, through `catallax_numbers::shared_attempt`, and is tried again in the next pass. After a pass that ends no body, a last pass lets each body spend all that is left, and a body that runs out of that gives it back too. A round gives back at most four times the allowance it started with. After that it tries its remaining bodies one after another, as before. When a later round remains and another body could still be admitted in it, a body that runs out of all that is left gives that back too, so the later round still runs.

Why it holds. A body spends at most its share, so the share of each body after it in the pass is no smaller. Every body a pass tries can spend at least what the pass started with over the number of bodies it tries. A try gives back at most what was left when it began, so a round does at most six times its allowance's work. A share of all that is left is set only to protect a later round, for a body that then gives back whatever it charged if it runs out. So a file with one body, a run with no work cap and a file where no body reaches its share read exactly as at main.

The test `a_body_that_spends_the_allowance_does_not_starve_the_next` reproduces the starvation with public fixtures: a spline-topped tube that needs more than the allowance, then a box that needs less than half of it. At main the box ends with `request_limit`. With sharing it is admitted and the tube is refused for want of work.

The ROADMAP line is not done yet. Its done-when asks for the edge-sample fix to ship, and the fix still waits, for the reason under [no work cap](#no-work-cap) below. The sharing ships on its own, and the fix stays on the `fm/p6-p12-edge-sample-clamp` branch.

Later: the fix has shipped. The [native surface fit evidence](p6-native-surface-fit.md) has the measurements with it.

Measured against main `f9b61a1a9` on the same 413 files and on the 822 census controls, with sharing alone (what ships) and with sharing and the edge-sample fix together. The sharing figures at the default allowance, and the controls at both allowances, were measured on the final code of this change, after both review fixes to the give-back that protects later rounds. With no cap no share binds and no try runs out, so sharing reads as main there. The no-cap survey of the 399 files ran on the code before those fixes, which no try reaches without a cap.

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

A gdb sample of 00006985 after 60 s shows where the time goes. Body 0 gets past the curve fit, which used to refuse it, and spends its time in the native surface fit: `NativeSurface::project_with`, then `Carrier::sample_region` and `ParameterChart::sample_box`, which encloses deep source expressions exactly. The fix can ship once that fit is fast enough to keep these files inside the census deadline (ROADMAP 6.1).

### Census controls

All 822 controls open with the same bodies, tiers, proofs and work at main and with sharing, under both allowances. At the default allowance their exports keep the same bodies, files and export work.

With the edge-sample fix as well, the controls still open identically under both allowances. In 6 of them the fix moves the last sample of a native-sampled edge back onto the edge's range, and a knot of the written line pcurve changes in its last digits, by about 1e-15 (00000157, 00000165, 00000166, 00001413, 00005142, 00009779). All 6 exports pass the census OpenCASCADE builder check at main and with the fix, with the same valid solid counts.

## Rerunning

Use the census observer `crates/catallax-import/examples/opened_import.rs` as the [P1 protocol](../research/step-census-phase-6/README.md#rerun-procedure) describes, with `u64::MAX` for its work allowance. Stop it after the opening checkpoint (`opened.json`), with 300 s per file. The default-allowance runs use the observer unchanged, with 600 s per file. The observer prints a short summary on stdout and writes the full export record, with the exported bodies, to `response.json` in its capture folder. The fair-sharing comparison counts a body as built when the opening record marks it exportable.
