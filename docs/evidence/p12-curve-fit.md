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

The native admission runs bodies one after another on one shared allowance. A body that used to refuse early now spends it, and a later body ends with `request_limit`. In 00006985, body 0 used to stop at the curve fit after 4.4M units of work. With the fix it works on until the allowance runs out, and body 1, a tolerant solid at main, is never tried. That breaks the sprint rule against new refusals of cases that built before, so the fix waits for the native allowance to be shared fairly between bodies (ROADMAP 6.1).

The bodies the fix admits are native sampled. The [P8 evidence](p8-swept-offset-census.md) found that tier fails the census builder check, so the checked-solid count does not change either way.

## Census controls

All 822 files that passed in P1 open with the same bodies, tiers, proofs and work at main and at the final revision. Each knot reading applies only to knots the spline rules refuse, so a file that opened before is read as before.

## Rerunning

Use the census observer `crates/catallax-import/examples/opened_import.rs` as the [P1 protocol](../research/step-census-phase-6/README.md#rerun-procedure) describes, with `u64::MAX` for its work allowance. Stop it after the opening checkpoint (`opened.json`), with 300 s per file. The default-allowance runs use the observer unchanged, with 600 s per file.
