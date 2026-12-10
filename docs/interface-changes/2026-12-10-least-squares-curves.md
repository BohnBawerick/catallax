## 2026-12-10: least-squares curves through points

Pieces: catallax-trace (SMLib port)

Change: `BSplineCurve::approximating_curve` ports SMLib's `SmBSplineCurve::CreateApproximatingCurve`: the least-squares curve with a given number of control points through the first and last point, with optional end derivatives. `curve_fit::approximate_within` returns a `ToleranceFit`: a least-squares curve whose every point lies within a tolerance, the bound reached and the number of fits made.

Why: Phase 6 step 6.10 (and 6.1) needs least-squares fitting of curves to points within a stated tolerance.

Migration: none. Both are additions. Like every `catallax-trace` curve, the result is an unproved candidate; compare `ToleranceFit::bound` with your tolerance before you use the curve.
