## 2026-12-18: native projections stop at a foot point, and a body reads its face surfaces first

Pieces: import, STEP export

Change: the tolerant native fit (`catallax_import::tolerant`) stops Newton's method at a foot point. That is a sample within the stopping width of its target, as before, or one where the part of the target's offset along the surface is no longer than that width. A seeded projection returns the foot point its seed's run reaches, and that run follows a step into the knot span that holds it. Projections with no seed keep the chart scan and its least-residual rule. Native admission reads every face's surface of a body before it fits any face, so a surface that cannot be read refuses the body at once. The fit also reads chart limits once per carrier and keeps samples it has already taken. See the [evidence](../evidence/p6-native-surface-fit.md#off-surface-projections-18-dec-2026).

Why: an edge sample off its surface by more than the stopping width never converged. Newton ran on through rounding-level gains, and the projection then scanned every chart in reach with a second Newton run. A body could also fit every face before one whose spline has a discontinuous internal knot refused it. Without a work cap census file 00009206 did not open within an hour.

Migration: none for callers. A native fit of an edge that lies off its surface can return parameters that differ in their last digits, and the fit charges less work. Native exports of such edges can change bytes; the evidence lists the census controls whose exports changed and the independent builder check of each. A body refused for an unreadable face surface may now report that refusal where it reported an earlier face's refusal before.
