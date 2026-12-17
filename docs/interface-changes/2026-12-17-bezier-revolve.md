## 2026-12-17: whole turns of Bezier profiles

Pieces: shapes, features

Change: `revolve` turns a profile with Bezier segments through 360 degrees. Each Bezier span becomes a face on the new `SplineSupport::SplineRevolution`: the exact rational turn of a polynomial B-spline meridian about an axis in its plane. The circle is four rational quadratic arcs with equal end weights, so every control and weight is rational. A span that ends on the axis meets it in a pole, a cone point unless the span leaves the axis at a right angle, and its face keeps the pole as an apex vertex, as a revolved cone does. Before, any Bezier profile refused `features.bezier-profile`. A partial turn of such a profile still refuses `features.bezier-profile`, and an axis that crosses the profile still refuses `revolve.axis-interior`. RECIPE [section 4.2](../RECIPE.md#42-revolve) states the rule.

Why: P9's agreed vase case turns a Bezier profile.

Migration: none for callers. A match on `SplineSupport` gains the `SplineRevolution` arm. A span away from the axis carries a rational atlas and answers exact point, line and side queries through it; a span with a pole answers only its normal away from the axis, and other exact queries refuse `shapes.spline-revolution-query`. On the turned body, a Boolean with a block refuses `intersect.unsupported-pair`, strict STEP export refuses `step.unsupported-geometry` and mass properties refuse `measure.unsupported-surface`, as they do for other spline faces they do not cover. A test evaluates every wall of a turned profile at binary parameters and finds it on its profile span turned about the axis.
