## 2026-12-11: bend and twist take curved and numerical bodies, with proved bounds

Pieces: features, topology, application

Change: `twist` and `bend` ([RECIPE.md section 4.20](../RECIPE.md#420-bend-and-twist)) no longer refuse curved input. They take every body the numerical embedding accepts and every body with tolerant entities, such as a fitted fillet or an earlier bend. `NumericalFilletEvaluation::deform_bounds` returns a `catallax_features::DeformBounds` for such a result: for each face and edge key, a proved upper bound in millimetres on the distance between the refitted spline and the exact warp of its source. Every edge use of the result is a derived copy under the new `CopyRule::WarpRefit`, with the new `CopySource::SourceUse`, so its record is `trim.edge-surface-derived-bound` and its tolerance is the stated bound without rule T4's margin. Circular edges are fitted as quintics. `deform.unsupported-face` now names a spline face that is only C0 across a knot, and `deform.unsupported-edge` a curve that is not a line, a circle or a spline. `deform.source` also names an edge use whose source gap could not be proved.

Why: Phase 6 item P21 (decision D2): general bend and twist with the refit error enclosed and tolerances grown only to proved bounds.

Migration: a caller that matches `CopyRule` or `CopySource` adds the new variants. A caller that expected `deform.unsupported-face` or `deform.unsupported-edge` for a cylinder or a circle gets a body. Results of the first build's cases keep their splines; their edge tolerances are now proved bounds, a few 1e-7 mm, where they were 1.1 times a measured gap. A full turn of a curved wall takes about 200 cubic spans, so such a body can use more than a 100M work allowance ([evidence](../evidence/p21-bend-twist.md)).
