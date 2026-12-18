## 2026-12-18: offset paths

Pieces: 2 (shapes), 4 (intersections), 5 (boolean); the recipe and feature crates

Change: Recipe format 6 adds `offset_path` ([RECIPE.md section 4.27](../RECIPE.md#427-offset-path)), and `Operation` gains `OffsetPath { path, direction, distance, tolerance }`, whose value is a path. `catallax-shapes` adds the `curve_offset` module: `OffsetSpan`, `FittedOffset`, `certify_regular`, `certify_fit`, `certify_point` and `fit_span`, with the codes `offset.direction-along-tangent`, `offset.curve-folds` and `offset.not-certified`. `catallax-features` adds `offset_recipe_path`, `default_offset_tolerance`, `OffsetPath` and `OffsetChecks`. `catallax-intersect` adds `native_spline_end_meetings`, and the boolean curve-pair solver uses it for two splines that no other rule answers ([piece 5](../pieces/05-boolean-engine.md)). Imprints of paths with consecutive spline segments now build where they refused with `boolean.imprint-ambiguous`.

Why: ROADMAP 6.10 lists offset spline curves among the surface tools ([evidence](../evidence/p6-offset-curves.md)).

Migration: Recipes written before this change read and build as before. `Operation` is non-exhaustive, so outside code needs no change; code inside the workspace that matches it names the new variant where a path step is named. A caller that matched the `boolean.imprint-ambiguous` refusal for two splines meeting only at shared ends now gets their meeting points.
