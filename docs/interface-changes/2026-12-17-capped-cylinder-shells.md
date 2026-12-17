## 2026-12-17: shells and inward offsets of cylinders between oblique caps

Pieces: features

Change: `cylinder_skin::CappedCylinder` recognises a cylinder between two planar caps at any angle to its axis. The B-rep evaluator now builds closed shells of such solids, shells open at a cap perpendicular to a kept wall, shells open at the wall beside perpendicular kept caps, and inward offsets. Each was `distance.cylinder-domain` or `distance.unsupported-envelope` before. Openings that need a pipe about the open rim still refuse with `distance.cylinder-domain`, now with a detail that names the pipe. RECIPE [section 7.15](../RECIPE.md#715-distance-feature-coverage) states the family.

Why: P9 asks for shells of oblique cylinders as checked solids.

Migration: none for callers. Recipes that refused can now build. `CylinderSkin::select` keeps its behaviour.
