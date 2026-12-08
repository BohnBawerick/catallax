## 2026-12-08: chamfer corners build where their planes meet

Pieces: features, app

Change: the B-rep builds the additional planar joints in [recipe section 4.6](../RECIPE.md#46-chamfer), which also defines the setback limits reported in corner refusals.

Why: extending the bevel planes closes joints whose contact strips previously needed continuation.

Migration: the calls and recipe format stay the same. Callers can now receive a built body for requests that previously returned `chamfer.unsupported-topology` or `chamfer.unsupported-overflow`. For refusals, use the code for classification and the detail for any setback limit.
