## 2027-01-02: a step after a fitted sweep goes on within a tolerance

Pieces: catallax-features (sweep preparation), catallax-app (`numerical_sweeps`), the CLI, catallax-measure

Change: in a recipe that the sweep evaluator builds, a step that the exact construction refuses is built within a tolerance, as in any other recipe. A spring through a bore of a plate joins the plate, and a helical groove cuts a cylinder. Such a result is a body a file holds: `admit` returns it as it is, and the app's preview and weights read it. `swept_volume_area_centroid` weighs a body within a tolerance as the other weights do.

Why: the sweep evaluator alone had no second construction, so such a step was refused (`intersect.parametric-surface`).

Migration: none. Code that expected the refusal now gets a body whose `ModelBody::opened` is some.
