## 2027-01-01: a wall or shrink that leaves nothing refuses

Pieces: 6 (features), 8 (STEP import)

Change: an exact `shell` whose inward cavity is empty, and an exact inward `offset` whose erosion is empty, refuse with `tolerant.too-thick` instead of returning the input body unchanged or an empty body. The refusal is one sentence, and states the largest wall or distance that works where the exact construction knows it. Opening every face of a `shell` still removes the body and gives the empty body. A shell or offset that the exact construction refuses still goes on within a tolerance where that construction can answer. `catallax_import::tolerant::edit` gains the shared constant `TOO_THICK` and the constructor `too_thick`.

Why: a wall that cannot fit must not be returned as the whole body, and an erosion that consumes the body must not be returned as an empty solid, with the step reporting success.

Migration: callers of `shell` or a negative `offset` that relied on an empty or unchanged result for a consumed cavity must handle `tolerant.too-thick`. Boolean cuts and intersections that leave nothing still return the empty body.
