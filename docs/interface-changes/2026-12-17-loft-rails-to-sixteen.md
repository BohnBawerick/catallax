## 2026-12-17: guided lofts take up to sixteen rails

Pieces: recipe evaluation (`catallax-features` guided lofts), 3 (topology, numerical admission)

Change: A loft with three to sixteen rails builds as a numerical body through a warped station map (RECIPE section 4.12.1). Two refusal codes are new: `loft.rails-in-line` when three or more guided points of a station lie on one line, and `loft.rails-too-close` when the warp's field is singular. `loft.rails-unsupported` now means more than sixteen rails.

Why: ROADMAP 6.8 P16 asks for the agreed lofts with rails, and solidcore's rail tests take up to sixteen. See [the P16 evidence](../evidence/p16-guided-lofts.md).

Migration: Callers that matched `loft.rails-unsupported` for three to sixteen rails now get a built body or one of the new codes.
