## 2026-12-11: screw sweep orientation

Pieces: catallax-recipe, catallax-features, catallax-app, catallax-field, catallax-boolean, catallax-shapes, catallax-topology

Change: `SweepOrientation` gains `Screw`, written `"screw"`, read only in `catallax-recipe/6`; older formats report "screw sweeps require catallax-recipe/6". A screw sweep is built only by `catallax_app::numerical_sweeps::build` ([RECIPE 4.11.2](../RECIPE.md#4112-numerical-guides-twist-and-helices)); the exact entry refuses it with `sweep.screw-path` and the field compiler with `field.sweep-motion-unsupported`. `SweepChecks` gains `proved_wall_bound_mm`, skipped in JSON when absent. New refusal codes: `sweep.screw-path`, `sweep.screw-section`, `sweep.screw-turns-meet`, `sweep.screw-tolerance` and `sweep.meridian-cut`. `catallax_topology::EMBEDDED_PATCH_ROWS` names the construction origin of the row incidences a builder records on an embedded wall of rational patches. `RationalPatch::normal_at_parameters`, `RationalPatchSection::curve_middles` and `PatchSectionBranch::between` are new. The P8 checkpoint recipe now uses `"screw"` for both sweeps and has a new hash.

Why: Phase 6 step 6.5 asks for the P8 spring and threaded boss. A rotation-minimising frame turns a section about the helix tangent, so it cannot stand for the screw motion a thread needs.

Migration: code that matches `SweepOrientation` exhaustively must add the `Screw` arm. Code that builds `SweepChecks` must set `proved_wall_bound_mm`. Saved recipes read and write unchanged. A numerical sweep result can now have more faces than its exact fitted model had before the embedding, because a cylinder face with rings and further loops is cut along two meridians first.
