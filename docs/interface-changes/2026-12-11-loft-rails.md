## 2026-12-11: loft rails and a section matching proposal

Pieces: catallax-recipe, catallax-features, catallax-app, catallax-field

Change: `Operation::Loft` gains `rails`, a list of path steps, omitted when empty. A loft with rails is built only by `catallax_app::numerical_sweeps::build` ([RECIPE 4.12.1](../RECIPE.md#4121-guide-rails)); the exact entry refuses it with `loft.requires-numerical-evaluation`, and the field compiler with `field.unfinished-operation`. `SweepChecks` gains `rail_bounds_mm`, skipped in JSON when empty. `catallax_features::loft_proposal::propose` returns proposed loft sections and loops that wind the wrong way. New refusal codes: `loft.rails-unsupported`, `loft.rail-kind`, `loft.rail-crossing`, `loft.rail-off-section`, `loft.rail-centre`, `loft.rails-meet`, `loft.rails-empty`, `loft.rail-station-cap` and `loft.requires-numerical-evaluation`.

Why: Phase 6 step 6.8 asks for lofts with guide curves and an automatic correspondence an editor can offer.

Migration: code that destructures `Operation::Loft` with every field named must add `rails` or `..`. Saved recipes without rails read and write unchanged. Code that builds `SweepChecks` must set `rail_bounds_mm`.
