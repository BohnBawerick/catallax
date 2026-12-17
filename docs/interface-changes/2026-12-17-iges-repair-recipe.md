## 2026-12-17: IGES repair policies in recipes

Pieces: 8
Change: `IgesRepairPolicy`, `IgesRepairOperation` and `IGES_REPAIR_POLICY_FORMAT` move to `catallax_recipe`, re-exported unchanged from `catallax_import`. `Operation::ImportIges` gains an optional `repair` policy, checked for its format by `Recipe::check` and omitted from the recipe's text when absent. A policy that selects an operation opens the file through new `catallax_import::apply_iges_repair`, which returns an `Imported` whose `RepairRecord` has format `catallax-iges-repair/1` and a new optional `iges_repair` field; `rebuild_source` replays it. A policy combined with import decisions refuses `import.iges-repair-decisions`. `StepReplacement` gains `repair`, the policy for the new bytes; an old policy is never carried over.
Why: Phase 6 P18. Every caller of the IGES repair route goes through the same serialized policy, saved with the recipe, and the record replays from the source alone.
Migration: Rust code constructing `Operation::ImportIges`, `RepairRecord` or `StepReplacement` directly supplies `repair: None` or `iges_repair: None`. Recipes without `repair` read and serialize as before.
