## 2026-12-17: Explicit IGES repair route

Pieces: 8
Change: New module `catallax_import::iges_repair` with `IgesRepairPolicy` (format `catallax-iges-repair-policy/1`), `IgesRepairOperation`, `open_iges`, `reopen_iges`, `import_iges_repaired`, `OpenedIges` and the persisted `IgesRepairRecord` (format `catallax-iges-repair/1`) with per-component outcomes, measured trim gaps and movements. Bodies built from repaired components carry `import.iges-repair` marks. IGES trimmed and bounded surfaces are read into a source-keyed intermediate before sewing; strict reading converts it with the same refusals in the same order.
Why: Phase 6 P18. Cases 3806 and 3845 need repairs that strict reading must never make; the owner's decision allows them only as an explicitly selected, recorded, opt-in operation with a caller-approved movement limit.
Migration: none. `read_iges`, `import_iges_bodies`, `apply_source` and the recipe import steps are unchanged.
