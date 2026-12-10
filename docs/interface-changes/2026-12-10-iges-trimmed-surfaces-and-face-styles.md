## 2026-12-10: IGES trimmed surfaces, spline and sheet IGES export, face styles

Pieces: 3, 7, 8, IGES export
Change: `read_iges` reads files without a 186 from their trimmed (144) and bounded (143) surfaces, sewn into solids and surface models, and reads standalone shells (514) as surface models. `write_iges` writes whole rational patch faces (128), B-spline edges (126) and surface bodies (514 form 1 or 2), and `IgesReport` gains `surface_shells`. New `catallax_topology::FaceStyle` holds a face colour and layer. `read_iges_styles`, `read_step_styles`, `catallax_iges::write_iges_styled` and `catallax_step::write_step_styled` read and write them. New refusal codes are `step.style-invalid` and `step.style-unsupported-body`.
Why: Phase 6 item P18 (step 6.11). See [the P18 evidence](../evidence/p18-iges-exchange.md).
Migration: none for callers of the existing functions. Files that refused `Unsupported` for their first 143, 144 or 514 entity may now read, and a solid-less file with none of them is `Malformed`. Code that builds an `IgesReport` literal adds `surface_shells`.
