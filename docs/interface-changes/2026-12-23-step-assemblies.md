## 2026-12-23: STEP assemblies for applications

Pieces: 8, 9, app
Change: new `catallax_app::step_assembly::{open, write}` and
`catallax_import::assembly::{split_step_assembly, compose_step_assembly}` with
`StepAssembly` and its types. `read_step_assembly` also reads mapped-item
placements and takes each placement frame's length unit from its own
representation context. See [STEP assemblies](../pieces/09-step-assemblies.md).
Why: roadmap step 7.1.
Migration: none. Existing entries keep their signatures, and single-part answers
and exported bytes are unchanged.
