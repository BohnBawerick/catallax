## 2026-12-12: spring junction and section trace queries

Pieces: 1 (numbers), 2 (shapes), 4 (intersection), 5 (Boolean), 6 (measurement)

Change: Section probes can use `RationalPatch::point_kept`, `PatchSectionBranch::{parameters_of, spans_are_rational}`, `SectionTracePiece::{about_middle, enclose, parameter_of}` and `TracePiece::{encloses_tighter, section_parameter_of}`. Placement caches use `ProofOwner` and `Decider::check_proof_reuse`. The [numerical screw sweep reference](../RECIPE.md#4112-numerical-guides-twist-and-helices) describes the P8 recipe path.

Why: Certified section enclosures and patch-chart probes let the Boolean trim the spring from the [screw sweep change](2026-12-11-screw-sweep-orientation.md) where it crosses the plate. The [spring junction evidence](../evidence/p15-spring-junction.md) records build and property request work.

Migration: Existing recipe and trace call sites need no changes. Callers using `section_parameter_of` must check the returned parameter against the clipped range before treating the point as part of the trace piece.
