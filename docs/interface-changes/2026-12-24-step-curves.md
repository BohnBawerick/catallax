## 2026-12-24: more STEP curves and surfaces import exactly

Pieces: 8, SolidDraft
Change: `apply_source`, `read_step` and `open_step` read hyperbola edges, ellipse edges where analytic faces meet, circles on a ring in any pose, rings that touch themselves, revolved arcs, `TRIMMED_CURVE` and `BREP_WITH_VOIDS`. `Curve` gains `Hyperbola`, `Surface` gains `TorusSheet`, and `Solid` gains `voids`, where in `faces` each hollow's shell starts. A face of a `TorusSheet` that reaches the ring's axis is refused. The display of a banded face whose holes cross its seam now moves the seam clear of them, where it left the face out or drew across a hole before. See [the evidence](../evidence/step-curves.md).
Why: a plain M3 hex nut did not open exact, because the reader refused the hyperbolas where its chamfers meet its flats.
Migration: exhaustive matches on `Curve` and `Surface` need the new variants, and `Solid` literals need `voids`. Files that import exactly today still do. A refused file may name a later refusal, since these entities no longer stop the read.
