## 2026-12-17: trimmed rational patch faces are measured

Pieces: 2 (shapes), 4 (intersections), 6 (measurement)

Change: `catallax-measure` measures a rational patch face bounded by patch rows and by sections of the patch's own chart, which it refused before with `numbers.geometric-gap-unproven`. `catallax_shapes::SectionTracePiece::model` returns a new `SectionModel`, a Taylor model of the section's root certified on complex disks, and `SectionTracePiece` gains `solved_axis`, `equation`, `transverse`, `along` and `coordinates`. `catallax_intersect::TracePiece::section_piece` returns the retained section a piece follows.

Why: ROADMAP 6.5 P15 measures the whole P8 part, whose spring the plate cuts along such sections. See [the trimmed patch evidence](../evidence/p15-trimmed-patch-properties.md).

Migration: callers that matched `numbers.geometric-gap-unproven` from mass properties of such a face now get an answer, or a budget refusal where the allowance is too small. Bodies without such a face keep their answers and their work.
