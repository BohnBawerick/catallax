## 2026-12-25: fillets and chamfers go on where an opened exact part has no exact form

Pieces: 5, 8, SolidDraft
Change: with `OpenedFiles`, a fillet or chamfer on a part that opened with an exact model may now give `EvaluationOutcome::Tolerant`. It does so where the exact construction refuses, and the steps after it go on within a tolerance too. On a part that is not exact, a run goes on over corners up to 0.1 radians, a strip wider than one face takes that face away, and one wider than both refuses with `fillet.radius-too-large` or `chamfer.tolerant-clearance`. An exact chamfer takes edge references with `near`, as an exact fillet does. See [the rules](../RECIPE.md#4183-steps-after-a-part-that-is-not-exact) and [the evidence](../evidence/tolerant-blends.md).
Why: 668 of 2,106 fillets and chamfers on public STEP files were refused, and 99 are now.
Migration: none in code. A caller that took an exact outcome for granted after opening an exact file has to read the outcome.
