## 2026-12-17: proved nesting for planar boundaries of lines and finite arcs

Pieces: 1 (numbers and decisions), 3 (topology), 8 (STEP import repair)

Change: Numerical admission proves the simplicity and nesting of planar boundaries made of lines and finite circular arcs, refining past 128 bits up to the decider's `max_precision_bits`. A face main admitted can now be refused as `numerical.invalid-trim` when the proof shows an overlap, a crossing or a hole on the wrong side. A new refusal code, `numerical.trim-unresolved`, reports a required decision that stayed open at the precision cap; it is not an invalid trim. `Decider::charge_counted` runs a closure and moves the arithmetic it counted from uncharged to charged work.

Why: Main kept the sampled polygon's admission whenever its 128-bit clearance filter tied, so it admitted overlapping holes below that resolution. See [the nesting evidence](../evidence/numerical-finite-arc-nesting.md).

Migration: Callers that branch on refusal codes should treat `numerical.trim-unresolved` as a decision the request could not finish, distinct from an invalid trim and from `numbers.operation-budget` or `numbers.deadline`, which keep their meaning. A recorded file whose face was admitted before may now be refused; its earlier admission is reproducible only on the earlier version. Charged work rises only where the 128-bit filter cannot decide a face.
