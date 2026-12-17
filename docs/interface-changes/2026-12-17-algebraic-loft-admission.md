## 2026-12-17: lofts with algebraic chart coefficients

Pieces: catallax-features, catallax-shapes

Change: A loft whose side carrier has algebraic coefficients now builds where main refused it with `loft.admissibility-unproven` or ran out of work in its chart cover. An example is a rounded rectangle lofted to a circle that the correspondence splits at 45 degrees. Its whole-domain positivity proofs use the tensor Bernstein form of each polynomial where the ball power form does not prove the whole box. Its rational atlas forms each knot span's tangent numerators `W X' - X W'` once from ball-enclosed Bernstein controls, so exact cancellations stay narrow, and encloses each cell's derivatives from them instead of from the cell's interval jets. The atlas takes the joins that the section charts prove G1 without deciding them again, decides every other knot line once for its whole length, and screens seam coefficients with 64-bit enclosures before any exact zero proof. New public API: `RationalAtlas::partition_with_ball_bounds`. Lofts whose coefficients are all rational keep the previous proofs, chart covers and charged work.

Why: ROADMAP 6.2 needs the phase-2 lofted duct's edit chain to build and export. On main its build refused at the outer loft. See [the lofted duct evidence](../evidence/edit-chain-lofted-duct-lofts.md).

Migration: Saved recipes read unchanged. A recipe that refused with `loft.admissibility-unproven` or `numbers.operation-budget` in its loft may now build; its earlier refusal is reproducible only on the earlier version. Display and measurement of such a body can still exhaust the default 100M allowance, as they do for both lofts of the lofted duct; STEP export answers inside it.
