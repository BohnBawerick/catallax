## 2026-12-17: Source pair summary in numerical admission records

Pieces: 8 (import)
Change: `NumericalSourceAdmission::intersection_checks` and `SewnSurfaceBody::source_pair_checks` list only the within-solid face pairs checked one at a time. New `pair_summary` (`NumericalSourcePairSummary`, `NumericalUnresolvedFace`) counts, per solid, the pairs whose face boxes are apart, the curved pairs the collective proof allowance did not reach, and, per face with an incidence refusal, the pairs that refusal leaves unresolved. `NumericalSourceAdmission::pair_count` gives the total. The observers write `pair_summary` beside `intersection_checks`.
Why: A record per pair grew with the square of the face count and stopped large files at the census memory guard: 28 GB of pair records for one 17,967-face solid. Work charges per pair are unchanged.
Migration: Count pairs with `pair_count`, or add `pair_summary` to the listed checks. Unresolved pairs from an incidence refusal are read from `pair_summary[..].unresolved_faces`, and curved pairs no proof reached from `pair_summary[..].unattempted_pairs`.
