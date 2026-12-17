## 2026-12-17: Native backup in whole-document STEP export

Pieces: 8 (import)
Change: `OpenedStep::export_step_document` writes a body's native tolerant geometry, recorded as `tolerant_solid` with `native_sampled` proof, when that body's own numerical or certified writer refuses and the opening also admitted native geometry for it. Only a spent allowance, a deadline or an undecided question still refuses the document. The refused attempt is refunded. Promoted extended-family bodies use the same rule, which before took only representation limits.
Why: One refusing body cost the whole document, siblings included. Ten of the frozen 2,706 reference files of the P1 census exported nothing for this reason.
Migration: none for callers that read `SelectedStepBody::tier` and `proof`. A caller that matched a whole-document refusal from one body's writer now receives a document; a body without native geometry still refuses as before.
