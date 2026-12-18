## 2026-12-17: Native backup for bodies admitted before the native admission

Pieces: 8 (import)
Change: `OpenedStep::export_step_document` also writes native tolerant geometry for a body the opening admitted before any native admission ran, when that body's own writer refuses. That body alone is then admitted natively during export and recorded as `tolerant_solid` with `native_sampled` proof. This extends the [native backup in whole-document export](2026-12-17-native-backup-in-document-export.md), which needed native geometry admitted while opening.
Why: An opening whose checked admission takes every body skips the native admission, so those bodies had no backup. Since the [numerical surface models](2026-12-17-numerical-surface-models.md) change, two bodies of P1 file 00004710 are admitted that way and the numerical writer refuses them, which cost the whole document.
Migration: none for callers that read `SelectedStepBody::tier` and `proof`. Export can now charge a native admission of a refused body. A body that this admission also refuses still refuses the document.
