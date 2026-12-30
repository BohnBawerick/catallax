## 2026-12-28: opening ends when the solid stands, and exactness is asked for

Pieces: 1 (recipe), 8 (import), the application, SolidDraft

Change: `tolerant::opened::open_step`, `open_step_placed` and `reopen` take [one way](../pieces/08-step-import-repair.md#opening-a-file). The reader takes every body once and measures it. A body that is exact at little cost comes back exact. The costly proof is a call of its own.

New:

- `OpenedStep::prove(index, dec)` makes one body exact on the caller's own allowance. It takes `&mut self`. An `OpenedStep` that is shared can be cloned first, which copies no geometry.
- `BodyOutcome::proof_left()` says that the proof was not carried to its end, so asking is worth it.
- `BodyOutcome::changes()` lists what the reader changed in how faces meet: `HealingChange`, with the new `FacesLeftOut` and its `LeftOutFace { face, why }`. An application must tell its user of a face that was left out.
- `BodyOutcome::moved()` says how far the fit moved each face of an exact body.
- `BodyView::Tolerant` may now hold a sheet. `import.bodies()[body].kind()` tells a solid from a sheet, as the outcome's tier does. `TolerantCounts` has `closed`.
- `OpenedStep::gaps(index)` gives each edge's gap from each of its faces and at its corners, with a point of the body, as the opening or the step measured it: `EdgeGap { edge, faces: Vec<FaceGap { face, widest: Gap { gap_mm, at_mm } }>, corner }`. `None` for an exact body. `OpenedStep::stated_accuracy_mm()` is the accuracy the file states for itself.
- `HealingChange::CornerPlaced { body, vertex, distance_upper_mm }`: a corner that its file writes off the flats it belongs to was put where they meet. The body keeps that distance as its tolerance, and `prove` refuses it with `import.corner-off-its-flats`. `TolerantEdge::redrawn` marks an edge whose line was drawn anew to such a corner.
- `ToleranceRecord` has `proved`, the bodies proved on request. `reopen` proves them again.

Removed:

- From `tolerant::opened`: `open_checked_step`, `OpenedStep::admission`, `BodyOutcome::healing`, `healing_failure`, `upgrade_refusal` and `source_repairs`, and the source repairs' types.
- From `numerical`: `import_step`, `StepImport`, `CertifiedImport`, `NumericalImport` and the evidence types of its admission. No file opens as `BodyView::Numerical` any more. What a direct edit builds still is one.
- The questions about small gaps: `propose`, `propose_source`, `ImportOptions`, `Proposal`, `ProposalSet`, `Decision`, `Disposition`, `GapKind`, `Approval`, `Change`, `Imported::left_open`, `RepairRecord::changes`, `AUTO_CAP_MM` and `OLDER_REPAIR_FORMATS`.
- From the recipe: `decisions` of `import_step` and `import_iges`, and the same field of `StepReplacement` and `StepFileReplacement`. The refusals `import.left-open` and `import.iges-repair-decisions`.
- `ImportRefusal::IncidenceGap` with `measure_incidence`.
- `recorded::RecordedField` and `RecordedTolerance`. `recorded_tolerance` returns the millimetres alone, and a file whose header has no record of its tolerance is measured.

Signatures: `apply(model, source, name, step)`, `apply_source(model, format, source, name, step)`, `apply_solid(model, format, source, solid, name, step)`, `rebuild(model, source, record, step)` and `rebuild_source(model, format, source, record, step)`.

Why: opening a file also tried to prove it exact, though nobody had asked, through a queue of attempts that each built the solid again. The proof took most of the time on slow files. See [the evidence](../evidence/open-then-prove.md).

For SolidDraft ([the patch for the released application](../../ci/edit-app/patches/2026-12-28-open-then-prove.patch), which the `edits` job builds with, shows the least that is needed):

- Call `open_step` first and show the part. Do not call `apply_source` before it: that is the exact import, and it proves everything.
- Offer the exact body as something the user asks for, where `proof_left`, with an allowance and a Cancel of its own. No edit, drawing, weight or export needs it.
- Drop the gap dialog, the `BodyView::Numerical` arm for opened files and `numerical::StepImport`.
- A gap that used to raise a question is now the body's stated tolerance.
- Read `gaps` for the largest gap and the worst places, and do not follow the edges again. It answers for opened files and for the results of steps.
- The proof of whole edges answers for bodies with exact or numerical geometry only, so a body that opened as numerical before and is within a tolerance now has none.
