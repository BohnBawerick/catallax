## 2026-12-29: A saved body no longer lists the samples of its traces

Pieces: 8 (STEP import), SolidDraft

Change: the `CATALLAX_REPORT_JSON` comments of a body or document written by `TolerantImport::export_body` and `export_step` no longer have the field `native_trims`. The other fields are as before, and so is all geometry. `TolerantEvidence::native_trims` still holds the traces of an opened file. `ParsedStep::entities` can now be walked from both ends.

Why: for each side of each edge the report listed 17 points on the curve and on the face, which took up to three quarters of a saved body. The file holds the same trace as a curve on the face, and whoever reads the file measures it again.

Writing is charged a unit for four bytes, as reading is, and no longer one for each byte. A program that pins the work of a save sees less.

Migration: none, unless a program reads `native_trims` from the comments. It opens the file and asks its evidence.
