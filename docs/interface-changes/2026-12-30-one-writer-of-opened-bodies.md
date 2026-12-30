## 2026-12-30: one writer of opened bodies

Pieces: 8 (STEP import), judge interface

Change: `catallax_import::tolerant::edit::write_opened(opened, index, dec)` writes one body of an opened STEP file, a solid or an open sheet, reads its own file again and refuses one that is not the body it was given. `TolerantImport::export_body` and `export_step` are gone with `NativeStepFile` and `ExportEvidence`. `OpenedStep::export_step_document` calls `write_opened` for each body with measured tolerances. A body that no writer takes keeps the entities of its source, and its entry in `source_roots` says `source` for its proof.

The file of a body is in millimetres whatever its source was in. Its solid and its product keep the names they have in the source, and where only one of them has a name it stands for both. A body of a recipe has the name of the recipe, and `write_fitted` gives a fitted body its own name (`write_fitted_as` another one). Faces and edges have no names in the file, and it holds no `CATALLAX_REPORT_JSON` comments.

A whole circle in the file starts at its corner, so that OpenCASCADE reads the body as valid without its repair.

Two shapes that the former writer took are refused with `tolerant.trace` or `tolerant.gate`: a ball written as a spline surface, whose edge goes through the pole that its seam ends at or passes it by less than 0.0001 mm, and a dome whose edge passes a pole of its surface by 0.00025 mm. The files this writer makes of them are not read back as the same body, by this kernel for the first and by OpenCASCADE for the second. A document keeps both as their source wrote them.

`OpenedStep::of_native` makes an opened file of a `TolerantImport`.

Why: two writers of the same body gave two files with two records, and only one of them read its file again.

Migration: open the file with `open_step`, or wrap the import with `OpenedStep::of_native`, call `write_opened(&opened, index, dec)` and take `bytes` and `tolerance_mm` of what it returns. A reader of the census records finds the kinds `solid`, `surface` and `selected_document`; `native_document` and `native_body` are gone.
