## 2026-12-27: every body of a STEP file opens where its assembly puts it

Pieces: 8 (import), 9 (STEP assemblies), SolidDraft

Change, bodies: `open_step`, `open_step_placed`, `open_checked_step`, `tolerant::read_step`, `tolerant::admission::import_step`, `numerical::import_step`, `read_step`, `read_step_styles` and `ParsedStep::read` give one body for each occurrence of a part, in its place. Before, they gave each part once, at its own origin, or refused the file. `OpenedStep::parsed_source` is the graph with the bodies in place, and `export_step_document` writes that: products, names and colours stay, usages and mapped items are gone. `ParsedStep::model_declarations` lists the same bodies under the same names as an opening.

Change, assemblies: `split_step_assembly` keeps a mirrored or scaled copy, as a definition of its own whose part file has the mirror or scale in it. An occurrence without a stated position is placed at its parent's origin. Both used to be left out.

Change, notes: `read_step_pmi` gives coordinates in the place of the part's first body, as an opening of the same bytes has it: polylines, annotation planes, cameras, datum targets and directions. `ParsedStep` moves the same records, and construction geometry and validation centres, with the body. `ParsedStep::placed` leaves a camera's view volume in the camera's frame. `read_step_assembly` still gives them in part coordinates.

Why: bodies opened at their part's origin, so an imported assembly lay on top of itself, and every later step and export kept that. Placement belonged to a separate reader that body openings did not use.

Migration: a body placed once keeps its name `#<entity>`. Later occurrences have names after the file's last entity number, the same at every reading. A saved import of a part that its file places elsewhere now has the body in that place: steps on its faces follow, and sketches at fixed coordinates do not. Code that places what `open_step` returns by its own reading of the assembly must stop doing so.

Limit: each occurrence is admitted on its own, so a file with many copies takes more of the request's work. A copy turned off the axes can cost a body its checked tier, as [an off-axis pose does](2026-12-25-mesh-face-names-and-placed-openings.md).

Refusals: a file whose assembly gives a position that cannot be read, that states two positions for one usage, or that contains itself, refuses as `Malformed` and names the record. `import.file-pose` no longer refuses a file that places a part by an operator. Parts in different length or angle units no longer refuse.
