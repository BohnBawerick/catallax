## 2027-01-02: the editing engine has its own crate

Pieces: catallax-import (edits within a tolerance), the new catallax-edit, every worker who changes an operation on a body that is not exact

Change: the files of `catallax-import/src/tolerant/edit` that read and write no file are the crate `catallax-edit`: the working solid, the meetings of faces, the cut within a tolerance, hollow, rounds, draft, holes and the steps on faces. `catallax-import` keeps the handle `EditSolid`, the writer, the judge of written files and the reading of files. No public name of `catallax_import::tolerant::edit` changed, and no result does.

Why: the engine that runs on every opened part sat in a crate named for importing, and a worker who looked for "the cut" found only the exact one. The architecture now has a table that names both places for every operation.

Migration: none for callers. A worker who changes an operation within a tolerance edits `crates/catallax-edit`. An operation there returns a solid; the step that wraps it in a handle and has it judged is in `catallax-import/src/tolerant/edit/steps.rs` or `edit.rs`.
