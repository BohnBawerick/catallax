## 2026-12-31: a body within a tolerance is written from the Model

Pieces: 3 (topology), 7 (STEP export), 8 (STEP import)

Change: `catallax_step::write_measured_step(model, body, options, dec, out)` writes a body of a `Model` whose vertices, edges and faces have tolerances. It writes through the same graph, units and header as the exact writer. `catallax_import::tolerant::edit` puts its body into a `Model`, calls that writer and reads the file again as before. Its own STEP text is gone.

`MeasuredStepReport` says where each face, edge and pcurve is in the file, and how far up from its tip a cone's written origin is. `catallax_step::{STAMP, RECORD, MOVED}` are the first words of the header's three strings. `Model::touching_corners` names one vertex for each corner at which boundaries of the body touch; both the STEP and the IGES writer use it.

The file name in the header is the product's name with `.step`, no longer `part.step`, and the uncertainty says that it is how closely the faces, edges and corners meet.

Why: two writers of the same format had two readings of a seam, a pole and a cone's tip.

Migration: none for callers of `write_fitted` and `write_opened`. A reader that looked for `part.step` in the header reads the product's name.
