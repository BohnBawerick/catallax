## 2026-12-31: an opened body is a body of the model

Pieces: 8 (STEP import), callers that open a STEP file

Change: gone from `catallax_import::tolerant` are the modules `admission` and `healing`, `TolerantFile`, `TolerantBody` with its shells, faces, loops, uses, edges and vertices, `ToleranceEntity`, `ToleranceChange` and `read_step`, and from `opened` `BodyView`, `OpenedStep::body` and `OpenedStep::tolerant_admission`. `OpenedStep::parsed_source` always has the file and gives no `Option`.

What takes their place:

| Before | Now |
| --- | --- |
| `BodyView::Certified { model, body }` | `OpenedStep::exact(index)` |
| `BodyView::Numerical`, `BodyView::Tolerant`, `TolerantImport::filled` | `OpenedStep::solid(index, dec)`, and `OpenedStep::followed(index, dec)` with the copies of the edges on their faces |
| No view of a body | `BodyOutcome::is_loose()` |
| The `TolerantFile` of `OpenedStep::source` | `DeclaredFile`: the hash, the length unit and the bodies the file declares |
| `admission::NativeStage` | `tolerant::Stage` |
| `healing::HealingChange` | `tolerant::Change` from `BodyOutcome::changes` |
| The tolerances of a body's corners and edges | those of the model's vertices and edges |
| The history of a tolerance | gone; `BodyOutcome::changes` says how far each repair went |

Why: a file's body was kept two and three times over, each time in another type with its own reading of the same faces. Now it is read, written to the model and dropped.

An edge of a face's side that is one point is a corner and no edge, so a cone's tip or a ball's pole counts no edge.

A saved part opens as before. Its record lists only the names of the bodies now, and the longer lists of an older record are passed over. A `tolerant::ToleranceRecord` built in code has no `vertices`, `edges` or `changes` any more.
