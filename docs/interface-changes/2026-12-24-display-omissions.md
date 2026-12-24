## 2026-12-24: a display says what it leaves out

Pieces: 8 and mesh display
Change: `PreviewMesh` gains `omitted`, a list of the new `PreviewOmission`: each face or edge of the body that is not drawn, with its refusal. A face whose boundary runs out and back along one trace is there with `mesh.preview-face-without-area`. The two lines on stderr that used to say so are gone. `preview_step` draws faces on kinds of surface it had no chart for, such as a surface of revolution, and faces on splines that close on themselves. `RetainedGeometry` gains `native_surface`.
Why: a caller could not tell a whole picture from one with a hole in it.
Migration: a `PreviewMesh` written out field by field needs `omitted: Vec::new()`; one made with `..Default::default()` needs nothing. Check `omitted` before using a preview as a picture of the whole body.
