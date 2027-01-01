## 2027-01-01: views of bodies that are not exact

Pieces: catallax-app (views), SolidDraft's Catallax kernel adapter

Change: `catallax_app::views::hidden_line_view` of a solid that has stored tolerances, or faces known by their parameters alone, is taken from the body's display mesh. Contours and edges come out as visible and hidden strokes on the edge's own circle, on lines, or on splines of degree one; none is uncertain. The answer carries a new mark, `VIEW_SAMPLED_MARK` (`app.view-sampled`), with the distance the mesh and the body may be apart as its bound. A face the mesh leaves out is listed in `unsupported`. Exact solids are drawn as before. `assembly_view` samples every instance when one of its parts is not exact, and each instance is hidden by all of them; each has a view of its own.

The outline has no gaps: it is the boundary of what faces the viewer, by the surfaces' own normals, both inside faces and along their edges. An edge or a seam that lies on the outline comes out with `smooth` and `seam` false. A tangent edge away from the outline is still a stroke of its own with `smooth` true, to be drawn thin or left out as the application chooses.

Why: no contour generator is traced on a face known by its parameters, so every piece such a face might cover was uncertain and drawings showed no outline.

Migration: none for callers that draw every stroke by `stroke_drawing`. A caller that lists marks has one more code.
