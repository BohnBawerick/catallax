## 2026-12-23: hidden-line views and viewer edges of placed parts

Pieces: catallax-app (views), SolidDraft's Catallax kernel adapter
Change: `catallax_app::views` gains three functions for several placed bodies. `assembly_view(definitions, instances, direction, part_work, dec)` is the hidden-line view of parts that hide each other. `assembly_drawing(view, dec)` gives a drawing curve in assembly coordinates for each stroke. `assembly_edges(definitions, instances, dec)` gives a viewer each part's edges once, with one placement per instance. The inputs are `PartDefinition { model, body }` and `PartInstance { definition, placement: Isometry }`. An instance that names a missing definition refuses with `app.view-instance`.
Why: roadmap step 7.9. `hidden_line_view` works on one body, so parts could not hide each other.
Migration: none. `hidden_line_view` and its answers are unchanged.

### Calling it from SolidDraft

List every distinct part body once as a definition, and every placed copy as an instance that points to it. Two instances share work only when they name the same definition. Build placements from a rational quaternion (`Isometry::from(&Pose)`). An irrational rotation, such as a 30 degree `Isometry::around_axis`, works but costs several times more.

For a drawing view:

1. Call `assembly_view` once per view direction, outside any work allowance, with `part_work` set to `TARGET_BUILD_WORK` (20M) and a deadline on the decider. Each part's own view, and then each instance behind the others, gets that allowance to itself. Inside a caller's allowance everything shares the caller's, and a large assembly may come back mostly undecided.
2. Call `assembly_drawing` and project its curves on the sheet as you project one body's strokes today. Its entries match `view.strokes` one to one.
3. Style each stroke by `stroke.visibility`. Draw `Uncertain` apart from both others, never as hidden. A stroke with a `fit` is approximate.
4. `AssemblyStroke::instance`, `stroke.source` and `faces` name the instance, the edge or contour face, and the faces beside it. The ids belong to the definition's model.
5. Check `view.instances`. An instance whose `view` is an error has no strokes: tell the user that part is not drawn. Everything it may cover is `Uncertain`.

For the 3D viewer, call `assembly_edges` when a part changes, not when an instance moves. Draw `definitions[i.definition]` at `i.placement` for each entry `i` of `instances`. The edge ids are the ones the part's display mesh gives its edge polylines, so the viewer can keep those polylines and take only `kind` from here. Show `Smooth` and `Seam` edges thin or not at all, and `Unproved` ones like `Sharp`.
