## 2026-12-27: shared border lines are split where a face needs it

Pieces: display meshing and its callers
Change: `mesh_body`, `display_mesh_body` and `plan_face_levels` keep their signatures. A face whose border lines come nearer to each other than the display accuracy, or that has no room beside a coarse one for the angle limit, no longer ends in `mesh.precision-or-budget`. Its shared edges are sampled more finely there, for both faces at the edge.
Why: a display accuracy is a wish. The inner ring of a ball bearing with a bore of 50 could not be drawn, and so not saved.
Migration: none. An edge can have more points than before, and a square of the lattice of a trimmed curved face can be cut along its other diagonal. The accuracy and the angle asked for still hold.
