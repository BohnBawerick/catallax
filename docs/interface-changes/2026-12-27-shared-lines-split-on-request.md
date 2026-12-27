## 2026-12-27: shared border lines are split where a face needs it

Pieces: display meshing and its callers
Change: `mesh_body`, `display_mesh_body` and `plan_face_levels` keep their signatures. Where the border lines of a face come nearer to each other than the display accuracy, run along one and the same chord, or leave no room for the angle limit, the shared edges are sampled more finely there, for both faces at the edge. `mesh.precision-or-budget` remains for a face that reaches the vertex limit or the rounding of its coordinates first.
Why: a display accuracy is a wish. The inner ring of a ball bearing with a bore of 50 could not be drawn, and so not saved.
Migration: none. An edge can have more points than before. A square of the lattice of a trimmed curved face can be cut along its other diagonal, a ball whose border passes close to a pole gets another grid, and a cylinder cut by a curved surface gets fewer rows away from its border. The accuracy and the angle asked for still hold.
