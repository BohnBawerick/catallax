## 2026-12-30: the nearest place of a surface from one beside it

Pieces: 2 (shapes), 3 (topology)

Change: `binary64::SurfaceForm::nearest_by` steps from a given place to the nearest one about it, and `Strand::slopes` gives a point with its first derivative alone. The copy of an edge on a face that `follow_loop` makes is a spline of the fifth degree where it was a cubic.

Why: `SurfaceForm::nearest` proves that no other place is nearer, which costs a thousand times more on an offset surface. Opening a file asked it for places that the edge's own copy already said.

Migration: none. A caller that knows a place near the answer, and can tell a wrong one, may ask `nearest_by` first.
