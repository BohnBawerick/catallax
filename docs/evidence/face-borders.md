# Borders of a face in its display mesh

How `mesh_body` triangulates a face between the polylines of its edges when those lines run close to each other, or straight along the chart. The code is `crates/catallax-mesh/src/trims.rs`, with the triangulation in `triangulate.rs` and the edges in `edges.rs`.

## Causes

- **The border was the triangulation's outer hull.** The inner ring of a ball bearing with a bore of 50 was refused with "boundary polylines cross", and no lines crossed. The land beside its groove is a cylinder between two circles, which are straight lines in the chart. With hundreds of points on one line for a hull, spade 2.15.1 left two edges that lie on each other. Its walk along the hull then stops, and an empty answer was read as a crossing. The last digits of one height decide it: 13 of 51 rings that differ only there were refused.
- **A curved face could not ask for a finer edge.** Its triangulation takes the shared polylines as they are. Where two of them cross, or a face is thinner than a chord's distance from the surface, points inside the face cannot help. With an angle limit each new point made the facet beside the chord thinner, until it had no area. Flat faces had a rule of their own for crossing chords, and none for a small hole that lies between a chord and its arc.

## Method

- **A frame.** The points of a trimmed face go into a triangulation of four corners well outside them, from far apart to neighbours. The border is never the hull, and exact predicates decide each insertion.
- **Settled borders.** Samples are rounded points, and projecting them into the chart scatters a parameter the edge keeps. Values within that rounding are given one value. The distance from the surface is measured where each sample is placed.
- **Splitting on request.** Any face names the shared chords it needs split: those that cross, those that another sample may lie behind, and those whose sagitta alone would take half of the angle limit at the next point. The edge is sampled again at its own middle, for both faces, and only faces at that edge are built again.
- **Distance from the border.** With an angle limit no grid point lies in the diametral disk of a border chord, nor within a quarter of its length from its ends. This is Ruppert's rule for encroached segments (1995). It had been applied to convex sphere corners only.

## Why it ends

Moving every chord straight onto its curve changes nothing of how the border nests while no chord meets another and no other sample lies within a chord's own deviation. Two edges of a valid face keep a distance away from their common ends. A split halves a chord and leaves a quarter of its deviation, so the deviation falls below that distance after finitely many splits.

A facet beside a chord turns by about the chord's sagitta over the facet's height, plus the turn of the surface over the facet. Grid points keep a height in proportion to the chord, and later points are placed only where the first part is at most half of the limit. Small facets then pass, so the points keep a least distance and are finite in number.

This holds down to the rounding of the coordinates. It says nothing of two edges that touch at a common end with one tangent. There the corner facet can stay beyond an angle limit at any size, and the face is refused by the vertex or work limit as before. The paper is cited from knowledge and was not reread.

## Proof

Before is main at `b053f9b2`. All runs keep the allowance of 20 million.

| | Before | Now |
| --- | ---: | ---: |
| Rings that differ in the last digits, refused | 13 of 51 | 0 |
| Bearing rings of 4 bores at 363 accuracies each and the app's angle limit, refused | 34 of 2,904 | 0 |
| Faces with near borders, refused | 53 of 810 | 0 |
| Public STEP files, displays refused | 8 of 8,754 | the same 8 |

The 810 are 81 bodies at five chord targets, with and without an angle limit: rings between two circles, two splines, holes from 0.01 to 3 mm by a round edge, holes by a cylinder's rim and by each other, narrow walls, and rings on a cylinder and a ball, with gaps of 0.3 to 0.0001 mm. Each mesh was checked for flat facets that face inward, and for volume where the exact volume was to be had. `crates/catallax-app/tests/near_boundaries.rs` keeps the ring and six of the others, each with an independent volume.

The public files are 2,848 files of FreeCAD-library, with 1,459 bodies that open as exact solids. The eight are three bodies that run out of work, and none was refused for crossing lines before.

Triangles over these files go from 7,439,734 to 7,468,094, and work rises by 0.4%. Twelve displays changed their count. Seven of them are at 0.01 or 0.1 mm without an angle limit, on four bodies that hold two torus bands between circles. Their border samples lay within 4e-15 of one height, so the row-by-row route for such bands, which asks for equal heights, passed them on to the free grid. Settled borders meet that condition. The route keeps a column at every border sample, 256 where the free grid had 128, and the band's largest deviation goes from 0.0046 to 0.0030 mm on one and stays at 0.0047 mm on the other. That is 2 to 29% more triangles on those bodies. The other five changed by at most 0.2%, all with an angle limit, where grid points now keep clear of the border.
