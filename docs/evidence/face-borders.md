# Borders of a face in its display mesh

How `mesh_body` triangulates a face between the polylines of its edges when those lines run close to each other, straight along the chart, or past a pole. The code is `crates/catallax-mesh/src/trims.rs`, with the triangulation in `triangulate.rs` and the edges in `edges.rs`.

## Causes

- **The border was the triangulation's outer hull.** The inner ring of a ball bearing with a bore of 50 was refused with "boundary polylines cross", and no lines crossed. The land beside its groove is a cylinder between two circles, which are straight lines in the chart. With hundreds of points on one line for a hull, spade 2.15.1 left two edges that lie on each other. Its walk along the hull then stops, and an empty answer was read as a crossing. The last digits of one height decide it: 13 of 51 rings that differ only there were refused.
- **A curved face could not ask for a finer edge.** Its triangulation takes the shared polylines as they are. Where two of them cross, or a face is thinner than a chord's distance from the surface, points inside the face cannot help. With an angle limit each new point made the facet beside the chord thinner, until it had no area.
- **Two edges could be one chord.** A line and a shallow arc with the same ends are both sampled as the line between them, and no face is left between the two.
- **The chart ends at a pole and the face does not.** Longitudes crowd together there. A border that passes nearer to a pole than its samples are apart crosses many of them in one chord.
- **A turn could lose its columns, and a long hole had too many rows.** A hole far smaller than the accuracy kept two columns, which lay its front on its back. Rows as far apart as columns all along put 500,000 facets on a hole 0.1 across.

## Method

- **A frame.** The points of a trimmed face go into a triangulation of four corners well outside them, from far apart to neighbours. The border is never the hull, and exact predicates decide each insertion. A facet at a corner of the frame belongs to no face, and a region that reaches one is open and refused.
- **Settled borders.** Samples are rounded points, and projecting them into the chart scatters a parameter the edge keeps. Values within that rounding are given one value. The distance from the surface is measured where each sample is placed.
- **One chord, one edge.** Chords that two edges share are split once before any face is built.
- **Splitting on request.** A face names the shared chords it needs split: those that cross, and those whose sagitta alone would take half of the angle limit at the next point. A face that cannot be built and names none has every chord split that another sample of its border may lie behind. The edge is sampled again at its own middle, for both faces, and only faces at that edge are built again.
- **The right side.** On a ball or a tube a border turned inside out bounds a whole face too. Each loop there needs one chord that has no sample in its reach and whose ends lie in no other's reach.
- **Poles.** The row of a pole is joined up and closes the face. A ball's chart is turned until its poles lie further from the border than the samples of the border are apart, or as far as one of thirteen directions allows.
- **Distance from the border.** With an angle limit no grid point lies in the diametral disk of a border chord, nor within a quarter of its length from its ends. This is Ruppert's rule for encroached segments (1995).
- **Rows and columns of a cut cylinder.** A turn has at least eight columns. Rows are as far apart as columns at the heights of the border, and further with the distance from it, since every facet between two rulings is flat.

## Why it ends

Moving every chord straight onto its curve changes nothing of how the border nests while no chord meets another and no other sample lies within a chord's own deviation. Two edges of a valid face keep a distance away from their common ends. A split halves a chord and leaves a quarter of its deviation, so the deviation falls below that distance after finitely many splits. Beside a common end where the edges part at an angle, their distance shrinks with the chord's length and the deviation with its square.

A facet beside a chord turns by about the chord's sagitta over the facet's height, plus the turn of the surface over the facet. Grid points keep a height in proportion to the chord, and later points are placed only where the first part is at most half of the limit. Small facets then pass, so the points keep a least distance and are finite in number.

## What it does not cover

- Two edges that leave a common end with one tangent. The face can still be refused there by the vertex or work limit.
- The work a face takes. The argument shows that splitting ends, not that every face fits the allowance.
- Two faces on opposite sides of a wall thinner than the accuracy. Each lies within the accuracy of its own surface, so their meshes can cross each other. Splitting looks at one face at a time.
- The rounding of the coordinates.

The paper is cited from knowledge and was not reread.

## Proof

Before is main without this change. All runs keep the allowance of 20 million.

| | Before | Now |
| --- | ---: | ---: |
| Rings that differ in the last digits, refused | 13 of 51 | 0 |
| Bearing rings of 4 bores at 363 accuracies each and the app's angle limit, refused | 34 of 2,904 | 0 |
| Faces with near borders, displays refused | 53 of 810 | 0 |
| Slivers, slots, holes past a pole and tiny holes, displays refused | 464 of 1,008 | 0 |
| Public STEP files, displays refused | 8 of 8,754 | the same 8 |

The 810 are 81 bodies at five chord targets, with and without an angle limit: rings between two circles, two splines, holes from 0.01 to 3 mm by a round edge, holes by a cylinder's rim and by each other, narrow walls, and rings on a cylinder and a ball, with gaps of 0.3 to 0.0001 mm.

The 1,008 are 144 bodies at seven settings from 1 to 0.01 mm and up to 5 degrees: slivers and crescents between arcs of 8 to 20,000 mm, as prisms, as holes and as slots in a bar and a ball, flats on a shaft, and holes of radius 0.001 to 20 mm in a bar and a ball at 0.5 to 0.0005 mm from a pole or a rim. Nine cones cut 0.5 to 0.005 mm from the tip draw as well. Every volume was compared with an independent one, except for a wide slot in a ball, which had none, and the smallest cone tips, whose volumes agree with each other. An earlier state of this change drew one of the 1,008 wrong, a ball with only its slot left, and this comparison found it.

`crates/catallax-app/tests/near_boundaries.rs` keeps the ring and members of each kind.

The public files are 2,848 files of FreeCAD-library, with 1,459 bodies that open as exact solids. The eight are three bodies that run out of work, and none was refused for crossing lines before. Triangles go from 7,439,734 to 7,461,876 (0.3%) and work rises by 0.2%. The previews of the same bodies take 0.4% less work in total; 19 of 8,754 take more, at most 5%. Of the 27 displays that changed their count, seven take 2 to 17% more and eight 2 to 29% fewer. The seven belong to four bodies with a torus band between two circles. Its border samples lay within 4e-15 of one height, so the row-by-row route for such bands, which asks for equal heights, passed them on to the free grid. Settled borders meet that condition, and the route keeps a column at every border sample.
