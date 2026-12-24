# Holes in bodies with stored tolerances

Measured on 24 December 2026 for [roadmap 7.15](../../ROADMAP.md). A release build ran on an Oracle E5 station. OpenCASCADE 8.0.1.1 read every result from its STEP file and made the same cut itself.

## Method

The hole's tool is a drill in binary64: bands of cylinders and cones about one axis, placed where the recipe puts it and never moved. The [Boolean of bodies with stored tolerances](../../crates/catallax-import/src/tolerant/edit/boolean.rs) subtracts it. The result is written as STEP and opened from those bytes. The Boolean follows OpenCASCADE's outline: corners, edges and faces within their tolerances first share one entity, then faces are cut and sorted.

Drill placements that touch something need these rules:

| Rule | Why |
| --- | --- |
| Curves that touch are within the tolerance over a stretch, and the whole stretch is one contact. | A rim tangent to an edge otherwise gets several corners a hair apart. |
| The clearest crossings are placed first. | A bore's seam can pass through the point where its wall grazes an edge. |
| Where an edge already runs along a shared curve, the edge's piece is the shared one. | A drill centred on an edge has its seam in the side face. |
| An edge that touches a face from one side is a point of both. | A countersink's rim touches a round face at two points. |
| Nothing past a cone's apex is on a face. | A cone's equation has a second half there. |
| A part of a face is judged away from where the solids touch. | A point on a shared line says nothing of the rest. |
| Touching curves are told apart where they have parted by more than a fit may be off. | Closer in, rounding decides their order. |

An edge's gap from a plane, cylinder, cone, sphere or torus is a bound over its whole length. The surface's equation along a Bezier piece of the edge is a polynomial that is no larger than its largest coefficient (Sederberg and Meyers, 1988). Against a spline patch or a turned curve the gap is sampled, four times in every smooth piece, and is no proved bound.

## Results

The parts are 88 public STEP files that open with a numerical body and two test blocks. The plain set drills up to eight flat faces of each part, tilted ones included. The hard set puts drills over edges, on corners, tangent to edges and older bores, level with faces, and into curved faces.

| Set | Holes | Built | Volume within 1 part in 10,000 | Called invalid by OpenCASCADE |
| --- | ---: | ---: | ---: | ---: |
| Plain | 3,570 | 3,554 | 3,554 | 0 |
| Hard | 6,563 | 6,520 | 6,509 | 79 |

Every part takes a through hole, a slanted hole, a blind hole, a drill point, a counterbore and a countersink. Every result is marked tolerant and states its tolerance. The costliest hole used 8.6M work units, and writing and opening it 3.8M. The median hole took 0.06 s.

@@OFF@@

Of the 43 hard holes that refuse, 13 leave nothing of the body. OpenCASCADE built the other cases it was asked to cut.

## What still refuses or is disputed

- **A spline patch that closes on itself.** On two parts a hole through such a patch does not always close (19 hard and 5 plain cases).
- **Curves with a sharp bend beside a cone's apex.** The curve of a drill point or countersink with a round face cannot always be followed (10 hard and 11 plain cases).
- **Rims that touch at a point.** OpenCASCADE calls 79 results invalid where two boundaries of a face touch. Their volumes agree to 7 parts in 100 million. One such file is valid when its coordinates are rounded to 12 digits.

## Holes after a numerical fillet

These used a separate construction for one plain through hole, square to flat faces. It is removed, and the results changed in three ways.

- **Better:** blind holes, drill points, heads, leaning holes and holes over an edge or through a fitted face now build. A bore beside a curvature corner no longer spends 45M units on a certificate.
- **Neutral:** the wall is one face where it was four, and the result is a tolerant body where it was a numerical one.
- **Worse:** certificates of whole edges from the fillet are not carried on, and a bend or twist cannot follow the hole. A bend or twist reads only a numerical body, so it has to come first.
