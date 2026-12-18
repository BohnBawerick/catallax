# P6 6.10: fill N-sided gaps

Roadmap item 6.10 asks for surface tools; this change adds the N-sided fill.
The agreed example list (17 Dec 2026, proposal for phase 6 examples) is F1 to
F4: a closed chain of three or more edges or path curves filled by a sheet
whose boundary is exactly those curves, with exact position-continuous Coons
patches.

## Construction

The recipe `fill` ([RECIPE section 4.25](../RECIPE.md#425-fill)) takes a
closed path of lines and arcs, or a body and one of its faces
([fill.rs](../../crates/catallax-features/src/fill.rs)):

- each line is a rational Bezier curve of degree 1, and each arc of degree 2
  whose middle control is where its end tangents meet, with weights 1, 1 and
  2 / (1 + cos t), so every control and weight is rational;
- four curves fill with one bilinearly blended Coons patch;
- any other count splits each curve at its parameter middle and fills one
  four-sided Coons patch round each corner, meeting at the mean of the split
  points;
- before blending, each curve's homogeneous controls are scaled, and one
  straight side reparametrised, so that neighbours share their corner weights.

Each patch is an exact rational patch. The tests check, with the topology's
exact row check (`RationalPatchFace::of_face`), that its four rows are its
physical edges: the boundary lines and arcs themselves, or the straight
spokes to the centre.

## Cases

Every build passes the Boolean body checker with no faults and no marks.
Work is the build's charged work on the build station
([fill.rs tests](../../crates/catallax-features/tests/fill.rs)).

| Case | Patches | Build work | Check |
| --- | --- | --- | --- |
| F1 twisted quad of four lines, one corner raised 5 | 1 bilinear | 952 | area [107.90370164415, 107.90370164416] against a 400 by 400 midpoint rule of the bilinear patch, 107.90369 |
| F1 edit: the corner raised 8 | 1 bilinear | 952 | area 118.918106 against 118.918082 |
| F2 three quarter circles of radius 10 bounding a sphere's octant | 3 | 24,672 | all six boundary half arcs are circles of radius 10 |
| F3 non-planar pentagon of lines | 5 | 6,745 | 5 patches named after their segments |
| F3 edit: a sixth side | 6 | 8,472 | 6 patches |
| F4 box 10 x 20 x 30 with its top face left out, filled and sewn back | 1 in a solid | 457 | volume exactly [6000, 6000], 237 work |

## Areas of rational patches

On main the area of a curved exact patch can come back with a wide but honest
enclosure and the `measure.accuracy-not-reached` mark: F3's five patches
enclose [173.2995, 173.3009], its six-sided edit is much wider, and F2's
degree-2 rational patches enclose [54.3, 270.4]. With the exact-patch area
panels of PR 917 the F3 patches measure to 1e-12 in 8K to 48K work each
(173.30032977814 for five sides, 192.68319342117 for six); F2's patches
stay loose, which is a measure limit outside this change.

## Status against the done-when line

6.10's surface tools include the N-sided fill: F1 to F4 build as agreed, and
the agreed edits (move one boundary vertex, change F3 to six sides) rebuild.
A tangent (G1) fill to neighbouring faces is not in the agreed list.
