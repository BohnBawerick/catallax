## 2027-01-02: plain splines made exact, a cancel heard while reading, broken faces left out

Pieces: catallax-import, catallax-numbers, every caller that opens STEP files

Change: `OpenedStep::prove` also makes exact a body whose spline curves and faces are lines, circles, planes, cylinders, cones, spheres or tori to within 1e-8 mm. Opening leaves out, and names, a face that is malformed or on a broken edge, and takes a value a file leaves out between commas as unset. `catallax_numbers::beside_the_allowance` is new; `uncharged_memo` is no longer stopped by a cancel.

Why: a cylinder written as a freeform face could not be edited exactly, one bad edge failed a whole file or surface body, and a fill of a value shared between requests must not fail because one of them was cancelled.

Migration: a caller of `uncharged_memo` for work that a cancel should stop calls `beside_the_allowance` instead. A caller that treats a refused body as final asks `prove`. Nothing else changes.
