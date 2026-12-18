# Curved housing: the cut of a smooth loft by a Bezier arch

ROADMAP 6.2 counts the phase-2 [curved housing](../../tools/checkpoint/phase2/curved-housing.json) among its three target edit chains. A smooth loft runs through three coaxial circles: radius 10 at z = 0, radius 14 at z = 15 (15 in the edited chain) and radius 10 at z = 30. A tool prism, a cubic Bezier arch from (-20, 34) to (20, 34) through controls (-10, 20) and (10, 20), closed above at z = 40, is extruded 40 mm across the loft and subtracted. A radius-2 fillet then rounds the cut edge. This page records the cut. The fillet is the next change.

## What main does

Main (`3c5aeec`) builds the loft and the tool for 0.51M work and refuses the cut with `intersect.unsupported-pair` after 0.52M: no rational atlas met a Bezier extrusion.

## The new edge

The loft's side is a rational atlas of 80 charts over a closed source. The arch's floor is a Bezier extrusion. They meet in one closed curve that winds once round the loft's axis, over four of the loft's spans and the extrusion's one span. The arch's lowest generator is at z = 23.5, so the top cap goes whole and the cut body has three faces: the loft's side, its bottom cap and the arch's floor, which the closed edge bounds alone.

## Change, by stage

Intersection:
- The pair of a rational atlas and a Bezier extrusion, in either order, admits the extrusion's carrier as a one-chart atlas and searches the two sources' original tensor spans. With the 288-chart cover the loft had before main's cover change, a search on the charts found the same loop but spent 673M tracing it; on the original spans the search is 0.5M.
- Each traced piece on whole spans is refined once into a parameter tube: panels of the graph parameter, each with a box of the four source parameters holding the graph there. The boxes come from a local search in outward-rounded double intervals: exclusion, Krawczyk steps with a midpoint inverse, and a slope bound that ends the search when a box is no wider than half its steepest slope times the panel. Refined pieces search boxes round their points for Taylor enclosures and root certificates, carry both sources' parameters, and keep the points they place on both sources' charts.
- A plane that holds an extrusion's generator direction meets it in generator lines at the profile's roots. The housing's top cap is such a plane.

Imprinting, classification and assembly:
- A probe leaving a pair-curve edge is cleared in its chart's parameters: the tube's space boxes, an interval-Jacobian injectivity test on the chart and a cross product of one sign round the start.
- An extrusion face cut by a pair curve probes on the pair's own source atlas, winds in the plane of the extrusion's chord and direction, and takes its witnesses at the extrusion's own parameters.
- Atlas normals, section locates, ray hits and finite-point exclusion skip charts whose control boxes, or planes through a ray, rule them out. A ray that is tangent to a patch tries another direction.
- Shell orientation starts from a planar face where a refined pair curve trims the shell.

Pieces traced without refinement, such as the native analytic windows of cylinder-torus, cone-cylinder and cone-sphere pairs, keep their existing paths.

## Measurements

Release builds on a shared build host, run-ahead threads on, two runs of each chain at the PR head. Work was the same in both runs; the times are the range.

| Chain | Cut work | Cut time | Faces |
|---|---|---|---|
| middle radius 14 | 43.2M | 3.8 to 4.0 s | 3 |
| middle radius 15 (the edit) | 46.3M | 4.8 to 5.7 s | 3 |

Of each cut, the loft and the tool take 0.51M, the same work as on main. Tube building takes about 0.5M and under 2 s for the four arcs.

## Witness

`crates/catallax-features/tests/edit_chain_curved_housing.rs` builds both cuts and checks, at eight points of each of the edge's four arcs, the distance to each source surface by its own inverse: Gauss-Newton on the surface's B-spline jets from the nearest point of a coarse grid, which shares nothing with the pair tracer. Every point lies within 1e-9 mm of both surfaces, and the samples turn once round the loft's axis.

## Existing answers

- The 822 census controls, the P1 baseline's checked exports, ran paired against main `3c5aeec` at the default 20M allowance and uncapped, 600 s per file, one kernel thread. Every file's opening and export records are identical, and so is every work counter: 2,396,368,970 opening and 358,633,136 export work at 20M, 1,537,763,874,246 and 532,094,708 uncapped, on both revisions.
- The rounded STEP probe that CI pairs (`crates/catallax-cli/examples/rounded_step.rs`) writes the same bytes for 193,870 work on both revisions.
- The workspace test suites pass. Three tests that pinned old behaviour follow it: the transfer version pins move to 5, the run-ahead cache scan lists the trace's compiled forms, and `bezier_sections` now expects the generator lines of a plane that holds the extrusion's direction instead of a refusal, checked against the exact roots of the profile.

## What is left

The fillet along the cut edge has no construction yet; the chain stops at `fillet.unsupported-topology` after the cut. The cut body itself cannot yet be measured (`measure.unsupported-surface` on the extrusion face) or written to STEP (`step.unsupported-geometry`); the chain's export is of the rounded body.
