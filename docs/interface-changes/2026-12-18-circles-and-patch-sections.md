## 2026-12-18: circles meet rational patches, and probe paths cross patch sections

Pieces: 2 (shapes), 4 (intersections), 5 (Boolean engine), recipe evaluation (`catallax-features` up-to extents)

Change: `RationalPatch::span_equations_along` and `SpanEquation` are new: for each knot span, its parameter rectangle and the span surface's equation along a homogeneous rational curve. `intersect_curve_surface` answers a circle with a rational frame against a rational patch or joined face, where it refused `intersect.parametric-surface`. Boolean probe paths clear patch-section barriers, where they refused `boolean.parametric-query`, and a joined face of one chart winds through its chart's embedding projection, where it refused `boolean.spline-chart`.

Why: ROADMAP 6.9 P17 asks for the agreed spline examples: a round post up to a Bézier extrusion wall and a post up to a twisted loft side. See [the P17 evidence](../evidence/p17-extents.md).

Migration: Callers that matched these refusals for such cases now get an answer. No answer that existed before changes.
