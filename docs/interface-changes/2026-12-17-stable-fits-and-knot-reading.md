## 2026-12-17: stable tolerance fits and wider knot reading

Pieces: 7 (import); the trace crate

Change: `catallax_trace::ToleranceFit` gains `parameters`, the parameter each point's bound was taken at. When no control count within the limit meets the tolerance with SMLib's normal equations, `approximate_within` and `approximate_within_at` search again with a Givens-rotation solve and then at lower degrees, so the returned curve's degree can be below the one asked for. The STEP spline reader reads more loosely written knot vectors, on curves and surfaces alike.

Why: ROADMAP 6.10 item P12: a generated set fits within the stated tolerance without refusing possible geometry, and curve-fit census blockers drop ([evidence](../evidence/p12-curve-fit.md#generated-set-and-the-last-knot-data-610)).

Migration: Code that builds a `ToleranceFit` literal sets `parameters`. A caller that needs the degree it asked for checks `curve.degree()`; a fit SMLib's solve accepts is unchanged. A STEP file whose spline was refused for its knot data can now open with that body built; files that read before read the same.
