## 2026-12-18: elliptic arcs in numerical admission, and u/v splines read inside their interval

Pieces: import, topology, STEP export, SolidDraft

Change: numerical admission (`catallax_import::numerical` and `catallax_topology::numerical`) takes an elliptic arc between two distinct vertices on a plane or a circular cylinder. On a cylinder its use carries a fitted u/v curve, and the numerical STEP writer keeps both written ends of the arc. A complete ellipse still has to bound an elliptic extrusion. Direct edits keep the fitted u/v curves when they sew the edited faces. The tolerant reader now reads a file's u/v spline inside the spline's own interval, rounded inwards to binary64. See the [evidence](../evidence/app-written-rounded-top.md).

Why: a block with mitred rounds, as Catallax's exact writer writes it, neither reopened as a solid nor took direct edits. The tolerant reader refused it with `shapes.bspline-domain`, and numerical admission refused its mitres.

Migration: none for files that open today; the 822 census controls give identical responses and work. A file with elliptic arcs on planes or circular cylinders can now open as a numerical solid where it refused, and edits of such bodies can succeed where they refused with `import.numerical-unsupported-family` or `numerical.invalid-trim`.
