## 2027-01-01: OpenCASCADE IGES trimmed faces read directly

Pieces: 8 (exchange)

Change: `read_iges`, `apply_source` and the other IGES readers accept OpenCASCADE-style IGES files directly: bounded and unbounded planes (108), surfaces of revolution (120) recognised as a cylinder, cone, sphere, ring or plane where they are one and as a turned spline face where they are not, tabulated cylinders (122), and their trims in 144/142. Loose faces are sewn within the resolution the file states; moved faces are reported in the accuracy record as for STEP. Inch and metre files keep their written size.

Why: OpenCASCADE writes trimmed faces as loose 144 faces on analytic and spline supports; callers previously had to rewrite or prepare the text before reading.

Migration: callers need no preparation: pass the original file bytes to the reader or import entry point. Check the returned accuracy record where a sewn or fitted face is toleranced, as already done for STEP.
