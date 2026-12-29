## 2026-12-29: IGES hollows, cylinder outlines and IGES within a tolerance

Pieces: STEP and IGES exchange (`catallax_import`, `catallax_iges`)

Change: `read_iges` reads a manifold solid with hollows. The exact IGES writer writes a cylinder or cone face with any outline, so faces it refused are now written. The tolerant IGES writer states the widest gap it measures in the body as the file's resolution. New: `catallax_import::iges_solids_as_step` gives an IGES file's solids as STEP text, which `open_step` opens within a tolerance.

Why: a solid with a hollow was refused, a split cylinder face was refused, and a body within a tolerance came back from its own IGES only if it happened to be exact.

Migration: a caller that opens IGES files may open the text from `iges_solids_as_step` with `open_step` where the strict reading refuses. The bytes of exact IGES files with cylinder or cone faces change.
