# A tube wider than its ring in STEP files

- `write_step` writes the outer sheet of a torus whose tube is wider than its core circle as `DEGENERATE_TOROIDAL_SURFACE` with `.T.`. Before, it was a `TOROIDAL_SURFACE`, or `step.unsupported-geometry` where the face had no seam cut.
- The seam cut at the widest circle of a ring now also holds for this surface, and for rims that come in several arcs.

Why: the name says which of the two sheets is meant. The exact reader refuses the file without it. A part with an edge round wider than its flat could be opened and drawn, but not saved.

Migration: a reader of these files that looks for `TOROIDAL_SURFACE` alone takes the other name too. Its first four fields are the same.
