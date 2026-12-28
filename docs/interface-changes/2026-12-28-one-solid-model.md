## 2026-12-28: the model holds every solid a file or a fit gives

Pieces: 2 (shapes), 3 (topology), 1 (saved records)

Change:

- `Curve::Charted` and `Surface::Charted` hold curves and surfaces known by their parameters: parabola, hyperbola, offset curve, plain spline surface, revolved, extruded and offset surface, and the inside of a ring that crosses its axis. `CurveKind` and `SurfaceKind` have a value for each.
- `binary64::CurveForm` and `SurfaceForm` are the one binary64 form of every kind. `GeomStore::curve_form` and `surface_form` read it once and keep it.
- `Model::add_ranged_edge`, `edge_range`, `add_traced_coedge` and `trace` store which part of its curve an edge is and its copy on each face. The struct literals of `Edge` and `Coedge` are unchanged.
- `Tolerance` says how it is known: `Tolerance::proved`, `Tolerance::measured`, `Tolerance::stated` for a number that a file gives, and `basis`. `Tolerance::new` still works and says that a search found it.
- `Model::check` has two more faults, `topology.missing-range` and `topology.missing-trace`, for an edge with a tolerance on a face that is not flat.
- `Model::check_tolerances` says whether the tolerances hold what they speak of and leave a body a solid, and which faces it could not read (`ToleranceCheck`). `shell_measures` gives volume and area from the faces, and `measured_edge_gap` the largest gap found at an edge.
- `follow_loop` draws the edges of a loop in the parameters of a face, and `widest_gap` finds how far two of them are apart.
- `TolerantImport::filled` gives a body of a file as the model.
- The tag of a trace is saved with it.
- `Model::record_check` and `passed_checks` keep which checks a body has passed.
- The saved format is version 8. As before, only the present one is read.

Why: the model could not hold an opened file or a fitted part. An edge had no place for its copy on a face, a tolerance did not say if it was a bound or a sample, and five of the surface kinds of STEP were missing. Each source of parts therefore kept a solid type of its own, with its own checks, drawing, weight and saving.

Migration: a builder that stores a tolerance on an edge stores its range, and a trace on each face that is not flat. A match on `Curve` or `Surface` inside `catallax-shapes` needs an arm for `Charted`; other crates have a default arm already, because both enums are non-exhaustive. A body saved by an earlier version is built again from its recipe or its file. The owner decided on 28 December 2026 that no earlier version is kept readable.
