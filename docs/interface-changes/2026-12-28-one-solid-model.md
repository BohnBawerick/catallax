## 2026-12-28: the model holds every solid a file or a fit gives

Pieces: 2 (shapes), 3 (topology), 1 (saved records)

Change:

- `Curve::Charted` and `Surface::Charted` hold curves and surfaces known by their parameters: parabola, hyperbola, offset curve, plain spline surface, revolved, extruded and offset surface, and the inside of a ring that crosses its axis. `CurveKind` and `SurfaceKind` have a value for each.
- `binary64::CurveForm` and `SurfaceForm` are the one binary64 form of every kind. `GeomStore::curve_form` and `surface_form` read it once and keep it.
- `Model::add_ranged_edge`, `edge_range`, `add_traced_coedge` and `trace` store which part of its curve an edge is and its copy on each face. The struct literals of `Edge` and `Coedge` are unchanged.
- `Tolerance` says how it is known: `Tolerance::proved`, `Tolerance::measured`, `Tolerance::stated` for a number that a file gives, and `basis`. `Tolerance::new` still works and says that a search found it.
- `Model::check` has two more faults, `topology.missing-range` and `topology.missing-trace`, for an edge with a tolerance on a face that is not flat.
- `Model::check_tolerances` says whether the tolerances hold what they speak of and leave a body a solid, and which faces it could not read (`ToleranceCheck`). It draws lines through every face, which have to enter and leave the solid in turn, and gives `topology.end-apart`, `copy-apart`, `corner-apart`, `zones-touch`, `faces-cross`, `no-inside`, `inside-out` and `out-of-turn`. `Lines` with the trait `Skin` is that search for faces of any kind, and `shell_places` says which shells lie inside which. `shell_measures` gives volume and area from the faces, and `measured_edge_gap` the largest gap found at an edge.
- `RevolvedSurface::over` keeps the part of its curve that is turned, and `part` gives it. `SurfaceForm::Revolved` has it as a third field, and `SurfaceForm::half` finds it for a closed curve that is its own mirror image across the axis.
- `follow_loop` draws the edges of a loop in the parameters of a face, and `widest_gap` finds how far two of them are apart.
- `SurfaceForm::poles` says where a surface is one point, as `Pole`: the value of the parameter and how far about it that holds. `next_pole` and `SurfaceForm::at_pole` ask for one near a place.
- `TolerantImport::filled` gives a body of a file as the model. `OpenedStep` fills every body while the file opens and keeps it, and the edits and the weight read it from there. `Filled` names each face and each edge by its place in the file. The error of a fitted surface is the tolerance of its face. A curve or surface of several pieces is stored as one fitted spline.
- Reading an entity of a file is charged once, by the time it takes: one unit and another for every four parameters, and more only for a very long text. It was one unit for each character and one for each look at the clock.
- The tag of a trace is saved with it.
- `Model::record_check` and `passed_checks` keep which checks a body has passed.
- The saved format is version 8. As before, only the present one is read.

Why: the model could not hold an opened file or a fitted part. An edge had no place for its copy on a face, a tolerance did not say if it was a bound or a sample, and five of the surface kinds of STEP were missing. Each source of parts therefore kept a solid type of its own, with its own checks, drawing, weight and saving.

Migration: a builder that stores a tolerance on an edge stores its range, and a trace on each face that is not flat. A match on `Curve` or `Surface` inside `catallax-shapes` needs an arm for `Charted`; other crates have a default arm already, because both enums are non-exhaustive. A body saved by an earlier version is built again from its recipe or its file. The owner decided on 28 December 2026 that no earlier version is kept readable.
