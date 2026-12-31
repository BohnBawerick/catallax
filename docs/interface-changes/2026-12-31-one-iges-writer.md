## 2026-12-31: one IGES writer

Pieces: 8 (exchange), judge interface

Change: `catallax_iges::tolerant` is gone with its `Body`, `Face`, `Use`, `Path` and `Report`. `catallax_iges::write_iges` and `write_iges_styled` take a `Model` whose vertices, edges and faces have tolerances too. Such an edge needs its range (`Model::add_ranged_edge`), and each use of it on a curved face its path (`Model::add_traced_coedge`); without one the writer refuses with `iges.unrepresentable-definition`.

`IgesReport::max_deviation` and `trim_deviation` are now `Option<Rational>`: `None` where a body has a tolerance, because there is no exact definition to prove a bound against. `IgesReport::resolution` is new, the least length the file says it tells apart: the widest tolerance of the bodies, and 1e-9 mm at least. `IgesOptions::tolerance` does not hold a body with tolerances to anything.

`catallax_import::tolerant::edit::write_iges` puts the bodies of an opened file into one `Model`, calls that writer and returns its `IgesReport`. The `iges` object of a judge manifest has null for a deviation that is not proved.

Why: two writers of the same format had two readings of a seam, a pole and a cone's tip.

Migration: build a `Model`, or call `edit::write_iges` with the opened file. Read `resolution` where `tolerance_mm` was read, and unwrap the deviations of an exact body.
