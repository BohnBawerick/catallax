## 2026-12-26: extruded spline walls in STEP and IGES

Pieces: shapes, step, iges, import, command line

Change: `write_step` and `write_iges` write every wall that is an extruded polynomial span, in any body: beside lines, arcs and other walls, round a hole or a hollow, in several lumps, cut along or across the sweep. Before, STEP refused `step.unsupported-geometry` and IGES `UnsupportedSurface(BSpline)`.

- step: a wall is one `B_SPLINE_SURFACE_WITH_KNOTS` of degree one along the sweep. An edge across the sweep is the part of its own polynomial between its two vertices, and an edge along it is a `LINE`. Both carry their exact place on the wall as a `PCURVE`, so `Seams::Required` passes. `max_deviation` covers the rounding of the controls, of a trimmed edge's end parameters and of the places. New refusal `step.spline-wall-unproven`: an edge of a wall is neither of these. `step.unsupported-geometry` now names the face, the step and the part of the step that made it.
- iges: a coordinate, radius or direction with no short finite decimal is rounded to 25 digits, and `IgesReport::trim_deviation` and `max_deviation` carry the bound. Before, it refused `UnrepresentableDefinition`. A trimmed cylinder or cone face may have arcs that end at any angle, and any number of arcs and straight generators. New variant `IgesError::OnFace { face, reason }` wraps `UnsupportedSurface`, `UnsupportedCurve` and `UnrepresentableDefinition` when one face is the cause.
- import: `read_iges` reads an edge's circular arc (type 100) whose placement matrix is orthonormal to 1e-18 and written in more digits than binary64 holds. A shorter one that is not exact keeps its refusal and the recorded cleanup, and other uses of a matrix still need it exact.
- shapes: `restricted_controls` gives the Bernstein controls of part of a span.

Why: gears, toothed belts and every part with a curved spline outline build as exact solids but could not be saved. See [the evidence](../evidence/spline-wall-exchange.md).

Migration: a match on `IgesError` gains the `OnFace` arm, and a match that looked for the three wrapped variants looks inside it. A caller that relied on an IGES refusal for a non-rational definition sets a zero `tolerance`, which refuses `ToleranceExceeded`. The command line writes these bodies through the exact writer, so their manifests say `exact: true` with a bound where they said `approximate`.
