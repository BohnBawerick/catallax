## 2026-12-26: spline walls against spline walls

Pieces: numbers, shapes, intersect, boolean, measure, features, step, application

Change: two walls extruded from polynomial spans along parallel directions are an ordinary surface pair. `intersect_surfaces` gives their crossings and touches as generators, with the contact of each. Booleans, imprints, splits, sheets and clash checks take them like any other pair. Before, they refused `intersect.unsupported-pair` unless their control hulls were apart.

How: a wall is a plane curve swept along a line, so two parallel walls meet where two plane curves meet. `plane_spans` answers that once, for the sketch reader and for the walls. Halving control hulls clears spans that are apart (Sederberg and Nishita, "Curve intersection using Bezier clipping", 1990). What is left becomes one polynomial in one curve's parameter, the determinant of the Bezout matrix (Sederberg, Anderson and Goldman, "Implicit representation of parametric curves and surfaces", 1984), and Descartes' rule isolates its roots. The matrix's cofactors give the parameter on the other curve. Two pieces of one curve are recognised by the affine change of parameter between them, and give their shared stretch.

What the pieces now answer:

- numbers: `UnitRoots` holds a polynomial's roots in the unit interval and writes roots that mirror one another with one number. `UnitRoot` gives its value and tells whether it is the only root in a bracket. `RealPoly::unit_roots` isolates roots in the unit interval alone and no longer certifies those outside it.
- shapes: `BSplineCurve::parameter_on` gives the parameter of a point known to lie on a quadratic or cubic span as a quotient of its coordinates, where no coordinate is a plain number. `BezierExtrusion` keeps the parameters of a point for the rest of a request. Hardware boxes rule out points and lines that are plainly off a spline support before anything is charged.
- intersect: `plane_spans` holds `span_meetings`, `spans_meet`, `change_of_parameter` and `halves`. A line meets a wall's section by one equation in the section's plane.
- boolean: walls of the two solids that run along one polynomial curve take one common surface before they are compared, so a shared stretch is a coincident pair. Face pairs, edges and carriers proved clear of the other solid are left out of the section graph, and each carrier is asked only about faces near the pairs that gave it. A carrier that is a solid's own edge is not asked about that solid's other faces, which it meets only at its ends. An edge between two faces that a section curve crosses while lying on both of their surfaces, such as an edge between coplanar neighbours, cuts that curve itself. A spline wall's own chart locates a point on it.
- measure: the gap between two solids built along one direction and apart in plan comes from a best-first search on their plan curves, when either has a spline wall. A sloped or rounded face is bounded by its outline in plan where the direction meets it in one place at most, and by its box otherwise. An integral along an edge does not prove again that the edge's recorded ends lie on it.
- features and step: an edge's ends take their parameters from `parameter_on`.

Refusals: `sketch.bezier-proof` is gone. Two spans that cross or touch refuse `sketch.self-intersection` or `sketch.loop-intersection`, like every other pair of curves. `intersect.bezier-wall-overlap` is two walls on one curve that no single surface can carry. `intersect.plane-spans` is a span with all its controls on one line, which a sketch turns into a line before it gets here. Walls along directions that are not parallel still refuse.

Limits:

- Two walls whose relative turn is not rational and that may cross refuse `intersect.bezier-frame`: a spline part and its copy turned by exactly 15 or 30 degrees, also in a circular pattern. A part placed by an angle is turned by a rational rotation close to it and answers.
- A pair turned together by an exact angle such as 30 or 45 degrees, or a pair in a general position in space, can use up the allowance or refuse where the same pair in its sketch plane answers.
- The gap search takes solids built along one direction and apart in plan. A gear above another, gears on tilted shafts and walls that only touch go to the general gap search, which knows no spline wall and mostly refuses.
- Two gears of 100 teeth that clash or join use up the allowance.

Migration: a match on `sketch.bezier-proof` goes. A body may lose vertices that split an edge where nothing met it: the unbounded surface of a face elsewhere passed through. Work counts fall wherever faces of two bodies are apart; a caller that pins them needs the new numbers. The lower bound of a wide gap answer can be slightly lower, because the search that tightens it may spend no more than the search before it, which is now cheaper.
