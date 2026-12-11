# P21 evidence: general bend and twist with an enclosed refit error

P21 widens bend and twist ([RECIPE.md section 4.20](../RECIPE.md#420-bend-and-twist)) from planar faces with straight edges to the bodies the numerical embedding accepts, and to bodies that are already numerical. It also replaces the sampled fit check with a proof. Every refitted face and edge now carries an upper bound on its distance from the true warped geometry, over its whole range. This note holds the design, written before the code, and the measurements.

## Design

### What is bounded

A warp is a map `W` of space. A source face has a surface `S(u, v)` and a source edge has a curve `C(t)`. The warped face is `W(S(u, v))` and the warped edge is `W(C(t))`. Neither is a spline, so each is replaced by a cubic B-spline over the source's own parameters, `F(u, v)` and `G(t)`. The refit error of a face is the largest `|F(u, v) - W(S(u, v))|` over the face's fitted parameter box, and that of an edge the largest `|G(t) - W(C(t))|` over its range. These two numbers are what the build now encloses. They are parametric distances, so each also bounds the distance between the two point sets.

`W` is the recipe's map, not its binary64 copy. The axis, the direction across it, the angle and the radius enter the proof as intervals round their exact values.

### What is refitted, and what is kept

Topology, keys, face origins and every face's u/v chart carry over, as in the first build. A face keeps its trims because `F` is fitted over the source's parameters. For each use of an edge on a face the face copy is the u/v curve of the source at the edge's parameter:

- the source's retained u/v curve, unchanged, where it has one;
- the straight u/v segment between the trim's ends for a line on a plane, a ring or a seam on an analytic face, where the source's copy is that segment;
- for a circle or a spline on a plane, the curve's plane coordinates. A spline keeps its knots and weights and has its control points projected. A circle is fitted as a quintic over its angle.

The fitted parameter box of a face is the box round its trim ends and the control points of its u/v curves, cut back to the source's knot domain for a spline source.

### The fit

Fits stay cubic and interpolate, as before. A source with no interior knots (a plane, a cylinder, a cone, a sphere, a torus, an elliptic cylinder, a line, a circle) gets the first build's fit unchanged: not-a-knot interpolation at equally spaced nodes, the spans doubled from four until the fit passes. So the bodies that built before get the same splines.

A spline source adds its own knots. The warp of a piecewise polynomial is only as smooth across a knot as the source is, and a cubic that is smoother than its target there loses its fourth-order convergence. So:

- every distinct interior knot of the source inside the box is a node of the fit;
- where the source is C2 or better the fit has a single knot;
- where the source is C1 the fit has a double knot and interpolates the first derivative there as well, so it is C1 by construction;
- where a source surface is only C0 inside one face the build refuses (`deform.unsupported-face`). A logical spline face must be G1 across its knots, and a fit with a triple knot is not, so admission would split the face. A source curve that is C0 at a knot is fitted in pieces joined C0, as the embedding joins traced pieces.

Refinement doubles every span of a direction, up to the 256 spans admission can check.

### The enclosure

Take one cell of a face: a rectangle of the box between neighbouring nodes in both directions, or a quarter of one after subdivision. On it `F` is one bicubic polynomial and the source is one smooth piece. Write `T = W(S)`, and `m` for the cell's middle, `hu` and `hv` for its half widths.

1. **Taylor polynomial of the target.** Interval arithmetic on truncated power series (jets) gives enclosures `t_ij` of `T`'s normalised derivatives at `m`, for `i, j <= 3`. The same arithmetic seeded with the whole cell gives enclosures `R_40` of `d^4 T / du^4 / 24` and `R_i4` of `d^(i+4) T / du^i dv^4 / (i! 24)` over the cell.
2. **Remainder.** Taylor's theorem in `u` and then in `v` gives, for every point `(m_u + a, m_v + b)` of the cell, `T = sum_{i,j<=3} t_ij a^i b^j + r` with `|r| <= hu^4 |R_40| + sum_{i<=3} hu^i hv^4 |R_i4|`, component by component.
3. **The cubic part.** `F`'s own coefficients `f_ij` at `m` come from the same jet arithmetic applied to de Boor's recurrence. They are complete, because `F` is bicubic on the cell. The difference `sum (f_ij - t_ij) a^i b^j` is a bicubic polynomial with interval coefficients. Its range over the cell lies in the hull of its Bernstein coefficients.
4. **Bound.** The cell's bound is the norm of the three component bounds, each the largest Bernstein magnitude plus the remainder, rounded up. The face's bound is the largest over its cells.

The remainder is a fourth-order term, the size of the fit error itself. Interval overestimation multiplies it by a small factor. It does not add a term that only a much finer subdivision removes, which is what a mean-value form does at a nanometre target. A cell that fails is quartered up to two times before the fit is refined.

The jets are bivariate, to degree four in each variable, with double-precision interval coefficients rounded outward. Sines and cosines of interval arguments come from the kernel's ball arithmetic, which carries its own tail bounds. The source's jet is closed form for the analytic charts and de Boor's recurrence, with a division for rational splines, for spline carriers. An edge uses the same machinery with one variable.

A fit is accepted when its sampled error is within a quarter of rule T2's target, as before, and its proved bound is within half of it. The two bounds of an edge use then add to at most the target.

### Tolerances

The stored tolerance of an edge is a bound on the gap between the edge's 3D curve and its face copies. After the refit both are splines, so the kernel's whole-range edge prover applies to the result alone, without reference to the source. The build admits the body, proves every edge use, and stores the proved bounds. No tolerance is set from samples.

The refit bounds explain the size of what the prover finds. For a use, `|G(t) - F(c(t))| <= e_edge + e_face + L g`, where `g` is the source's own gap for that use and `L` bounds the warp's stretch. A twist has stretch `sqrt(1 + (rate x distance from the axis)^2)` at most, and a bend `max(1, u / R)`.

### The bend's domain

The first build read the bend's two domain rules (the body stays on the neutral plane's side of the axis, and spans less than a turn) off the vertices, which is exact for a polyhedron and still used for one. On a curved body the vertices do not bound the faces. There the rules are decided on interval enclosures of the source surface over cells of each face's box, quartered where an enclosure is undecided. A box that reaches the axis refuses even where the trimmed face would not.

### What refuses

- A source the numerical embedding does not take: more than one shell, a face with no boundary, a face that uses an edge twice outside a ring band.
- A spline face that is only C0 across a knot inside the face, as above.
- A face whose warped chart is not regular over its whole box, such as a cone with its apex. The atlas admission refuses it.
- A fit that needs more than 256 spans a side.

### What comes from solidcore

The order of work follows solidcore's `deform_brep`: map the vertices, refit each face over its active parameter domain so that the trims stay valid, refit each edge, certify every fit cell by cell with interval arithmetic and subdivision, fit to a fraction of the tolerance so that the two errors of an edge use add up inside it, and grow tolerances only to proved bounds. The certificate differs. solidcore encloses the error with a mean-value form and a second-order Taylor form, at a default tolerance of 0.01 mm. At rule T2's 1e-6 mm that needs cells a small fraction of a span wide. The fourth-order remainder above certifies a whole span or a quarter of one. solidcore's positive-volume check is replaced by the warp's own Jacobian: the twist's determinant is one and the bend's is `u / R`, positive on the domain the build checks. See [the attribution](../THIRD-PARTY.md#solidcore-deformation-refit).

## Results

Recorded below from the build station once the code is in place.
