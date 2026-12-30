# Catallax recipe language

Version 6 specification, format `catallax-recipe/6`. The reader accepts versions 3 through 6 explicitly. Version 6 adds blind extrusion from a face, the evaluated-face B-rep paths described in sections 4.1.2 and 4.1.2a, and the `screw` sweep orientation of section 4.11. Version 5 adds optional face-origin filters, explicit variable-radius fillet laws, curvature-continuous fillets (section 4.5.3), bend and twist (section 4.20), and mesh Booleans and decimation (sections 4.21 and 4.22), and retains version 4 operation meanings. One-sided through-all and bounded face/next extrusions have data-model and evaluator support; other additions below remain implementation contracts where noted.

A recipe is the feature tree, the master model of a part. The B-rep kernel and the field kernel both build the part from it. This document gives each operation its parameters, one mathematical definition both kernels can be checked against, the names of the faces it makes, and the inputs that are impossible. It defines how names survive upstream edits, how a lost name fails, the file format, and how SolidDraft's present references map onto Catallax names.

The crate `catallax-recipe` holds the data model: the types, their canonical JSON text and the checks that need no geometry. Both evaluators build stock solids, sketches, signed extrusions, revolutions, through-all cuts, named holes and booleans. Exact elementary fillets construct cylinder and torus strips in B-rep and independent fillet regions in the field. Bounded face/next extrusions currently reduce planar target boundaries to an exact projected arrangement, including trimmed hits, reference disambiguation and interior curtains; a single stock sphere, cylinder or cone also supports a uniformly separated curved cap over one rectangular sketch. Other non-planar target limits remain an implementation gap. The field's certified queries are described in [FIELD.md](FIELD.md). Section 7.14 lists inherited feature geometry gaps. Neither evaluator covers the whole language.

The exchange contract in [JUDGE-INTERFACE.md](JUDGE-INTERFACE.md) is unchanged. Its question format stays the way the independent tester talks to the B-rep half. The recipe language sits beside it and does not replace it.

Where a definition is open, section 7 says so and lists the options. Every design choice in this document comes with its reason and one alternative with that alternative's cost.

## 1. The model

### 1.1 Steps and values

A recipe is a list of steps. Each step has an id and runs one operation. An operation reads the values of earlier steps by their ids and makes one new value. It never changes a value it reads.

A value is one of four kinds:

| Kind | Made by | Read by |
|---|---|---|
| profile | `sketch` | `extrude`, `extrude_on_face`, `extrude_through`, `extrude_to`, `extrude_next`, `revolve`, `sweep`, `loft` |
| path | `path` | `sweep` |
| body | solid operations below | the operations that act on solids |
| scan | `scan_import` | application reconstruction and deviation queries; no solid operation |

The recipe names one step as its `result`, which must make a body. Version 4 also permits a scan reference value, described in section 4.19.1; it is never a body or the recipe result.

- **Operations make new values and never edit their inputs.** The reason is that one definition per operation then reads as a function from inputs to output, and any step can be rebuilt or compared on its own. SolidDraft's kernel slot works the same way. The alternative is features that edit "the part" in place, such as an extrude that merges into whatever came before. Recipes get shorter, but every such feature hides a boolean whose naming must also be defined.
- **A step reads only earlier steps.** The recipe is then a sequence a rebuild walks once, with no cycles to detect. The alternative is a graph whose order the reader works out. Steps could then be listed in any order, at the cost of a cycle check and a second order to keep stable.

An incremental B-rep build reuses the checkpoints for the unchanged leading steps. It evaluates from the first changed step onwards. A format or numeric policy change prevents reuse, and the build still verifies every import source.

### 1.2 Ids

Step ids, and element ids inside a step (sketch segments, path segments, hole placements), use the grammar of the exchange contract's step names: 1 to 64 characters from `a-z 0-9 _ -`.

- **Faces are named through ids that the user's edits leave alone.** Changing a parameter never changes an id. Inserting or deleting another step or segment never changes one either. The alternative is positional indices, such as "segment 3 of loop 0". Those need no ids in the file, but inserting one segment renames the side face of every segment after it.

### 1.3 Numbers, units and placements

- Lengths are millimetres. Angles are degrees.
- Every input number is a JSON string in the exact rational grammar of piece 1, the grammar of the exchange contract (ND2): a decimal with an optional exponent, such as `"1.1"` or `"-2.5e-3"`, or a fraction, such as `"1/3"`. A JSON number where a geometric value belongs is an error. Counts and indices, which are not geometry, are JSON integers. Section 2.1 also admits a solved algebraic construction in a sketch coordinate or radius. Its coefficients use this same rational grammar; it does not add a rounded numeric spelling.
- A placement is a pose as in the exchange contract (ND1): a quaternion `[w, x, y, z]` of exact numbers, not all zero and of any length, then a translation. A sketch plane is the image of the local plane `z = 0`, with sketch coordinates `(u, v)` along local `x` and `y`. Its normal is local `+z`. That normal is a unit vector with rational coordinates, because a rational quaternion gives a rational orthogonal matrix.
- A direction, such as an extrude direction or a hole axis, is a vector of any non-zero length.

Choices:

- **Exact rationals, as in the exchange contract.** Both kernels then read the same number, and no value passes through a double. The alternative is JSON numbers. They are shorter, but every reader rounds `0.1` to a different binary value before the kernel sees it.
- **Angles in rational degrees.** A rational number of degrees is a rational multiple of pi, so its sine and cosine are algebraic numbers and the B-rep can hold them exactly. Their degree can be high: `cos 1°` has degree 48. The alternative is giving each angle as a rational point on the unit circle, such as `(3/5, 4/5)`. Every value then stays rational, but no user can type "30 degrees". Walls and turns use both: the user types degrees, and the kernel picks the rational point where no circle has to close ([section 1.3.2](#132-wall-slopes)).
- **Poses by quaternion, not by origin, normal and x-direction.** A quaternion gives an orthonormal frame by construction, and every rational rotation matrix comes from an integer quaternion. The alternative is three vectors, as SolidDraft's slot uses. Users read those easily, but rational vectors are rarely exactly unit length and orthogonal, so the frame needs a tolerance check.

### 1.3.1 Algebraic evaluation of rational inputs

The 2026-10-22 architecture decision changes evaluated geometry, not the rational number input grammar. A turn by a rational number of degrees is converted to exact sine/cosine values, algebraic or rational by the rule of [section 1.3.2](#132-wall-slopes). Normalising a direction or computing an arc radius may also introduce algebraic values. Both evaluators keep these expressions exactly in the shared shape definitions; they must not reject a legal input merely because the result is not rational. An arc centred at the origin through `(1,1)` has radius `sqrt(2)` without requiring a new number syntax.

An oblique circular extrusion reduces to an elliptic-cylinder support with the original cap planes and finite sweep domain. A supported meridional revolve reduces to analytic supports with exact angular trims. The recipe and segment origins remain the definition of the operation after reduction. Unsupported trimmed revolution carriers remain implementation gaps, not additional impossible inputs. Generic derived-surface storage for future profiles follows the architecture decision when its full proof/query path is supplied.

The definitions in this document do not enlarge `Real` to arbitrary real-valued functions. Algebraic sketch solutions, rational-degree rotations, rational spline charts and algebraic offset/contact equations can use the shared algebraic foundation. A helix or the rotation-minimising frame of a general spline needs certified function and differential-equation definitions beyond `Real`. Their exact definitions remain required even while their implementation is deferred.

### 1.3.2 Wall slopes

Within one recipe, one asked angle has one construction, whoever asks for it: a tapered extrusion, a draft, a drill tip, a countersink, a revolve or a circular pattern. So a wedge turned by 20 degrees lies flush against a wall sloped by 20 degrees. The construction is read from the recipe alone, before anything is built.

- **Simple angles are exact.** Multiples of 15 and 22.5 degrees have a tangent that is rational or a single square root. A hole's cone counts half its full angle.
- **Angles that close a circle are exact.** Twenty copies at 18 degrees come back to the start, so 18 degrees is exact in that recipe, for its walls too. The same holds wherever a whole number of one angle puts two faces of the recipe parallel or square to each other. A turn by `1/n` of a circle has a low degree for the counts people use.
- **Angles that add up do so exactly.** Where the recipe's own steps make one angle the sum or difference of others and a multiple of 90 degrees, it is built as that sum: 20 as 13 and 7, or 80 as 90 less 10.
- **Every other angle is built at a rational turn.** Let `t` be the simplest rational number from the tangent of half the angle up to one part in `2^56` above it. The sine is `2t / (1 + t²)` and the cosine `(1 - t²) / (1 + t²)`, both rational. The built angle is at least the asked one and above it by less than one part in `2^55`. It stays short of a quarter turn when the asked angle does.

A face at radius 1 m turned by any one such angle moves by less than `2·10^-13` mm, and copy `k` of a pattern by `k` times the difference of one step. Opposite angles give opposite turns. An angle built as a sum differs by the sum of its parts' differences, so it can lie on either side of the asked one.

`catallax_features::AnglePlan` holds the construction, and `AnglePlan::built` lists every angle that is not built as asked, with bounds on the difference. The verification manifest carries the list as `built_angles`.

The ties are found by following how far the faces of each body can lean: a wall adds its angle, a revolve turns its end, and copy `k` of a pattern adds `k` angles. A recipe with more than 16,384 different leans builds every angle exactly instead, which needs no ties. Two angles typed a hair apart are two angles.

Every derived carrier must retain its inputs, branch selectors, parameter domains and orientation. Analytic reduction must preserve names and trims. It is complete only with certified charts, predicates, intersections, integration and export, as required by [ARCHITECTURE.md](ARCHITECTURE.md#geometry-by-definition). Missing carriers or proofs are implementation gaps, never impossible geometry.

The [tolerance and proof rules](ARCHITECTURE.md#tolerance-and-proof) apply to each definition below. Exact, bounded and numerical results must report the checks and limits that apply to their claimed scope. A root isolating interval, display mesh or sampled comparison is not permission to perturb a definition. STEP approximation has its own bound and never replaces the model. Neither tolerance nor thread order may choose a root, a contact branch, a reference or a topology.

### 1.4 Solids, faces and agreement

A body is a solid: a bounded closed set `S` in space that is the closure of its interior. Set operations are regularised: `A ∪* B` is the closure of the interior of `A ∪ B`, and likewise for `−` and `∩`. The empty set is a valid body. Its result is the empty body, not a refusal.

Each definition below defines the point set `S` the step makes. The face structure is the maximal one on its boundary, as in the B-rep half's contract (ND6): no edge separates two faces on the same surface with the same sense. There are three bounded exceptions. A fillet rail that touches a countersink mouth at an isolated point cuts a cap off the plane beside that contact, because a maximal face would pass through the contact vertex twice. Each cap keeps the plane's names. An imprint keeps the edges it cuts into faces (section 4.23). A mesh Boolean and a decimation keep the edge between two imported faces that meet in one plane (sections 4.21 and 4.22). Each face carries the names of section 3.

Agreement between the kernels is agreement on the set and on the names. The B-rep's boundary must be the boundary of `S`. The field must be negative inside `S`, positive outside and zero on its boundary. It need not be the true signed distance, except where a definition reads distance values: offset, shell, thicken, smooth blend and graded features. At every boundary point away from edges, both kernels must report the same origin set.

### 1.5 Refusals

Each operation lists its impossible inputs. These are the only geometry refusals a finished kernel may give. Both kernels must refuse exactly these inputs, with the same stable code. The code is assigned when the operation lands in a kernel.

Every operation also refuses a result that touches itself along a curve or at a point where edges meet, because no manifold shell can bound it. This is today's `boolean.self-touching-shell`. Each operation's list leaves it out.

Recipe errors are a separate class. They are mistakes in the recipe, not in the geometry. Section 3.6 lists them.

## 2. Profiles and paths

### 2.1 Sketch

| Parameter | Value |
|---|---|
| `plane` | pose of the sketch plane |
| `loops` | list of loops; each loop is a list of segments |

Segments, in sketch coordinates:

| `kind` | Fields | Meaning |
|---|---|---|
| `line` | `id`, `to` | straight segment from the previous segment's end to `to` |
| `arc` | `id`, `centre`, `to`, `turn` | arc of the circle about `centre` from the previous segment's end to `to`, counterclockwise (`"ccw"`) or clockwise (`"cw"`) seen from the side the normal points to |
| `circle` | `id`, `centre`, `radius` | a full circle, alone in its loop |
| `bezier` | `id`, `controls`, `to` | the quadratic or cubic polynomial span from the previous segment's end through one or two interior controls to `to` |
| `ellipse` | `id`, `centre`, `axis`, `ratio` | a full ellipse, alone in its loop; the semi-axis vectors are `axis` and `perp(axis) * ratio` |
| `elliptic_arc` | `id`, `centre`, `axis`, `ratio`, `to`, `turn` | a directed arc of that ellipse; both endpoints must lie exactly on it |

One loop, and one sketch, may mix lines, circular arcs, circles and polynomial spans in any order. A span lies on a line's or a circle's carrier where one rational polynomial in the span's parameter vanishes, so the kernel decides every crossing and every tangency between them exactly. Two spans that their control hulls do not separate meet where one polynomial in one span's parameter vanishes, so those crossings and touches are exact too. A span that does not advance along its chord, such as one that bulges past its ends or closes on itself, is cut at rational parameters into the fewest dyadic pieces that do. The sweep then makes one wall for each piece, and every one of them carries the span's `id`. A span with a cusp, or one that runs back over itself, refuses `shapes.bezier-extrusion-embedding`.

Ellipse axes must be nonzero and `ratio` positive. The current exact profile implementation accepts lines, polynomial spans and ellipses with parallel first axes and equal aspect ratios across all loops. It validates crossings, tangencies and nesting after an invertible rational affine reduction to circular profiles. Other ellipse frames return `sketch.ellipse-frame`; mixing circular and elliptical curves returns `sketch.ellipse-circular-mix`. Normal extrusion creates exact ellipse edges and elliptic-cylinder faces. Oblique extrusion, revolution, path sweep through a turn or circular span, first-hit extrusion limits and field compilation have explicit ellipse-profile refusals; section 4.11.1 gives the line sweeps that build.

Each segment starts where the previous segment in its loop ends. The first segment starts where the last ends. Every loop is closed by construction.

**Definition.** Each loop is a closed curve `L_i` in the sketch plane. The profile's region is

`R = closure { q in the plane, not on any loop : q is enclosed by an odd number of loops }`.

**Names.** A sketch makes no faces. Its segment ids name the faces that sweeps make from them, as `side` roles of the sweeping step.

**Impossible.**

- an arc whose two ends are not at exactly the same distance from its centre;
- a line or arc whose end equals its start;
- a circle with a radius of zero or less;
- a loop that crosses or touches itself;
- two loops that cross or touch.

A loop that touches another loop makes a region whose sweep touches itself along a curve. A sketch with no loops is allowed and has an empty region.

Choices:

- **The recipe stores solved geometry, not constraints.** The kernels need positions, and constraint solving is the application's job. The alternative is storing the constraint system and letting both kernels solve it. That could preserve editing intent, but both kernels would need the same exact solver. The solved constructions below preserve tangency without that solver.
- **Each segment gives only its end point.** Closure needs no tolerance, and two segments can never disagree about a shared point. The alternative is both ends per segment, as SolidDraft does. That reads better on its own, but it needs a join tolerance, and a gap below it is a hidden approximation.
- **The region is "enclosed by an odd number of loops".** Islands inside holes need no extra structure, and loop order and direction do not matter. The alternative is an explicit outer loop with a list of holes. It is simpler to read, but an island inside a hole then needs a second profile.

#### 2.1.1 Solved algebraic sketch values

Version 4 permits a sketch `to` or `centre` coordinate, or a circle `radius`, to be either an existing rational string or a root definition:

```json
{ "root": { "coefficients": ["-2", "0", "1"], "index": 1 } }
```

The coefficients define `p(x) = c0 + c1 x + ... + cn x^n`. `index` is the zero-based position among its distinct real roots in increasing order. The example defines positive `sqrt(2)`. Coefficients are rational strings, the polynomial is nonconstant, and the selected root must exist. A writer removes trailing zeros, divides out repeated polynomial factors, clears denominators, divides the integer coefficients by their gcd and makes the leading coefficient positive. The index refers to the distinct roots before and after this normalisation. A zero or constant polynomial, or an out-of-range index, is a recipe error.

This is a solved construction, not an approximate coordinate or a constraint to solve during rebuild. The application chooses the branch and writes it. Kernels construct a certified algebraic leaf and retain its definition in `Real`; rational isolation intervals are caches. Different polynomial definitions of the same root need not have identical JSON. Canonical writing normalises the supplied definition, and geometric equality still needs proof.

For example, a line tangent to a unit circle at `(sqrt(2)/2, sqrt(2)/2)` can store each coordinate as the positive root of `2x² - 1`. Both incidence and tangency then hold exactly. All sketch validation and `side.segment` naming remain those of section 2.1. An inconsistent solved sketch is impossible under its existing rules. High algebraic degree or an unfinished root solver is not a new refusal. An underdetermined constraint system must be resolved by the application before it writes a sketch.

This keeps constraint editing outside both kernels while allowing every algebraic solved sketch. Rounding to rationals would lose tangency. Storing the whole constraint system would add solver branch choices to rebuilds.

### 2.2 Path

| Parameter | Value |
|---|---|
| `start` | point where the first segment starts |
| `segments` | list of path segments |

| `kind` | Fields | Meaning |
|---|---|---|
| `line` | `id`, `to` | straight segment to `to` |
| `arc` | `id`, `centre`, `to`, `axis` | arc about `centre`, counterclockwise about `axis` by the right-hand rule, to `to` |
| `helix` | `id`, `centre`, `axis`, `angle`, `rise` | rotation about the axis with simultaneous axial translation, as below |
| `spline` | `id`, `degree`, `control_points`, `weights`, `knots` | clamped rational B-spline, as below |

**Definition.** A path is the curve `γ(s)`, `s` in `[0, L]`, the segments joined end to end and parametrised by arc length.

**Names.** A path makes no faces. Its segment ids name sweep faces.

**Impossible.**

- a line whose end equals its start;
- an arc whose ends are not at exactly the same distance from its centre, or whose ends do not both lie in the plane through the centre perpendicular to `axis`;
- an arc whose end equals its start;
- a zero arc or helix axis;
- a helix with zero radius or zero angle.

Version 4 accepts corners. Every segment may have an optional `corner_axis`, last in its field order. It specifies the positive rotation axis at the join before that segment only when the incoming and outgoing unit tangents are opposite. It must be nonzero and perpendicular to those tangents. Section 4.11 defines the turn. A rotation-minimising sweep at a reversal without this axis has an incomplete recipe, not impossible geometry. A fixed-orientation sweep needs no such axis. A supplied axis at a non-reversing join, including the path start, is a recipe error.

For a helix starting at `p`, let `a` be the unit `axis` and `c` its `centre`. Require `(p-c) · a = 0`; otherwise the given centre and start do not define this helix and the input is impossible. For `u` in `[0,1]`, its curve is

`γ(u) = c + Rot_a(u angle)(p-c) + u rise a`.

`angle` is a nonzero signed rational number of degrees; `rise` is a signed length. Zero rise gives a circular path, including full turns. The endpoint is derived, so this segment has no `to` field. At rational endpoint angles it is algebraic. A nonzero-rise helix between those endpoints is not an algebraic curve; the zero-rise circle is.

A spline with degree `d >= 1`, controls `P_i` and positive weights `w_i` is `γ(u) = Σ N_i,d(u) w_i P_i / Σ N_i,d(u) w_i`. Use the Cox-de Boor basis on a nondecreasing rational knot vector over `[0,1]`, clamped with `d+1` copies of each end knot. There are `controls + d + 1` knots and one weight per control; interior knot multiplicities are at most `d`. There must be at least `d+1` controls. The first control equals the preceding endpoint exactly, and the last is this segment's endpoint. A wrong count, knot range, endpoint join or nonpositive weight is a recipe error. Repeated controls are allowed. A wholly constant segment is impossible as a path segment. At isolated stationary parameters use the one-sided tangent limits of the geometric curve, splitting its internal traversal there. If those limits reverse, a rotation-minimising traversal needs an explicit split into segments and a `corner_axis`.

An empty segment list has zero path length; its swept profile regularises to the empty body. Paths may cross themselves or repeat a point. The sweep's regularised result decides validity, not the path alone. Segment ids remain the naming source through internal knot spans and turn patches. No internal subdivision allocates a new user id. Optional guide and twist laws belong to the sweep operation, not its path.

The reader accepts helix segments and structurally checks rational spline paths. Spline degree, control/weight/knot counts, positive weights, clamping and interior multiplicity are checked before geometry. Endpoint joins are checked structurally when the preceding endpoint is authored; a helix's derived endpoint needs geometric evaluation. The numerical sweep builder currently accepts one complete authored segment per spine or guide. Repeated controls and stationary points remain legal definitions, although a missing regularity or transport check can still refuse construction. Saved feature instances transform every spline control and helix centre and axis. A reflection reverses the helix angle and sweep twist, preserving the signed axial rise.

## 3. Names

### 3.1 Origins

An **origin** says which step made a face and which part of the step's operation made it:

```json
{ "step": "base", "role": { "side": { "segment": "top" } } }
```

Each operation's section lists the roles it makes. All of them:

| Role | Made by | Fields |
|---|---|---|
| `start`, `end` | block, cylinder, cone, extrude, extrude_on_face, extrude_to, extrude_next, revolve, sweep, loft; extrude_through makes only `start` when one-sided | none |
| `side` | stock solids, extrude, extrude_on_face, extrude_through, extrude_to, extrude_next, revolve, sweep, loft | `segment`; a fixed segment id for stock solids; for a sweep also `path` |
| `envelope` | sweep | `path` |
| `hole` | hole | `at` (placement id), `part` |
| `blend` | fillet | `edge` (edge name) |
| `bevel` | chamfer | `edge` |
| `corner` | fillet, chamfer | `vertex` (vertex name) |
| `inner` | shell | `of` (origin) |
| `round` | shell, offset, thicken | `edge` |
| `round_corner` | shell, offset, thicken | `vertex` |
| `offset` | thicken | `of` |
| `rim` | thicken | `edge` |
| `copy` | pattern, mirror | `instance`, `of` |
| `beams` | lattice | none |
| `surface` | gyroid | none |
| `smooth` | smooth blend | none |
| `imported` | STEP, IGES and mesh import | `key` |
| `mesh` | none; in a reference, every face of a mesh import | none |
| `cut` | split | none |
| `fill` | fill | `segment`, absent for a face filled again in a body |
| `form` | form | `face`, the lasting number of a cage face |

Sketches, paths, booleans, imprints and drafts make no origins.

Origins have a canonical order: the order of their compact canonical JSON text, compared byte by byte. Any implementation can compute it from the text alone.

### 3.2 Faces carry origin sets

Every face of every body carries a non-empty set of origins. The sets follow these rules:

1. **Made.** A face an operation makes from its own geometry gets that operation's origin.
2. **Kept.** A face of an input that survives into the result, perhaps trimmed, keeps its set.
3. **Split.** When an operation divides a face, every piece keeps the whole set.
4. **Merged.** When faces merge into one, because they lie on the same surface and share an edge, the merged face takes the union of their sets. A union of two blocks with coplanar tops has one top face with both tops' origins.
5. **Replaced.** When an operation replaces a face's surface one for one, as draft and offset do, the new face keeps the old face's set.
6. **Copied.** A copy made by a pattern or mirror wraps each origin: `{"step": "<pattern>", "role": {"copy": {"instance": k, "of": <origin>}}}`.
7. **Gone.** A face with no part left on the boundary is gone. Its origins may live on in faces that merged with it.

The set of a face depends only on the recipe and on the point set each step makes. It never depends on the order in which a kernel lists faces, or on its handles.

- **Origin sets rather than one origin per face.** The B-rep half merges faces to keep topology maximal (ND6), and a merged face really has two makers. The alternative is keeping one origin per face and never merging faces of different origins. Names would stay one-to-one, but the B-rep would have to keep edges that separate nothing, against its contract, and STEP files would carry them.
- **A boolean makes no faces.** Every face of a regularised set operation lies on a face of an input, so rules 2 to 4 name it. The alternative is giving a boolean its own `split` origins for pieces. Pieces would get unique names, but every boolean would rename the faces a later fillet refers to.

### 3.3 Edge and vertex names

An edge lies between two faces. Its **edge name** is a pair of their origins, in canonical order:

```json
{ "between": [ { "step": "base", "role": "end" },
               { "step": "base", "role": { "side": { "segment": "top" } } } ] }
```

Keep the incident origin pair from the edge's construction before merging faces. Splitting an edge carries its construction names to the pieces; merging edge pieces unions those names. Pick the first canonical construction name whose two origins still belong to opposite incident faces. If no construction name applies, use the first origin of each incident face. Exact copies and origin remapping also map the construction names. This history changes neither geometry nor maximal topology.

For example, two cylinders with coplanar tops produce a merged cap with both `a:end` and `b:end`. The exposed rim of cylinder `b` keeps `b:end` / `b:wall`, not the cap's lexically first `a:end` / `b:wall`. Raising cylinder `a` then separates the caps without losing cylinder `b`'s rim name. A pair whose faces no longer meet still does not resolve. Construction history does not make every old reference valid after a topology change.

A **vertex name** lists the first origin of each face that meets at the vertex, in canonical order. Ordinary vertices have at least two origins. A singular vertex such as a cone apex has one, the wall's origin. The list is never empty and never repeats an origin.

Edge and vertex names appear inside roles: a fillet names its blend face by the edge it rounds. The edge or vertex they name is on the step's input body.

- **Edges are named by their faces, never by their own maker.** On a manifold solid every edge lies between two faces, so face names are enough. The PRD's own example is "the edge between the side face of extrude 1 and the floor of cut 2". The alternative is an origin per edge as well. Some edges, such as intersection curves, would get more precise names, but every operation would need edge rules as well as face rules, and the two would have to agree.

### 3.4 References

A step that acts on chosen faces or edges names them by **references**, resolved against the body it reads.

A reference term is an **origin pattern**: an origin whose role may be left out. `{"step": "boss"}` matches every origin step `boss` made. A pattern matches a face when it matches any origin in the face's set.

| Reference | Fields | Chooses |
|---|---|---|
| face reference | optional `face`, optional `touching`, optional `near` | faces matching `face`, or every input face when `face` is absent |
| edge reference | `between` (two patterns), optional `touching`, optional `near` | edges between a face matching one pattern and a face matching the other |
| edge selection | `"all"`, or a list of edge references | every edge, or the union of what the references choose |

Since version 5, `{}` is an all-faces reference. `{"near":["0","0","10"]}` starts with every face and selects the uniquely nearest one. `touching` still filters this candidate set by shared-edge adjacency. Versions 3 and 4 require `face`. An empty reference list selects no faces, so shell `open: []` is closed while `open: [{}]` opens every face. A named reference remains mandatory: a vanished origin fails rather than broadening to all faces.

Resolution has three steps:

1. Take every face or edge that matches.
2. If `touching` is present, keep a face only when it shares an edge with a face matching each listed pattern. Keep an edge only when one of its end vertices lies on a face matching each listed pattern. A ring edge has no vertices, so `touching` never keeps it.
3. If `near` is absent, the reference chooses all that remain. If `near` is present, it chooses the one at strictly the smallest distance from that point.

A reference without `near` deliberately chooses every piece. "Fillet the edge between the top and the side" still means every piece of that edge after an upstream cut divides it.

- **Topology first, a point last.** `touching` survives dimension changes, which move every point. `near` breaks ties that topology cannot, such as two circles where a sphere meets a coaxial cylinder. The alternative is a point only, as SolidDraft's positional selectors use. It needs no names at all, but any edit that moves the part changes what it chooses.
- **An exact tie under `near` fails.** A rebuild must give the same answer on every machine, and both kernels decide distances exactly. The alternative is a tie-breaking rule, such as the lower name. Rebuilds would always succeed, but a near-symmetric part would choose a side the user never saw. After a numerical fillet, fillets and chamfers compare distance bounds instead, and the choice also fails when the bounds cannot single out one nearest edge. See [physical-edge selection](#45-fillet).

#### 3.4.1 Stored near points

`near` is a model-space point and part of the recipe's definition. A rebuild never rewrites it, including after a successful upstream edit. The selected entity minimises Euclidean distance to its closed trimmed set, not to its supporting surface, centre or sampled mesh. Exact equality between the smallest distances is `recipe.ambiguous-reference`.

An editor may offer an explicit retarget edit. It resolves the old recipe, lets the user choose the intended entity in the edited recipe, and saves a new rational point only after proving it uniquely selects that entity. A tie remains a tie until the edit changes it. The edit and its undo record include the new point; rebuild order, caches and the last successful build have no effect. Automatic refresh was rejected because the same saved recipe could otherwise acquire different future meanings on two machines.

### 3.5 How names survive upstream edits

| Edit upstream | What happens to names |
|---|---|
| A parameter changes | Nothing. No name holds a dimension. |
| A step is inserted, or a step no name mentions is deleted | Nothing. |
| A step is renamed | The editor rewrites every name that mentions it. Names are structured, so the rewrite is exact. |
| A step is deleted that names mention | The structural check fails each such name (`recipe.unknown-origin`). |
| A sketch segment changes shape, for example a line becomes an arc | Nothing. The role holds the id, not the surface type. |
| A sketch segment is deleted | Names of its faces fail the structural check (`recipe.unknown-element`). |
| A sketch segment is split in two | The piece starting at the old directed start keeps the old id. Other pieces get fresh saved ids, under section 3.5.1. |
| New geometry divides a face | References without `near` choose every piece. References with `near` choose the nearest. |
| Two faces merge | A face reference to either origin finds the merged face. An edge between them is gone, so references to it fail. |
| A face disappears | References to it fail (`recipe.missing-reference`). |
| A pattern's count shrinks | Names of copies it no longer makes fail the structural check (`recipe.no-such-copy`). |

#### 3.5.1 Segment split identity

For a directed line or arc, use its traversal from its old start to its old end. Split at strictly interior, distinct parameters `0 < t1 < ... < tk < 1`. The interval `[0,t1]` keeps the old id. Each later interval receives a fresh id supplied by the edit and saved in traversal order. Its actual spelling is editorial; it must be unique within the sketch and satisfy section 1.2. Duplicate or endpoint split parameters are recipe-edit errors. Splitting makes no face by itself, and every swept piece gets its own resulting `side.segment` origin.

A circle has the canonical start `centre + (radius,0)` in sketch coordinates and counterclockwise traversal. Split it into at least two arcs. The arc beginning at that start keeps the old id if the start is a split point; otherwise the arc containing it in its relative interior keeps the old id. Store the resulting arcs in cyclic traversal order. The same rule applies to more than two cuts. A reversed or reshaped segment uses its direction immediately before the split, not a coordinate ordering or history from an earlier revision.

References to the old id select only the retained piece after this edit. The editor must explicitly rewrite a downstream selection to include new pieces when that is intended. Kernel-internal subdivision is different: it keeps the original segment origin on every piece under section 3.2. Allowing each editor to choose the retained id would make identical split edits rename different downstream faces.

### 3.6 How a lost name fails

The structural check, in `catallax-recipe`, catches every name that can never exist. A name may mention only an earlier step, with a role that step's operation makes, with element ids that step has, and with a copy instance it makes. These failures are recipe errors with stable codes such as `recipe.unknown-origin`, `recipe.wrong-role` and `recipe.unknown-element`. The crate lists all of them.

A rebuild catches what only geometry can show:

| Code | When |
|---|---|
| `recipe.missing-reference` | a reference chooses nothing |
| `recipe.ambiguous-reference` | `near` ties exactly, or a two-distance chamfer edge matches its two patterns both ways round |
| `recipe.input-failed` | a step reads a step that failed |

A failed step fails every step that reads it, directly or through other steps. A recipe either builds its result completely or reports the first failing step and its code. A kernel never returns part of a result.

- **No skipping past a failure.** The PRD forbids showing the user a half-built state. The alternative is SolidWorks' behaviour: suppress the failed feature and build the rest. The user would see more of the part, but it would be a body the recipe does not describe.
- **The application keeps the last good build.** Showing that while the user fixes the recipe is the application's choice, not the language's.

### 3.7 What the kernels must report

Version 4 fillet, chamfer and draft also report the canonical consumed-face history defined in their sections. This is provenance, not a selectable origin on a surviving face. Empty results retain the history. Scan values report reference measurements under section 4.19.1 and never masquerade as named solid faces.

Each kernel reports, for every face of every body it builds, its origin set. In the B-rep this is a label on each face. In the field kernel it is the origin of the input primitive whose field is active at a boundary point, which min and max operations already identify. The agreement checks of PRD section 3.5 compare these sets at sampled boundary points, as well as the surfaces.

## 4. Operations

Notation: `S` is the input body, `∂S` its boundary, `d(p, X)` the distance from a point to a set, `B(c, r)` the closed ball. For a face `F`, `S_F` is its surface extended beyond the face, and `n_F` its unit normal pointing out of the material.

### 4.0 Stock solids

Sketch, extrude and revolve remain the main way users build parts. Stock solids give both kernels the exact inputs the B-rep builders already accept, without requiring those feature evaluators first. Every stock operation makes a body and takes a required `pose`, the rigid placement of section 1.3. The sets below are in local coordinates before that pose. No dimensions pass through floating point.

| `op` | Parameters in canonical order after `op` | One local solid definition |
|---|---|---|
| `block` | `size: [sx, sy, sz]`, `pose` | `0 <= x <= sx`, `0 <= y <= sy`, `0 <= z <= sz` |
| `cylinder` | `radius: r`, `height: h`, `pose` | `x² + y² <= r²`, `0 <= z <= h` |
| `sphere` | `radius: r`, `pose` | `x² + y² + z² <= r²` |
| `cone` | `base_radius: rb`, `top_radius: rt`, `height: h`, `pose` | `0 <= z <= h`, `x² + y² <= (rb + (rt-rb)z/h)²` |
| `torus` | `major: R`, `minor: r`, `pose` | `(sqrt(x²+y²)-R)² + z² <= r²` |

The cone definition includes capped expanding and contracting frusta, the top apex at `rt = 0`, and the cylinder at `rb = rt`. Both recipe evaluators use the cylinder definition at equal radii. Ring tori require `0 < r < R`, so the equivalent quartic has no extra solid branch.

Impossible inputs:

- block: any side length not positive;
- cylinder: radius or height not positive;
- sphere: radius not positive;
- cone: base radius or height not positive, or top radius negative;
- torus: tube radius not positive, or major radius not greater than tube radius;
- every stock solid: the zero rotation quaternion.

The field evaluator reports `field.impossible-primitive` for invalid dimensions and `shapes.zero-quaternion` for the invalid pose. The recipe structural reader does not perform geometric validation. B-rep refusal codes remain unchanged; unifying them belongs to the B-rep recipe adapter, not to this field implementation.

**Face names.** The creating stock step supplies `step` in every origin.

| Solid | Roles and exact trimmed domains |
|---|---|
| block | `start` at `z = 0`, `end` at `z = sz`; `side` with fixed segment ids `x_min`, `x_max`, `y_min`, `y_max` on the corresponding coordinate bounds, trimmed by the other bounds |
| cylinder | `start` and `end` for the two closed disks; `side` with segment `wall` for `x²+y² = r²`, `0 <= z <= h` |
| sphere | `side` with segment `wall`, the whole sphere |
| cone | `start` for the base disk; `end` for the top disk only when `rt > 0`; `side` with segment `wall` for the conical side between the caps, or the cylindrical side for equal radii |
| torus | `side` with segment `wall`, the whole torus |

For example, a sphere's face is `{"step":"ball","role":{"side":{"segment":"wall"}}}`. `path` is absent for every stock `side`. Fixed segment ids are local to their stock operation, not user-created sketch elements. A cone apex has no zero-area `end` face.

**Edge and vertex names.** Section 3.3 applies without arena indices. Each box edge is between two adjacent named planes; each corner lists its three named planes. A capped cylinder has two ring edges, between `start` and `wall`, and between `end` and `wall`, and no vertices. A frustum has the same rings where their radii are positive. A cone with a top apex has one base ring and one singular vertex named by the singleton wall origin. A sphere and a torus have no physical edges or vertices. Parameter seams and sphere poles create none.

**Equivalent features.** A stock solid must give the same set and named result as its canonical equivalent extrude or revolve once those evaluators exist in the B-rep half. The creating stock step id stays the identity of that equivalent operation; internal construction steps must not leak different origins.

- A block is a rectangle extruded by `sz`. Its profile segments use the fixed side ids above, so the generated `start`, `end` and `side` roles agree directly.
- A cylinder is a circle with segment id `wall`, extruded by `h`.
- A sphere is a half-circle meridian `wall` revolved through 360 degrees.
- A torus is a circle meridian `wall`, centred at radial distance `R`, revolved through 360 degrees.
- A cone is its axial trapezoid or triangle revolved through 360 degrees. The sloped meridian generates `side.wall`. The lower and upper radial meridians generate the named `start` and `end` disks. An expansion to generic revolve must map those radial-segment side origins to these cap origins before exposing the stock result. The axis generates no face.

`catallax_recipe::CanonicalStock` supplies these exact sketch/sweep definitions and their explicit origin correspondence. `catallax_features::evaluate_canonical_stock` and `catallax_field::Plan::compile_canonical_stock` build them with the stock step's public names. The B-rep retains the original stock definition; the field keeps generated domain roles separate from public names, so remapping a cone cap does not change its trim or sampling predicate. Ordinary stock evaluation keeps its direct analytic builders. Generic authored revolutions still use `side.segment` for radial meridians, without implicit renaming.

`CanonicalStock::new` returns `Result<Option<CanonicalStock>, Refusal>`: non-stock operations yield `Ok(None)`, and stock dimensions violating section 4.0 refuse with `recipe.impossible-stock`. This guard is necessary because a negative extrusion length or a meridian on the other side of its axis can be a legal generic feature but not the requested stock solid. Placement validity remains checked by the evaluators. Direct stock refusal codes are unchanged.


### 4.1 Extrude

| Parameter | Value |
|---|---|
| `profile` | sketch step, region `R`, unit normal `n` |
| `distance` | `d`, not zero |
| `direction` | optional vector `w` |

**Definition.** The sweep vector is `v = d n`, or `v = d w / |w|` when `direction` is present. The solid is `E = { q + t v : q in R, t in [0, 1] }`.

**Names.**

- `start`: the face `R`, at `t = 0`;
- `end`: the face `R + v`;
- `side` with `segment` `s`: the face `{ q + t v : q on segment s, t in [0, 1] }`.

Two consecutive collinear lines make coplanar side faces. These merge (ND6), and the merged face carries both `side` origins.

Normal circular sweeps retain each side cylinder's exact squared radius. A rational centre and endpoints may define an irrational radius, such as radius squared `5/4`; neither kernel needs to extract that radius to construct the sweep. The input sketch coordinates and the shared tolerance are unchanged.

**Impossible.** `d = 0`. `w = 0`. `w` parallel to the sketch plane, `w · n = 0`, which gives zero thickness.

- **A negative distance is allowed.** It extrudes the other way, and `start` stays in the sketch plane. Flipping the direction is then a parameter edit that keeps every name. The alternative is requiring `d > 0`, as SolidDraft's slot does, and flipping by `direction`. One sign rule is less to explain, but a flip becomes a different kind of edit.

#### Face-mounted extrusion

`extrude_on_face` retains a supporting face instead of reconstructing its plane from display coordinates.

| Parameter | Value |
|---|---|
| `profile` | sketch step in local XY, with identity placement |
| `body` | body carrying the supporting face |
| `face` | origin pattern; all matches must be planar and share one supporting plane |
| `normal_direction` | selects the normal with a positive dot product against this direction |
| `x_direction` | nonzero direction whose projection onto the plane defines local X |
| `offset` | signed distance along the selected unit normal |
| `distance` | signed sweep length along that normal, not zero |
| `placement` | optional model-space pose applied after attachment; identity by default |

Let `n` be the exact unit normal selected by `normal_direction` and `o` the projection of world zero onto the supporting plane. Normalize the projection of `x_direction` onto the plane to obtain `x`; set `y = n × x`. A profile point `(u,v)` starts at `o + offset n + u x + v y`. Sweep it by `distance n`. Normalization may be algebraic. No rational-quaternion fit or geometric tolerance changes the supporting plane.

Feature copies keep the profile local and compose their model-space pose into `placement`. The carrier body is a reference context, bound through the instance's `origins` map, not the accumulating Boolean target. Copying the carrier in the same feature graph, sharing its local profile with a world-space feature, and reflected feature copies are refused.

The field interpreter recovers the carrier's certified planar boundary before resolving an origin. Removed faces cannot supply a plane. A carrier outside that recovery path is refused rather than resolved from stale face candidates.

Both kernels build the local sweep and apply this exact rigid placement. Names are the same `start`, `end` and `side` roles as `extrude`. A missing face, nonplanar match, conflicting planes, tangential normal direction, parallel X direction, nonlocal profile or zero distance is refused. The result is a tool body, not an automatic union or subtraction.

#### 4.1.1 Through-all cut

Version 3 adds `op: "extrude_through"` with fields in this order:

| Parameter | Value |
|---|---|
| `target` | body `S` |
| `profile` | sketch step, region `R`, unit normal `n` |
| `direction` | optional non-zero vector `w`; defaults to `n` |
| `side` | version 4 optional `"both"`, `"forward"` or `"backward"`; defaults to `"both"` |

**Definition.** Let `T = { q + t w : q in R, t in the real numbers }`. The result is `S −* T`. With `side: "both"`, the tool extends in both directions from the sketch plane. Version 4 uses `t >= 0` for `"forward"` and `t <= 0` for `"backward"`. A one-sided blind cut is an ordinary signed `extrude` followed by `boolean` subtraction.

**Names.** Target faces keep their origins. Tool walls carry this step's `side` origins, with the sketch segment ids. A two-sided tool has no `start` or `end` origins. A one-sided tool has a `start` cap in the sketch plane, named by this step wherever it bounds the cut result, and no `end`. The surviving tool boundary is oriented outward from the result, as for boolean subtraction. Collinear or cocircular consecutive segments merge their origin sets.

**Impossible.** `w = 0`, or `w · n = 0`. Empty profiles leave the target unchanged; an empty target stays empty. The self-touching-shell rule still applies.

The B-rep implementation uses finite construction caps whose exclusion is proved from the target's defining bounds, not an arbitrary large length. Let the target lie within the sphere of radius `B` about model-space zero, and let `o` be the sketch origin. Choose

`k = ((B + |o|₁) |n|₁) / |w · n| + 1`.

For every target point, its line parameter `(p − o) · n / (w · n)` lies strictly between `−k` and `k`. Sweeping the shifted profile `R − k w` by `2 k w` therefore gives exactly the same cut inside `S`, with both caps outside it. Stock and swept definitions supply conservative bounds; union takes their maximum, intersection their minimum, and subtraction keeps the target bound. For a one-sided cut use `[0,k]` or `[-k,0]`; only its real cap at zero may survive. No artificial construction cap can survive on the result boundary.

#### 4.1.2 Extrude to a face or to the next boundary

Version 4 adds two body-valued operations. They do not implicitly add to or cut their target.

| Parameter | Value |
|---|---|
| `target` | body `S` supplying the limiting boundary |
| `profile` | sketch with region `R` and unit normal `n` |
| `direction` | optional nonzero vector `w`, defaults to `n` |
| `limit` | face reference, required for `extrude_to`, absent for `extrude_next` |

Resolve `limit` once against `S`. For `extrude_to`, let `H(q)` be the set of strictly positive `t` such that `q + t w` is on one of those closed trimmed faces. Choose its least element `h(q)`. Multiple selected faces are deliberate, and equal hits at one point are one hit. A tangent contact counts. For `extrude_next`, use the first strictly positive boundary hit at which the ray changes between inside and outside `S`. Mere tangency does not count. Starting on the target boundary does not stop the extrusion at zero; starting within material uses the first exit.

The result is `closure interior { q + t w : q in R, 0 <= t <= h(q) }`. Require a positive finite hit for every point in the relative interior of `R` and a uniform finite bound on `h` there. Boundary values come from closure. This defines a bounded solid even when the first-hit branch changes across the profile. Empty `R` gives the empty body after structural reference validation.

`start` names surviving pieces at `t=0`. `side.segment` names surviving walls over profile segments. `end` names the limiting cap and any curtains at discontinuities of `h` inside `R`. Those curtains are part of the closure boundary, not missing side faces. If a physical face contains more than one such contribution, it carries their union. The target contributes a limit, not its own origins: this extrusion creates every output face. Subsequent booleans use the usual naming rules.

A zero direction or `w · n = 0` is impossible. Missing reference matches are recipe errors. If positive hits accumulate at zero without a least positive hit, the ray has no first positive cap under this definition. A profile ray without the required hit, or hits with no uniform finite bound, cannot make the requested finite capped extrusion and is impossible. A proof or intersection method that has not yet found an existing hit is an implementation gap. Section 1.5 still applies to the resulting shell.

Using trimmed faces and the first positive hit makes cavities and several intersections deterministic. Using an untrimmed support could cap against an extension the user did not select. An unbounded body-valued extrusion is excluded by the bounded-body type; through-all remains an operation on a bounded target.

The curved implementation covers one authored axis-aligned rectangle in its sketch chart against one stock sphere, cylinder or cone/frustum. Exact outward enclosures certify a strictly positive quadratic coefficient and discriminant over the entire rectangle, a uniform entry or exit state at the start, positive finite roots, and separation from all stock cap trims. The raw authored direction and exact placement are retained. Both `extrude_to` on the stock wall and `extrude_next` use the certified first branch. B-rep construction intersects or subtracts finite analytic construction cells; the field independently compiles those defining cells without reading topology. Every surviving face belongs to the extrusion.

Coaxial annular profiles also support a stock torus. The two full circles must share the torus axis, their plane must be normal to it, and the authored direction must be parallel to it. Both radii lie strictly within the torus's radial silhouette. An exact bound on `(radius - major)² + start_height²` certifies a uniform material start for exit caps; a start below the entire tube in the ray direction certifies entry caps. Entry subtracts the torus from a finite annular column ending at the torus centre plane. Exit intersects the torus with a column ending beyond the tube. The construction cap cannot survive either operation. Both kernels use these defining sets; the B-rep reuses the existing target geometry and creates extrusion-owned face records.

In version 6, the B-rep evaluator can also resolve a single selected planar face against the evaluated target. This uses the actual trim, even when the target's recipe contains a circle. A normal extrusion of one circle is reduced to an equivalent stock cylinder for limits on its wall. Axial up-to-next sweeps on that cylinder use the first positive cap crossing. Circular profiles on stock quadrics can use a certified rectangular enclosure, trimmed back to the circular profile before publication. The original cylindrical, conical and spherical carriers are retained.

Version 6 also resolves one selected curved face with a global equation, a cylinder, cone, sphere, torus or elliptic cylinder, on any evaluated target, once the stock and circle-cylinder paths decline it. The extrusion and a copy of the trimmed face share one arrangement. Each cell is classified from the exact real roots of the face's equation along its sweep line. A cap cell stays when no earlier root lies on the trimmed face. A wall or start cell stays when the first root on the trimmed face lies ahead of it. Bores, second sheets and the back of a round therefore resolve to the first hit on the selected face, not on its support. A profile corner whose sweep line has no positive hit on the closed trimmed face, and does not lie on it, reports `features.limit-missed`: the face is compact, so interior profile points beside that corner miss it too. A first hit that jumps across the face's trim inside the profile needs a curtain that this path does not build, and reports `features.unsupported-curved-limit`.

A selected torus face takes this path for profiles of lines too. A flat wall that is neither square to the torus axis nor through it meets the torus along one square root of the minor angle, which the intersector builds exactly in its traced pass. A Boolean takes that pass only when every face of both operands lies on a plane or a torus. A wall at an angle to the torus axis, as when the sweep leans away from it, can still exhaust the work allowance where two such walls meet on the torus.

A selected spline face, such as a rational patch of a loft or of a revolved or swept spline, takes the same arrangement and cell rule. Its roots along a sweep line come from the support's exact line intersection instead of an equation. A Bézier extrusion wall outside the chart path below takes this path too, met in its exact rational patch form: the same points at the same parameters. A sweep line whose hits the support cannot settle reports `features.unsupported-curved-limit`. A round, conical or ring wall, straight or leaning, meets such a face in an exact section of the patch, and where the section's plane or round only touches another side the touch is settled exactly. Where a cap is oriented, its normal is the support's normal at the cap point. When the arrangement itself refuses, as for spline pairs outside intersector coverage, the limit reports `features.unsupported-curved-limit` as before; a missed limit still reports `features.limit-missed`.

Version 6 also lets a finite Bézier extrusion wall limit a rectangular profile in its chord and generator chart. The profile must project inside the selected wall's trims. Exact section parameters restrict the original control points and produce the cap and four profile walls. This path uses rational section coordinates and a sweep perpendicular to the chord and generators.

Silhouettes, tangencies, other profile and target combinations, and general spline limits may still require an intersection or whole-profile proof. `features.unsupported-curved-limit` reports the missing proof. `features.limit-missed` reports a cap that cannot cover the profile. `features.limit-parallel` reports a sweep direction in a selected planar cap.

#### 4.1.2a Blind extrusion from a face

In `catallax-recipe/6`, `extrude_from` takes `target`, `profile`, `start`, a nonzero signed `distance`, and an optional `direction` in model coordinates. `start` is a face reference on `target`. On a stock torus, an annulus coaxial with it takes the annular construction of section 4.1.2, and any other profile the selected curved face path. The direction defaults to the sketch normal. The sketch supplies the sweep lines. Their locations along the sweep direction do not affect which start cap is used. The first crossing is found in `direction` from behind the selected face. The end cap is a translation of the start cap by the signed distance along the unit sweep direction.

Both caps and the walls belong to the extrusion step. `start` names the cap on the selected face, `end` names its translated copy, and `side.segment` names each wall by its profile segment. The operation returns a new solid. A subsequent `boolean` can unite it with or subtract it from a target. The B-rep evaluator handles this operation.

A round that starts or ends on an extruded spline wall joins and cuts that wall. The Boolean first asks the wall in its own form, which answers planes along or square to its generators. Where that form has no answer, both bodies are read again with their spline walls as rational patches: the same points at the same parameters. Walls of both bodies that run along one curve are first written on one patch that holds them all. A wall whose every edge afterwards runs along it or square to it gets its own form back, also when an earlier step cut it. When the patches have no answer either, the refusal keeps the first code and names both reasons; when the patches ran out of time or work, that is the refusal.

A step that leaves a solid with a cut patch face measures its volume once, coarsely. A solid with no volume, or whose edges do not bound its faces in the patch's parameters, is refused with `feature.no-volume` and the reason. A solid that a time, work or precision limit leaves unmeasured is not judged.

#### 4.1.3 Tapered extrusion

`extrude_tapered` takes `profile`, nonzero signed `distance` and `angle` in degrees strictly between -90 and 90. It extrudes along the signed sketch normal, then drafts every side about the starting sketch plane. Positive angles narrow the material in the extrusion direction. Corners use sharp support intersections, not rounded offsets.

The implementation composes the existing exact extrusion and draft arrangements. Planar sides remain planes and circular walls become exact cones where that arrangement applies. The slope follows [section 1.3.2](#132-wall-slopes). The draft builder supplies the resulting bounding radius, including outward tapers; it is not estimated from the original profile size. `start`, `end` and `side.segment` origins belong to this single extrusion step and survive parameter rebuilds. A reflected feature instance reverses the signed distance.

Where the draft arrangement refuses an outline made only of lines and circular arcs, such as a slot, a D shape or a rounded rectangle, the B-rep builds the prism face by face. Each line wall is the drafted plane through its line and each arc wall the cone of the draft angle through its arc, the same supports the draft arrangement uses. The top outline moves each line into the material by the depth times the angle's tangent and changes each arc's radius by the same amount, so holes widen as the outside narrows. Neighbours that meet tangentially share a straight generator. At a sharp corner the seam is the two supports' exact intersection curve: a parabola where a line wall meets an arc wall, and a planar conic where two arc walls meet. Every outline the draft arrangement already answers keeps that answer. The build refuses `draft.unsupported-arrangement` when the taper would close a line, an arc or a circle of the outline, turn an arc round, or make the moved outline meet itself; the last check compares the top outline in binary64 with a margin of one part in 10^9 of the profile size. Outlines with ellipses or Bezier curves still refuse.

Drafting narrows the material, so each hole of the profile widens by the same angle. Where the draft arrangement refuses a hole, the B-rep builds the same set as the tapered outer loops less the hole regions tapered by the opposite angle. This covers profiles whose loops nest at most one deep. The hole walls keep their `side.segment` origins from this step.

An outline with an ellipse or a Bezier curve has no exact tapered wall, because its offset is not a rational curve. The exact build refuses it as before, and `requires_numerical` reports the step. The numerical evaluator, under its stated tolerance as for helical sweeps, fits each wall to the true draft surface instead: its segment moved into the material by the height times the angle's tangent. Each wall is a bicubic patch over its own face. Its side rows are the seams with its neighbours: a shared straight generator at a tangent junction, and at a sharp corner the curve where the two drafted walls meet, solved at each height. Neighbours share these rows and the caps share the bottom and top rows, so the walls close exactly. A curved wall is split so that each piece turns through at most an eighth of a turn, and into bands up the wall where the offset nears a centre of curvature, so that every patch keeps a proved one-to-one projection. Each fit is checked at 32 points per cell against the true draft surface and must lie within a quarter of the tolerance. The fitted build refuses `draft.unsupported-arrangement` when the taper would move a curved wall past its centre of curvature or a sharp corner off its segments.

This uses the support-replacement construction of [OpenCASCADE DraftAngle](https://dev.opencascade.org/doc/refman/html/class_b_rep_offset_a_p_i___draft_angle.html) and SMLib's [draft sweep API](https://github.com/tangency-labs/smlib/blob/main/.agents/operations/sweeps.md#draft_sweep), through Catallax's existing draft checks. Existing draft coverage limits remain visible.

### 4.2 Revolve

| Parameter | Value |
|---|---|
| `profile` | sketch step, region `R` |
| `axis` | `point` `a` and `direction` `u`, a line in the sketch plane |
| `angle` | `θ` in degrees |

**Definition.** `Rot(φ)` turns by `φ` degrees about the axis, counterclockwise about `u` by the right-hand rule. The solid is the union of `Rot(φ)(R)` for `φ` in `[0, θ]`.

**Names.** `start`, the face `R`. `end`, the face `Rot(θ)(R)`. Neither exists when `θ = 360`. `side` with `segment` `s`, the surface `s` sweeps. A segment that lies on the axis sweeps no area and makes no face.

At 180 degrees, caps joined along an axis segment merge into one physical face carrying both `start` and `end` origins. The shared axis segment is not a physical edge. Disjoint caps remain separate faces.

**Impossible.** `θ <= 0` or `θ > 360`. `u = 0`. An axis that does not lie in the sketch plane. An axis that meets the interior of `R`, because the solid would then pass through itself. The region may touch the axis along segments or at points.

A profile with Bezier segments turns through 360 degrees only; other angles refuse `features.bezier-profile`. Each span's face is the exact turn of its meridian: the circle is four rational quadratic arcs with equal end weights, so every control and weight stays rational, and the face's parameters run along the meridian and round the turn. A span whose controls lie on both sides of the axis refuses `revolve.axis-interior`. A span may meet the axis only at an end, where its face has a pole: a cone point, or a smooth pole where the span leaves the axis at a right angle. The face keeps the pole as an apex vertex. A span away from the axis also carries a rational atlas for exact point, line and side queries; a span with a pole answers only its normal away from the axis, and other exact queries of it refuse `shapes.spline-revolution-query`. Booleans, strict STEP export and mass properties do not cover these faces yet and refuse with their own codes.

### 4.3 Hole and countersink

| Parameter | Value |
|---|---|
| `target` | body `S` |
| `at` | placements, each with `id`, `point` `p` and `direction` `w`, the drilling direction into the material |
| `diameter` | `D` |
| `depth` | `{"blind": h}` or `"through"` |
| `tip` | `"flat"`, or `{"cone": α}` with `α` the full point angle in degrees |
| `head` | optional `{"counterbore": {"diameter": Dc, "depth": hc}}` or `{"countersink": {"diameter": Dk, "angle": β}}` |

**Definition.** For one placement let `ŵ = w / |w|`. A point `x` has depth `z = (x − p) · ŵ` and distance `ρ` from the axis. The tool is `T = { x : ρ <= r(z) }`, where `r(z)` is:

- for `z < 0`, the entry: `r = r0`, the radius at depth 0, and only where `x` lies behind the start face, as defined below. `r0` is `Dc/2` with a counterbore, `Dk/2` with a countersink, and `D/2` otherwise;
- with a counterbore: `Dc/2` for `0 <= z <= hc`, then `D/2` down to `h`;
- with a countersink: `max(D/2, Dk/2 − z tan(β/2))` for `0 <= z <= h`;
- with no head: `D/2` for `0 <= z <= h`;
- below a blind hole with a cone tip: `D/2 − (z − h) tan(α/2)` while that is positive. With a flat tip, nothing below `h`;
- for `"through"`, `h` is infinite and there is no tip.

The result is `S −* (T_1 ∪ T_2 ∪ ...)`, one tool per placement. Every tool starts on the body `S` the step was given, not on what an earlier placement left.

**The start face.** A hole starts on a face and goes one way. Its start face is the nearest to `p` of the faces that the axis crosses, in the face or in an opening of it, and that the drilling direction enters there. `p` is a number somebody wrote, and a point a little above or under a slanted face means that face. So the rule asks which face is nearest and never whether `p` is on one:

- a face within 0.001 mm of `p` along the axis is the start face;
- for `p` inside the material it is the first face met on the way back from `p` against `ŵ`;
- otherwise a face below `p` counts always, and one above `p` only where `p` is in an opening of it and the material round the opening goes up to it from the level of `p` without a break. A roof over `p` is no start face.

Faces that meet at the place, as the two sides of a groove, start the hole together. Where no face is found, nothing above depth 0 is cut.

Above depth 0 the tool takes, on each line along the axis within `r0`, the points between depth 0 and the start face, where the start face rises above depth 0. A plane counts beyond its trims. A curved start face goes on over smooth and outward edges. Everything else above depth 0 stays:

- a flat start face square to the axis has nothing above depth 0 to clear when `p` is on it;
- a slanted or curved one loses the lip that rises within the mouth;
- what stands in front of the start face, across open space, is never cut;
- a wall beside the mouth is cut below the start face and not above it, so a head wider than its pocket leaves the pocket's walls standing.

Where nothing stands in front of the start face, this is the same cut as that of a tool without an upper end, and it is built that way.

**Names.** `{"hole": {"at": <placement id>, "part": <part>}}` with part:

| `part` | Surface |
|---|---|
| `start` | the flat the tool starts with, where a wall beside the mouth leaves some of it |
| `entry` | the cylinder of radius `r0` above depth 0 |
| `counterbore_wall`, `counterbore_floor` | the counterbore's cylinder and its flat floor at `hc` |
| `countersink` | the countersink cone |
| `wall` | the cylinder of diameter `D` |
| `floor` | the flat floor at `h` for a flat tip, or the planar annular ledge at `h` where the head's remaining radius exceeds the cone tip's starting radius |
| `tip` | the point cone, cone tip only |

A part exists only where it bounds the result. `entry` appears only where the start face rises above the placement point within `r0` of the axis. Faces of `S` keep their origins. The structural check rejects parts a hole cannot make, such as `floor` on a through hole.

For a blind hole whose countersink or counterbore has not narrowed to `D/2` at `h`, the cone tip still starts at radius `D/2` as defined above. The planar annulus between those radii carries `floor`, including when `tip` is a cone. This records the naming decision without changing the tool's point set.

**Impossible.** `D <= 0`, `h <= 0`, `w = 0`. `α` or `β` outside `(0, 180)`. `Dc <= D`, `Dk <= D` or `hc <= 0`, where the head would have no width or no depth.

Choices:

- **The tool goes above the placement point as far as its start face does.** A hole started on a slanted or curved face then leaves no lip, and a hole on a pocket floor or between two plates leaves what stands in front. A tool that starts exactly at depth 0 needs its start point placed by hand above every face that is not flat. A tool without an upper end would also drill whatever stands in front of the start face. To drill several plates, start on the first one.
- **Placements are points and directions, not positions on a named face.** A hole then depends on no face's frame, and moving the face does not move the hole by surprise. The alternative is a face reference plus 2D coordinates. The hole would follow its face, but the language would need a rule for each face's 2D frame.
- **One step holds several placements, each with an id.** A bolt circle is one feature, and deleting one hole keeps the others' names. The alternative is one step per hole. That is simpler, but a bolt circle of twelve holes becomes twelve steps.

Both kernels implement the named hole operation from these axial bands, including through holes, flat and conical blind tips, counterbores, countersinks and their surviving origins. The B-rep first bounds every face over the mouth. Where none stands in front of the start face it uses a finite construction cap excluded by the target's defining bound. Otherwise the tool starts in the open space between the lip and what stands in front, which is the same cut, and where a wall beside the mouth leaves none, on the plane of a flat start face. A curved start face with a wall beside it within `r0` refuses with `hole.start-beside-wall`. The field finds the same start face from its own values: along a pattern of lines over the mouth its value can change sides only where a line crosses the surface of one of its faces, so one value between each two crossings tells the line. It refuses with `field.hole-start` where a start face that is not one plane has something in front. Strictly disjoint parallel tools can be subtracted as one compound; other placements are subtracted successively. The field compiles the same defining bands into independent analytic cells, not a B-rep. Inherited general cone/torus intersection gaps remain unfinished work.

Standard 118-degree blind drill points and 82- and 100-degree countersinks build at the exact slopes of [section 1.3.2](#132-wall-slopes) within the unchanged 100,000,000 request allowance. Construction retains the defining meridian stations and coaxial circular sections, including real annular floors when a head is shorter than its transition depth. Planar first-hit extrusions and separated single-branch stock-quadric caps are implemented; general non-planar limits remain an unfinished reduction.

**On a body with stored tolerances.** An imported part that is not exact, and a body after a numerical fillet, bend or twist, take the same hole step with every depth, tip and head. The tool is placed where the recipe puts it and never moved. It may lean, cross edges and older holes, touch a wall, end level with a face, and leave through any surface. The result is `EvaluationOutcome::Tolerant`, which states its tolerance and is never exact. The tolerance bounds the whole length of an edge against a plane, cylinder, cone, sphere or torus, and is sampled on every span of the edge against any other surface. See the [measured results and what still refuses](evidence/tolerant-holes.md).

### 4.4 Boolean

| Parameter | Value |
|---|---|
| `kind` | `"union"`, `"subtract"` or `"intersect"` |
| `target`, `tool` | bodies `A`, `B` |

**Definition.** `A ∪* B`, `A −* B` or `A ∩* B`, regularised (section 1.4). `A` and `B` may be the same body.

**Names.** None made. Rules 2 to 4 of section 3.2 name every face.

**Impossible.** Only a result that touches itself (section 1.5).

- **One tool per step.** Each step is then exactly one set operation. The alternative is a list of tools. That is shorter for many unions, but the step's naming would need a rule for the order of its tools.

**B-rep continuation after a numerical fillet.** Use `subtract` or `union` with an exact solid tool. The [same numerical source rules as for fillet](#45-fillet) apply to the target. For a linear or circular pattern of a cut, use the patterned exact tool as described in [section 4.13](#413-pattern). An intersection, a tool that itself has stored tolerances, and a union with a tool of several lumps run on the body with its stored tolerances, by the rules of [section 4.18.3](#4183-steps-after-a-part-that-is-not-exact), and give `EvaluationOutcome::Tolerant`. So does any Boolean on a body made by a form, bend or twist. An empty tool refuses with `features.tolerant-input`.

This construction cuts planes, cylinders and tori. It accepts clean crossings and supported planar contact where the tool stands on or starts flush with a target face. A disjoint subtraction keeps the target geometry and face names and can update its edge tolerances. A union or subtraction must leave one closed shell. Long sections with very low curvature can exceed the tracing or closed-section search limits and refuse. See the [construction rules and refusal codes](../crates/catallax-features/src/boolean_tolerant.rs).

When the target retains a [fitted curvature corner patch](#453-curvature-continuous-fillets), `subtract` and `union` run on the body with its stored tolerances, as a [hole](#43-hole-and-countersink) does, with any tool. The result is `EvaluationOutcome::Tolerant`.

### 4.5 Fillet

| Parameter | Value |
|---|---|
| `body` | `S` |
| `edges` | edge selection |
| `radius` | `r` |
| `overflow` | optional `"roll_over"`, the default, or `{"keep_neighbours": limits}` under section 4.5.1 |
| `corner` | optional `"cliff"`, the default, or `"smooth"` under section 4.5.1, or `"curvature"` under section 4.5.3 |
| `setback` | optional `σ`, positive, with `"corner": "curvature"` only; `3r/2` when absent |
| `fit` | optional `"reduce"` or `"taper"` with `"corner": "curvature"` only; by default the setback must fit |

**Definition.** Take one chosen edge `e` between faces `A` and `B`. Call it convex where the material angle across `e` is less than 180 degrees, and concave where it is more. An edge whose angle is 180 degrees along its whole length is smooth and has no blend; an `"all"` selection leaves smooth edges out. Let `σ` be the **spine**: the centres `c` at distance `r` from both `S_A` and `S_B`, on the material side for a convex edge and on the outside for a concave edge, in the component that runs along `e`. Each centre touches `S_A` at a foot point `a(c)` and `S_B` at `b(c)`. The **blend surface** is the union, over `c` in `σ`, of the shorter arc from `a(c)` to `b(c)` of the circle about `c` of radius `r` in the plane through `c`, `a(c)` and `b(c)`. The **blend region** `W_e` is the union, over the same `c`, of the part of that plane enclosed by the arc and the curves of `S_A` and `S_B` back to `e`.

The rolling ball `B(c, r)` touches `A` and `B` and rolls along `σ`. Where the edge ends at a vertex with a third face `C`, and the blend surface crosses `S_C` transversally, the blend continues along the spine's extension and is cut by `S_C`.

The result is `(S −* ∪ W_e over convex edges) ∪* (∪ W_e over concave edges)`. Every chosen edge uses the same `r`, and all edges are blended at once, so their order does not matter.

Exactness: two planes give a cylinder. Two parallel cylinders meeting at a straight generator give a cylinder, and so does a cylinder meeting a plane parallel to its axis. A plane and a perpendicular cylinder give a torus, and so does any circle where two surfaces of revolution about one axis meet: planes normal to it, and cylinders, cones, spheres and tori about it. A plane and an oblique cylinder meeting at a closed ellipse give an exact rational surface of degree (4, 2). A plane cutting a cone in a closed ellipse gives one of degree (6, 2); its rail on the cone is a row of that surface, exact but no conic. Any other blend between two curved faces has no closed STEP form. Both kernels hold it exactly by this definition, and only the STEP file approximates it (PRD section 3.1). A closed ring between two nonparallel cylinders, with the narrow one passing cleanly through the wide one, is such a blend. The B-rep holds its definition and a rational band of degree (9, 2) fitted to it, with a recomputed bound of 100 nm where the fit reaches that and 1 um at most, and rails exactly on the two cylinders. So is a closed ring where a cylinder passes cleanly through a sphere off its centre. Its band is of degree (8, 2), with the same bounds, its cylinder rail exactly on the cylinder and its sphere rail exactly on the sphere.

**Names.**

- `{"blend": {"edge": <edge name of e>}}` for the blend face;
- `{"corner": {"vertex": <vertex name>}}` for a patch where blends meet at a vertex, see section 7.2;
- `A`, `B` and `C` keep their origins.

**Impossible.** `r <= 0`, section 1.5, or incompatible explicit keep-neighbours constraints under section 4.5.1. Foot points leaving the trimmed faces are valid roll-over geometry, not proof of impossibility.

Strips that share no vertex build together when the regions they change stay apart, whatever their complete cylinders, tori and cones do beyond them. The B-rep bounds a straight strip by the hull of its two end sections, which reach to where its contacts meet a neighbouring strip's, an arc strip by the hull of its arcs less the cylinder inside them, and a whole ring by its turned section, and proves two regions apart by a plane or by one lying in the other's bore. Chamfers use the same test. Where the rounds of two edges meet on a face, the refusal names both edges and the radius at which they meet. That is `fillet.unsupported-overflow`, or `fillet.radius-too-large` with the same radius when a contact also leaves its face.

The B-rep refuses `fillet.radius-too-large` when a strip construction fails and the radius reaches or exceeds a proved strict regular-contact limit, or one contact curve lies wholly outside its face past a sharp boundary. Equality can leave a singular centre path, such as tangent offset shadows, rather than no centres at all. The refusal carries the limit when the proof gives one. This does not construct the singular continuation or put the radius on the impossible list above: roll-over still defines a result. A regular-contact proof does not relabel cases already singular at radius zero.

A convex partial oblique cylindrical rim can end on a vertical plane through the cylinder axis.
The B-rep retains one exact pipe-plane section shared by the blend and wall at each end.
STEP numerically qualifies its end parameter maps and marks the export approximate, as described in [the verification exchange](VERIFY-INTERFACE.md).

These refusals state the contact upper bound exactly when it is rational, or as a certified enclosure otherwise. Offset-contact failures name their source supports; a contact proved wholly outside a trimmed face names that face. The older `radius limit` number remains a hint rounded down to three decimals. It is not the exact bound or a proved fitting radius. `maximum unknown` means the builder has not proved the largest radius that the complete operation can build, including continuation and corners. Coverage refusals without a bound say `maximum unknown` too. This diagnostic rule changes no geometry or recipe version.

One singular continuation is built. Take a shell of two faces of revolution about one axis that meet only along two circles, both selected and convex, in version 4 or 5. If the radius equals the inscribed radius of their meridian section exactly, the two supports' offsets touch at one centre circle. Both rings' balls reach it with contacts at opposite ends of a diameter. Each ring keeps the half tube on its own side, the one-sided limit of its homotopy. The two halves form one whole ring torus, which replaces the shell. They share both contact circles. Both input faces are consumed by both blends. A convex shell must be the only shell of its lump, and a concave shell must be a void of the body's only lump, so nothing else lies in the rounded region; otherwise the B-rep refuses `fillet.unsupported-overflow`. Other configurations at that radius keep the radius refusal.

- **The rolling-ball definition, as the PRD states it.** It is a pure function of the two surfaces and `r`, and the field kernel can evaluate it exactly because the recipe names both faces. The alternative is the morphological opening `(S ⊖ B_r) ⊕ B_r`. It is fully defined at every corner, but it rounds unselected convex edges too and can remove thin material.

**B-rep continuation after a numerical fillet.** A rolling-ball fillet can round an edge between two planes or between a plane and a cylinder whose axis is parallel or normal to the plane. The source can be a numerical fillet or a chain of supported Booleans, fillets and chamfers on it. After a hole, a fillet or chamfer is built within the stored tolerances and the result is `EvaluationOutcome::Tolerant`. On a body made by a form, bend or twist the round or bevel is built by the rules of [section 4.18.3](#4183-steps-after-a-part-that-is-not-exact), and the result is `EvaluationOutcome::Tolerant` too.

Select edges by their physical faces. A circular rim split across charts counts as one edge when matching references and ranking candidates by `near`. Chart joins within a periodic face are skipped, and artificial rim endpoints do not count for `touching`. When `near` ranks multiple candidates, the chosen edge's upper distance bound must be below every other candidate's lower bound. Overlapping bounds that prevent this choice cause `recipe.ambiguous-reference`.

At an open end, a plane or cylinder must cut the round at a vertex where three edges meet. A round can also continue tangentially across chart boundaries at a rim. An edit that needs to cross a seam used twice by the same face refuses with `fillet.tolerant-end`. Untouched faces keep both uses of their seams.

The round stays within the selected blend region and requires clearance from other geometry. Use the default `roll_over` and `cliff` options for ordinary rounds. See the [curvature corner rules](#453-curvature-continuous-fillets) for `"corner": "curvature"` on this path. This construction stops at its end faces and supports no sharp-corner junctions. `keep_neighbours` and `smooth` refuse with `features.numerical-fillet-closure`. Prefer named edges when `"all"` would select unsupported geometry. See the [construction rules and refusal codes](../crates/catallax-features/src/boolean_tolerant/blend.rs).

#### 4.5.1 Ends, corners and overflow

Version 4 uses `roll_over` by default. Continue the selected blend across neighbouring input faces when a contact foot reaches a trimming boundary. The neighbouring face can be trimmed away completely. The alternative `keep_neighbours` mode supplies explicit setback limits and preserves those neighbours. Neither mode may be chosen from a size heuristic.

Use a radius homotopy `ρ = λ r`, `0 < λ <= 1`, starting at the selected input edges. At a regular contact, centres satisfy `|c-a| = |c-b| = ρ`, `c-a` and `c-b` are normal to their contacting input supports, with the convex/concave material sides specified in section 4.5. Retain the contact sheets whose limit at zero is the selected edge and follow their oriented continuation. On a contact sheet, stay with the same pair of source faces until a foot reaches a trimmed boundary. At that event replace that foot's face by the adjacent input face, following the same continuous centre/foot limits and material sense. Do not start another edge run merely because it is connected to a selected vertex. If an event has several continuations with those limits, retain all and trim their hidden portions by the material-set rule below. Exact contact equations and domain predicates decide the event, never a sampled nearest face. The B-rep constructs one such continuation at a corner: both feet of a straight strip between planes reach an earlier mitre of two equal rounds together, both of the strip's convexity and wider than its ball. The ball rolls between the two rounds to the mitre's apex, with its centre on the ellipse where their offsets meet, and sweeps one exact rational band. Rounds of different radii there remain unsupported.

A foot can reach a face that the ball cannot roll onto. That face curves away from the ball more tightly than the ball does, so its offset at distance `r` folds back at the event. An earlier round of radius less than `r` is the common case. The contact equations then have only the folded solution, whose ball contains that face's centre of curvature. The folded solution is not a continuation. The run takes the cliff rule instead. Both feet stay on their original supports, and the run continues along its spine's extension, as in section 4.5's third-face rule. The neighbouring faces cut the extended region `W_e` through the material-set rule below. The decision uses the full radius `r`. Where the ball of radius `r` cannot roll onto the face, that run end keeps the cliff region at `r` alone. Continuations that exist only at smaller `λ` add nothing there. A round exactly as wide as the ball is not a cliff: the ball's centre stays on the round's axis. The B-rep constructs the cliff rule where a foot of a straight strip between planes reaches an earlier round of the strip's convexity, narrower than its ball and tangent to the foot's face. Each face the extended strip meets cuts it, from that foot to the other rail's end. A tangent chain stops at such a round instead of continuing over it. The independent field compiler constructs the same case (4.2a step 5): its strip runs on to the plane normal to the run that holds the other rail's end, and the narrower round cuts it. Where both feet reach such rounds at once, as under an earlier mitre, it runs on to the plane both rounds roll on, and both cut it. Where both rounds of an earlier mitre are exactly as wide as the ball, the material-set rule below gives the trihedral corner of the run's two planes and that plane, less the ball, and the field builds that corner. Where both are wider than the ball, the field rolls it over the mitre as the B-rep does, its centre on the quarter ellipse where the rounds' offsets meet, and names the band after the run's end vertex. Where every edge is chosen and both rounds are exactly as wide as the ball, the seam between them is a chosen edge too, but the only ball one radius from both rounds on their material side is the corner's own, and the seam lies inside the corner's cell, so it gets no round of its own; both kernels build it so.

At a selected multi-edge junction, join the active contact sheets through their common higher-contact strata. A centre with three or more simultaneous contacts contributes the portion of its sphere whose directions lie in the spherical convex hull of its active contact normals on the appropriate material side. Here spherical convex hull means the unit vectors in their positive cone, restricted to the same local material sector as the incoming sheets. This supplies the vertex patch; it is not a fitted spline through trim points. At three independent convex planar faces with equal radii, it is the sector of the sphere about the three inward offsets, bounded by the shorter great-circle arcs between the contact normals. Contact sheets and these spherical sectors are an envelope construction: retain only patches exposed on the boundary after all selected contributions have combined. Tangential contacts use the one-sided limits of the same sheets; coincident contributions merge. A vanished contact branch makes no new envelope beyond its collapse; the material already consumed or added by its affected region remains consumed or added.

For a partial selection, the active normals come from the selected runs and their continued contact sheets. A ball touching an additional unselected face does not by itself activate that face. At a convex planar junction, its affected region is the part of the input material inside the translated positive cone of those active normals and outside the common ball. The tangent input support planes bound this cone cell. A boundary of the cone with no incoming active sheet closes against its plane through the ball centre. This planar cliff is part of the default result, not a construction cap to discard.

For example, selected edges A/B and B/C can meet at a four-face vertex with an unselected face D. If their common ball also touches D, use the active A/B/C cone, not the A/B/C/D cone. Close the exposed A/C side against the plane through the centre spanned by the active A and C normals. Do not create an A/C run or round the unselected A/D and C/D edges. D and those unselected edges stay sharp until the combined affected regions cut them. The spherical patch and any exposed cliff face carry the original vertex's `corner.vertex` name.

The optional `corner` policy is accepted from version 4. Version 3
rejects an explicit policy. `"curvature"` and its `setback` need version 5 or later
and are defined with the optional transition `fit` in section 4.5.3. Absence and `"cliff"` retain the exposed-side
cell rule above. `"smooth"` instead continues a regular radius-`r` contact
sheet from an exposed side of the active normal cone. Its two contacts are
on that side's bounding source supports. Follow the component leaving the
common centre away from the other active supports into the junction gap,
using the same material sense, contact equations and trim-event rules as an
incoming sheet. Add its regularised affected region before removing hidden
patches. No smaller radius, fitted filling surface or planar wall replaces
the requested continuation. An unproved continuation remains a refusal;
the evaluator must not silently substitute the cliff result.

For the planar A/B, B/C example, smooth closure continues the A/C sheet at
the unchanged radius. Its spine is the intersection of the inward
radius-offset A and C planes, leaving the common sphere away from B. The
shorter A/C circular section sweeps an exact cylinder. It joins the
spherical A/C arc tangentially and is cut by the actual end wall D, just as
a regular strip is cut by a transversal third face. Its two contact rails
remain tangent to A and C. The cut against D can remain sharp; `"smooth"`
does not request another blend along D. The new sheet is a continuation of
the junction, not a newly selected input edge, and carries that original
vertex's `corner.vertex` origin.

Keeping the full-radius contact law makes this option independently
checkable by both evaluators. An arbitrary tangent spline could also hide
the wall, but would introduce a different point set and an unspecified
shape choice.

At a vertex where selected convex and concave edges meet, the concave blends are formed first and the convex sheets roll over them. Each concave blend leaves a boundary arc against the vertex's other faces. That arc is tangent to the convex edges it joins, so the convex sheets continue along the chain and touch the concave blend there. The patch rolling over the concave blend is the vertex's junction sector and is named `corner.vertex`. The result equals one fillet operation on the concave edges followed by another on the remaining selected convex edges and those arcs. The independent field compiler builds that second operation too (4.2a step 5): a convex chain rolls round the outside of an earlier concave round, or a concave chain round an earlier convex one, on a ring sector about the round's axis, and every patch keeps the selected edge's `blend.edge` name. The B-rep also builds an equal-radius partial mixed end where a plane/cylinder torus meets a wall tangent to its concave cylindrical support: an exact rational quartic cuts the torus against the wall, and the unselected input edge's remaining segment stays sharp. Other partial mixed ends retain their typed coverage refusals.

For each active convex sheet, `W_e` is the swept region between the input boundary chain and the inward envelope; for a concave sheet it is the region between that chain and the outward envelope. Continue the oriented region as its contact faces change, including the vertex sectors above. Take the union of its affected regions over `0 < λ <= 1`, so material does not reappear when its last contact sheet collapses. The result remains `(S −* union W_convex) ∪* union W_concave`, all selections at once. Overlapping additions/removals therefore have the same order-independent set meaning as section 4.5. The boundary is the boundary of that regularised set, not every patch generated by the parametrisation. A fully consumed solid is empty. A parameter fold, a tangential end or loss of an input face is not itself impossible geometry.

In `keep_neighbours`, `limits` is a list of `{edge, at, setback}` records. `edge` is an edge reference resolving to one selected input edge, `at` is one of its endpoint vertex names, and positive `setback` is distance along that edge from the endpoint. The two ends may have different setbacks; a ring has no ends and cannot have such a record. Stop the run at each specified station and close its affected region against the plane normal to the edge there, keeping the side toward the remaining run. A limit on a nonsmooth station must choose a smooth subedge explicitly. The planes are part of the definition, not approximate construction caps. Every unselected neighbouring input face must survive with its whole trimmed point set and original origins. If the specified radius and limits cannot satisfy that preservation, or the two stations leave no run, the simultaneous constraints have no solution. Report that incompatibility; never reduce the radius, move a station or switch modes. Missing/ambiguous endpoint references are recipe errors. Arc-length stations on general curves may need certified derived definitions beyond algebraic `Real`.

The parser accepts the fillet `overflow` field in versions 4 and 5. Each `at` uses the existing vertex-name object, `{"faces": [origin, ...]}`, not an array of origins. Distances remain exact number strings. Structural checks validate positive setbacks and earlier-step origin names; resolving a selected edge and its endpoint is a geometric check. The B-rep constructs one straight plane/plane run with explicit limits at both endpoints when its exact tangent-triangle hull is strictly clear of every other input support. It subtracts the station-clipped affected region for a convex edge and adds it for a concave edge. Shared exact circle arcs close the cylinder against the two station planes, whose faces keep the endpoint `corner.vertex` names. Asymmetric limits follow endpoint names, not record order. Conflicting stations, a non-endpoint limit and stations leaving no positive run refuse `fillet.incompatible-setbacks`; unsupported contact or preservation proofs retain `fillet.unsupported-overflow`. The independent field compiler still refuses this mode explicitly rather than dropping the limits or substituting roll-over.

In `roll_over`, the B-rep also builds one straight plane/plane run whose two endpoints are three-face vertices with plane end walls normal to the edge. Its affected region is the exact tangent-triangle prism cut by those end-wall planes, subtracted for a convex edge and added for a concave edge. Every other input support must be strictly clear of the prism's hull or touch it only along a contact rail. That proof keeps each foot in its closed face for every radius up to the requested one, so no continuation event occurs. A foot may reach the far boundary of its face exactly at the requested radius. The face is then consumed and reported under `consumed`, `by` the blend origin. For a convex selected edge, a foot can also reach a whole straight boundary edge of its face before the requested radius. When that edge is convex and not tangent, and the same proof holds at the event radius, no contact branch continues: the old foot normal is not normal to the next face, and a ball inside the material cannot rest on a convex edge. The union of regions then stops at the event, so the B-rep builds the region at the event radius, keeps the declared radius as the definition's `requested_radius` and reports the consumed face. An event at a concave edge, where the ball could roll on, still refuses, and so does any such event of a concave selected edge, whose outside ball can keep touching a convex boundary edge; this construction is not tried for other runs.

Every exposed edge-run patch keeps `blend.edge` for the originally selected input edge, including after roll-over. Junction sectors and setback closures use `corner.vertex` for their original input vertex. Surviving input faces keep their origins; merged contributions union origins. The operation also reports `consumed`, sorted canonically: records with `source`, the origin set of an input face removed completely, and `by`, the origins of the blend/corner patches or affected regions that consumed it. If several input faces share the same origin set, coalesce identical records and union `by`. This history does not put a vanished source origin on a new face or make a stale face reference succeed. A fully consumed result still reports its history.

`fillet` retains one constant radius per operation. Different constant radii use separate, explicitly ordered operations; each resolves its own input edges and preserves its own history. Version 5 writes variable-radius intent as `fillet_variable` under section 4.5.2, never as a sequence of guessed constant radii.

Roll-over was chosen because reaching a neighbour does not make the requested geometry impossible. Explicit limits retain the local alternative when preserving that neighbour matters. Algebraic contacts fit `Real` and `RealPoly`; the complete continuation, canal, spherical-sector and trimming proof paths remain implementation work on deferred derived carriers. These equations and branch rules must be shared by both evaluators.

#### 4.5.2 Variable-radius fillets

Version 5 adds `fillet_variable`. Versions 3 and 4 reject it. The B-rep
constructs the exact planar-contact family described below. A parser round trip
alone is not a geometry or proof pass.

| Parameter | Value |
|---|---|
| `body` | input solid `S` |
| `edges` | nonempty list of `{edge, from, radius}` records |
| `edge` | an edge reference resolving to exactly one open input edge |
| `from` | the vertex name of one endpoint of that edge |
| `radius` | a tagged radius law, initially `{"kind":"linear","start":"1","end":"2"}` |

`from` fixes the law's direction independently of carrier orientation, face-list
order, storage ids and tessellation. It must resolve to exactly one endpoint of
the selected edge. Closed edges need a separately authored periodic station
contract and are not expressible by this operation.

Let `u` be normalized arc length along the original input edge, with `u = 0` at
`from` and `u = 1` at the other endpoint. A linear law is
`r(u) = (1-u) start + u end`, in millimetres. Both values must be non-negative,
and at least one must be positive. Zero at either end is an exact collapsed end,
not a small positive replacement. Equal positive endpoints specify a constant
law. Unknown law kinds and fields are rejected rather than silently sampled.
The tagged law admits later law kinds without changing this spelling.

For a regular station `e(u)`, take ball centres `c(u)` in its normal plane,
`(c(u)-e(u)) dot tangent(u) = 0`, at distance `r(u)` from both contact supports,
with the same material-side and zero-radius continuation rules as section 4.5.1.
At each station use the shorter contact arc of the circle about `c(u)` with
radius `r(u)` in the plane through the centre and its two contact feet, as in
section 4.5. The blend surface is the union of these arcs. This specifies the
radius of the contact section, not the envelope of spheres with varying radii;
those are different constructions when `r` changes.

Use the radius homotopy `rho(u) = lambda r(u)` and regularised affected-region
rules of section 4.5.1. At transversal end faces, extend the endpoint tangent and
the linear law by its endpoint slope while the radius is positive, then cut by
the actual end support. A zero-radius endpoint terminates at its limit vertex.
At a junction of selected edges, all incident endpoint laws must have the same
radius; incompatible values are an error, not a list-order choice. Distinct
references that resolve to the same edge are also an error. Repeated identical
references, empty lists, negative endpoint radii and identically zero laws fail
the structural recipe check. Endpoint incidence, selector uniqueness and
junction compatibility require geometry checks in the evaluator.

The default is `roll_over` with no size-dependent policy switch. This operation
does not yet spell explicit keep-neighbours limits. It preserves `blend.edge`,
`corner.vertex`, surviving input origins and consumed-face history as in
section 4.5.1. Construction must retain the law and its oriented input domain,
prove complete trims and zero-end incidence, and bound every represented face
against this contact-section surface under the existing whole-result and
100 nm target rules.

The nonconstant B-rep constructor supports disjoint straight convex
plane/plane runs on one checked convex polyhedral skin. Each endpoint is a
three-face vertex with a planar end support normal to the selected edge.
The complete tangent-triangle hull must stay inside the input material and
strictly clear of nonincident neighbours; selected affected regions must be
separated. This proves that no unhandled continuation event occurs. The exact
degree-(2,1) rational band retains the original supports, directed edge and
linear law. Its two rails and positive-radius end circles are shared physical
edges; a zero end reuses one input apex vertex, with no physical zero-length edge.

Disjoint constant and nonconstant laws can share this construction. If every
law is the same positive constant, the existing scalar constructor handles the
operation and preserves its consumed-face history, including a face-limit
contact. Curved or nonconvex input skins, oblique end supports, interacting
nonconstant runs and unproved overflow are typed refusals of this exact
constructor, not impossible-geometry verdicts.

Through the numerical outcome, the application's build fits one open edge
that the exact constructor refuses, on curved, concave or oblique-ended
supports. The rolling-ball walk keeps each centre in the edge's normal plane
and offsets both supports by `r(u)`, where `u` is the share of the edge's
arc length. Each section is the contact circle of that radius. Past an end
the walk extends the law by its end slope, and the end support cuts the
strip. A zero end, a closed edge and several selected edges refuse by name.
The fitted face carries sampled checks against the walked stations, not a
whole-face bound. See the [whole-face identity and consumer
proof](archive/research/fillet-coverage.md#exact-linear-construction).

- A separate operation leaves the scalar `fillet` contract and saved recipes
  unchanged. Extending the scalar field with guessed samples would hide both
  orientation and interpolation, and could change the requested solid.

#### 4.5.3 Curvature-continuous fillets

Version 5 adds `fillet_g2`. Versions 3 and 4 reject it.

| Parameter | Value |
|---|---|
| `body` | `S` |
| `edges` | edge selection |
| `radius` | `r`, positive |
| `fullness` | optional `w`, `0 < w <= 5/4`; 1 when absent |

**Definition.** Take a chosen edge `e` between `A` and `B`, its spine `σ` and the feet `a(c)` and `b(c)` of the ball of radius `r`, as in section 4.5. The blend surface is the union, over `c` in `σ`, of a curvature-continuous section from `a(c)` to `b(c)` in place of the circular arc. The section is SMLib's blend curve of continuity 2 (`SmBlendCurveCrossSectionFSG::CreateSurfaceFromCurves`): the degree-5 polynomial curve `q(t)`, `0 <= t <= 1`, with

- `q(0) = a` and `q(1) = b`;
- `q'(0) = m T_a` and `q'(1) = m T_b`, where `T_a` and `T_b` are the circular arc's unit tangents at `a` and `b`, running from `a` to `b`;
- `q''(0)` equal to `m^2` times the second derivative at zero of the curve on `A` through `a` with initial velocity `T_a` whose surface parameters run in a straight line (SMLib's `SmSurface::ComputeHigherOrderDerivs`), and `q''(1)` the same on `B` at `b`. On a plane both are zero.

The length `m` is SMLib's fairing rule (`SmBSplineCurve::FairBlendCurveDerivatives`) times the fullness: `m = 3 t w`, where `t` is the smallest positive root of `|a + t T_a - (b - t T_b)| = t`, the length that makes the three legs of the cubic Hermite polygon equal. `W_e` is the region between the blend surface and `e`. The result combines the regions as for `fillet`.

Between two planes the arc tangents meet at the edge station `p`. Both feet are `s = r cot(α/2)` from it, where `α` is the material angle, and `t = 2 s sin(α/2) / (1 + 2 sin(α/2))`. The section is then the Bezier curve with controls `a`, `a + λ(p - a)`, `a + 2λ(p - a)`, `b + 2λ(p - b)`, `b + λ(p - b)` and `b`, where `λ = 6 w sin(α/2) / (5 (1 + 2 sin(α/2)))` rounded down to a multiple of `2^-52`. The rounding stays within SMLib's own binary64 precision. It keeps the controls rational wherever the feet are, and no foot, tangent plane or rail curvature depends on `λ`. The first three controls lie on `A` and the last three on `B`, so the blend meets each plane with the plane's tangent plane and the plane's zero normal curvature: curvature continuity, G2. A circular fillet meets them with curvature `1/r`. Because `12 sin(α/2) / (5 (1 + 2 sin(α/2)))` is below 4/5, `2λ < 1` whenever `w <= 5/4`, and every section lies in its tangent triangle `a p b`. Along a straight edge the surface is the ruled surface between the end sections, as SMLib builds it (`SmBSplineSurface::CreateRuledSurface`): an exact degree-(5,1) patch.

**Corners.** Take a vertex where three chosen edges end between three plane faces square to each other. The three blends end on their sections through the centre `o` of the ball of radius `r` that touches all three faces, and a patch closes them. Let `A`, `B` and `C` be the ball's feet on the faces. With `o` as origin, `r` as unit and the directions to the feet as axes, the section from `A` to `B` is `c_AB(s) = (β(1 - s), β(s), 0)`, where `β` is the quintic with Bezier controls 0, `λ`, `2λ`, 1, 1, 1 and `λ` is the step above at a right angle. Sliding one section along the other from their shared foot gives the surface `S_A(s, t) = c_AB(s) + c_AC(t) - A`, and `S_B` and `S_C` likewise. `S_A` holds the two sections through `A`. A section leaves its foot along the other blend's edge with no curvature, so along both sections `S_A` has the tangent plane and curvature of the blend that ends there. All three surfaces are graphs over the plane through `o` square to `A + B + C`, with heights `h_A`, `h_B` and `h_C`. The patch is the graph of

`h = (m_A^4 h_A + m_B^4 h_B + m_C^4 h_C) / (m_A^4 + m_B^4 + m_C^4)`,

where `m_A` is the mean of the first coordinates of the points of `S_B` and `S_C` over the same point of the plane, and `m_B` and `m_C` likewise. On the section from `A` to `B` the surfaces `S_A` and `S_B` meet and `m_C` is zero. So the patch ends on the three sections, and beside a section the surface that does not hold it counts for nothing up to third order: the patch meets each blend with the blend's tangent plane and curvature. Faces count as square when the absolute cosine of the angle between each pair of normals is at most `10^-9`.

`fillet` uses the square patch at fullness 1 with `"corner": "curvature"`. On an exact body each patch closes exactly three strips between square planes. The strips must all be convex or all be concave. A selection outside these limits refuses with `fillet.unsupported-corner`. Where fewer than three chosen edges end at each vertex, `"curvature"` uses the default corner behavior on both exact and tolerant bodies. On a body with tolerant entities, a selection with at least three edges ending at one vertex refuses with `fillet.unsupported-corner`.

Each strip that ends at the patch passes from the ball's arc into the corner's section within the setback `σ`, measured along its edge from the vertex. Other strips keep the ball's arc throughout. The patch starts `r` from the vertex. From there to about `r + (σ - r)/3` the blend's section is the corner's. From `σ` on it is the arc. Between them its weighted controls are `1 - μ` of the arc's, raised to degree 5, plus `μ` of the corner section's. `μ` falls from 1 to 0 by the step made of three cubics that meet a quarter and three quarters of the way along with their first two derivatives, both of which are zero at its ends. The step runs in the guide parameter. The fitter rounds the setback station towards the vertex on a grid of binary fractions of the guide's domain. It rounds the parameter gap back to the start of the step to a multiple of sixteen grid intervals.

A strip can meet a patch at either end or both. A setback can occupy the edge length, or half that length if both ends have patches. If any setback would overrun its edge, `"fit": "reduce"` shortens all the transitions to the shortest available run. `"fit": "taper"` shortens just the ones that overrun, each to its own available length. Neither changes the ball radius. For example, with `r = 2`, `σ = 8` and edge lengths 60, 40 and 5, reduce uses 5 on all three edges; taper uses 8, 8 and 5.

**Names.** As section 4.5: `{"blend": {"edge": <edge name of e>}}` for the blend face and `{"corner": {"vertex": <vertex name>}}` for a corner's patch. `A`, `B` and the end faces keep their origins.

**Impossible.** `r <= 0`, `w <= 0`, or section 1.5. A fullness above 5/4 is a recipe error: past it a section's middle controls can pass the edge where the two faces are nearly flat. When a patch is needed, the setback must exceed `r` (`fillet.setback-too-short`). An overrun without a fit option, or no room past `r` even with one, gives `fillet.setback-too-long`. The evaluator keeps these refusal codes when the fitted path follows an exact refusal. A `setback` or `fit` without `"corner": "curvature"` is a recipe error.

**Construction.** The B-rep builds straight convex edges between planes of one valid convex polyhedral shell. Each edge ends at three-face vertices whose third faces are planes normal to the edge, the tangent-triangle prism must be strictly clear of every other face, and the selected prisms must be apart. These are the conditions of the variable-radius constructor (section 4.5.2), whose exact feet the section reuses. The blend face is an exact rational patch whose edges are the two contact lines and the two end sections. Other input refuses by name: `fillet.unsupported-g2-contact` for curved faces, concave edges or a nonconvex shell, `fillet.unsupported-end` for other edge ends, `fillet.unsupported-corner` where two bands meet and `fillet.unsupported-overflow` where a band reaches another face.

Through the numerical outcome, the application's build fits one open edge that this constructor refuses, on curved or concave supports or with oblique ends. The rolling-ball walk gives each station's contacts and arc tangents. The section is the quintic above, with `q''` at each contact taken from the support's own straight parameter line through it: on a cylinder, crossed square to its axis, that is `m^2/R` towards the axis. The end supports cut the strip. A blend that ends on a plane square to its edge ends on its own section there. An edge that continues tangentially into an unblended edge refuses before the walk because no face cuts the strip off there. The application reports the exact constructor's code and includes the fitted cause in the detail.

A cylinder tangent to a strip's support can cut a `fillet_g2` strip if the cylinder has a closed circular rim and holds no tangent continuation of the chosen edge. The same rule applies to a `fillet` strip with a curvature corner run. If the ordinary cut returns `fillet.numerical-spine`, the solver retries from a touching rail.

A closed edge, such as a hole's rim or a boss's root, gets a strip that closes exactly at its start on the periodic support's seam. Separate rings each get their band. For a source cylinder with one closed rim, the embedding first tries a seam from that rim to the first vertex of the other rim. The embedding checks the finite seam segment against each trim on the other rim, treating circular arcs as level lines and axial edges as meridians. A seam that reaches its end clear is left as it is, so bodies that embed without the vertex are unchanged. If a trim blocks the seam, the embedding can split an unselected arc on the other rim. For a selected ring it prefers the meridian through the circle's start. Otherwise it tries midpoints of unselected arcs in descending order of angular span, then a point inside the clear interval if the midpoint fails. It uses the same segment check for each candidate and requires the rim to fit in a one-turn chart. The new seam endpoint lies on the opposite rim. When the embedded ring vertex is within the fit tolerance of the circle's native start, the fitter walks from that start without moving the embedded seam. For a larger offset, the guide must start near the embedded seam and the strip must still close there.

The square patch's carrier is a least-squares quintic spline of its graph on whole-number knots, measured against the definition at samples: within half the fit target along the three sections, which the blends share, and within half the class cap elsewhere. Beside the patch the carrier follows the definition's own continuation, which passes the faces by up to about 2% of the radius; the face itself does not.

`fillet_g2` also fits complete fans of three to five strips on planes and cylinders where the contacts share a ball and the sections project onto one plane. The fitted graph matches the sections' positions, tangent planes and curvatures at samples. Only edges incident to a non-square corner qualify for open circular guide extension. A mixed corner on three square planes uses a fourth boundary on the shared plane. One operation can close several corners. Two strips meeting without a closing fan still need a junction. See [Boolean continuation](#44-boolean) for cuts after fitting and [P20 evidence](evidence/p20-variable-g2-fillets.md#fourth-batch-corner-fans-and-setback-fits) for measured cases.

A square three-strip patch without the extra plane boundary requires the strips to be all convex or all concave. The field kernel refuses `fillet_g2` with `field.unsupported-operation`. For `fillet`, `"corner": "curvature"` leaves the default result unchanged unless three or more selected edges meet at a vertex. There the field kernel refuses with `fillet.unsupported-corner`: the ball's own corner is not the requested patch.

- **A separate operation with SMLib's section.** Existing `fillet` recipes with the default corner keep their circular sections. Of the two reference kernels only SMLib has a curvature-continuous edge blend. OpenCASCADE's fillets have circular sections (`ChFi3d`), and its G2 tools fill N-sided holes (`GeomPlate`, `BRepFill_Filling`) rather than blend an edge. The alternative is a conic section with a rho value, as some CAD tools offer, but a conic meets the faces with tangent continuity only.

### 4.6 Chamfer

| Parameter | Value |
|---|---|
| `body` | `S` |
| `edges` | edge selection |
| `distance` | `d1`, on the face matching the first pattern of each edge reference |
| `other_distance` | optional `d2`, on the other face; `d1` when absent |
| `overflow` | optional `"roll_over"`, the default, or `{"keep_neighbours": limits}` |

**Definition.** Take one chosen edge `e` between `A` and `B`. The **contact curve** on `A` is the curve of `S_A` at distance `d1` from the curve of `e`, its intersection with the tube of radius `d1` about `e`, in the component next to `e`. The contact curve on `B` is the same with `d2`. The chamfer face is the ruled surface joining the point of each contact curve that lies in the normal plane of `e` at each point of `e`. `W_e` is the region between the ruled face and `e`. The result combines the `W_e` exactly as for a fillet, and ends meet a third face in the same way.

Exactness: two planes give a plane. A plane and a cylinder meeting at a circle give a cone.

**Names.** `{"bevel": {"edge": <edge name>}}` and `{"corner": {"vertex": <vertex name>}}`. A two-distance chamfer must list its edges, because `"all"` gives no first face. The structural check rejects that combination, and a rebuild fails an edge that matches both patterns both ways round.

**Impossible.** `d1 <= 0`, `d2 <= 0`, section 1.5, or incompatible explicit keep-neighbours constraints. Leaving a trimmed face triggers continuation onto the neighbouring face.

- **Setback measured in space from the edge.** It is the distance a user measures on the part, and on planes it equals the usual setback. The alternative is distance measured along each surface. That is the same on planes, but on a curved face it needs geodesics, which neither kernel computes exactly.

Use the continuation and regularised region rules of section 4.5.1 with distances `λ d1, λ d2` in place of radius. Each contact remains on its tube about the original selected edge and in that edge's normal section, continuing across a neighbour when it reaches a trim.

At a vertex, close the active bevels by the planar facets of the convex hull of their endpoint contacts within each local material sector. Except for the three-plane mixed mitre below, form hulls separately in the incident convex sectors of a nonconvex fan and combine their oriented regions by convex removal and concave addition. The input face tangent planes cut out the sectors at the vertex, and the input material classifies them. Keep all incident active sectors. Take tangent-plane limits on the incident smooth face branches at a singular vertex. A collapsed facet makes no face.

Where a chosen straight edge runs smoothly into a chosen arc, both bevels end on one straight section and need no corner face, so a rounded outline or a slot takes a bevel all round.

On an exact source, the B-rep supports the following cases for straight bevels between planes.

- Two bevels of the same convexity at a three-plane vertex meet in a mitre when their contacts reach different points on the third edge. The bevel that reaches farther along that edge continues over the other bevel's face. The two faces meet along the line through their rails' crossing on the shared input face.
- Three bevels of mixed convexity at a three-plane vertex meet in a mitre with no corner face. This occurs at the inner corner of an L-block when the two top edges and the inner edge are selected. Each pair meets along the line from its rails' crossing to the point all three bevel planes share. The two bevels of the same convexity continue over the third bevel's wedge. The common point must lie beyond both input faces of the third bevel and on the pair's side of their shared input face. The crossing of each pair's rails must lie on the vertex's side of the remaining bevel plane.
- Four or more convex bevels at a vertex of as many planes close with one facet when every incident edge is selected and the rails' crossings are coplanar and bound a convex polygon.
- Two bevels of the same convexity can cross at opposite ends of an unchosen edge, each alone at its end. They share one input face and both end on the other face of that edge. When the feet pass each other across the edge, the bevel faces meet along the line from their rails' crossing on the shared face to the end face. The unchosen edge disappears. The B-rep refuses exact contact, crossing ends of opposite convexities and multiple crossings that share a bevel end.

**Corner refusals.** A zero limit means the corner fails at every positive common scale of the current setback pair, as when the mixed mitre fails a side test or the crossings for a single facet are noncoplanar. When a refusal establishes a positive limit, it gives an excluded setback pair at the current ratio, using exact values or certified enclosures. A pair can bound a local check, such as the feet meeting across an unchosen edge, without establishing the largest setback that fits the whole step. The B-rep can report such a pair alongside `maximum unknown`. A coverage refusal means the current construction has no route for that corner at any size. Support limits are computed only against planes. A smaller setback may build when a curved support causes the refusal.

`bevel.edge` continues to name an edge run across neighbours. `corner.vertex` names the junction facets and setback closures. Report consumed input faces exactly as for fillet. The explicit keep-neighbours mode has the same station planes and preservation constraint. For unequal distances, overlapping references must agree on which input face receives each distance; conflicting assignments are a recipe error, never resolved by list order. Missing contact, hull, continuation or trimming proofs remain implementation gaps.

The current recipe reader rejects the `overflow` field on chamfer steps for both exact and numerical sources.

**B-rep continuation after a numerical fillet.** The [same source and physical-edge selection rules](#45-fillet) apply. A chamfer bevels edges between two planes. Each end closes against a plane or cylinder at a vertex with three incident edges. Against a plane, the closing edge is straight, including where the end plane is oblique. An edge against a cylinder refuses with `chamfer.tolerant-support`. Bevels that meet refuse with `chamfer.tolerant-end`. See the [construction rules and refusal codes](../crates/catallax-features/src/boolean_tolerant/blend.rs).

### 4.7 Shell

| Parameter | Value |
|---|---|
| `body` | `S` |
| `open` | face references, possibly none |
| `thickness` | `t` |

**Definition.** Resolve `open` against the final input body, including boolean splits and merges. Let `K` be the union of the closures of the faces not selected as open. The result is `closure interior { p in S : d(p, K) <= t }`: the material within `t` of a kept face. Distance to the empty set is infinite, so opening every face gives the empty body. Regularisation removes zero-thickness remnants.

Points near an open face but far from every kept face are removed, so the cavity reaches through the open faces. The cavity is the set of points of `S` farther than `t` from `K`. At convex edges the walls' inner faces meet sharply. At concave straight edges and vertices of `K`, the inner surface is a cylinder or sphere of radius `t`. A curved edge gives a pipe envelope. The new inner boundary is the distance level `t` wherever a cavity remains. Opposing walls can consume the cavity entirely; this is a valid result, not a thickness failure.

A proved gap between opposing walls therefore does not establish a maximum shell thickness. Existing shell and thicken coverage refusals say `maximum unknown` when no maximum is proved. A refused circular projection sector also states its exact regular carrier thickness bound, or a certified enclosure, and the named source edge whose sector reaches the axis. That bound describes the strict carrier condition, not a failure of the regularised set definition.

**Names.**

- `{"inner": {"of": <origin>}}` for the inner wall at distance `t` from a kept face;
- `{"round": {"edge": <edge name>}}` for the inner surface at distance `t` from a concave edge;
- `{"round_corner": {"vertex": <vertex name>}}` at distance `t` from a concave vertex;
- kept faces keep their origins. What remains of an open face is its rim, the ring of the face within `t` of `K`, and it keeps the open face's origin.

**Impossible.** `t <= 0`.

- **Distance from the kept faces.** This is the PRD's description of the field side: "the field measures distance from the faces themselves". It gives exactly constant thickness. The alternative is offsetting each face and extending neighbours until they meet. That matches most CAD tools, but the walls are thicker at concave corners, and section 7.3 explains why the choice matters after booleans.

Distance semantics also apply after booleans. There is no face-offset variant hidden behind a topology change. A nearest witness in a kept face's relative interior contributes `inner.of` for each of its origins. Closest edge or vertex witnesses instead generate `round.edge` or `round_corner.vertex`. All generating witnesses contribute, and maximal merged faces union their origins under section 3.2. Naming uses the input body, never the order of distance queries.

An outward closed shell is already the composition `offset(S,t) −* S` for `t > 0`. For an open outward shell, first form that composition `C`, then apply `extrude_through` to `C`, or model a cutter `T` explicitly and form `C −* T`. The cutter defines the lip and opening, including which remote wall it reaches. The recipe stores these ordinary steps and their origins; there is no automatic clipping against an infinite open-face support. The outer offset inherits source names and adds its rounds, the inner boundary inherits the subtracted body's names, and the cutter supplies its wall names. References may therefore need `near` to distinguish inner and outer copies of one origin.

This settles outward-shell construction without changing `shell` to accept negative thickness. Extending `shell.open` to infer a cutter from arbitrary curved faces would hide another geometric choice. The explicit cutter is longer to write but gives both kernels the same lip, and works after booleans. Distance computations require trimmed-face metrics; a field residual is not a substitute. Curved offsets and pipes beyond analytic reductions need derived carriers.

### 4.8 Offset

| Parameter | Value |
|---|---|
| `body` | `S` |
| `distance` | `d` |

**Definition.** For `d > 0`, `{ p : d(p, S) <= d }`. For `d < 0`, `{ p in S : d(p, outside of S) >= |d| }`. For `d = 0`, `S`.

**Names.** Each face's offset replaces it and keeps its origins (rule 5). An outward offset adds `{"round": {"edge": ...}}`, a pipe of radius `d` about each convex edge, and `{"round_corner": {"vertex": ...}}`, a sphere about each convex vertex. An inward offset adds them about concave edges and vertices. Faces that vanish are gone.

**Impossible.** Nothing beyond section 1.5. An inward offset that removes everything gives the empty body.

- **True distance, so convex edges round over.** This is the definition the field kernel evaluates natively, and offsets of planes, cylinders, spheres and tori stay in those families. The alternative is the sharp offset, where faces move and their neighbours extend to meet. Edges stay sharp, but no single distance defines the result, and faces that do not meet after extension have no answer.

### 4.9 Thicken

| Parameter | Value |
|---|---|
| `body` | body `S` whose faces are thickened |
| `faces` | face references, their closed union `F` |
| `thickness` | `t` |
| `side` | `"front"`, toward the outside of `S`, or `"back"`, toward its interior |

**Definition.** Version 4 extends normal sweeps through sharp selected joins. In the relative interior of each smooth selected face, take the outward unit normal for `front` and its negative for `back`. At an interior edge or vertex of `F`, also take the unit directions `v` for which `q` is a local nearest point of `F` to `q + ε v` for every sufficiently small positive `ε`, with that point outside `S` for `front` and inside `S` for `back`. These are the local projection normal sectors. Take the closure of this relation in `(q,v)` to include the boundary of `F`; do not add new sectors at that boundary.

Let this closed relation be `G`. The result is

`closure interior { q + λ v : (q,v) in G, 0 <= λ <= t }`.

At a convex selected edge, the front sectors fill the gap by a circular round; at a concave edge the separate front sweeps overlap and their union trims the hidden part. Back reverses these cases. A boundary rim gets only limiting directions from the selected interior, so it remains the normal-sweep wall, not a rounded distance lip. Curvature folds and overlapping sweeps are regularised as sets, never rejected merely because two parameter sheets overlap. Section 1.5 applies to a non-manifold result. The result is this solid alone, without an implicit union with `S`.

**Names.** Surviving base patches keep the selected face origins. A surviving face-normal patch at `λ=t` has `offset.of` for each contributing origin. Exposed patches from sharp-edge sectors have `round.edge`; vertex sectors have `round_corner.vertex`, using input names. The sweep of a boundary edge of `F` has `rim.edge`. At a boundary vertex, a limiting sharp-edge sector can sweep an end fan that closes the gap between rim sheets. Give that fan the union of `rim.edge` origins of its incident boundary edges. It adds no spherical lip beyond the limiting sector. Singular envelopes formed before `λ=t` by a face sweep also use that face's `offset.of`; only exposed boundary portions receive names. Coincident contributions union their origins, and buried contributions have no face.

**Impossible.** `t <= 0`, plus section 1.5. A missing selection is a reference error. Sharp selected edges, excessive overlap and disappearance of a base face are not impossible-input rules.

A two-sided thicken is two steps on the same face selection, one `front` and one `back`, followed by boolean union. Their distinct step ids distinguish both far sides without a side field in `offset.of`. Thicknesses may differ. The zero-level base is internal and vanishes wherever both sides cover it. Each half uses the definition above; the boolean handles shared boundaries and origin unions.

Projection sectors preserve the existing normal sweep on smooth faces and straight rims while closing sharp-edge gaps. Extending offset supports until they meet would produce mitres with different thickness. Rounding the entire boundary of `F` would change the rim. Algebraic input faces give algebraic normal-sector and envelope equations, but general envelopes need certified derived carriers. A singular parameter chart alone is not evidence of impossible geometry.

#### 4.9.1 Graded walls

In `catallax-recipe/5`, `shell_graded` and `thicken_graded` use the same body and face references as `shell` and `thicken`. Their `thickness` is a grade. For example:

```json
{"linear":{"from":["0","0","0"],"to":["10","0","0"],"start":"1","end":"3"}}
```

Anchors are in part coordinates, in mm. A linear grade follows the projection onto the line through its anchors and clamps to the positive endpoint values outside the anchor planes. The line can be oblique. Point and radial grades use distance to the centre or axis, with the same radius and clamp rules as graded lattice radii. A `constant` grade or a valid grade with equal endpoint values uses the scalar operation. Coincident linear anchors return `distance.grade-coincident-anchors`. Invalid radii or a zero radial direction return `distance.grade-invalid-radius`.

`thicken_graded` certifies the normal sweep of one convex planar face of an exact convex planar solid. At each source point the sweep length is the grade at that point. `side` selects the same front or back direction as scalar Thicken. The base preserves the source origins, the outer patches use `offset.of`, and edge walls use `rim.edge`. A clamp inside the face can split the outer boundary into several patches with the same origin.

`shell_graded` certifies an axis-aligned rectangular solid with an open or closed cavity. For a point in the box, each kept wall tests the inward normal clearance against the grade at that point's perpendicular foot on the source wall. The cavity consists of the points beyond the wall in every kept direction. The inner patches use `inner.of`. Outer faces and the rim of an opening inherit their source origins. Opening every face gives an empty body.

A point or radial grade can use a constant clamp when the entire selected or kept face lies within it. A radial axis in the plane of a face also gives an exact planar ramp on either side of the axis. Other point and radial ramps return `distance.grade-curved-wall-unsupported` because the exact planar wall construction cannot represent the curved offsets. Face-distance grades return `distance.grade-function-unsupported`.

Sources and selections outside the supported geometry return `distance.grade-source-unsupported` or `distance.grade-selection-unsupported`. Shell checks for positive cavity width and returns `distance.grade-clearance` when the opposing wall thickness bounds consume that width. For oblique, point and radial grades, those bounds cover each full kept source face. Both evaluators use exact planar cuts and the same work allowances as the scalar operations.

### 4.10 Draft

| Parameter | Value |
|---|---|
| `body` | `S` |
| `faces` | face references |
| `pull` | `w`, the direction the part leaves its mould |
| `neutral` | plane `N`, by `point` and `normal` |
| `angle` | `θ` in degrees |
| `keep_regions` | optional list of exact model-space points overriding neutral-plane retention |

**Definition.** For each chosen face `F`, the **neutral curve** is `ν = S_F ∩ N`. At a point `x` of `ν`, split `n_F(x)` into its part along `ŵ = w / |w|` and its part `m` perpendicular to `ŵ`, and let `m̂ = m / |m|`. The drafted surface is

`D_F = { x + s (cos θ ŵ − sin θ m̂(x)) : x on ν, s real }`.

A positive angle tilts the face into the material on the `+w` side of `N`. A plane turns about its neutral line, and a cylinder parallel to `w` becomes a cone with half-angle `θ` when the neutral plane's normal is parallel to `w`. The result is the solid bounded like `S`, with each chosen face's surface replaced by `D_F`, and each neighbouring face extended or trimmed along its own surface to meet it. Section 4.10.1 defines material selection when the arrangement changes. Swallowed neighbours disappear; old adjacency is not a constraint.

**Names.** None made. Drafted faces keep their origins (rule 5).

**Impossible.** `|θ| >= 90`. `w = 0`. A neutral normal of zero. A face whose normal is parallel to `w` somewhere on its neutral curve, or whose surface misses `N`, because it then has no draft direction. A draft that would reverse the solid, so that the replaced boundary bounds no solid. Swallowing a neighbour is allowed under section 4.10.1.

- **A neutral plane, not a parting line.** One plane defines every neutral curve, and both kernels compute `S_F ∩ N` exactly for analytic faces. The alternative is drafting about a chosen edge chain, the parting line. That follows the part's own edges, but the neutral curve is no longer planar, and the definition needs the chain's order.

**Oblique cylindrical implementation.** For a cylinder of radius `R` parallel to unit pull `a`, choose an orthonormal transverse frame `e,f`. Write the neutral normal as `n` and its axis intercept as `h0`, with `n·a != 0`. At axial height `z`, the prescribed generators give the polar section

`rho(z,u) = A(z) + B cos(u) + C sin(u)`,

where `A(z) = R + tan(theta)(h0-z)`, `B = -R tan(theta)(n·e)/(n·a)` and `C = -R tan(theta)(n·f)/(n·a)`. This is generally a limacon, not an ellipse or an oblique cone. The exact four-quarter rational chart has degree `(4,1)`. Both evaluators retain that law and its finite radial branch; squaring it into a quartic also introduces the cylinder axis, which is interior material, not an extra boundary.

The implemented solid-cell case has two complete caps perpendicular to pull and proves `A(z) > 2 sqrt(B²+C²)` at both ends. Since `A` is affine, this proves positive, strictly convex sections throughout the finite interval and an embedded ruled side. It does not assert a convex three-dimensional solid: the side can have saddle curvature. The source wall and cap origins survive unchanged. Display uses the whole chart's second derivatives, including its mixed derivative, and one shared periodic grid. STEP writes two open rational side charts and common cap rows with a separately bounded file displacement. Requested volume integrates the polar sections, `pi integral(A(z)² + (B²+C²)/2) dz`; no property work is added to construction.

| Draft inventory case | Current result in both evaluators |
| --- | --- |
| Planar wall, including swallowed planar neighbours | Existing planar arrangement construction and retained-region rules. |
| Axial neutral on a pull-parallel cylinder | Existing cone construction, including a swallowed axial cap. |
| Nonzero oblique neutral on one complete cylinder with the strict section margin above | Exact ruled cell; positive/negative angles, reversed pull, neutral-normal rescaling, rigid placement and model scaling preserve the law. |
| Zero-angle oblique neutral | Existing cylindrical identity construction, with the authored neutral-plane retention test. |
| Drafted boss with a preserved hole; hollow section | Existing planar/axial inventory remains supported. A selected cylindrical wall with a nonzero oblique neutral in the hollow arrangement retains `draft.unsupported-oblique-neutral`. It is not silently filled or reduced to a cone. |
| An oblique draft reaching the axis, losing the section margin, or needing several interacting curved cells | `draft.unsupported-oblique-arrangement` or the existing `draft.unsupported-arrangement`; these are coverage refusals, not proofs of impossibility. |
| Nontransverse neutral, partial cylindrical source, or nonperpendicular neighbouring caps | Typed oblique arrangement/cap refusal. No replacement cap or support extension is invented. |
| Neutral axis intercept within the finite cap interval | Positive-area anchoring is proved; default retention keeps the cell. |
| Remote neutral plane separated from the complete carrier-control hull | The cell is in one and stays. An empty `keep_regions` drops it and records consumed origins. |
| Remote neutral cut not settled by those proofs | `draft.unsupported-oblique-retention`; explicit interior region points remain available. |
| Boundary or exterior retained-region point | `draft.invalid-keep-region`, as for the other draft arrangements. |

The public [oblique draft fixture](../crates/catallax-features/tests/fixtures/draft-oblique.json) has `rho = 9-z-cos(u)-2sin(u)` for `0 <= z <= 2` and volume `401 pi / 3` mm³. The [independent STEP suite](../tools/step-regressions/test_draft_oblique.py) integrates its polar sections separately and reads the raw file without shape healing. Certified angular display controls, general oblique cap trimming, swallowed oblique caps and coupled oblique hollow/boss arrangements remain explicit coverage gaps. This slice does not claim the complete interactive P1 or M5 exit.

#### 4.10.1 Swallowed faces and retained regions

Build the arrangement of the drafted supports and the unchanged input supports, retaining their exact branch/domain predicates. Extend or trim their candidate patches at exact intersections. The candidate material cells are those bounded with the input material sense: crossing a surviving outward-oriented patch goes from material to exterior, and crossing it backwards goes from exterior to material. Cancel coincident opposite patches and union coincident same-sense origins. A vanished neighbour contributes no separating patch. Use winding number one for the oriented closed candidate boundary; cells of winding zero are exterior. A contradictory orientation, nonclosing boundary or self-touching shell is impossible. Failure to construct an existing closed arrangement is an implementation gap.

Let `C` be the resulting regular closed candidate material and let `C_j` be the closures of its connected interior components. Call `C_j` anchored where its intersection with the neutral plane contains a nonempty relatively open two-dimensional subset. A point or edge contact does not anchor a volume. Each solid of `S` is settled by itself, by the components that its boundary leaves:

| The components of one solid | What stays |
|---|---|
| At least one is anchored | The anchored ones. A component that the draft has cut off from the neutral plane disappears. |
| None is anchored, and there is one | It stays. The plane may lie past the solid, or miss its base by the last digits of a turned position. |
| None is anchored, and there are several | Nothing says which to keep. The draft refuses with `draft.missing-keep-region`, and `keep_regions` names them. |

The draft does not move the neutral section, so a solid that the plane goes through keeps an anchored component. An empty result comes only from an empty `keep_regions`, never from where the plane lies. When a drafted face consumes a neighbour, remove that neighbour and recompute the arrangement and components. All anchored components survive, with no largest-piece or nearest-point tie-break.

Walls that lean towards each other end where they meet. Past that line or point their patches bound a cell once more with every one of them turned over, also the walls that stay and that the drafted ones have met, and the winding number there is one again. That cell is no material past the walls of a boss, and no hollow past the walls of a hole. Where a ring of walls has met before it begins, the hole or the boss is gone, with its mouth or its cap. A result that would have a turned part of a drafted wall on its boundary is refused with `draft.walls-meet`.

When `keep_regions` is present, replace the neutral-plane test by `C_j` containing at least one listed point in its three-dimensional interior. The list is saved intent, not a point cache. An empty list explicitly chooses the empty result. A point on a boundary or outside all candidate material cells is a recipe reference error, and several points in one component select it once. Points may be retargeted only by an explicit edit. The override can retain remote components that automatic neutral-plane retention drops.

Drafted patches keep the origin sets of their source faces. Split neighbours keep their origins, consumed neighbours lose them, and merged patches union names. Report `consumed` with the same `source`/`by` convention as fillet; use the replacing drafted-face origins in `by`. The report preserves the removed face's history without making a lost reference resolve. Edges come from the final adjacent origin sets. The operation adds no undeclared cap.

A parting-plane draft with different angles on the two sides is an explicit composition. Intersect `S` with each half-space of `N` using finite cutters proved to cover `S`, draft each half with its signed angle and its own retention picks, then regularised-union the two outputs. The artificial cut faces disappear where the halves meet; any exposed remainder keeps its cutter origins. The recipe stores all these steps and their ordinary names. A nonplanar parting-line law is a different future operation, not inferred from this neutral-plane definition.

Automatic neutral-plane retention handles consumed faces without a new user pick. Explicit retained-region points provide the override when that default removes wanted material. Planar and axial cylindrical draft reduce to planes and cones on the algebraic foundation. The finite oblique cylindrical case above uses its exact checked ruled carrier; more general neutral curves, ruled arrangements and cell-selection proofs remain unfinished.

### 4.11 Sweep

| Parameter | Value |
|---|---|
| `profile` | sketch step, region `R` |
| `path` | path step, `γ(s)`, `s` in `[0, L]` |
| `orientation` | `"rotation_minimising"`, `"fixed"` or, from version 6 on a path of one helix segment, `"screw"` |
| `guide` | optional auxiliary path step; equal normalized native parameters correspond |
| `twist` | optional signed total rotation in degrees, linear in normalized native path parameter |

**Definition.** `M(s)` is a rigid motion with `M(0)` the identity that moves `γ(0)` to `γ(s)`. With `"fixed"`, `M(s)` is the translation by `γ(s) − γ(0)`. With `"rotation_minimising"`, its rotation `Q(s)` solves `Q' = [T × T'] Q`, `Q(0) = I`, where `T` is the unit tangent. The profile turns only as much as the tangent turns. With `"screw"`, on a path of one helix segment, `Q(s)` is the rotation about the helix axis by the angle the path has turned up to `s`, so `M(s)` is the screw motion of the helix itself and a profile drawn in a plane through the axis stays in one. For the rotation-minimising mode, `Q` is constant along a line and turns about an arc's axis along an arc, giving a chain of extrusion and revolution motions. Fixed-orientation translation along an arc is a different motion and may need a derived carrier. Write the motion explicitly as `M(s)(x) = γ(s) + Q(s)(x - γ(0))`. The solid is the regularised union of these profile positions and the corner positions defined below. Internal parameter overlaps are set union, not automatic self-intersection refusals.

The profile is carried rigidly from where it lies. It need not start in the plane normal to the path.

With a guide, project the guide-to-spine displacement into the plane normal to the spine tangent. This defines section X, with Y given by tangent cross X. Transport is relative to the starting guide frame, so the authored profile is not silently relocated or realigned. A guide defines rotation instead of the `orientation` mode. An additional `twist` rotates the transported section about the current tangent. Without a guide, twist is added to the selected orientation law. Helix and line native parameters have constant speed; a spline guide uses its authored knot parameter, not an inferred arc-length correspondence.

**Names.** `start`, the face `R`. `end`, the face `M(L)(R)`. `{"side": {"segment": s, "path": g}}`, the surface profile segment `s` sweeps along path segment `g`.

**Impossible.** Nothing beyond the profile's, the path's and section 1.5.

- **Rotation-minimising, not Frenet.** It is defined on straight segments, where the Frenet frame is not, and it does not flip at inflections. The alternative is the Frenet frame. It needs no integration, but it is undefined on lines and jumps where curvature changes sign.

#### 4.11.1 Corners and general paths

With fixed orientation, `Q=I` throughout, including corners, so the translated profile moves continuously. With rotation-minimising orientation at a corner `c`, let `T-` and `T+` be the one-sided tangents. If they agree, do nothing. Otherwise turn through `α = arccos(T- · T+)`, measured in degrees in `[0,180]`, about `a = (T- × T+)/|T- × T+|`. At a reversal use the outgoing segment's `corner_axis` and `α=180` instead. Include every position

`c + Rot_a(β) Q- (R - γ(0)), 0 <= β <= α`.

Continue the next segment with `Q+ = Rot_a(α) Q-`. This is a stationary round turn of the entire profile, not an inferred fillet radius on the path. The corner patch uses `side` with the generating profile segment and the outgoing path segment id. It makes no ordinary cap at the join. An internal spline knot uses the spline's id. Turning the profile can add material or overlap earlier material; the regularised union defines both cases. A zero-volume remnant disappears, and only the resulting shell is subject to section 1.5.

At the two path endpoints, keep `start` and `end` only where their profiles contribute actual boundary. A general oblique sweep can also expose an envelope generated by the profile interior, where the swept-volume map loses rank. Such a patch gets `{envelope: {path: g}}`, with `g` the generating path segment, or the outgoing segment at a corner. This role also covers an exposed interior profile at an internal join. Keep all generating origins on maximal merged faces. Internal folds that are buried in the union create no face. A closed path does not force the final frame to the initial frame. Any frame holonomy follows the differential equation, and any surviving endpoint patches keep those roles. Silently distributing an extra closing twist would define another part.

The stationary round turn gives one answer without a mitre plane that might fail to meet a remote or oblique profile. Mitred sweeps are not an alias for this operation. They would need a separate mode and clipping definition. Missing axes at reversals are explicit recipe errors, so coordinate axes or thread order never choose a half-turn.

Lines, circular arcs and their round turns can reduce to exact algebraic extrude/revolve supports where the profile permits. Fixed sweeps of rational spline paths also have algebraic rational charts. An exact nonzero-rise helix or rotating spline answer would need transcendental definitions and proved transport. Section 4.11.2 instead provides an explicitly numerical B-rep under a stated tolerance; its fitted charts are never an exact answer to the authored motion.

The B-rep evaluator supports empty paths, rational line chains in fixed orientation, and analytically reducible line/arc chains in rotation-minimising orientation. An individual line retains the exact endpoint displacement, without moving the profile to the path start or normalising that displacement. A circular span may turn through any angle. Its rotation is rational: equal rational radii `a` and `b` give `cos t = a.b/|a|^2` and `sin t` times the unit axis as `(a x b)/|a|^2`, so `(1 + cos t, (a x b)/|a|^2)` is its quaternion. Quarter, half and three-quarter turns keep their earlier representation. The carried profile must be meridional and lie on one side of each rotation axis, within the existing revolution carrier domain. Fixed-orientation circular spans and non-meridional or folded rotations report `features.unsupported-path`, not impossible geometry. Existing analytic Boolean coverage and work limits still apply.

A fixed polygon profile also sweeps along one rational spline segment when every extracted positive-weight Bezier span has strictly ordered controls projected onto the profile normal, with the same direction across all spans. This proves a strictly monotone normal coordinate, distinct section planes and an injective volume map over the complete validated material region. The exact tensor law is `P(u) + gamma(v) - gamma(0)`; it retains the profile placement, rational path weights, knots and source segment ids. Planar and spatial paths share the ordinary atlas consumers for display, requested properties and STEP. Chart seams allocate no selectable faces or names.

Self-crossings, returns, tangent sections and other paths that fail this sufficient certificate report `sweep.spline-admissibility-unproven`. These remain legal recipe definitions that need a separate regularised-envelope proof. In particular, a tight returning path relative to the profile is refused rather than published with overlapping sides. Curvature alone imposes no radius limit on an admitted fixed sweep: distinct normal section planes prove separation even for a large profile. Curved profiles, multiple path segments containing a spline and rotating spline frames report `features.unsupported-path`. The independent field evaluator retains its spline-path coverage refusal. The [planar](../crates/catallax-features/tests/fixtures/spline-sweep-planar.json) and [spatial](../crates/catallax-features/tests/fixtures/spline-sweep-spatial.json) fixtures each have six logical and STEP faces.

At agreeing tangents the frame continues unchanged. Perpendicular tangents add the complete stationary 90-degree turn about their cross product. Other tangents `p` and `q` add the stationary turn through the angle between them about `p x q` when `|p||q|` is rational, which makes `(|p||q| + p.q, p x q)` a rational quaternion. Otherwise the join reports `features.unsupported-path`. A reversal adds the stationary 180-degree turn about the outgoing segment's `corner_axis`; a missing axis reports `sweep.missing-corner-axis`. Version 4 now serialises that optional field last on both line and arc segments; version 3 rejects it. A supplied axis at the path start or any non-reversing join, a zero axis or a nonperpendicular reversal axis reports `path.corner-axis`. Coincident arc endpoints and invalid radii/planes report `path.arc`; a zero-length line reports `path.zero-length`.

Each span and stationary turn reduces to existing exact extrusion or revolution supports. Rotations about the profile normal stay planar and regularise to empty, as do in-plane translations. The regularised union removes buried joins and overlaps.

Pieces that meet only in their shared sections join without a Boolean. Each line piece lies on one side of the planes of its two end sections and meets each only in the section. A turn of less than a half turn does the same, because its axis lies in the profile plane and the profile lies on one side of it; a half turn lies on one side but meets the plane in both its sections. Consecutive pieces must lie on opposite sides of their shared section plane, and one of them must meet that plane only in the section; then they meet exactly in that section. Pieces further apart must be strictly separated by a shared-section plane between them or by a coordinate plane. The test uses finite rational point sets whose convex hulls contain the pieces: the profile's segment ends, the corners of each circle's bounding square and the Bezier controls, carried along each line, and for a turn each such point, its turned image and the meeting point of their tangents (a rectangle on the diameter for a half turn). When the test passes, the section boundaries are matched exactly (equal end points, equal carriers by `same_curve` and the direction of travel), each later piece is copied onto the earlier piece's edges, the shared sections are dropped and the rest is sewn into maximal faces. A test or match that fails unites the same pieces by the Boolean path as before, and the refused attempt's work goes back to the allowance. The joined chains in the [P15 evidence](evidence/p15-sweeps.md) cost about 1,000 work units where the Boolean path cost 200,000 to 530,000, with the same faces. A circular span of a circle profile leaves a torus face bounded only by tube circles; the STEP writer still refuses that face with `step.budget-exhausted`, as it refuses a 90 degree revolve of a circle.

A profile with an ellipse or Bezier segment sweeps along a single line as the matching extrusion, and along a chain of lines that needs no turn. A Bezier wall has no strict STEP form yet, so a request that writes STEP still refuses `step.unsupported-geometry`, as a plain Bezier extrusion does. A turn or a circular span of such a profile reports `sweep.ellipse-profile` or `features.bezier-profile`. Only global endpoint profiles that survive on the boundary keep `start` or `end`; exposed internal profile caps use `envelope.path`. Turn sides use the outgoing path id. Maximal merged faces retain all generating side origins, and checkpointed paths remain immutable. A tangent edge between faces with the same origin can lack a persistent origin-pair edge name under the existing naming contract; its revision-bound application handle remains pickable.

The [round-turn fixture](../crates/catallax-features/tests/fixtures/round-turn-sweep.json) uses the ordinary application, requested property and bounded STEP entries. Its volume is `16 + 3π/2`. The earlier [straight-sweep fixture](../crates/catallax-features/tests/fixtures/straight-sweep.json) retains both orientation modes and its signed oblique displacement. Neither path adds field sweep compilation, general derived carriers or loft evaluation.

#### 4.11.2 Numerical guides, twist and helices

Ordinary recipes retain `helix` path segments and optional `sweep.guide` and `sweep.twist` fields. `catallax_app::numerical_sweeps::build` accepts that recipe and explicit `NumericalOptions`. Its result is separate from exact application bodies and evaluation checkpoints. `edit` rebuilds the edited recipe without changing the prior result. Saving `recipe()` and parsing it again before the same builder reopens the authored definition, not stored check claims.

The section construction follows [OpenCASCADE MakePipeShell](https://dev.opencascade.org/doc/refman/html/class_b_rep_offset_a_p_i___make_pipe_shell.html) and SMLib's separation of sweep geometry and topology. A helix uses the analytic rotation-minimising frame law, including its torsion correction, rather than substituting a Frenet frame. Four transported sections propose each cubic longitudinal span. Linear motion with no guide or twist uses an exact ruled span instead. Rational profile weights and section coordinates are fitted numerically. Shared parameter rows define common B-rep edges; no mesh substitutes for the solid.

An integer number of helix turns does not generally return a rotation-minimising frame: its torsion contributes holonomy. An authored oblique section therefore cannot be copied by a plain axial screw motion. [OCCT's rigid-instance reuse](https://occt3d.com/dev/doc/refman/html/class_b_rep_builder_a_p_i___transform.html) applies when the complete geometry is a rigid copy, not merely its centreline. This implementation retains the authored frame instead of substituting Frenet transport.

Without an authored plane, the saved `reference` seeds the initial perpendicular heading, including for a helix. An authored plane instead retains its section axes; a guide supplies its own relative transport frame.

Line directions subtract the authored rational endpoints before binary64 conversion, following [OCCT's point-difference vector representation](https://occt3d.com/dev/doc/refman/html/classgp___vec.html). Converted line-spine and line-guide endpoints are checked independently against those authored values, rather than against the rounded proposal itself. Outward squared residuals must meet the exact tolerance/4 allowance. `max_motion_endpoint_error_mm` reports that coverage and is null when neither path is a line. These are input endpoint checks, not an interior guide-frame or continuous generating-law bound; the original-versus-fit sampling principle follows [SMLib](https://github.com/NVIDIA-Omniverse/usd-brep/blob/main/source/SMLib/src/SmCurve.cpp).

For a line spine and line guide, the relative point-pair vector and its transverse projection are formed from authored rationals before conversion. The exact triple-cross projection removes the tangent component; local rescaling precedes binary64 normalization. This follows [OCCT's auxiliary-spine point-pair normal](https://occt3d.com/dev/doc/refman/html/class_b_rep_offset_a_p_i___make_pipe_shell.html), while retaining the declared equal-native-parameter correspondence. Bounding the two absolute paths separately is not treated as a bound on their normalized relative heading.

Terminal scale conversion is checked independently of the rounded fitting target. The authored rational scale is compared with the represented affine terminal coefficient at each retained section-control radius, including the normal offset. Outward squared displacement must meet the exact tolerance/4 allowance; otherwise construction or editing refuses with `sweep.scale-sample-tolerance`. This is a finite input-conversion check, not a continuous motion bound.

For single rational bicubic charts the kernel couples the projected Jacobian numerators before taking exact Bernstein hulls, following the homogeneous control-hull principle used in [SMLib's Bezier bounds](https://github.com/NVIDIA-Omniverse/usd-brep/blob/main/source/SMLib/src/SmBSplineCurve.cpp). Positive diagonal lower bounds and a strict determinant bound prove the same positive symmetric Jacobian and global embedding as the existing interval criterion. [OCCT's B-spline constructor checks](https://occt3d.com/dev/doc/refman/html/class_geom___b_spline_surface.html) validate the representation, not this whole-chart embedding claim. The existing finite cell, depth and caller work allowances are unchanged. Analytic stock remains analytic through the recipe's prefix Booleans.

The coupled proof clears the six centre-dual projection coefficients' denominators by one positive common factor before polynomial arithmetic. It divides that factor out of the final margin, leaving the selected projection, geometry and strong-monotonicity bound unchanged by this normalization. This is exact homogeneous normalization, not a reduced precision, tolerance or arithmetic charge.

For a single rational bicubic span, shared exact derivative numerators first preserve a complete original centre-dual certificate. Otherwise a positive dyadic metric-balanced projection may supply a complete certificate. If neither hull suffices, the original projection retains its bounded cover attempt unless exact corner coefficients prove it cannot be positive; then the balanced projection uses that same finite cover allowance. Corner positivity never admits geometry. This extends the existing ruled-chart row-scaling approach, not the representation-only [OCCT](https://occt3d.com/dev/doc/refman/html/class_geom___b_spline_surface.html) or [SMLib](https://github.com/NVIDIA-Omniverse/usd-brep/blob/main/source/SMLib/src/SmBSplineSurface.cpp) constructor checks.

Finite cut contacts reuse the existing exact one-sided Bernstein corner certificate for every admitted analytic cutter, not only planes. A nonzero same-sign coefficient makes the cell interior strict; every edge must also have a nonzero coefficient, excluding contact intervals. Cone nappe admission still precedes this reduction. Isolated points remain distinct from arcs, following [OCCT's single-point versus intersection-line results](https://occt3d.com/dev/doc/refman/html/class_int_patch___intersection.html); [SMLib's advanced intersector](https://github.com/NVIDIA-Omniverse/usd-brep/blob/main/source/SMLib/src/SmSurface.cpp) instead includes touching points as degenerate curve records. No proximity snap or normal-parallel claim is used for a finite boundary point.

Contact reduction retains each certificate's native chart and exact parameters. Its regular arc-cell certificate decides same-chart coverage without reconstructing a bivariate preimage; other charts retain the existing exact endpoint/preimage checks. This follows [OCCT's retained parameters on both surfaces](https://occt3d.com/dev/doc/refman/html/class_int_patch___point.html) and [SMLib's paired native UV-curve outputs](https://github.com/NVIDIA-Omniverse/usd-brep/blob/main/source/SMLib/src/SmSurface.cpp), rather than discarding parameter bindings after constructing 3D points.

Branch membership retains endpoint identity, the analytic cutting-surface equation, the original exact preimage and the retained arc-cell checks. It no longer duplicates the exact inverse with a preliminary interval-box inverse: that added search regressed the existing bounded M10 side Booleans. Precision, subdivision and caller-work limits are unchanged.

Each accepted rational chart has its own exact embedding proof about the fitted carrier. Agreement with the authored motion is numerical. Profile checks evaluate the unrounded authored curve at nine parameters and enclose its difference from the fitted initial section in the declared section frame. Squared sample bounds are compared with the exact tolerance/4 allowance before converting diagnostics to binary64; unresolved or excessive displacement refuses. Section fitting still checks seven interior locations per longitudinal span for every profile control at binary64 samples. `max_sections` and the active work allowance remain finite and are never enlarged on failure. These checks establish no continuous or whole-body approximation bound.

Unguided helices seed the cubic fit with at most a quarter turn per span, retaining the separate authored-twist floor. Failed fits propose a finer count from the fourth-order interpolation-error ratio, then run the same seven-point checks again; the estimate never admits geometry. Counts strictly increase and still refuse at `max_sections` or the caller's work allowance. Guided and general-spline fits retain their existing refinement. This follows [SMLib's sample-error-driven span fitting](https://github.com/NVIDIA-Omniverse/usd-brep/blob/main/source/SMLib/src/SmCurve.cpp) and [OCCT's tolerance with a finite V-span limit](https://dev.opencascade.org/doc/refman/html/class_b_rep_offset_a_p_i___make_pipe_shell.html), without SMLib's small-span force-pass escape.

Standalone `build` and `edit` apply one numerical work allowance to fitting and final admission together, retaining an existing caller allowance rather than nesting or resetting it. Without one, they use the existing 20M numerical default. Before allocating section capacity, the builder meters the fixed section-frame payload and uses fallible reservation. The caller controls the app work allowance. Fitting does not change arithmetic charge rates or tolerance.

The lower-level `general_sweep::prepare_recipe` / `RecipeCandidate::admit` pair requires the caller to keep one `catallax_numbers::with_operation_budget` scope active across both stages. Neither installs or resets a budget; an absent scope refuses with `sweep.operation-budget-required`. The application builder already supplies its bounded outer scope.

**Screw sweeps.** A sweep with `"orientation": "screw"` on a path of one helix segment is built here too, and nowhere else: the exact evaluator and the sampled sweep builder report `sweep.screw-path` and the field compiler `field.sweep-motion-unsupported`. The section turns about the helix axis by the path's own angle and rises with it. A thread or a spring needs this motion. Over the eight turns of the P8 thread the rotation-minimising frame turns the section 85.9 degrees about the tangent, and the end sections of the two sweeps lie 0.024 mm apart, more than the part's 0.01 mm tolerance. Saved `rotation_minimising` recipes keep their meaning.

The wall span follows solidcore's screw sweep ([third-party record](THIRD-PARTY.md#solidcore-screw-sweep)): an exact circular arc as a rational quadratic, with a rise that follows the same quadratic. The stations have rational sines and cosines and repeat every turn, so every control is rational. The rise is the only approximation. Its distance from the authored screw surface at the same angle has a closed form. The builder encloses that form in rational interval arithmetic and adds spans per turn until the bound is at most a quarter of the tolerance. `SweepChecks.proved_wall_bound_mm` reports it. It bounds the whole wall and is not a sample. Each span of each profile piece is one face on its own rational patch. A patch shape is proved embedded once, and an exact rigid motion carries the proof to the other spans.

The section must lie in a plane through the axis and stay clear of the axis. Lines, circular arcs and Bezier curves are admitted. An ellipse reports `sweep.ellipse-profile`. A guide, a twist or any other path reports `sweep.screw-path`. A section plane that does not hold the axis, or a section that reaches the axis, reports `sweep.screw-section`. From one full turn on, the section must be shorter along the axis than the pitch less twice the proved wall bound, or the turns would meet and the sweep reports `sweep.screw-turns-meet`. A bound that needs more than 4096 spans reports `sweep.screw-tolerance`. There is no radial law for a thread run-out, and turns that overlap are refused, not resolved.

Booleans on a screw-swept body run exactly on the fitted patches, as for the other numerical sweeps. The builder records every row on its patches, and with that record the Boolean treats the wall as embedded: a curve on one patch meets another patch of the same wall only along the rows they share. A cut that follows rows builds, as where the P8 thread sits on its boss. The P8 spring also builds where the plate's top face cuts its patches at an angle. Each section curve is exact in its patch's parameters. The Boolean uses certified enclosures of the curves to sample and probe the trimmed faces, with an exact fallback when the enclosures leave a probe undecided. Before the numerical embedding, a cylinder face left with rings and further loops is cut along two meridians through its own vertices, because such a face has no single sheet of parameters; `sweep.meridian-cut` reports a face no such pair of meridians clears. Display and numerical STEP treat the result as they treat any numerical sweep. See the [P8 spring junction evidence](evidence/p15-spring-junction.md).

Numerical admission rechecks finite trims, endpoint agreement and shell topology under the stated tolerance. For verifier requests and export guarantees, see [Numerical STEP output](VERIFY-INTERFACE.md#numerical-step-output).

Preview is unproved. Certified display bounds and property integration enclosures concern the retained rational fit only, not the original sweep. The numerical application result exposes that distinction instead of wrapping original-geometry measurements in an exact answer. Face origins remain operation-based; internal chart edges do not acquire persistent user edge names. The current numerical construction accepts one complete line, arc, helix or spline segment per spine and guide. A spline spine requires fixed orientation or a guide; unguided rotation-minimising transport is not implemented for a general spline. Boolean operations still use the fitted definitions and retain the existing intersector's coverage refusals.

`SweepBody::properties` measures the retained fit. It uses complete knot rectangles and groups the volume and moment integrals on the face geometry. For spans with rational weights that depend only on the profile parameter, it integrates the polynomial travel direction exactly. It sums signed volume and moment numerators with identical denominators before integrating in the profile direction. This shares integration work and preserves cancellation between neighbouring faces, as needed for centroid coordinates near zero. For complete screw-wall patches whose rational weights factor into a profile term and a travel term, it sums compatible volume and first-moment terms before integrating their one-variable factors. A wall patch trimmed by the plate in the finished P8 lacks the complete domain required by this path. [OpenCASCADE Gauss integration](https://github.com/Open-Cascade-SAS/OCCT/blob/master/src/ModelingAlgorithms/TKTopAlgo/BRepGProp/BRepGProp_Gauss.cxx), [SMLib precise face properties](https://github.com/NVIDIA-Omniverse/usd-brep/blob/main/source/SMLib/src/SmFace.cpp).

Area can use outward binary64 interval arithmetic on complete fitted patch spans of degree at most three in each surface parameter. This path requires rational coefficients in the weight and squared-normal polynomials. The tensor rule applies the Gauss remainder to each axis over the whole panel. The larger remainder steers subdivision. Complete fitted screw-wall spans with matching rational weight and squared-normal polynomials share an area integral. A request that needs more precision can use the ball integrator. These enclosures cover integration of the retained fit. [Gauss remainder](https://dlmf.nist.gov/3.5.E19).

Curve comparison retains explicit-definition and complete-component equality proofs. A certified point on one retained branch that lies off another curve proves difference; matching witnesses never prove equality. [OpenCASCADE's curve-on-surface check](https://occt3d.com/dev/doc/refman/html/class_geom_lib___check_curve_on_surface.html) measures maximum distance. [SMLib's curve intersection](https://github.com/NVIDIA-Omniverse/usd-brep/blob/main/source/SMLib/src/SmCurve.cpp) separates analytic cases before its tolerance-based global check. Here the corresponding rejection remains exact because the retained witnesses and curve equations are already algebraic.

Before algebraic membership checks, retained branch witnesses are tested against certified positive-weight control hulls. This follows the pole-box broad phase of [OCCT](https://occt3d.com/dev/doc/refman/html/class_bnd_lib___add3d_curve.html) and [SMLib](https://github.com/NVIDIA-Omniverse/usd-brep/blob/main/source/SMLib/src/SmBSplineCurve.cpp). A shared endpoint does not require an expensive equality proof when another witness is already outside the other finite carrier. Overlapping boxes prove nothing; no tolerance is added to the separation decision.

A native spline also cannot equal a retained section if a complete span leaves that section's analytic cutting surface. The existing homogeneous implicit substitution now handles curve spans as well as surface spans; a proved nonzero pullback polynomial supplies this exact rejection without solving algebraic point preimages. A zero polynomial proves no component equality. This follows [OCCT's separate curve/quadric path](https://occt3d.com/dev/doc/refman/html/class_int_curve_surface___h_inter.html); unlike a full [SMLib curve/surface intersection](https://github.com/NVIDIA-Omniverse/usd-brep/blob/main/source/SMLib/src/SmCurve.cpp), this rejection needs neither intersection roots nor a tolerance.

For open section components on one globally embedded chart, separated endpoint sets also disprove point-set equality. The Boolean pass prepares these outward endpoint bounds once per immutable curve, using the bounded enclosure API and the existing face-bound cache convention. Matching bounds prove nothing. Such an open component has distinct endpoints and cannot equal a whole closed circle or ellipse, even when every sampled witness belongs to that conic. Closed and multi-chart components keep their prior comparison path.

Certified native cell-edge root queries retain their algebraic representation while permitting wider isolating brackets. When bounded rational-divisor enumeration is incomplete, a rootless prime reduction of the monic polynomial can exclude every rational root. Primes dividing any coefficient denominator are skipped. This proves no absence of irrational real roots; the complete real-root isolator still enumerates them. The optional reduction uses the existing bounded-exact allowance and charged arithmetic. An inconclusive reduction leaves coefficient-grid reconstruction responsible. Ordinary scalar roots, cyclotomic angles and tower resolvents retain their prior reconstruction path. Decider caches, request proofs and run-ahead identities distinguish these publication strategies: a coarse native-edge certificate must not change an ordinary query's brackets, enclosure-derived STEP bounds or work.

##### Work recorded for Phase 5

In Phase 5, the P8 original and spring-rise edit reached the same prefix below under a 100M work allowance and 0.01 mm generating tolerance. See the [Phase 6 spring junction evidence](evidence/p15-spring-junction.md) for the current P8 recipe. Common-denominator normalization, residual-driven helix fitting and shared-net projection selection retain the declared source checks. The thread uses 59 sections and 236 charts, rather than the earlier fixed-floor 128 sections and 512 charts. Endpoint-bound preparation, modular rational-root exclusion and open-versus-closed carrier identity clear the earlier work-budget refusal. Both variants refused `intersect.parametric-surface` during finite curve/rational-patch clipping in `threaded = base ∪ thread`, with work left in the allowance. That run stopped before the spring and final union. Nested per-chart charges belong to the sweep row, not a second total.

| Stage | Witness-separation checkpoint | Narrow-repair checkpoint | Carrier-repair checkpoint | Phase 5 outcome |
|---|---:|---:|---:|---|
| Plate and boss stock | 0 | 0 | 0 | Built |
| Base union | 11,050 | 11,050 | 11,050 | Built |
| Thread sketch | 1 | 1 | 1 | Built |
| Thread sweep | 96,979,475 | 33,876,285 | 33,876,285 | Fitted carrier built; source motion numerical |
| Threaded union | 3,007,286 | 66,112,656 | 21,738,949 | Finite curve/rational-patch solver gap |
| Request before refusal | 99,997,812 | 99,999,992 | 55,626,285 | `intersect.parametric-surface` |

Thread fitting in that run exceeded the 20M flag level.

After the source-review repairs, the standalone quarter helix builds, applies a rise edit, saves and reopens with identical edited/reopened STEP bytes under explicit 100M request allowances and `max_sections=2`. Build work is 1,229,367; edit/reopen work is 1,199,767 each. STEP export uses 4,530,003 initially and 4,530,440 after edit/reopen. All three STEP bodies open in OpenCASCADE with healing off as valid, closed, one-solid bodies with ten faces matching the numerical producer. This proves that feature case, not complete P8.

The guide/twist 90° → 180° and helical-twist 30° → 45° cases likewise build, edit, save and reopen with identical edited/reopened STEP bytes. All six files read raw as valid, closed, one-solid bodies. Face-count checks use each artifact's own producer count, including when the edit changes the section count.

### 4.12 Loft

| Parameter | Value |
|---|---|
| `sections` | at least two, each a sketch step `profile` and a `start` segment for each of its loops |
| `shape` | `"ruled"` or `"smooth"` |
| `rails` | optional path steps the side faces follow (section 4.12.1), each named once; versions 4 and later |

**Definition.** Loops correspond by their place in each section's `start` list, which must cover every loop once. All sections have the same number of loops. Walk each loop from its designated segment in stored order. Version 4 uses the following rational charts instead of fraction of arc length.

A line has its affine chart over `[0,1]`. Split a circular arc of directed angle `φ` into `ceil(|φ|/90°)` equal-angle spans, each at most 90 degrees. Each span uses a rational quadratic Bezier chart with endpoint controls `P0,P2`, middle control `P1` at the intersection of the endpoint tangents, and weights `1, cos(span_angle/2), 1`. Subdivision endpoints and weights are algebraic and retain exact branch selectors. A full circle starts at local `centre + (radius,0)`, goes counterclockwise and has four quarter-circle spans. An ellipse or elliptic arc takes the chart of the circle or arc it becomes under the profile's affine reduction (section 2.1), mapped back by that reduction's linear map with the same weights: a full ellipse starts at `centre + axis` and runs toward the second semi-axis. Assign equal parameter intervals to the spans of each original segment.

For a loop with `m` original segments, assign its segment `j` the interval `[j/m,(j+1)/m]` of a common loop parameter `u`. Within that interval use the segment's chart above. Take the union of all segment and chart breakpoints from corresponding loops in all sections and refine each chart at those exact rational values. This permits unequal segment counts without changing any authored id. It makes the correspondence explicit and reproducible; it is not nearest-point matching or equal arc length.

Let `C_i(u)` be the resulting position in section `i`. On each common parameter interval:

- `"ruled"` uses `(1-v) C_i(u) + v C_(i+1)(u)` for `0 <= v <= 1` between adjacent sections;
- `"smooth"` uses the natural interpolating cubic spline in station parameter `v`, with value `C_i(u)` at integer station `i`, zero second derivative at the first and last stations, and continuous first and second derivatives at interior stations.

With two sections the two shapes agree. Uniform station spacing is part of the definition even when sections are unevenly placed. Chord-length spacing would change the solid when a section moved and would introduce another parametrisation choice. Rational section charts and this linear interpolation system give piecewise rational surfaces with algebraic coefficients. They can be represented as exact rational spline patches after a common-denominator refinement; no arc-length inversion or transcendental parameter is required.

Orient the first cap inward against increasing station, the last outward, and the side patches consistently with their loop's material side under the profile nesting rule. The body is the regular closed region bounded by those caps and side patches. A collapsed side patch can disappear. A self-crossing or inconsistent shell that cannot bound that region is impossible; an internal chart seam is not a physical edge. Zero-volume output regularises to the empty body. Inability to prove patch intersections is an implementation gap.

**Names.** `start` and `end` name surviving first and last caps. On an open common interval, `side.segment` uses the original segment of the first section whose parameter interval contains it. Later sections' extra breaks subdivide that origin but do not create names. Internal chart refinement preserves it. If several first-section segments contribute to a maximal face, that face carries all their side origins. An interval boundary alone has no area and invents no face. Ruled spans at different stations may be separate faces with the same origin.

**Recipe errors.** Fewer than two sections, unequal numbers of loops, a missing or repeated start segment, or a start not in its assigned loop. Unequal segment counts are valid. Profile failures and section 1.5 remain the geometric refusal rules.

Explicit start segments keep correspondence independent of geometric nearest-point guesses. Automatic chart refinement accepts different counts while making every split derivable from the input. The trade-off is that adding an authored segment changes its loop's uniform parameter allocation and can change the loft; editors must treat that as a geometry edit. Exact rational spline carriers and joined logical chart faces support this construction; general patch intersections remain a coverage gap, not a consequence of algebraic coefficients alone.

The Rust schema retains `sections`, their ordered per-loop `start` ids and `shape` without adding inferred correspondence. `Recipe::loft_parameterization()` distinguishes legacy version 3 arc length from version 4/5 rational charts. The version 4/5 structural check rejects unequal loop counts with `recipe.loft-loops`, but accepts unequal segment counts. Parsing and canonical writing preserve the saved format. The B-rep application entry evaluates version 4/5 rational lofts with certified whole-body admission, physical names, display, requested properties and STEP. See [the loft case inventory](LOFT-CASES.md) for sufficient admission conditions and remaining typed coverage refusals. The [field loft compiler](FIELD.md) admits its own certified subset of rational-chart recipes. Legacy arc-length lofts retain a typed refusal.

#### 4.12.1 Guide rails

A loft with `rails` is a different solid from the plain loft above. Its stations follow the rails. It is built only as a numerical body, by `catallax_app::numerical_sweeps::build` under the caller's stated tolerance `T`, and admitted like a numerical sweep (section 4.11.2). The exact application entry refuses it with `loft.requires-numerical-evaluation`. Where the exact plain loft has no certificate and refuses with `loft.admissibility-unproven`, such as sections on planes at right angles, the numerical entry fits the plain loft the same way, with no rails and no station map.

**Rails.** A rail is a path step with one segment: a line, a spline, or an arc of less than a half turn. One to sixteen rails are built. A rail crosses the plane of every section once, in section order. Where it crosses the first section's plane it meets a point of one loop of the first section, at the common loop parameter `u*` of section 4.12. At every other section the rail must pass within `T/4` of that section's point at the same `u*`. A rail therefore never pairs points differently from the authored starts.

**Stations.** Let the sections stand at station parameter `s = 0, 1, ..., n-1`. The plain loft at `s` is the section 4.12 interpolation of every chart control at `s`: linear for `"ruled"`, the natural cubic for `"smooth"`. At a section the station is the section itself. Between sections `i` and `i+1`, each rail's guided point `g` is the plain station's point at `u*`. Its target is where the rail crosses the plane through `g` whose normal blends the two sections' normals linearly in `s`. The station is the plain station moved by a map that puts every guided point on its target:

- With one rail, let `c` be the mean of the plain station's points at the common chart breakpoints, and `d` the unit direction of the derivative of `c` in `s`. The map keeps each point's component along `d`, shifts it along `d` by the difference between the target and `g` in that direction, and turns and sizes its part across `d` about `c` so that `g` lands on its target.
- With two rails, the map is `x -> r1 + k R (x - g1)`. `R` is the smallest rotation that takes the direction of `g2 - g1` to that of `r2 - r1`, and `k = |r2 - r1| / |g2 - g1|`.
- Two rails can keep two planes instead. A column of charts that lies in one plane in every section lies in it at every plain station, which is an affine combination of the sections. When two such planes cross and each holds one rail, write a point as `o + a d + b e1 + c e2`, where `o` and `d` give the line the planes meet in and `e1`, `e2` lie in the first and second plane across `d`. The map is `a -> a + s1 b + s2 c`, `b -> k1 b`, `c -> k2 c`, with `k_j` and `s_j` set by the rail in plane `j` so its guided point lands on its target. Both planes and their line stay where they are, so a half body's flat sides stay flat. When a target leaves its plane or a size is not positive, the station is turned as above.
- With three to sixteen rails, each straight chart of the common layout is first raised to a cubic, and every chart is split exactly into equal parameter pieces, eight or twice the number of rails if that is more, so a station has controls between its guided points. The sections' curves and correspondence are unchanged. The map then moves controls in two parts. The affine part keeps each control's offset along the blended normal `m` and maps its offset across `m`, about the mean `a` of the guided points, by the linear map that best takes the guided points' offsets to the targets' offsets about their mean `q`, in least squares. It is exact for three rails. What is left is taken up by the field `f(x) = sum_j w_j / sqrt(|x - g_j|^2 + c^2)`, where `c` is the mean distance from each guided point to its nearest other. A chart's point is linear in its controls for fixed weights, so the weights `w_j` solve the linear system that puts every guided point of the moved controls on its target, and every point of the station moves alike: charts that meet still meet. A control beside a tangent joint of two charts of degree two or more takes the first-order expansion of each term about the joint instead, so the joint stays tangent.

These maps adapt the station maps and the warp of solidcore's guided loft ([THIRD-PARTY](THIRD-PARTY.md#solidcore-guided-lofts)). solidcore lets a rail guide a different section point at each section. Here the explicit correspondence fixes `u*`, so the guided edge is one curve of the skin.

**Fit and certificate.** Stations start at the sections. Each span between neighbouring stations is one cubic in `s` through the stations at its ends and its thirds, as in the numerical sweep. The edge a rail guides is the fit's curve at `u*`. Its weight does not vary along the span, so it is a polynomial cubic. The rail's parameter is carried by the cubic through the rail's parameters at the same four stations, composed exactly with the rail's Bezier form within one knot span, and linearly otherwise. The largest Bernstein coefficient of the difference, in exact rationals and divided by the rail's least composed weight, bounds the distance between the two curves both ways: every point of either lies within it of the other. A span is split at its middle while a rail's bound exceeds `T` or the fit misses its stations by more than `T/4` at seven sampled points. At 4096 spans the loft refuses with `loft.rail-station-cap` and names the largest rail bound and sampled fit error reached. No tolerance is enlarged. `SweepChecks::rail_bounds_mm` reports each rail's largest bound.

An arc rail of angle `theta` below a half turn is the exact rational quadratic from its start through `c + (a + b) / (1 + cos theta)` to its end, where `a` and `b` run from the centre `c` to the ends, with weights `(1, k, k)` and `k = (1 + cos theta) / 2`. This is the common Mobius form of section 4.12. Its parameter at angle fraction `t` follows in binary64 from the symmetric form's half-angle tangents, and the certificate holds for any parameter map.

**Names.** As section 4.12: `start`, `end` and `side.segment` of the first section. Each span is a separate face with the same origin.

**Refusals.** `loft.rails-unsupported` for more than sixteen rails. `loft.rails-in-line` when three or more guided points of a station lie on one line, so no map across the station fits them. `loft.rails-too-close` when the field's system is singular. `loft.rail-kind` for a helix or an arc of a half turn or more, and `sweep.numerical-definition` for a rail of several segments. `loft.rail-crossing` when a rail does not cross each section's plane once and in order, or misses a station's plane between two sections. `loft.rail-off-section` when a rail misses a section's point at `u*`. `loft.rail-centre` when one rail passes through the loft's middle. `loft.rails-meet` when two rails start at one point, or two rails close a station to nothing. `loft.rails-empty` for empty sections. Rails in version 3 and a rail named twice are recipe errors.

#### 4.12.2 Section matching proposal

`catallax_features::loft_proposal::propose` proposes the `start` ids an editor writes for a list of section sketches. It does not change the recipe's meaning: the saved recipe keeps explicit starts. The first section keeps each loop's first segment. Each later loop pairs with a first-section loop of the same nesting depth whose centre sits at the nearest offset from its section's centre. For a paired loop the proposal tries every segment as the start. It takes 48 points at equal steps of the common loop parameter of section 4.12, centres them on the loop's mean and divides them by the loop's root-mean-square radius. It keeps the start whose points lie closest to the first loop's in least squares. Loops whose winding opposes the first section's are listed in `LoftProposal::reversed`. The loft refuses such a correspondence until the editor reverses the loop. The idea follows solidcore's section matching; no code is carried.

### 4.13 Pattern

| Parameter | Value |
|---|---|
| `body` | `S`, the seed |
| `layout` | `{"linear": {"vector": v, "count": n}}` or `{"circular": {"axis": ..., "count": n, "angle": φ}}` |

**Definition.** Copy `k`, for `k` from `0` to `n − 1`, is `T_k(S)`. Linear: `T_k` translates by `k v`. Circular: `T_k` turns by `k φ` degrees about the axis. The result is the regularised union of all copies.

**Names.** Copy 0 is the seed itself and keeps its origins. Copy `k >= 1` wraps them: `{"copy": {"instance": k, "of": <origin>}}`. Copies that touch along faces merge as usual.

**Impossible.** `n = 0`. A zero axis direction.

Both recipe evaluators apply these placements as exact isometries of the seed definitions, then use the ordinary regularised union. Circular placements use certified algebraic sine and cosine, not rounded pose parameters. B-rep copies retain analytic dimensions, remap intersection and meeting definitions, and transport proven incidences. A copy is never a fitted replacement surface.

For disjoint B-rep copies, the existing certified body-bounds query supplies an enclosing seed box. Exact placements propagate that enclosure. Strict separation from every prior copy proves that union can retain the existing lumps directly, without intersecting their unbounded supports. Touching or overlapping boxes use the ordinary Boolean path. Bounds are proof-only; their enclosure width never moves geometry or changes a tolerance.

Choices:

- **A pattern copies a body, and a boolean applies it.** To pattern a cut, pattern its tool and subtract once. Every step keeps one definition, and the field kernel can repeat its domain for a pattern of tools almost for free. The alternative is a feature pattern that reruns an earlier step at each copy. That is closer to how SolidWorks users think, but every copy would need its references resolved again, which is a second naming problem.
- **An angle between copies, not a total angle.** No special case for 360 degrees. The alternative is a total angle with equal spacing. Changing the count would then keep the arc, but full and partial circles would need different spacing rules.

#### 4.13.1 Feature pattern expansion

A feature pattern is an application edit that writes ordinary recipe steps, not another meaning of `pattern`. Given an ordered list of transformations `T_k`, the editor instantiates the feature's operation graph at each placement and saves every instantiated step, input id and reference. For a single target-changing feature, its mathematical result is `B_0 = S`, `B_(k+1) = F_k(B_k)`, where `F_k` is the saved operation for instance `k`. More complex feature graphs use the same earlier-step rule. The explicit step order matters whenever features interact.

Transform geometric inputs in model space by `T_k`, including points used in `near`; directions use its rotation. Rebind profile/path/body ids to the saved instance inputs. Each reference must explicitly name either an unchanged external origin or the corresponding creating step in that instance. Resolve it against the body that instance actually reads, using section 3.4. No implicit search for a geometrically similar face is allowed. `touching` patterns and nested origins are rewritten by the same map. If a transformed parameter has no spelling in that format's schema, expansion requires a later exact construction form; it must not round it to fit.

The editor allocates and saves a unique step id for each instance operation under section 1.2. Increasing the count preserves earlier ids; deleting instances follows the ordinary lost-name rules. Output faces carry the creating expanded steps' origins. They do not receive `copy.instance`, which belongs to copying a completed body. Thus a hole re-evaluated on a differently shaped target still has its own `hole.at` parts, and a fillet refers to the input edge it actually found.

Saved copies are ordinary steps, so an edit sequence is checked against fresh replay: after a copy is deleted, its readers are rebound by the editor and every surviving copy keeps its own origins; a copy reinserted under a new id is a new feature and never takes over a geometrically similar neighbour's name; a later cut that splits a hole wall leaves every piece with the hole's origin. `crates/catallax-app/tests/pattern_edit_sequence.rs` holds these checks. An external face reference such as a stock `end` is rebound by step id only: a reflected or half-turned copy that moves the feature to the opposite stock face needs an editor-chosen reference, and expansion does not remap the role.

An unresolved or ambiguous reference fails the expanded recipe as usual. Any geometry refusal is the underlying operation's refusal. Expansion has no extra impossible-geometry rule. A compact kernel-level feature-pattern opcode would need a new schema and the same explicit binding rules. Expansion costs file size; it avoids an undocumented per-copy binding language. It is buildable for exactly representable instances as those operations land. General circular placements can produce algebraic parameters outside the current non-sketch input schema; an exact construction extension is required before claiming all feature-pattern placements.

`catallax_app::pattern::expand_feature` implements saved expansion for the existing stock, sketch, path, sweep-feature and reference-bearing operation schemas. The editor supplies an ordered source graph and a `FeatureInstance` for each placement. Its `steps` map supplies every saved instance id; `inputs` explicitly binds external body, profile and path reads; `origins` explicitly binds external creating steps, including unchanged origins. Internal creators use the instance's `steps` map. A target-changing instance binds its original target input to the preceding instance's saved result. The returned value is an ordinary checked recipe, without an extra opcode or hidden binding record.

The edit transforms model-space points, directions, reference `near` points and nested origins before saving. Reflection preserves sketch segment ids, supplies the corresponding extrusion direction, and reverses revolution axes. Reflected stock-box references exchange the local `x_min` and `x_max` roles when the saved proper frame requires that exchange. Missing bindings, conflicting ids and invalid ordering return `pattern.expansion` without changing the source recipe. Parameters without a provably rational spelling in this schema return `pattern.expansion-exact-parameter`; they are not rounded. These are edit or implementation failures, not new impossible-geometry rules.

### 4.14 Mirror

| Parameter | Value |
|---|---|
| `body` | `S` |
| `plane` | `point` `a`, `normal` `m` |
| `keep_original` | `true` or `false` |

**Definition.** The reflection `M(x) = x − 2 ((x − a) · m / (m · m)) m`. It is rational for rational `m` of any length. The result is `S ∪* M(S)` when `keep_original` is true, else `M(S)`.

**Names.** Faces of `S` keep their origins. Faces of `M(S)` are `{"copy": {"instance": 1, "of": <origin>}}`.

**Impossible.** `m = 0`.

Both evaluators use the rational reflection formula directly, without normalising the plane normal. B-rep copies reverse loop traversal, preserve outward surface normals and retain all source definitions and incidence proofs. The field composes the inverse isometry into each source evaluator and transforms its independent face registry. `keep_original: false` removes the original's selectable origins even when the reflected geometry coincides with the seed.

### 4.15 Lattice

| Parameter | Value |
|---|---|
| `region` | body `S` the lattice fills |
| `cell` | `"cubic"`, `"body_centred"`, `"face_centred"`, `"octet"`, or `{"custom": {"nodes": [...], "beams": [[i, j], ...]}}` |
| `size` | `a`, edge of the cubic cell |
| `frame` | pose `P` of the cell grid |
| `radius` | grade `ρ(p)` |

Preset cells, in unit-cell coordinates:

| Cell | Nodes | Beams |
|---|---|---|
| `cubic` | the 8 corners | the 12 cube edges |
| `body_centred` | corners and the centre | centre to each corner, 8 |
| `face_centred` | corners and the 6 face centres | each face centre to the 4 corners of its face, 24 |
| `octet` | corners and the 6 face centres | the `face_centred` beams and each face centre to its 4 neighbouring face centres, 36 |

**Definition.** The beams are the segments from `P(a (k + n_i))` to `P(a (k + n_j))` for every beam `(i, j)` and every integer vector `k`. Let `β(p)` be the distance from `p` to the nearest beam. The lattice is `{ p : β(p) <= ρ(p) }`, and the result is `S ∩* lattice`.

**Names.** `beams` for the beam surfaces, one origin for all of them. Faces of `S` that cut the lattice keep their origins.

**Impossible.** `a <= 0`. A radius of zero or less anywhere in the region. A beam whose two nodes coincide.

- **The radius is read at the query point.** The field is then one minimum of distances minus one grade, which is cheap and exact. The alternative is reading the radius at the nearest point of the beam, which gives true tapered beams. The geometry is nicer, but the field must find that point first.
- **One origin for all beams.** The PRD says freeform field surfaces have nothing to pick, and a part may hold a million beams. The alternative is a name per beam by cell index and beam. Each beam would then be pickable, but names would depend on the frame, and moving the frame would rename them all.

### 4.16 Gyroid and graded density

| Parameter | Value |
|---|---|
| `region` | body `S` |
| `period` | `a` |
| `level` | grade `c(p)` |
| `kind` | `"sheet"` or `"network"` |
| `frame` | pose `P` |

**Definition.** In local coordinates `(x, y, z) = P⁻¹(p)`, with `X = 2πx/a` and likewise `Y`, `Z`, let `g(p) = sin X cos Y + sin Y cos Z + sin Z cos X`. A sheet is `{ p : |g(p)| <= c(p) }`, and a network is `{ p : g(p) <= c(p) }`. The result is `S ∩*` that set.

**Grades.** A grade is a value that varies over space. It is used for a gyroid's level and a lattice's radius:

| Grade | Value at `p` |
|---|---|
| `{"constant": c}` | `c` |
| `{"linear": {"from": f, "to": g, "start": c0, "end": c1}}` | `c0 + τ (c1 − c0)` with `τ = clamp(((p − f) · (g − f)) / |g − f|², 0, 1)` |
| `{"distance": {"faces": [...], "near": c0, "far": c1, "span": D}}` | `c0 + clamp(d(p, faces) / D, 0, 1) (c1 − c0)`, faces of the region |
| `{"point": {"centre": o, "r0": r0, "r1": r1, "start": c0, "end": c1}}` | `c0 + clamp((d(p, o) − r0) / (r1 − r0), 0, 1) (c1 − c0)` |
| `{"radial": {"origin": o, "direction": v, "r0": r0, "r1": r1, "start": c0, "end": c1}}` | The same ramp with perpendicular distance to the line through `o` in direction `v` |

Graded density, as PRD section 4 means it, is a lattice radius or gyroid level given by a non-constant grade.

**Names.** `surface` for the gyroid surface. Faces of `S` keep their origins.

**Impossible.** `a <= 0`. A sheet with a level of zero or less anywhere, which is zero thickness. A linear grade with `f = g`. A face-distance grade with `D <= 0`. A point or radial grade unless `0 <= r0 < r1`. A radial grade with a zero direction.

**Field support.** The field kernel evaluates a network with an identity `frame` and a constant level, or a linear level with distinct anchors and endpoints in `[-1/4, 1/4]` and slope `|c1 − c0|/|g − f|` at most `1/10` per millimetre. A linear grade with equal endpoints is the constant it equals. Positive-level sheets use the regularized difference of networks at `c` and `−c`, with the same frame and grade restrictions and strictly positive endpoints. Face-distance grades are also supported for network gyroids and lattices on axis-aligned blocks and rectangular extrusions, using the same family limits. Point and radial grades use the same family limits. See [field grade coverage](FIELD.md#graded-fields). Other gyroid frames refuse with `gyroid.unsupported`; a terminal field stage names a linear level outside that subset with `gyroid.grade-range-unsupported`. A valid network level may be zero or negative. Sheet field support does not establish printable cell topology: legacy sheet printing refuses with `field.print-detail-topology`; see the [M19 increment](archive/interface-changes/2026-11-11-adaptive-print-and-sheets.md). The B-rep kernel does not evaluate gyroids; like a lattice, it carries one by its region envelope for the explicit mass stand-in only.

- **A level band, not a true thickness.** The function is the definition, and both kernels hold it exactly (PRD section 3.1). The alternative is the set within `t/2` of the surface `g = 0`. Wall thickness would then be exact in millimetres, but the field would need the distance to an implicit surface, which only numerics can find.

### 4.17 Smooth blend

| Parameter | Value |
|---|---|
| `kind` | `"union"`, `"subtract"` or `"intersect"` |
| `target`, `tool` | bodies `A`, `B` |
| `radius` | `k` |

**Definition.** Let `a` and `b` be the exact signed distances to `A` and `B`, negative inside. The result is `{ p : f(p) <= 0 }` with:

- union: `f = max(k, min(a, b)) − |(max(k − a, 0), max(k − b, 0))|`;
- intersect: `f = min(−k, max(a, b)) + |(max(k + a, 0), max(k + b, 0))|`;
- subtract: the intersect formula with `b` replaced by `−b`.

For two planes meeting at a right angle this is exactly a rolling-ball fillet of radius `k`.

**Names.** `smooth` for the part of the boundary where the blend term differs from plain `min` or `max`. Elsewhere faces keep the origins of `A` and `B`.

**Impossible.** `k <= 0`.

The definition reads true distances. A field kernel that holds only a bound on distance, as after booleans, must compute true distance for `A` and `B` here. The B-rep can only fit splines (PRD section 4).

- **The circular blend.** It matches a fillet in the right-angle case, which gives the agreement checks one exact case to test. The alternative is the quadratic polynomial blend. It is cheaper and has no square root, but it matches no fillet anywhere.

### 4.18 STEP import

| Parameter | Value |
|---|---|
| `file` | `name` and `sha256` of the file's bytes |
| `pose` | placement |

**Definition.** The solid the file's B-rep bounds, placed by `pose`. The file's units convert to millimetres exactly, for example one inch is exactly 25.4 mm. Nothing is asked about a small gap: a file with one is no exact solid, and a caller that has opened the file builds on within its stated tolerance.

**Names.** `{"imported": {"key": "#1234"}}`, the entity name of the face's `ADVANCED_FACE` in that file.

**Impossible.** A file that bounds no solid: an open shell, or faces that cross. A file whose bytes do not match `sha256` is a recipe error, not geometry.

- **Names are the file's entity names.** The hash fixes the file, so its entity names are fixed too, and they are exact. The alternative is keys built from each face's geometry. Those survive a re-export from the source CAD tool, but two faces on the same surface collide. Section 7.10 covers replacing the file.

#### 4.18.1 Replacing an imported file

Replacement is an explicit recipe edit, never a rebuild side effect. The editor writes the new file name and content hash, and rewrites every affected structured reference to the new `ADVANCED_FACE` keys in the same transaction. The old recipe and old bytes remain the undoable previous revision. A kernel evaluates only the new saved recipe and never guesses a correspondence.

A replacement map is an editorial relation from old face keys to sets of new keys. One-to-one matches rewrite directly. Several old faces may map to one new face; an old edge between them then vanishes and its reference must be edited or fail. A split maps one old face to several new keys. An editor may expand a list selection to those keys only after verifying the intended selection. A single reference or nested `of`/edge name that cannot express the split needs an explicit user selection or fails. Unmatched old keys never bind to a numerically identical key by accident: each match must be confirmed against the old and new file hashes.

The new import's origin is still `{step: import_id, role: {imported: {key: new_key}}}`. No alias is carried invisibly by the kernel. Candidate matching may use measured geometry, but closeness is evidence for an edit, not proof of identity or permission to alter geometry within 1 nm. The editor must not silently save an arbitrary member of a tied candidate set. A rename table inside the import was rejected because it would preserve stale keys indefinitely and need its own split/merge semantics. Ordinary rewritten references keep the saved recipe self-contained.

#### 4.18.2 IGES import

`import_iges` takes the same parameters as `import_step`: `file` and `pose`. **Definition.** The solid the IGES file's manifold solid B-rep objects (type 186) bound, placed by `pose`, with lengths converted to millimetres exactly. Reading, multiple solids and refusals are those of section 4.18.

An `import_iges` step may also carry `repair`, an explicit IGES repair policy with format `catallax-iges-repair-policy/1`: `operations` (`reconcile_constraints`, `close_trim_gaps`), `source_displacement_mm`, `representation_error_mm`, `beyond_resolution` and `approver`. Omitted, or with no operation selected, the file is read as above. With an operation, the file opens through the IGES repair route of piece 8. A component the route refuses refuses the step. A repaired component builds as a derived body marked `import.iges-repair`, never presented as the exact source. The step's import record has format `catallax-iges-repair/1` and holds the IGES repair record; it replays from the source and the record alone. The policy's format is a recipe check. Its limits are the importer's: a policy outside rule T3 is refused with `import.invalid-decision`. Replacing the file never carries the old policy to the new bytes; the replacement names its own.

```json
{
  "id": "box", "op": "import_iges",
  "file": {"name": "box.igs", "sha256": "<source SHA-256>"},
  "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]},
  "repair": {
    "format": "catallax-iges-repair-policy/1",
    "operations": ["close_trim_gaps"],
    "source_displacement_mm": "0.02",
    "representation_error_mm": "0",
    "beyond_resolution": true,
    "approver": "reviewer"
  }
}
```

**Names.** `{"imported": {"key": "D17"}}`, the directory-entry sequence number of the face's type 510 entity. The hash fixes the file, so these keys are fixed too.

**Impossible.** As section 4.18. Entities outside the supported IGES subset are a refusal naming the entity and type, not geometry.

Replacing an imported IGES file is the explicit edit of section 4.18.1, with IGES keys on both sides.

- **The same step shape as STEP import.** A separate operation names the format in the saved recipe, so no reader guesses a file's format from its bytes. The alternative, one `import` step with a format field, would change every saved `import_step`.

#### 4.18.3 Steps after a part that is not exact

An imported part whose file gives it no exact model still takes the steps after it, and so does any part within a tolerance that has no way on of its own kind, such as a form or a bent part. The caller passes the file as [`open_step`](../crates/catallax-import/src/tolerant/opened.rs) opened it, under its hash, to `evaluate_outcome_with_opened`, and no rebuild opens it again. A part with an exact model goes through the exact importer as before, up to a cut, a join, a hole, a fillet, a chamfer, a shell, an offset, a draft, a mirror, a pattern, a split or an extrusion up to a face that has no exact form or none within the allowance. That step and those after it then build within a tolerance. What the exact attempt spent is not charged to it. The import itself goes on the same way. Where it names one solid of the file, only that solid is read and built if the whole file has no exact form.

**What runs.** `boolean`, `hole`, `fillet`, `chamfer`, `shell`, `offset`, `draft`, `mirror`, `pattern`, `split` and `extrude_to`, one after another. Thicken refuses with `features.tolerant-input`. The same steps run on every body with stored tolerances, whatever step made it: a form, a bend or twist, a fitted corner. Only a round, a bevel, and a cut or union with an exact tool after a numerical fillet have constructions of their own.

Which way a file's loops run is read from the areas they go round on its flat faces, each edge by its own curve. So it does not depend on how a rim is cut into edges, and a tube with a thin wall opens the same with its rim in one circle or in several arcs. Every area that a boundary holds is summed this way, wherever one decides: on opening, in the choice of the boundary that goes round a face, and in the two readings of a written face in the parameters of its surface. In a plane the sum is exact, and it takes in the straight way across a corner where two edges end a little apart. A curve that a file writes in the parameters is summed exactly as a line, and as a spline by Gauss's rule between its knots. Where the kernel reads an edge's path in the parameters of a curved surface itself, the path has no form to sum, and its readings are summed by Romberg's rule, which leaves less than a thousand-millionth of the area round a whole circle where chords leave a two-thousandth.

A step may also start from a body that is exact, such as a part the exact import took. It is handed over with every edge it has. An edge that is the meeting of two surfaces is a line or a conic where the pair has one, and is otherwise walked on both surfaces from its start vertex, the way the two surfaces give it, to its end vertex, or all the way round where it has one vertex or none. Nothing but the edge bounds the walk, so the edge read is the arc between its vertices that it is, at any size of the part. An edge that does not come to its end is refused. The edge that a round's strip shares with a face beside it is walked the same way, from its one end to its other.

**The result.** `EvaluationOutcome::Tolerant`: one body for each lump, with a stated tolerance, never exact. The tolerance is the largest gap between an edge or corner and its faces, with a tenth more. From a plane, a cylinder, a cone, a ball or a ring the gap is a bound over the whole edge. From a spline or a turned surface it is read at four points in every smooth piece of the edge, and is a measurement and no proved bound. The body is written as STEP with that tolerance and read from those bytes, so it is an opened file like any other. A face that goes round its surface is written cut open along a seam: its boundaries then close in the surface's own parameters, one of them goes round the face, and a reader that works in those parameters has nothing to add or to guess. A seam is one edge used twice with two curves in those parameters, and a file does not say which curve is for which use. OpenCASCADE's reader tells them apart by their direction and where they start, and sets them again at each use of the seam, so the last use listed decides. So a seam's lines are written exactly along one parameter, the second as the first moved by one turn, and each boundary lists the seam's uses in the order that reader needs: on a cylinder, a cone, a ball or a ring the use that goes the seam's way last, which reads valid with and without that reader's repair, and on a turned or a spline surface the other one, which is what reads valid with the repair ([what was measured](evidence/tolerant-parts.md#a-seam-as-another-reader-takes-it)).

A ball has no axis of its own, and a seam that ends at a pole is what that reader took for another part of the ball: its own union of a block and a ball at an edge comes back from its own STEP file as another solid. So a ball's face is written on the ball with its poles where the face is not, 17 degrees or more from its edges, and then has no seam and no pole at all. Where the face leaves no two opposite points free that far from its edges, as a ball that stands out of a block by more than half does, it is cut in three along lines a third of a turn apart, and each part is written so. The parts are faces of the file with one name between them, and a part opened again has them as one face. The tip of a cone and the end of a turned curve on its axis are where their surfaces have them, and such a face keeps its one seam to the pole. That seam is the line to the pole that crosses the fewest boundaries, and the surface is written turned about its axis so that the seam is its own first line. A seam of an opened part that lies in pieces on its way to a pole is taken away and the face cut again. Faces keep their origins.

**What the steps decide by.** Two corners or edges closer than the sum of their tolerances and 0.000001 mm are one. Things that stay within 0.000002 mm of each other over a stretch have one contact there. Faces are exact surfaces and carry no tolerance: two that lie farther apart than that, but within the tolerance of a loose part, are not joined, and the step refuses. These are the contacts of two bodies and what a Boolean makes of them:

| Contact | Rule |
|---|---|
| corner on corner, edge or face | One corner. The edge or face is cut there where something else crosses it. A loose corner also takes in the point where its own faces meet, which can be farther from it than any of its edges ends. |
| edge along edge | One shared edge over the length they have in common. |
| edge in a face | The edge cuts the face where it runs from boundary to boundary. A piece with a free end separates nothing and is dropped. |
| face on face, in one surface | The part they share is kept once, by a union on the same side and by a cut on opposite sides, and dropped otherwise. |
| faces that cross | They are cut along the curve they share: a line, circle or ellipse where it is one, and otherwise a curve walked on both and fitted until it reads within 0.000002 mm of both at three points in every span. That is a measurement. |
| faces that touch at a point, along a line, round a circle, or over a strip or an area | No cut, unless the body falls apart by it, as told below. Surfaces that keep within 0.000002 mm of each other all over a strip or an area only touch. So do two of which one goes into the other by less than the two bodies are known to: what their edges and faces are off by, and no less than 0.00000005 mm, half of the least any file states. Faces drawn to touch, as a rounded edge and its wall, miss by the last digits of their file and stay a touch. |
| a face that goes into another by more than that, however little | Cut along the two curves they share, where the curves are more than 0.000016 mm apart. A bore that breaks through a wall by 0.0000001 mm opens it, by a slot about 0.0015 mm wide. Each edge that passes there goes through the other face twice and gets a corner on each curve. Between the two curves each face is on the other side of the other body from its parts beside them, and is placed by that. This holds where the shared curves are lines or circles. Other pairs still take a depth under 0.000002 mm for a touch. |
| edges of two faces that touch, such as the rims of two holes, or of a hole and a wall | One corner, at the point where the two are nearest. A closed edge whose only corner is such a touch gets a second corner on its far side, so every boundary of a face is a simple loop and two boundaries meet only at a corner they share. |
| a line of touch that is an edge of one face, such as the seam of a hole's wall | The other face is cut along it, and each wedge of material gets its own copy of the edge. |
| faces whose shared curves cross each other or themselves, such as two bores of one size or a ball that touches the wall of a bore | A corner where both faces have one normal. The curves end there. |
| a cone whose tip is on a face | A corner at the tip. |

A union joins the tool to the bodies of the part that it meets itself. The part's other bodies stay as they are, also where they run into those. Bodies that share no more than points, lines or circles stay separate lumps. A body that touches itself along an edge or at a corner gets one copy of the edge or corner for each wedge of material, so its boundary stays closed. `TolerantEvaluation::touches` gives one point for each place where a wall or a gap has no thickness left, such as two bores that meet along a line. A place is one when separate sheets of the boundary meet there. A sheet is what edges and corners join at the place, so one face can have a part in two sheets, as the wall of a bore has where another bore touches it along the wall's own seam.

A wall of no thickness holds nothing together. Where a cut or an intersection leaves a body with faces that touch along a line or a circle, it is also tried with both faces cut along that contact, and along those the two bodies had before. Where that makes more separate shells, the body has fallen apart, and the pieces are the result: a bore as wide as its block leaves two. Otherwise the body stays one piece with its faces whole, and the contact is listed. Contacts along any other curve are not cut.

**How shared curves are found.** One of the two surfaces is cut into parts inside the box where the faces can meet, and every part gets an answer. It is clear of the other surface when its middle is farther off than the part reaches. The distance from the other surface is also written as a polynomial over the part, with a bound on what the polynomial leaves out. Where that distance grows one way all over the part, or no normal of the part is along a normal of the other surface near it, no closed curve and no touch lies inside, so every curve leaves through a side, and the sides are searched as edges are. Where the distance keeps within 0.000002 mm all over the part, the part is one contact at any size. Any other part is halved. A curve goes through a contact only if the surfaces go deeper than that on both sides of it. No size of tool is assumed, so a tool a thousandth of the wall is found like any other. The work follows the box and what is in it, and faces that agree closely over a strip take no more of it than faces that cross.

Two faces are in one surface when the same bound keeps every part of one of them within 0.000002 mm of the other. Points only ever show that they are not. Splines on the same knots are told from their controls.

**What is refused and not guessed.** A curve two faces share that ends inside a face, crosses an edge where no corner was found, or leaves a corner too close to another to order them, refuses with `tolerant.section`. So do two faces whose distance stays unsettled after 400,000 parts. Every result is checked along lines through the parts of its faces. It refuses with `tolerant.check` where a line shows that it is not what the two bodies give, where no line through a part of a face tells, or where a part has no point to put a line through. More lines go through the point of each face nearest the middle of every face of the other body that can meet it, whatever the search found. Such a point often lies on an edge of the other body, as under the wall of a boss, and no line through it tells: it is passed over, since every part of every face has its own line. A hollow or a separate shell counts as inside or outside a shell of its body only when none of its faces runs through a face of that shell, and `tolerant.void` refuses a body whose shells do.

**The written file is judged again.** After that check a Boolean's result is written as STEP, read back from the bytes, and that body is judged against the two bodies it was made from by code that uses nothing the Boolean recorded. It refuses with `tolerant.gate` and the place where:

- a boundary does not close, passes a corner twice, or does not close in the parameters of its surface; no boundary of a face goes round it, or two do; a hole lies outside its face;
- two boundaries of a face come within 0.0000005 mm of each other away from a corner they share, or cross between their corners;
- two boundaries of a face that leave one corner nearly along one line come together again beside it, more than 0.00000011 mm from the corner, as OpenCASCADE's check of a boundary finds it: two lines or conics that lie on each other again, within 0.0000000001 in the parameters, after they have parted; any two that lie on each other again or cross where either bends by more than 0.0000002 mm on the way there from the corner. On a plane the edges are asked, on a surface that goes round the file's curves in its parameters;
- an edge ends farther from its corner, or leaves its faces by more, than one and a half times what the file states and the 0.000001 mm that corners are joined at, twice that for the faces;
- an edge's copy in the parameters of a face is more than 0.001 mm from the edge, beyond what the file states;
- a seam's two curves in the parameters of its surface are written, or its two uses are listed in a boundary, so that OpenCASCADE's reader would take the seam's two sides for each other, or a ball's seam ends at a pole;
- on a face that goes round a cylinder, cone, ball, ring, turned or drawn surface, read from the file's own curves in the parameters after each is put on the turn of the one before it, as that reader's repair puts them: a boundary does not go on, a face with a seam lies over more than the one turn between the seam's two copies, a boundary crosses itself or another, has the face on its right, or a point beside a curve is inside the face by the file's curves there and outside by its edges;
- a solid of the file is inside out or runs through itself, or the body is not what the operation gives, along lines through points of the two bodies' faces where a face of one is near a face of the other, through the box the two share, through every face the step made, through every face of the two bodies that the result does not keep as it was, and through one face of every shell, so that a hollow or a body far from where the two meet is read too;
- no line tells through a face the step made or did not keep, or through any face of a shell. A face is read beside its edges and at points inside it by its parameters, which a whole ball or ring has alone, along twelve directions each. What was not read is not taken for right. Only a face that is nowhere wider than its edges are loose has no point to read, and is left to the lines through the faces round it;
- the faces read back are not the file's faces in their order, so that the reading from the file's curves could not be placed.

The rules for boundaries are those OpenCASCADE checks a face by. A result that this kernel reads as right and OpenCASCADE reads as another shape was what earlier checks let through, because they read the body in memory with the Boolean's own reader.

A Boolean is judged on what it made. A face of the result that is written as a face of one of the two bodies is written, entity for entity down to the numbers, is that body's own face. The rules that read one face alone are not asked of it again, so a step is not refused for a face it left alone: its boundaries, its seams, its copies in the parameters and its second reading. How far each edge and corner is off is asked of every edge of the file, and the rules along lines of the whole body. A pattern joins its copies one after another and is judged once, against the first body and every copy. A fillet or a chamfer is judged the same way against the one body it was made on: the faces it made by the rules for one face, and along lines only that no solid of the file is inside out or runs through itself. What a strip may change, and that every chosen edge is gone, is asked below.

Every file given out is judged. A body that no judged step made as it stands is judged where it is written. One that is nothing but judged or opened bodies, each moved and set beside the others, such as a mirrored copy, a row of copies that stand apart, or an opened part given a pose, has nothing new but where it stands and how its file is written. Its file is held to that: every corner of each body, moved, is a corner of the file, every edge lies on an edge of the file at three places, the file has a face there that looks the way the body's does, every seam and every face that goes round is read as for any file, and a line goes through every shell. Any other body is judged against itself, every face of it by the rules for one face, and along lines through every shell and through faces all over it. There is one place where a body is written and opened, so no step can leave the judgement out.

**Fillets and chamfers.** A strip runs on from its edge to the next where the two turn by no more than 0.1 radians (5.7 degrees), as in OpenCASCADE. Sharper corners end a run, unless the next edge is chosen too.

An edge that its file writes in pieces, on one line or one circle between the same two faces, is one edge. The pieces are joined before any is chosen, and a chosen edge is found again in the changing body by what an edge is: its curve, the stretch of it, and the two faces it lies between, each face being its surface and the side of it the body is on. So a strip never takes one piece and leaves the next, and it never takes the edge of another lump that stands along the chosen one, such as a plug on the rim of a bore. A reference that finds no edge refuses with `fillet.lost-edge` or `chamfer.lost-edge`, and so does a chosen edge that the body no longer has when the strips are put in. A point that picks an edge may be at the place where the file cuts that edge in two: it picks the edge.

A run of edges that go on from one another without a corner has one bevel, with its two distances the same way round along all of it. An edge that is not named takes them as the named edge has them that it goes on from. References that give one edge, or two edges of one run, the two distances the other way round refuse with `chamfer.conflicting-distances`, whichever of them comes first.

| Where | What the strip does |
|---|---|
| The contact reaches a smooth edge of its face | It goes on onto the next face, as often as it takes, also where the ball has no place beside the face at the edge itself. The strip breaks where the contact turns a corner. The ball goes on from where it was, and never to another ball that the plane square to the edge also holds. |
| The edge bends little wider than the ball | The strip goes the way of the ball's centre there, and each of its sections is square to that way and not to the edge. |
| The ball rests on two places of one side at once | The strips before and after end on one arc of that ball, between the two places. No line of the joint may leave a face or a strip by more than 0.005 mm, and how far it does is stored. |
| Two chosen edges meet | The strips end on each other, along the curve their surfaces share. Two that miss each other by no more than 0.005 mm share a corner. The gap is stored, and so is how far the shared curve is off either strip. |
| Three rounded edges meet, all hollow or none | They end on the ball that touches all three faces. A bevelled corner ends in the curves the bevels share. |
| The strip's contact rests nowhere on a wall beside its edge, or on what goes on from that wall without a crease | The step refuses with `fillet.radius-too-large` or `chamfer.tolerant-clearance`, as the exact way does. The wall is lower than the strip is wide, and what is left would be no round between the two faces. |
| The contact runs along the far border of a wall | The wall is gone, and the strip ends on the border. |
| The contact leaves the wall over part of its length, as over a hole | The strip is cut off there. |
| A wall stands closer than the strip is wide | The strip goes round it, and the wall goes on down to the strip. |
| A boss, a rib or a hole stands wholly within the strip's width | It stays, and its walls go on to the strip. |
| The run ends at open air | The strip runs out over the end. |
| The run ends at a wall | The strip ends on the wall. |
| Neither, such as where the faces go on past the edge | The strip ends square to the edge, on a flat piece. |
| A hollow lies behind the faces | The strip opens it. |

A ball that cannot go on, or whose strip folds, refuses with `fillet.radius-too-large` and the place where it stops, unless the strips before and after it meet over that part. Two strips that end farther apart than a joint may be refuse with `fillet.tolerant-end`, the place, the distance and the reason.

The strips replace the part of the boundary that holds the edges, from contact curve to contact curve. Which part that is follows from the curves alone, however many faces it runs over. Where they do not close round one, no body comes out and the step refuses. Nothing looks for crossings of a strip with the faces it touches along its border, so each such pair is proved clear: away from the border the two do not meet, and beside it, within a quarter of the strip's size, the strip goes no deeper through the face than 0.0001 mm and the tolerance of its own edges. What is not proved is refused.

**What a strip may change.** A strip takes away, or fills, only the wedge between itself and the two faces beside its edge. What lies wholly in the wedge goes with it: a dent shallower than the round cuts, or a bump lower than a hollow round fills. What stands on those faces and reaches out of the wedge stays: a boss on the face beside a rounded edge, a hole in the floor under a hollow round. SolidWorks calls this keeping features.

The part of the two faces that goes is the floor of the wedge. The walk over the boundary that finds what goes never crosses a border of the floor where the next face leaves it on the far side from the wedge. Where such borders close round a foot, the body is closed under it for the time being by the piece of the floor inside. Once every strip of the step is in, a column from that piece towards the strip, between the walls carried on, is joined to the body, or cut out of it under a hollow round, as a Boolean. So the walls end on whatever strips, joints and corner balls lie under the foot.

A wall is carried on straight only: along one direction in which every wall of the foot keeps its surface, as the walls of a drilled hole and of an extruded boss do. The step refuses with `fillet.radius-too-large` or `chamfer.tolerant-clearance`, and names the place, where the walls do not go on straight, as a cone's do not, where too little of the body lies past the strip, and where a later strip of the same step changes the face under the foot. It refuses with `tolerant.section` and the place where a wall on the floor runs on past the strip and the strip did not go round it, such as a boss that one strip goes round and the next covers.

The result is then compared with the body before the step, by the boundary alone. A point of an old face that the result lacks, and a point of a new face, must lie in the wedge of a chosen edge: in the section of the edge nearest the point, no farther from the edge than the strip's contacts and a tenth more, on the wedge's side of both faces within 0.005 mm, and beyond the strip. Within one size of an end of the edge, and past it, the last is not asked: other strips, a ball or a flat piece end the strip there, and past an end the strip goes on along the edge's curve as far as it takes to leave the body. Any other change refuses with `tolerant.check` and the point. A face that both bodies have, on the same surface with the same edges, is not read. Every other face is read at up to four points inside and at the middle of each edge, taken on the face and placed with the tolerance stored on its edges, so the comparison is by points and proves nothing between them. `EditSolid::blended_within` asks the same of any body.

That comparison sees what a step changes too much, and not what it leaves: a body handed back as it was differs nowhere. So each chosen edge is also asked for, at three places along it. The result must have no edge there between two faces that look the two ways the edge's faces did, told apart from a strip's own border by a quarter of the angle between them. A result with a chosen edge still on it refuses with `tolerant.check` and the place.

Where the body touches itself is read again on the result. A contact on a wall that a strip took away is gone, and a strip that comes to lie against a face it does not end on is one.

An opened part with an exact model whose fillet or chamfer has no exact form goes on in the same way, with a stated tolerance. So do the steps after it. A request that contradicts itself is not built a second way: a reference that names two edges as well, an edge given its two distances both ways, a size that is not positive. Where both constructions refuse, the code of the exact refusal stands, as without an opened file, and its detail adds what the second found. A strip too large for the part keeps its own code and place. An attempt that ran out of work or time decided nothing, and is reported as undecided.

**Walls, and bodies grown and shrunk.** `shell` and `offset` follow their definitions in sections [4.7](#47-shell) and [4.8](#48-offset): both end at the points whose nearest kept point is exactly the distance away. A `shell` or `offset` on an opened part with an exact model is built this way too where the exact step has no construction for it.

| Where | What the inner side is |
|---|---|
| Inside a face | The face moved along its normal. A plane, cylinder, cone, ball or ring stays one, and a circle or line turned about an axis is the ring, ball, cylinder, cone or plane it makes. Any other turned face stays turned, with its profile moved. One that comes past its axis ends on it in a point, and one that turns back or runs into itself is moved in parts. Where a face ends on its axis smoothly, as a dome does, that point goes along the axis. A spline face is a spline. Both are within 0.00001 mm of their true place. |
| At an edge the wall is on the outer side of, such as a box's | The moved faces cut each other, and the corner is sharp. |
| At an edge the other way round, such as the foot of a boss | A pipe about the edge. |
| At a corner of such edges, or at the tip of a turned face, such as that of a drilled hole | A ball about the corner. |
| At a round or bevel that is smaller than the wall | Nothing of it is left, and its neighbours meet. |
| Round a pin, in a rib or in a neck thinner than twice the wall | Nothing is hollow, and it stays whole. What is wide enough beside it is hollow. |
| At an opening | The wall ends in the opening's own face. Where it leans over the opening, or the opening is at the foot of a standing wall or runs on smoothly from it, the wall ends in a pipe about the edge. |

Each face of the inner side is named `inner.of`, `round.edge` or `round_corner.vertex`, as those sections say. The wall is the body with the hollow taken out of it, and the result is judged as that cut is. Its outer faces are the body's own. Before that, the hollow is read both ways: points of it, and of every edge of it, are as far from the nearest kept face as asked within 0.0001 mm and what the edges state, and the moved point of every sampled point of a kept face that no other is nearer to is on it. These are samples and no proof. That no cut is missed is proved: any two sheets are searched for shared curves, but for those proved to keep apart, and no sheet runs into itself. Where that cannot be told within the steps allowed the wall is refused with `tolerant.section`. Two that go on into each other along an edge are proved to do nothing else, or are cut along each other elsewhere.

A wall that does not fit is refused with `tolerant.too-thick`, the place, and the largest wall that works where one was found: where a spline face is curved too tightly, where an edge bends too tightly for the pipe about it, and where nothing is left inside. Where several places are too tight, the figure is the smallest, whichever face comes first. For a skin of spline faces it is [proved](SURFACE-BODIES.md#moving-a-whole-skin), and it is 5 to 15 % under the true limit. Other refusals: `tolerant.level-edge` for an edge that runs out into a smooth face or turns from hollow to round, which is not supported yet, `tolerant.lost-face` for an opening that names no face, and `tolerant.section` where the moved faces do not close.

**Drafted walls.** `draft` follows its definition in section [4.10](#410-draft). The lines from the neutral curve make a plane for a flat wall, a cone for a wall round the pull where the neutral plane is square to the pull, also where a cylinder leans from the pull by the last digits of its file, and a ruled spline for any other wall, within 0.000001 mm of the lines. A `draft` on an opened part with an exact model is built this way too where the exact step has no construction for it.

| Where | What the draft does |
|---|---|
| A wall and a face that stays | The face keeps its surface, carried on or cut back, and ends where the wall is now. |
| Two chosen walls that go on into each other, as a side and its rounded corner | They still do. |
| A corner where more than three faces met | It parts into corners of three with new edges between, as the tip of a pyramid does when one side is tilted. |
| A bevel or a rounding that the wall has passed | It is gone, and the wall ends on what was behind it. |
| A hole or a pocket behind the wall | The wall opens it. |
| A boss that the wall leans in under | It stays where it stands, and its underside is open where the wall has gone back. |
| Walls that meet before the face they ended at | They end where they meet: a boss in an edge or a tip, with its cap gone, and a hole likewise, with its mouth closed. A curved wall that is no cone refuses there with `tolerant.draft`. |
| A part of several solids | Each is drafted by itself. One with no chosen wall stays as it is. |
| Lumps of a drafted solid | Those that the neutral plane goes through or that stand on it stay, or those that hold a point of `keep_regions` (section 4.10.1). Where none is there, a lump that is in one stays, and a solid that the draft has parted refuses with `draft.missing-keep-region`. |

The new boundary has the same faces round the same corners, so it always closes, but it may run through itself. Then its faces are cut along each other, and a part of a face stays where the boundary goes round one side of it once and round the other not at all. The result is compared with the body before, as a rounded one is: it may differ only beside a chosen wall, between the wall's old place and its new one.

Then it is asked what the walls have swept. In a plane beside the neutral one a wall moves from its old place to its new one, and the points it goes over change. A point that changed has to lie between the two places of a chosen wall, in the part of that plane that the wall bounds: the walls of a hole that have met inside the part do not come out of its side. And a point straight across from a wall, with nothing between, has to have changed. This knows only the body before and where the walls are, and not how the result was made. A draft that fails it is refused with `tolerant.draft` ([what was measured](evidence/tolerant-draft.md)). Then its file is judged.

A wall that comes clear of a face it was joined to has no edge with it any more, whatever builds the step. The step refuses with `tolerant.draft` and the place. This is common beside a rounded edge that is not chosen: a wall that leans out leaves the rounding at once, and choosing the rounding too takes it along. The refusals of section 4.10 keep their codes: `draft.parallel-face-normal`, `draft.missing-neutral`, `draft.degenerate-neutral`, `draft.degenerate-support`, `draft.angle`, `draft.zero-pull`, `draft.zero-neutral-normal`, `draft.invalid-keep-region` and `draft.missing-keep-region`. A draft that keeps nothing refuses with `tolerant.empty`, and one whose walls close over the whole body with `draft.reversed-solid`.

**What the reading of a face costs.** Whether a point is on a face is asked by steps that have no budget at hand. What is read of the face's boundary for it is counted and charged to the step, one unit of work for 256 chords or boxes of chords, which is what a unit takes in time elsewhere, so a face with many holes cannot run past the work limit unseen.

Not every chord is read. The chords of an edge are kept in boxes of eight. A point is held against the boxes of the face's edges first, and the edges are read from the nearest box on, until the next box alone is farther off than the edges that count; within an edge, a box of chords farther off than the nearest chord so far is passed over. A path across the face in the parameters of its surface reads the stretches of eight chords that its line comes near. A stretch that lies farther to one side of the line than eight times what its chords may be off the curve cannot cross the path, and all it could add is that the path is told eight times over there, where every reader of a path takes four times for as good as any. So each answer is the one that reading every chord gives, and a tolerance has no part in which chords are left out. Read whole, a path on the public parts took 650 to 2,100 chords. The judgement of a moved copy looks up the file's corners and faces by their boxes, and that of a face's outline holds each stretch only against those beside it, and both charge what they read.

**Split.** With a plane, the part above is what the body shares with a block that stands on the plane and holds all of the body on that side, and the part below is the body without it. A face of the body in the plane is settled as in any Boolean. With a path, the sheet of section 4.23 and the body are cut along each other as two bodies are. The parts of the sheet in the material are the cut, and the body's faces fall into groups that only the cut parts. A group is on the side of the sheet that its border runs along. A hollow that the cut does not touch is on the side of whatever a line from it through the material comes to first. Each half is judged as the body without the other half, so the two make up the whole and share nothing. A sheet that ends in the material, a piece with the sheet on both sides and a lump that the sheet misses refuse with the codes of section 4.24. A plane that leaves nothing on the side that was asked for refuses with `tolerant.empty`. The application can also split by chosen faces of any solid: `EditSolid::split_by_sheet` with `EditSheet::of_faces`.

**Extrude to.** The profile is swept past the body and cut where its lines first come to the limit (section 4.1.2). Limits in one plane cut it by the plane, and the faces must hold all of the end: a border of theirs may run along the outline of the profile within twice what the borders are off by and 0.00001 mm. Other limits, round or spline, are laid across the sweep as they are, and a part of a wall stays where its line has not come to one yet. Such a result is written and read back, and then held to the definition: a little to either side of every face, a place is in the body where it is in the sweep and its line has not come to the limit. These are samples and no proof. A line that comes to no limit refuses with `features.limit-missed`, a sweep along a flat limit with `features.limit-parallel`, and one whose lines beside each other end on two folds of the limit, or past a border inside the profile, with `features.unsupported-curved-limit`. The result is a body of its own, and a Boolean adds it or cuts it.

**IGES.** `write_iges` writes an opened part that is not exact as a manifold solid, with the part's tolerance as the file's resolution and no stated deviation. Its faces have the boundaries of the part's STEP file, with a seam where a face goes all the way round, and every edge on a curved face has its path in the surface's parameters. The face of a cone that goes up to its tip is written as the part has it, without a seam or a path; a tip that ends no edge is a loop of one vertex. A whole ball, which has no edge, is written as three faces.

### 4.19 Mesh import

| Parameter | Value |
|---|---|
| `file` | `name` and `sha256` |
| `pose` | placement |
| `scale` | millimetres per file unit |

**Definition.** The closed, oriented triangle mesh bounds a polyhedron, and the solid is the region it encloses, placed by `pose` after `scale`. Every coordinate in the file is a binary or decimal number, which is an exact rational. PRD section 7 describes the reconstruction route: an AI model writes ordinary recipe steps from the mesh, and the app measures the deviation. The import step stays as the reference that deviation is measured from.

**Names.** `imported`, one origin for each planar face. Edge-connected coplanar triangles make one face, and its `key` is `t` and the number of its first triangle in the file, counted from 0, such as `t42`. The file is fixed by its hash, so the key is too. A region whose boundary passes a vertex twice is built triangle by triangle, each with its own key. Recipes saved while the whole surface had one origin refer to it by the role `mesh`. That role still matches every face of the import, also inside the origin of a copy, an inner wall, an edge or a corner made from one.

**Impossible.** A mesh that is not closed or not consistently oriented. Triangles that cross. `scale <= 0`.

**Files.** Binary STL, ASCII STL and Wavefront OBJ, told apart by their content. A binary STL coordinate is its exact binary32 value and a text coordinate is its exact decimal. Vertices with exactly equal coordinates are one vertex; nothing is joined by distance. An OBJ face must be a triangle; a polygon is refused, never split. A file with no triangles is the empty solid. A file whose bytes do not match `sha256` is a recipe error, not geometry.

**Refusals.** The impossible cases have their own codes: `import.mesh-open` for an edge with one triangle, `import.mesh-orientation` for an edge used more often one way than the other, `import.mesh-degenerate` for a triangle of zero area, which has no orientation, `import.mesh-crossing` for two triangles that meet away from their shared edge or vertex, `import.mesh-winding` when the winding number is not zero outside and one inside, as for an inside-out surface or a cavity facing the material, and `import.mesh-scale`. An edge shared by four or more triangles (`import.mesh-nonmanifold-edge`) or a vertex joining two fans of triangles (`import.mesh-pinched-vertex`) still bounds a solid; these are unsupported, not impossible. Unreadable bytes refuse with `import.mesh-malformed`.

**Size limit.** At most 200,000 triangles. A larger file refuses with `import.mesh-too-large`, which states the count when the file gives it, before any geometry is built. The B-rep sets the limit: it holds each triangle that no coplanar neighbour absorbs as an exact planar face. Raising the limit is speed work for M26.

- **A closed mesh is required.** Inside and outside are then decided exactly, by an integer winding number. The alternative is the generalised winding number, which accepts open scans. Real scans have holes, but the inside test would then involve solid angles and a chosen threshold.

#### 4.19.1 Open scans as reference data

Version 4 adds `scan_import` with `file`, `pose` and `scale` in the same order as mesh import. Its value is the placed union `M` of the file's closed triangles, a reference surface with no inside or outside. Boundary edges, inconsistent triangle orientations, crossings and isolated samples are allowed. Degenerate triangles contribute their segments or points. Empty data is an empty reference. Coordinates remain exact file rationals under exact scale and placement; `scale <= 0` or a hash mismatch is a recipe error for this non-solid value.

**Reading.** A scan is read by the mesh readers of section 4.19, and nothing is joined by distance. An OBJ vertex that no triangle uses is an isolated sample unless it equals a triangle corner, so a file of vertices alone is a point cloud. A triangle of zero area contributes its longest side, or its one point when its corners are equal. The rotation of `pose` is the rational orthogonal matrix of its quaternion, so placed points stay exact. The reader reports, and never repairs, the distinct points, triangles, degenerate segments and points, isolated samples, boundary edges used by one positive-area triangle (the borders of holes and of the scanned region), edges used twice in one direction, and edges used by three or more triangles. A scan holds at most 200,000 triangles and its OBJ file states at most 1,000,000 vertices; above either it refuses with `import.scan-too-large`. The check refuses `scale <= 0` as a recipe error, and a direct read refuses it with `import.scan-scale`. Bytes whose SHA-256 differs from the step's refuse with `import.scan-hash` before they are read. Unreadable bytes keep the mesh reader's `import.mesh-malformed`. Distances to the reference for sampled deviation reports are computed on the points' nearest binary64 copies and are unproved.

A scan has no body faces, solid face origins or volume. Source items may be selected by their index in the hash-fixed file for reconstruction measurements, never as a solid face reference. `scan_import` cannot be the recipe result or an input to a solid boolean, shell, offset, fillet or other body operation. Those type mismatches are recipe errors, not geometric refusals. Replacing a scan uses the same explicit file/hash edit as STEP replacement; sample indices are not assumed to survive a replacement.

The application reconstructs a solid by writing ordinary recipe steps against the reference and evaluating those steps under their existing definitions. It reports measured deviation against the saved scan hash and recipe revision. For scan surface `M` and reconstructed body boundary `B`, report separate directed bounds

`d_scan_to_body = sup_(x in M) inf_(y in B) |x-y|`,
`d_body_to_scan = sup_(y in B) inf_(x in M) |x-y|`.

Report certified intervals only when the whole surfaces were covered with a proof. A finite sample report must state the sampled domain and maximum observed distances, not claim a Hausdorff bound. Direction matters: an intended closure over a hole in the scan can have a large body-to-scan deviation even when scan-to-body is small. Distance to an empty comparison set is infinite; two empty sets have zero directed deviation. A nonempty scan versus an empty reconstruction has infinite scan-to-body deviation.

The reconstruction's model error remains relative to its own exact recipe under ARCHITECTURE.md. Scan deviation is a separate measurement, not a claim that the unknown scanned object is correct within 1 nm. There is no winding threshold, automatic hole closure or inferred solid in `scan_import`. This preserves the observed data and makes every solid assumption visible in the reconstruction recipe. Reference storage needs no new surface carrier beyond exact triangles; certified deviation to reconstructed curved faces needs the corresponding closest-point proof paths.

### 4.20 Bend and twist

Version 5 adds `twist` and `bend`. Each sends one body through a space warp: Barr's global deformations (Barr, "Global and local deformations of solid primitives", SIGGRAPH 1984), in the frames SMLib's `SmTwistVolume` and `SmBendVolume` define.

| `twist` parameter | Value |
|---|---|
| `body` | the body |
| `axis` | `point` `O` and `direction` `a`, not zero |
| `angle` | signed turn `θ` in degrees, right-handed about `a` |
| `length` | positive distance `L` along the axis over which the turn is `θ` |

**Definition.** With `â` the unit axis, a point `p` at `w = (p − O)·â` turns about the axis by `θ w / L`. The plane across the axis through `O` stays put. SMLib states the same map by its period, the distance for one whole turn, `360 L / θ`; the angle over a length reads as a designer states a twist. A twist is one-to-one and keeps volume.

| `bend` parameter | Value |
|---|---|
| `body` | the body |
| `axis` | `point` `O` and `direction` `a`, not zero |
| `toward` | the direction from the axis to the neutral plane, not parallel to `a` |
| `radius` | positive distance `R` from the axis to the neutral plane |

**Definition.** Let `â` be the unit axis, `m̂` the unit part of `toward` across it, and `b̂ = â × m̂`. A point with coordinates `u = (p − O)·m̂`, `v = (p − O)·b̂` and `w = (p − O)·â` goes to `O + u cos(v/R) m̂ + u sin(v/R) b̂ + w â`. Planes `u = c` become cylinders of radius `c` about the axis, so the neutral plane `u = R` keeps its lengths, as sheet metal does in a brake press. The plane `v = 0` stays put. Volume scales by `u / R`, so a plate centred on the neutral plane keeps its volume.

**Names.** Neither makes faces. Every face keeps the origins of the body's face it came from.

**Impossible.** A zero axis; for a twist, `L <= 0`; for a bend, `R <= 0` or `toward` along the axis. A bend whose body reaches the axis (`u <= 0`) or spans a whole turn or more along `b̂` (`v` range `>= 2πR`): SMLib's bend is defined on the half-space `u > 0` and folds the body onto itself past one turn.

**Construction.** Both build only as fitted geometry, through the numerical outcome; the exact build refuses with `deform.requires-numerical-evaluation`. SMLib keeps a warped surface procedural (`SmSrfInVolume`) and makes a B-spline only where an exact one exists. Catallax has no procedural carrier, so it follows OpenCASCADE's conversion of a procedural surface (`GeomConvert_ApproxSurface`): each face's warped surface and each edge's warped curve is fitted in binary64 as a B-spline over the source's own parameters. Faces keep their source charts and trims, so topology and keys carry over. The source is any body the numerical embedding takes (planes, cylinders, cones, spheres, tori and spline faces, with line, circle and spline edges), or a body that already has tolerant entities.

**Fits.** A face is fitted with cubics over the box round its trims. A line or a spline edge is fitted with cubics, and a circle with quintics. A source without knots is interpolated at equally spaced nodes with not-a-knot ends, the spans doubled from four (eight for a quintic); past 64 spans they grow by the fit's order of convergence. A spline source puts each of its knots at a node of the fit: a single knot where the source is C2, a double knot with the first derivative interpolated where it is C1. A fit stops at 256 spans a side.

**Proof.** Every fit is proved, not only sampled. On each cell between nodes the warp of the source is expanded as a Taylor polynomial of the fit's degree, with a remainder of the next order, in interval arithmetic on the recipe's own map. The difference from the fit is a polynomial, bounded by its Bernstein coefficients. A fit is accepted when its error at the eighths of every span is within a quarter of rule T2's target and its proved bound over the whole range is within half of it. The result carries both bounds for every face and edge. An edge use then stores, as the bound of a derived copy, the edge's bound plus the face's plus the gap of the source use times the warp's largest stretch along the edge. The source gap is the one a numerical source states, or is proved here: by the same expansion on an analytic face, by the kernel's whole-range edge prover on a spline face. No tolerance comes from a sample. [The evidence](evidence/p21-bend-twist.md) has the argument and the measurements.

**Refusals.** `deform.bend-axis`, `deform.bend-overlap`, `deform.definition` and `deform.fit`, as before. On a body with a curved face or edge the bend's two domain rules are decided on interval enclosures of each face over its parameter box. `deform.unsupported-face` names a spline face that is only C0 across a knot inside the face, and `deform.unsupported-edge` a curve that is not a line, a circle or a spline. `deform.source` names an edge use whose source gap is not proved on an analytic face, and `numerical.edge-proof` one the kernel's prover could not bound on a spline face. A source the embedding does not take keeps the embedding's refusal: more than one shell, a whole sphere or torus, a face with no boundary. A face whose warped chart is not regular over its whole box, such as a cone with its apex, is refused by the atlas admission. A later bend or twist reads the result. A Boolean, a hole, a fillet, a chamfer, a shell, an offset, a mirror and a pattern take it as a [body with stored tolerances](#4183-steps-after-a-part-that-is-not-exact).

- **A warp of the whole space.** SMLib bends and twists everything, without trim planes. The alternative is a bend zone between two planes with rigid motion beyond it, as some CAD tools offer. That needs knots where the zone ends and a choice of how far the zone reaches, and no reference kernel defines it.

### 4.21 Mesh Booleans

Version 5 adds `mesh_boolean`: the union, difference or intersection of two closed triangle meshes, kept as a closed triangle mesh.

| Parameter | Value |
|---|---|
| `kind` | `union`, `subtract` or `intersect`, as for `boolean` |
| `target` | a mesh step: `import_mesh`, `mesh_boolean` or `mesh_decimate` |
| `tool` | a mesh step of the same kinds |

**Definition.** The region is the one `boolean` defines for the same two solids (section 4.4). The result's surface is made of pieces of the operands' triangles, each split along the curve where the two surfaces cross; the tool's pieces face inward for `subtract`. Every new vertex is the exact rational point where an edge of one mesh crosses the plane of a triangle of the other, or crosses an edge of the other in a plane they share, and every decision is an exact orientation sign, so nothing is joined by distance, as in section 4.19. Where the two surfaces share a planar region, the result keeps one copy of it, the target's, when the solids lie on the same side of it and the operation is `union` or `intersect`, or on opposite sides and the operation is `subtract`; otherwise it keeps neither, since material then lies on both sides or on none.

**Names.** It makes no faces. Each face keeps the origin of the imported face its triangles came from, through any chain of mesh steps. Coplanar neighbouring triangles join one planar face only when they share that origin. A name belongs to one plane. Pieces of one cut face that lie apart in its plane keep its name, as section 3.2 has it. Where a mesh step leaves the triangles of a face in faces that share an edge or lie in different planes, the name ends. Each of those faces gets a key of its own: the old key, a dot and the number of its first triangle in the file, such as `t44.45`, with `-2` and so on where one triangle of the file ends up in several of them. So no two faces that share an edge have one name. A saved reference to a name that has ended matches nothing, and the step that uses it refuses; it never takes one of the pieces. A reference to the whole import by `mesh`, or by the step alone, still includes them.

**Impossible.** None beyond the operands' own: two valid closed meshes always have a Boolean.

**Construction.** It follows SMLib's `SmPolyMerge::ManifoldBoolean`: candidate triangle pairs come from a box tree, each pair is intersected, the intersection edges go into both meshes, the pieces are sorted into inside and outside of the other solid by a flood fill that stops at intersection edges, and the operation keeps its pieces. SMLib works in binary64 and relates points within its tolerances. Catallax works on the exact coordinates instead: the corefinement of CGAL's Polygon Mesh Processing package under its exact-construction kernel. Each cut triangle is retriangulated in its own plane, its intersection segments recovered by edge flips (Sloan 1993). Triangles that overlap in one plane are cut along the parts of each other's edges that lie inside them, so a piece lies either in the other surface or off it. A piece in the other surface is decided by its own orientation against the coincident triangle's; one exact winding number per flood-filled set of the other pieces, along the import's perturbed ray, decides inside or outside. The result passes the full closed-mesh check of section 4.19 once, and its B-rep is built as an imported mesh's is. OpenCASCADE's open-source kernel has no mesh Boolean.

**Refusals.** `mesh-boolean.non-manifold` when the meshes touch along an edge or at a point so that the result is not a manifold solid, as section 4.19 refuses for an import. `mesh-boolean.internal` names a result that fails its own check, which is a bug. A step that is not a mesh step is a recipe error. The field kernel refuses `mesh_boolean` with `field.unsupported-operation`, so a print of its result refuses too.

- **A separate operation.** `boolean` keeps every answer it gives today. On two 224-triangle sphere imports it had not finished after ten minutes in a recorded run; `mesh_boolean` builds the same region in about 1M work. SMLib keeps the two apart as well (`SmPolyMerge` beside `SmMerge`). The alternative is to send `boolean` to this path when both inputs are meshes; that changes existing B-rep results and their face structure.

### 4.22 Mesh decimation

Version 5 adds `mesh_decimate`: a closed triangle mesh with edges collapsed towards a triangle count.

| Parameter | Value |
|---|---|
| `body` | a mesh step: `import_mesh`, `mesh_boolean` or `mesh_decimate` |
| `triangles` | the triangle count at which collapsing stops, a positive integer; the result keeps more when its queue empties first |

**Definition.** Edges collapse one at a time, cheapest first by the quadric error metric of Garland and Heckbert ("Surface simplification using quadric error metrics", SIGGRAPH 1997), until at most `triangles` remain or the queue of collapses is empty. A vertex's quadric is the sum over its triangles of the squared distance to each triangle's plane, weighted by a third of the triangle's area, as SMLib's `SmQuadricVertexAttr` weights it; a collapse adds the two quadrics. Each edge is queued at one placement for the surviving vertex: whichever of the two ends and their midpoint has the least error, Garland and Heckbert's own fallback set. Ties break by vertex index. A collapse is allowed when it keeps a 2-manifold, by the link condition of Dey, Edelsbrunner, Guha and Nekhayev ("Topology preserving edge contraction", 1999), and when no moved triangle turns over or becomes flat: each moved triangle's exact normal keeps a positive dot product with its old one. A refused collapse leaves the queue. After each collapse, every edge at the surviving vertex is queued again with new costs, so a refused edge comes back only when a collapse moves one of its ends. An empty queue therefore does not prove that no allowed collapse is left: a refused edge can be allowed at another placement, or after a collapse nearby that moves neither of its ends. A second `mesh_decimate` step starts a new queue and can collapse more. A count at or above the mesh's own keeps the mesh as it is.

**Names.** It makes no faces. A collapse keeps every triangle it does not remove, with corners moved, so each result triangle keeps its input triangle's origin, unless the collapses bent its face into several. Then the face's name ends and its pieces are named as in section 4.21. Neighbours from two faces of the import that end up in one plane stay two faces.

**Impossible.** `triangles` of zero.

**Construction.** It follows SMLib's `SmPolyDecimate::DoQuadricDecimation` with four differences, each for a reason. The optimal point `-Q^-1 b` needs a rank test with a threshold and is a fitted binary64 point, while ends and midpoints are exact, so the result stays an exact mesh. SMLib checks no topology; the link condition keeps the result a closed manifold. SMLib checks no inversion; the normal test does. The queue is SMLib's: `GetOrCreateQuadricEdgeAttr` gives each edge one point, the main loop marks an edge whose `SqueezeEdge` fails as bad and skips it from then on, and a collapse costs only the moved edges again. Here a refused edge also comes back when a collapse moves one of its ends, because the move changes what its test saw; SMLib keeps it out. Costs and placement choices are binary64 decisions; the chosen positions and the inversion test are exact. The result passes the full closed-mesh check of section 4.19 once. OpenCASCADE's open-source kernel has no decimation.

**Refusals.** `mesh-decimate.crossing` when the collapsed surface would cross itself, which only the final check sees; the first build does not test crossings per collapse. `mesh-decimate.internal` names any other failed check, which is a bug. A step that is not a mesh step, or a count of zero, is a recipe error. The field kernel refuses `mesh_decimate` with `field.unsupported-operation`.

- **A triangle count, not a deviation.** SMLib's stopping test also takes a maximum quadric error, but its own code applies it only when an edge first enters the queue. A count is what a designer can predict. A bound on distance from the input needs a certified surface-to-surface distance, which coverage follow-on item 3 can add.
- **One placement per edge, as in SMLib.** The alternative tries the other two placements of a refused edge and queues again every edge whose neighbourhood a collapse changes, so that an empty queue proves no allowed collapse is left. SMLib does neither. It would test again the edges around every neighbour of the surviving vertex after each collapse, and it can change results this step gives today.

### 4.23 Imprint

Version 6 adds `imprint`: the target with its faces cut where a tool meets them.

| Parameter | Value |
|---|---|
| `target` | body `A` |
| `tool` | body `B`; absent when `path` is given |
| `path` | a path `C`, in place of `tool` |
| `direction` | optional with `path`: a nonzero vector `d` |
| `faces` | optional with `direction`: face references; absent or empty means every face |

**Definition.** The point set is `A`. Each face of `A` is cut along curves, and the cuts stay as edges:

- With `tool`, along the curves where the boundary of `B` meets the face. A tool that misses `A`, or an empty tool, leaves the faces of `A` as they are.
- With `path` alone, along the curves of `C` that lie on the face.
- With `path` and `direction`, along the curves where the sheet `S` meets the face. `S` is the set of points `c + t d` for every `c` on `C` and every real `t`: the path swept along `d` both ways. Only the faces that `faces` chooses are cut.

**Names.** None made. Each piece keeps the set of the face it came from (rule 3 of section 3.2), so a reference to that origin resolves to every piece. A reference with `near` (section 3.4) picks one.

**Impossible.** A target with no material, and a tool with no material, such as a surface body. A cut whose end lies inside a face, because a face holds no edge with a free end: `boolean.imprint-open-end`. One cut from rim to rim of a closed band, which leaves the band in one piece with a slit: `boolean.imprint-slit`. A path curve that lies on no face of `A`: `boolean.imprint-off-body`. A path that does not sweep a sheet along `d`: a line along `d` (`features.sheet-along-direction`) or an arc whose plane holds `d` (`features.sheet-arc-in-plane`).

- **The cuts break the maximal face structure on purpose.** An imprint exists to keep edges between faces on one surface, so its own result is the second exception of section 1.4. A later step that sews faces, such as a boolean or a split, merges the pieces back. The alternative is keeping imprint edges through every later step. Each operation would then have to tell an imprint edge from a redundant one, and existing recipes would make different faces.
- **A path is projected along a direction, both ways.** A sweep along a direction is exact for every path the language has: a line sweeps a plane, an arc a circular or elliptic cylinder, and a spline span a ruled rational patch. OpenCASCADE's cylindrical projection (`BRepProj_Projection`) also projects both ways; `faces` chooses which faces take the cut. The alternative, a projection along face normals, gives curves of higher degree that have no exact representation here. Normal projection, wrapping and projection from a point are not covered.
- **A tool is a body or a path.** To imprint a sketch, use a path with the same segments. The kernel call `catallax_boolean::imprint_body` also takes a wire body whose curves lie on the target, or a surface body. `imprint_faces` cuts only chosen faces.

### 4.24 Split

Version 6 adds `split`: the part of a body on one side of a plane or a sheet.

| Parameter | Value |
|---|---|
| `target` | body `A` |
| `plane` | a placement; its local `z = 0` plane is the cut and its local `+z` the normal `n`. Absent when `path` is given |
| `path` | a path `C`, in place of `plane` |
| `direction` | with `path`: a nonzero vector `d` |
| `keep` | `"above"`, the side the normal points to, or `"below"` |

**Definition.** With a plane, and `H` the closed half-space of points `p` with `(p - o)·n >= 0`, where `o` is the plane's origin, `above` is `A ∩* H` and `below` is `A −* H`, regularised (section 1.4).

With a path, the sheet `S` of section 4.23 cuts `A` into pieces: the closures of the components of `A` less `S`. At a point of `S` its normal is `T × d`, with `T` the path's tangent there. `above` is the union of the pieces that the normal points into where `S` bounds them, and `below` the union of the others.

**Names.** `cut` for the faces on the plane or the sheet. Every other face follows rules 2 to 4 of section 3.2.

**Impossible.** With a plane, only what a boolean finds impossible. A plane that misses `A` keeps all of `A` on one side and nothing on the other. With a path:

- a sheet with an edge inside `A`, which does not cut through: `boolean.split-sheet-open`;
- a piece with `S` on both of its sides, as when one cut crosses a tube, or a piece that `S` does not bound: `boolean.split-sheet-joins` or `features.split-side`;
- a path that does not sweep a sheet along `d`, as in section 4.23.

- **One side per step.** Two steps give both parts. The alternative is one step that returns both parts. A step makes one body, and the two parts in one body would touch along the cut. The kernel call `catallax_boolean::split_by_sheet` returns every piece with its side.
- **A plane or a sheet, not any tool.** A split by a solid tool is a boolean: `intersect` keeps the inside and `subtract` the outside. The kernel call `catallax_boolean::split_body` returns both parts, from one boolean each.
- **A sheet must cut through.** A sheet that ends inside the target would leave a face inside the material, which a solid cannot hold. The alternative, extending the sheet past its edges, would make geometry the recipe did not ask for; the kernel's exact sheet extension (`SplineSurfaceBody::extend`) does that as a separate step.

The B-rep half builds `H` as a block that holds the target's certified bounding sphere on the kept side, so no face of the block but the cut meets the target. It builds the sheet past the same sphere along `d`, imprints it on the target, keeps the sheet's pieces inside the target and sews each cell, pairing the uses of each sheet edge from the faces' senses. It builds `split` with the same sub-tolerance gap merge as the `boolean` step. Where two segments of the path join tangentially, as a line running into a spline, their sheet faces touch along the ruling they share; the B-rep proves from their shadows along `d` that they meet only there. A spline face of the sheet or of the target that meets a plane face of the other where the spline's parameter is a root of a cubic, even where the plane runs on past its face, gives a point that two meetings find, and proving the two equal exhausts the work allowance. A path that enters and leaves the target along lines, and sheets whose straight faces miss each other's spline faces, avoid it. The field kernel refuses `imprint` and `split` with `field.unsupported-operation`.

### 4.25 Fill

Version 6 adds `fill`: a sheet spanning a closed chain of curves, or a body with one face left out and filled again.

| Parameter | Value |
|---|---|
| `boundary` | a path `C` of three or more line and arc segments that ends where it starts |
| `body` | in place of `boundary`: a body `A` |
| `face` | with `body`: an origin pattern matching exactly one face `F` of `A` |

**Definition.** Each segment of `C` is a rational Bezier curve with rational controls and weights: a line of degree 1, and an arc of degree 2 whose middle control is where its end tangents meet, with weights 1, 1 and 2 / (1 + cos t) for an arc that turns by `t`. With four segments the sheet is the bilinearly blended Coons patch of the four curves, the first and third as opposite sides. With any other count each segment splits at its parameter middle, and one four-sided Coons patch fills each corner of `C`: its sides are the two half segments at the corner and the two straight lines from their split points to the centre, the mean of all split points. Before blending, each curve's weights are scaled, and one straight side is reparametrised, so that neighbouring curves share their corner weights. Each patch is then an exact rational patch whose four rows are its boundary curves.

With `body`, `F` must have one loop of four line or arc edges. The result is `A` with `F` replaced by the Coons patch of those edges, sewn to the same edges.

**Names.** `fill` with `segment`, the boundary segment a patch starts at, for each patch of a sheet; with four segments the one patch takes the first segment's id. With `body`, the filled face is `fill` with no segment, and every other face of `A` keeps its origins.

**Impossible.** Fewer than three segments, a path that does not end where it starts, or a helix or spline segment. The B-rep refuses with `fill.unsupported-boundary`: an arc of half a turn or more, which can be split into two path segments; a face with other than one loop of four line or arc edges; four arcs and no line, whose corner weights the fill cannot match without a degree change; and blended weights that are not all positive. A face pattern that matches no face, or several, refuses `fill.face`.

- **Position continuity only.** The sheet meets its boundary curves exactly but takes no tangent from neighbouring faces. A tangent (G1) fill would need the neighbours' cross-boundary derivatives and is a separate operation.
- **A centre at the mean of the split points.** The alternative, a centre chosen to minimise area or bending, is not rational in general.

The fill follows S. A. Coons, *Surfaces for computer-aided design of space forms* (MIT, 1967). The field kernel refuses `fill` with `field.unsupported-operation`.

### 4.26 Wrap

`wrap` lays a sketch's loops onto one face of a body by arc length.

| Parameter | Value |
|---|---|
| `profile` | the sketch |
| `body` | the body |
| `face` | an origin pattern that names exactly one face of the body: a plane, or a whole band of a cylinder between two circles round its axis |
| `mode` | `scribe`, `emboss` or `deboss` |
| `height` | with `emboss` and `deboss`, the positive height; absent for `scribe` |

**Definition.** On a cylinder of radius `R` about the axis `a`, the sketch plane is parallel to `a`. Let `m` be the unit direction from the axis to the sketch plane, or the sketch normal when the plane holds the axis. A sketch point at distance `u` along `a × m` from the plane's line nearest the axis, and at `w` along `a`, goes to the point of the cylinder at arc length `u` round the axis from `m`, at the same `w`. On a plane face, the sketch plane is parallel to the face and the sketch moves along the normal onto it. A scribe splits the face along the wrapped outline. An emboss raises the wrapped region off the face by `height`, along the face's outward normal, and a deboss sinks it into the body by `height`. On a cylinder the walls run square to the axis and the cap is the coaxial cylinder at `R` plus or minus `height`.

**Exact and numerical.** A wrap onto a plane is exact: an emboss is the union with the outline extruded off the face, a deboss the difference with the outline extruded into the body, and a scribe imprints the outline's extrusion. A wrap onto a cylinder is numerical. The angle `u / R` is in radians, so at any rational `u` other than zero the wrapped point is not a rational point, and a rational-length wrap cannot be exact. The exact evaluator refuses it with `wrap.requires-numerical-evaluation`, and the numerical evaluator builds it within its stated tolerance. Every wrapped curve still lies exactly on its cylinder: its points are `O + w a + R ((1 − t²) r + 2 t b) / (1 + t²)`, with `t` the tangent of the half angle and `r`, `b` a rational frame square to the axis. A line along the axis wraps to a line and a line square to it to an arc of a circle, with each corner's `t` and `w` rounded once to a multiple of 2⁻³². Any other curve is fitted: `t` is a cubic of the curve's parameter, and the weighted height is a sextic over the same weight `1 + t²`. Each piece is checked at 17 points against the true wrapped point and halved until every checked point is within a quarter of the tolerance. A raised or sunk wall over a fitted curve is the ruled rational patch from the curve to its copy at the cap's radius, split until its one-to-one projection is proved. The face's band is cut along two meridians clear of the outline, so that each piece of it spans less than a turn.

**Names.** An emboss or a deboss names each wall `side` with its sketch segment, and its cap `end`. On a cylinder, a scribe names the wrapped region `start` and keeps the face's names on it; the rest of the face keeps the face's names. On a plane, both pieces of a scribed face keep the face's names.

**Impossible.** `wrap.face`: the pattern names no face or several, the face is neither a plane nor a cylinder, or the cylinder's origin or radius is not rational, or its axis is not a rational direction of rational length. The seam direction may have any length: an extruded circle's is as long as its radius, and one of irrational length gives way to another rational direction square to the axis. `wrap.face-shape`: a cylinder face that is not a whole band between two circles round its axis. `wrap.sketch-plane`: the sketch plane is not parallel to the axis, or to the plane face. `wrap.height`: a height missing for an emboss or deboss, given for a scribe, or one that reaches the axis. `wrap.overlap`: the outline goes all the way round the cylinder, or leaves no room to cut the band. `wrap.outside-face`: the wrapped outline leaves the face. `wrap.unsupported-outline`: loops nested more than one deep. `wrap.clearance-unproven`: an emboss or deboss on a body with a face other than coaxial cylinders, planes square to the axis and planes along it, or with one of those that the raised or sunk region would reach. `wrap.fit` and `wrap.precision`: a curve not fitted within the tolerance, or corners of lines along and across the axis that disagree.

- **Projection instead of arc length.** Projecting the sketch along its normal onto the cylinder keeps lines along the axis exact but stretches every length round it, and cannot reach past a quarter turn. Arc length keeps the sketch's lengths, which is what a label or a band of knurling needs.

### 4.27 Offset path

Version 6 adds `offset_path`: a path moved square to a direction by a distance. Its value is a path, which later steps read as they read a `path` step.

| Parameter | Value |
|---|---|
| `path` | a path `C` |
| `direction` | a nonzero vector `d` |
| `distance` | a nonzero signed length `s` |
| `tolerance` | optional: a positive length less than `|s|`; 1/1000 mm when absent |

**Definition.** At a point `c` of `C` with tangent `T`, the offset point is `c + s N`, where `N` is the unit vector along `T × d`. `N` points the way a split sheet's normal does (section 4.24), so a positive distance moves the path to the `above` side of its sheet. `N` is square to `d`, so each point keeps its height along `d`: seen along `d`, the offset is the plane offset of the path's shadow by `|s|`.

Where two segments meet with different tangents, their offsets have a gap on the outside of the turn and cross on the inside. On the outside, an arc of radius `|s|` about the corner, square to `d`, joins them. On the inside, both offsets stop where they cross, seen along `d`. A closed path is joined at its start the same way.

**Exact and fitted.** The unit normal `N` has a square root in it, so the offset is fitted within the tolerance, never exact. Every point the offset stores is rounded to a dyadic grid finer than the tolerance over 1024. A line's offset is the line between its two rounded ends. An arc's or a spline's offset is a clamped cubic spline with weights 1: cubic Hermite pieces through rounded offset points, with the offset's tangents there. A piece is halved until nine binary64 samples along it lie within a quarter of the tolerance, at most 16 times. Each piece, a line's included, is then proved within the tolerance of the true offset at the same parameter: by the signs of the Bernstein coefficients of two polynomials, in exact rational arithmetic, after at most eight halvings of the proof. Each join point is proved within an eighth of the tolerance of the offsets it ends. A corner arc is an exact circular arc about the corner, stored as a rational quadratic spline, from one join point to the other turned about `d` by a rotation rounded to 2⁻⁴⁰. Its radius is within an eighth of the tolerance of `|s|`. A source arc is first written as exact rational quadratic spans in the same way, then fitted like a spline.

Each segment of the offset keeps the id of the segment it offsets. A corner arc takes the id of the segment after the corner with `-corner` added.

**Impossible.**

- `offset.direction-along-tangent`: `d` is along the path's tangent somewhere, so `N` is not defined.
- `offset.curve-folds`: the distance reaches past the centre of curvature of the path's shadow somewhere on the inside of a bend, so the offset turns back on itself.
- `offset.corner-trim`: on the inside of a corner, the offsets do not cross near it, or cross at different heights along `d`, or one of them is used up between two corners.
- `offset.path-reverses`: the path turns back on itself at a corner.
- `offset.spline-corner`: a spline turns at an inner knot. Splitting it there into two segments gives the corner a join.
- `offset.not-certified`: a piece not sampled or proved within the tolerance after 16 halvings.
- `offset.input`: the path is one only the numerical sweep evaluator builds. `offset.arc` and `offset.spline`: an arc or a spline with no exact rational parametrisation.

The recipe checker refuses a zero direction, a zero distance, and a tolerance that is not positive or not less than `|s|`.

- **Square to a direction, not along a surface.** A planar offset square to the plane's normal is the common case: a band of constant width on a face, a wall of constant thickness, a toolpath. Measuring the offset in the plane square to `d` keeps it independent of the path's height, so a path on a sloping face is offset as seen along `d`. Offsets along a face's normal, or of geodesic width on a curved face, are not covered.
- **Arcs at outside corners, trims at inside ones.** These are the round joins of OpenCASCADE's `BRepOffsetAPI_MakeOffset` with `GeomAbs_Arc`. An offset that extends the two segments to meet would need the extension's curve type, which a spline does not fix.
- **A fitted result, not an exact one.** The offset of a spline is not a rational curve, so no exact path can hold it. The proof bounds the true distance, not only the sampled one. A lower tolerance gives more spans and makes later steps slower.

The field kernel refuses `offset_path` with `field.unsupported-operation`. The sheet of a fitted offset has one ruled patch per cubic span, and a split by it meets the limit of section 4.24 where a span crosses a plane face at a root of a cubic. The kernel call `catallax_features::offset_recipe_path` offsets a path given as a start and segments, and returns the offset path with its counts of pieces, rounded and trimmed corners and largest sampled error. `catallax_shapes::curve_offset` holds the span fit and its proofs.

### 4.28 Form

Version 6 adds `form`: a smooth closed body from a cage of flat four-sided faces.

| Parameter | Value |
|---|---|
| `cage` | the cage, an object in the format below, in the part's own axes |

A cage:

```json
{
  "form": 1,
  "points": [["-20", "-20", "-20"], ["20", "-20", "-20"]],
  "point_ids": [1, 2],
  "faces": [[0, 1, 2, 3]],
  "face_ids": [9],
  "next_id": 15,
  "mirror": [{ "axis": "x", "points": [[0, 1]] }]
}
```

The example is shortened; a cage lists every point and face.

| Key | Value |
|---|---|
| `form` | the version of the format and of the rule that makes the surface: 1 |
| `points` | the points, in millimetres |
| `point_ids`, `face_ids` | the lasting number of each point and face, each once in its list |
| `faces` | four positions in `points`, counted from 0 and counter-clockwise seen from outside; the first two set the face's u direction |
| `next_id` | greater than every number in use; an editor gives numbers out from here, so a number is never used again |
| `mirror` | optional: planes through the origin about which the cage is symmetric. `axis` is the axis square to the plane, and `points` pairs every point with its image once; a point on the plane is its own |

A cage is **legal** when it is one closed body of 1 to 2,000 faces: each face has four different points, every edge belongs to exactly two faces that run along it in opposite directions, three to eight faces meet at every point, the faces are counter-clockwise seen from outside, and every mirror pairs points and faces that match. A point where other than four faces meet is a **hard point**.

**Definition.** Each cage face becomes one bicubic spline face over the unit square, and the body is what they enclose.

1. A face with no hard point is the bicubic Bezier patch of its uniform B-spline, whose 16 control points are the face's own four and the twelve round it. That is the limit of Catmull and Clark's refinement there.
2. A face with a hard point is refined three times by Catmull and Clark's rules, together with the faces round it. Its 11 by 11 refined points, one row outside the face on each side, are the control points of a uniform bicubic spline of 8 by 8 cells. Knots are inserted until the ends have four and the first and last inner knots two: 13 by 13 control points.
3. At a hard point where `n` faces meet, the control points within three of the corner move by Peters' construction. The corner is Catmull and Clark's limit point. The first points along the `n` edges are projected onto one affine image of a regular polygon round it. The second follows from the first and fourth. The inner point of each face is the one nearest the refined spline's for which the two faces at each edge share a tangent plane along it. With an even `n` the fourth points first lose the part that alternates from edge to edge, since no inner points exist otherwise.

The cosines of a fifth, a seventh and an eighth of a turn are cut to twenty decimals. Every control point is then a rational combination of the cage's points, so neighbours share each edge curve exactly. Two faces of an edge share their tangent planes along it, exactly where three, four or six faces meet at each end and to about 1e-19 of a radian elsewhere. Curvature is continuous between faces with no hard point. Inside and round a face with one, only the tangent plane is sure to be.

This is version 1 of the rule. A change that moves the surface is a new version, and a cage keeps the version it was written with.

**Names.** `form` with `face`, the lasting number of the cage face. Moving points keeps every name. A reference to a face that an edit of the cage took away is lost (section 3.6).

**Impossible.** Each refusal names the points or faces by their numbers.

- `form.not-closed`: an edge without two faces in opposite directions, two parts of the cage that touch only at a point, or more than one body.
- `form.face-sides`: a face with more or fewer than four points or with one point twice, or a cage that is inside out or holds no space.
- `form.point-faces`: fewer than three or more than eight faces at a point, or a point no face uses.
- `form.mirror`: points or faces that do not match across a mirror.
- `form.crosses-itself`: two faces of the form run through each other or touch, or one folds over itself. It names both faces and a place. Walls thinner than about a millionth of the form's size count as touching.
- `form.unproven-face`: a face that turns too sharply to be shown smooth. It names the face.
- `form.cage`: the lists and numbers do not fit each other. Two items have one number, a number is not below `next_id`, a face uses a point that is not in the list, or a list has more or fewer numbers than items. It is also the refusal for an unknown version and for more than 2,000 faces, which name no item.

**Construction.** The step needs the numerical evaluator; the exact one refuses `form.requires-numerical-evaluation`. Faces, edges and vertices are stored with rational control points and no gap. The body is admitted as one with tolerances because its later intersections are fitted. Whether the skin crosses itself is decided on the control points before the solid is built. Every pair of faces is cut into parts until each pair of parts passes a test that holds for the whole parts: a plane or a bent sheet between two parts, a plane through the corner they share, or, for one part or two that share an edge, one direction with a positive product with the cross product of every control difference along and every one across. Then no two points of the parts are one. This follows the use of normal bounds by Grinspun and Schroder ("Normal bounds for subdivision-surface interference detection", 2001). Parts still not settled after 28 halvings each way count as meeting. The same condition on the control differences gives each face its regular charts, most often with one test for the whole face. Lengths do not enter it, so a thin wall takes about as many charts as a thick one. Stretching a form cannot change either answer, so both searches run where the stretch is taken out by a linear map, and a long or strip-like form costs what a compact one does. The search and the proofs are charged to the request, and its allowance and deadline stop them. A cage of 2,000 faces with a hard point on every face takes about 16 million units of the default 20 million ([measurements](evidence/cage-forms.md)).

The kernel call `catallax_features::form::form_surface` gives the same faces in binary64 for drawing and picking. `catallax_shapes::form::FormLayout` keeps what depends on the faces alone, so that a drag only moves points. `form_solid` gives the checked solid without a recipe. The field kernel refuses `form` with `field.unsupported-operation`.

A later `boolean`, `hole`, `fillet`, `chamfer`, `mirror` or `pattern` runs as after any part within a tolerance (section 4.18.3), and the result is `EvaluationOutcome::Tolerant`.

- **The spline is the shape, not the limit of the refinement.** Beside a hard point the two differ slightly. An editor that drew the limit and fitted splines on finishing would show one body and make another. With one surface nothing moves, and no fitting tolerance is needed.
- **Three refinements beside a hard point.** Two leave a visible dent where six faces meet. More would make every face heavier for later steps.
- **No sharp edges inside a cage.** A later cut makes them. The names `creases`, `match` and `open` are kept for later versions, and a reader refuses them now.

The construction follows E. Catmull and J. Clark, "Recursively generated B-spline surfaces on arbitrary topological meshes" (Computer-Aided Design 10, 1978), and J. Peters, "Patching Catmull-Clark meshes" (SIGGRAPH 2000), with its published modifications.

## 5. On-disk form

A recipe is a JSON text, RFC 8259, in UTF-8:

| Key | Value |
|---|---|
| `format` | `"catallax-recipe/6"` |
| `name` | the part's name |
| `description` | optional |
| `steps` | list of steps; each is an object with `id`, `op` and the operation's parameters |
| `result` | id of the step whose body is the part |
| `materials` | optional list of `{id, region, material}` objects binding a unique region id and non-empty material name to a body-valued step |

A small recipe in canonical text:

```json
{
  "format": "catallax-recipe/4",
  "name": "plate",
  "steps": [
    {
      "id": "outline",
      "op": "sketch",
      "plane": {
        "rotation": ["1", "0", "0", "0"],
        "translation": ["0", "0", "0"]
      },
      "loops": [
        [
          {
            "kind": "line",
            "id": "bottom",
            "to": ["40", "0"]
          },
          {
            "kind": "line",
            "id": "right",
            "to": ["40", "30"]
          },
          {
            "kind": "line",
            "id": "top",
            "to": ["0", "30"]
          },
          {
            "kind": "line",
            "id": "left",
            "to": ["0", "0"]
          }
        ],
        [
          {
            "kind": "circle",
            "id": "bore",
            "centre": ["20", "15"],
            "radius": "4"
          }
        ]
      ]
    },
    {
      "id": "plate",
      "op": "extrude",
      "profile": "outline",
      "distance": "5"
    },
    {
      "id": "round",
      "op": "fillet",
      "body": "plate",
      "edges": [
        {
          "between": [
            {
              "step": "plate",
              "role": "end"
            },
            {
              "step": "plate",
              "role": {
                "side": {
                  "segment": "top"
                }
              }
            }
          ]
        }
      ],
      "radius": "1"
    }
  ],
  "result": "round"
}
```

The example uses version 4 syntax, also accepted unchanged under version 5. `crates/catallax-recipe/tests/fixtures/every-operation.json` covers the implemented version 3 feature operations and roles. `tests/primitives.rs` covers stock-solid round trips, exact parameters, face references and singleton apex names.

**Reading.** A reader accepts any whitespace, any key order and any spelling of a number in the grammar. It rejects unknown keys, unknown operations and roles, ids outside the grammar, JSON numbers where an exact number belongs, edge names whose two origins are equal, and vertex names with no origins or repeated origins.

**Writing.** The same recipe always gives the same bytes. The canonical text:

- lists keys in the order this document's tables list them, which the version 4 data model must follow, and leaves out optional keys that are absent or empty;
- writes every number in canonical form: a plain decimal when the value has a terminating one, `"0.0025"`, otherwise a fraction in lowest terms, `"1/3"`. `"-0"` is `"0"`;
- writes edge and vertex names in canonical order (section 3.3). Root definitions write `root`, then `coefficients` and `index`, with coefficients normalised under section 2.1.1;
- indents by two spaces and puts each object member, and each element of an array of objects or arrays, on its own line. An array of strings or numbers stays on one line, as `["1", "0"]`. A colon and one space follow each key;
- ends with one newline.

**Versions.** The format name carries the version. Any change of meaning or schema makes a new version and a new [interface-change fragment](interface-changes/README.md). A reader reads only the versions it knows, and older ones go through an explicit conversion.

Version 2 added the five stock-solid operations and singleton singular-vertex names. Version 3 adds `extrude_through`; older operation meanings do not change. Reviewed version 1 or 2 files migrate by explicitly changing `format` to `catallax-recipe/3`, then parsing, checking and writing canonical text. The reader does not silently relabel older files or accept a version alias. Both kernels evaluate the version 3 sketch profiles, signed extrusions, through-all cuts and full or rational-frame partial revolutions. Section 7.14 lists the specific unfinished algebraic feature cases.

Version 4 changes loft correspondence and segment-count handling, sharp-join thicken semantics, path corner acceptance and fillet/chamfer overflow semantics and draft region retention. It adds solved sketch roots, helix/spline paths, one-sided through-all, bounded face/next extrusions, reference-only scan values, blend overflow modes and draft kept-region picks. `shell` now states its regularisation and empty-kept-set case explicitly. The version bump prevents an old reader from silently producing the old arc-length loft or rejecting the newly defined geometry.

Do not relabel every version 3 recipe mechanically. Unchanged operations can migrate after reference validation. A loft containing arcs or unequal authored segmentation needs explicit review of correspondence; preserve the old version when its old solid is intended. Thicken edits involving sharp joins need review of the sectors and new `round` roles. The no-refresh `near` rule and split-ID policy govern new editing actions, not a rewrite of old saved ids. The reader now accepts version 4 end-condition syntax without changing version 3 fixtures, canonical output or exchange-contract formats. Schema and interpreter work for the other version 4 additions remains separate.

See the opening version summary and the operation sections for version 5 additions. Migrate a version 4 recipe by changing `format` to `catallax-recipe/5`, checking it and saving canonical text. Keep every existing `face`, `touching` and `near` unchanged. Do not replace named references with `{}` during migration. Version 3 recipes first need the version 4 semantic review above. Parsing never upgrades a saved recipe automatically. Rust callers wrap existing origin patterns in `Some`; use `FaceRef::all()` for an unfiltered reference.

Version 6 retains the version 5 schema and adds `extrude_from`, `imprint`, `split`, `fill`, `wrap`, `offset_path`, `form` and the `screw` value of `sweep.orientation`. It also enables the new evaluated-face paths for `extrude_to` and `extrude_next` in the B-rep evaluator. Use `Recipe::upgrade_to(FORMAT_V6)` or explicitly change `format` to `catallax-recipe/6` to opt in. Keep the authored steps and references when upgrading. Review any previously refused extrusion that now builds. See [the version 6 interface change](archive/interface-changes/2026-11-24-face-bounded-extrusion.md).

`Recipe::upgrade_to(format)` checks the source and target without mutating the source. It upgrades unchanged operation graphs, preserving references. A version 3 loft, thicken, sweep, fillet, chamfer or draft conservatively returns `recipe.migration-review`; callers must retain version 3 or explicitly review and author the new definition. Downgrades also require review. The API does not claim that a reviewed geometry change preserves the old solid. See the [rational path and loft schema inventory](archive/interface-changes/2026-11-10-rational-path-schema.md).

The canonical [P5 flanged housing](../parts/P5-flanged-housing.json) has a [reviewed version-4 migration](archive/interface-changes/2026-10-27-p5-roll-over-recipe-migration.md) for default roll-over at the countersink mouths. Only its format changes: the operation graph, names and radius-2-to-2.5 edit remain fixed, and the version-3 reader is unchanged. The retained legacy fixture and migration check establish graph preservation. Envelope construction, certified exchange and application display of the fitted body are covered separately in [the interface note](archive/interface-changes/2026-10-31-p5-certified-exchange.md). The continuation answers in any exact [rigid placement of the definition](archive/interface-changes/2026-10-31-p5-any-placement.md). A rail that stays clear of every mouth keeps one exact torus. A [rail exactly tangent to every mouth](archive/interface-changes/2026-10-31-p5-tangent-rail.md) also keeps it, with an isolated shared contact at each mouth. A tube too short to carry the rail, a rail tangent to one mouth while the ball rolls onto another, and radii past the contact regime keep their refusals.


Choices:

- **Unknown keys are errors.** A reader that dropped a key it did not know would build a different part without saying so. The alternative is ignoring unknown keys for forward compatibility. Older readers could then open newer files, but they would build them wrong.
- **An indented canonical text.** The recipe is the part file, and people diff it in Git. The alternative is one-line canonical JSON, such as RFC 8785. It is smaller and standard for hashing, but a one-number change becomes a one-line diff of the whole part.
- **Canonical numbers on writing, any spelling on reading.** Equal recipes then have equal bytes, and a hash of the text identifies the part. The alternative is keeping each number as the user typed it. `"1.10"` would survive a round trip, but equal parts could hash differently.

## 6. SolidDraft's kernel slot

SolidDraft is the application Catallax serves (PRD section 9.4). This section describes its present kernel slot and recipe in Catallax's own terms, and how each maps onto this language.

### 6.1 The slot

The slot is a set of operations on bodies the kernel owns. The application holds only opaque handles. Every operation returns a new body and leaves its inputs as they were:

- a planar sheet body from a closed profile, given as an outer loop and hole loops, each segment with both its ends;
- extrude by a positive distance along the profile normal or a given unit direction;
- revolve about an axis by an angle in degrees;
- union, subtract and intersect;
- fillet chosen edges with one radius, chamfer them with one width;
- shell with chosen faces left open, to one thickness;
- display, drawing and mass queries, which are outside this language.

The application tags each call with its own name for the operation. For each call the kernel reports which faces, edges and vertices it created, modified, deleted or split, with per-session ids. It also reports a role for each face it created: the profile region, the start or end cap of a sweep, a side swept from segment `j` of loop `i`, a blend of a given edge, an inner wall offset from a given face, or "other". Numbers are binary floating point, in millimetres and degrees.

The application's recipe is an ordered list of these calls, each with an id. Calls read earlier calls by id. Faces and edges are chosen by selectors evaluated against the body when the step runs:

- every entity;
- the entities a given step generated, followed through later splits and deletions;
- the one entity whose centre is nearest a point;
- the entities inside a box;
- the entities every one of several selectors chooses.

### 6.2 The mapping

| SolidDraft | Catallax |
|---|---|
| The application's tag for a call | The step id. Tags outside the id grammar, such as mixed case, are lower-cased, and a converter renames any that then collide. |
| A floating-point number | The shortest decimal that reads back as the same double. That is the number the user typed, not the double's long exact binary value. |
| A profile call that makes a sheet body | A `sketch` step, which makes a profile, not a body. The sheet's "region" face role has no counterpart. |
| Loop `i`, segment `j` | Segment id `l{i}s{j}`, for example `l0s3`. The outer-and-holes region equals the odd-nesting region for every valid profile. |
| A segment with both ends, joined within a tolerance | A segment with only its end. A converter checks each gap against the application's tolerance and makes shared endpoints exact. It preserves those endpoints. If an arc's supplied centre gives unequal endpoint radii, the converter projects the centre onto the chord's perpendicular bisector, rejecting a correction outside the source join tolerance. An already consistent centre is unchanged. |
| A sketch plane by origin, normal and x-direction | A pose. The world planes are exact. XY, with normal `+z` and `u` along `+x`, is the identity. YZ, with normal `+x` and `u` along `+y`, is `[1, 1, 1, 1]`. ZX, with normal `+y` and `u` along `+z`, is `[1, -1, -1, -1]`. A converter replaces any other plane by a rational quaternion whose frame is within tolerance. Rational rotations are dense, so one always exists. |
| Extrude, revolve | `extrude`, `revolve` with the same parameters. Catallax also defines negative distances. |
| Union, subtract, intersect | `boolean`. Catallax also defines a body combined with itself. |
| Fillet, chamfer, shell | `fillet`, `chamfer`, `shell`, choosing edges and faces by reference |
| Start cap, end cap, side from loop `i` segment `j` | `start`, `end`, `{"side": {"segment": "l{i}s{j}"}}` |
| Blend of an edge, where several blends meet "the nearest of them" | `{"blend": {"edge": ...}}`, and `{"corner": {"vertex": ...}}` where blends meet. Catallax has no nearest rule. |
| Inner wall offset from a face | `{"inner": {"of": ...}}` |
| "Other" | No counterpart. Every Catallax face has a defined role, and booleans make none. |
| Created, modified, split, deleted | Made (rule 1); kept or replaced (rules 2, 5); pieces keep the set (rule 3); gone (rule 7). The slot has no merge record. An adapter that reports a merge as one face modified and one deleted loses an origin, so it must keep the union instead (rule 4). |
| Seam edges, reported as a face listed twice | No selectable counterpart. See [physical-edge selection on numerical bodies](#45-fillet). |
| Every entity | `"all"` |
| The entities a step generated | A face reference `{"face": {"step": "<step>"}}`. For the edges a boolean generated, edge references between the operands' patterns, such as `{"between": [{"step": "base"}, {"step": "boss"}]}`, one per pair of steps whose faces meet. |
| Nearest a point, inside a box, all of several | No direct counterpart, because these depend on where faces are, not what made them. A converter resolves them once against a built part and writes the names they chose, adding `near` with the old point only where names alone tie. |
| A step marked as expected to fail | No counterpart. A test that expects a step to fail says so outside the recipe. |

The slot's digest compares two builds by rounded geometry. Catallax compares builds by agreement on point sets and names (section 1.4) and needs no digest in the recipe.

### 6.3 Application entry

`catallax-app` owns the converter and the B-rep application entry. It has no build-time dependency on a SolidDraft checkout. The SolidDraft backend belongs in SolidDraft's repository.

- `soliddraft::convert(json)` reads `soliddraft-recipe/1` and returns a checked recipe plus an original-tag to step-id table. It emits version 5 when a shell selects all faces, otherwise version 3. It retains the description, normalises tags without collisions, uses shortest round-trip decimal numbers, and gives profile segments their `l{i}s{j}` names. Rectangle arithmetic happens after conversion to exact numbers.
- Named and offset XY, YZ and ZX planes convert exactly. Full frames convert to rational quaternions, with exact checks that their axes stay within the source frame tolerance of `1e-9`. Loop joins use SolidDraft's `1e-7` mm tolerance before making shared endpoints exact. Arc centres follow the endpoint-preserving mapping in §6.2; ellipse charts retain rational unit-circle projection.
- `build(&recipe, &mesh_options, &mut decider)` returns `ApplicationBody`. Its `built` contains the exact model, result body, intermediate bodies and immutable recipe definition. Its `display` retains the mesh answer's marks. Its `names` maps every result face to its complete origin set and every edge or vertex to its optional persistent name.
- The eager entries topology-check, mesh and collect picking maps only for the requested result. Intermediate bodies retain their exact topology and origins, but their display limits cannot refuse a different requested result. Callers can explicitly query or mesh those bodies through the existing model APIs.
- `build_incremental_without_display(&recipe, prefix, &mut decider)` checks the requested exact result and returns its checkpoint and picking names without meshing it. Request a certified mesh later with `EvaluatedApplicationBody::display`; bodies used only as tools or rebuild prefixes need no display.
- `build_soliddraft(json, &mesh_options, &mut decider)` converts and builds in one call, returning the body and the tag table. These build entries do not compute mass properties or write STEP as part of rebuilding.
- `ApplicationBody::mass_properties(&accuracy, &mut decider)` requests proven volume, area, centroid and unit-density centroidal inertia for that result. `ApplicationBody::inertia` requests only the tensor. Both borrow the body; a measurement refusal leaves the build and display available. See [measurement coverage for fitted blends](pieces/06-measurement.md#fitted-rolling-envelope-blends).
- `ApplicationBody::face_centroid`, `edge_length` and `edge_midpoint` request proven enclosures for exact picking handles. The midpoint is halfway along the trimmed arc. `bounding_box` requests the result body's axis-aligned box; `face_bounding_box` requests one face's box. Bounds have no display chord padding. All queries borrow the existing build and leave it usable after a refusal.
- Display options can request an angular-deviation bound in radians and a maximum triangle/polyline edge length. Face reports include an aspect-ratio bound. A requested aspect limit that is not certified appears in `Mesh::unavailable_controls`; callers must not treat it as a guarantee.

For picking, a display triangle's `face` indexes `names.faces` directly. An `EdgeMesh` identifies its B-rep edge and indexes the shared `Mesh::positions` to form that edge's polyline. Its closed polylines repeat their first index. Handle indices belong only to this returned model. A backend may allocate its own opaque ids, but must retain an explicit correspondence rather than cast indices or guess face order. Persist the recipe origins and edge/vertex names, not handles. Merged faces keep every creating origin, not just the first.

Failures distinguish conversion errors, feature-build errors, invalid topology and display refusals. `Error::code()` exposes their stable codes without parsing prose. A feature-build error retains its failing step and original refusal. Fillet and chamfer with `all` edges convert to their native operations over `"all"` edges. Shell `open_faces: "all"` converts directly to `open: [{}]` in version 5, including after booleans and finishing operations. No ancestor-origin enumeration is needed, so consumed ancestors do not produce lost references. The shell still resolves against its final input and can return a geometric refusal for unsupported input geometry. Shell with `created_by` converts to a named reference, `{"face":{"step":"<step>"}}`, opening every surviving face carrying that origin, merged faces included. A vanished producer still fails resolution. A tag whose step makes no faces, such as a profile or boolean, is not converted. Unknown bodies, unknown selector tags and malformed or non-positive parameters return `soliddraft.invalid` before selector conversion. Positional selectors `nearest`, `within` and `all_of` remain `ConversionError::NotYet` with `features.unsupported-operation`; the legacy centre-nearest rule is not Catallax's closed-face `near`. Conversion builds no mesh and makes no measurement. An all-arc loop whose rounded endpoints cannot close on the same exact circles returns `soliddraft.arc-closure`. Uncertified frame or arc conversion returns the corresponding `soliddraft.*-conversion` not-yet code. Expected-failure annotations are checked and removed, never used to skip operations or return an earlier body.

The example runs the same library entry and writes face-grouped display OBJ:

```sh
cargo run --release -p catallax-app --example build -- recipe.json display.obj
```

The bracket fixture exercises a flush plate/flange union, a boss and bore, four holes and a cross-plane slot. Its tests edit the flange height, pick the resulting faces through their triangles, retain merged origins, and check edge names and certified polylines. The application still needs its backend and UI integration before this repository's entry becomes a SolidDraft editing session.

#### Evaluated prefixes

`catallax_features::evaluate_incremental(&recipe, prefix, &mut decider)` returns an
opaque `EvaluationCheckpoint`. Pass `None` for the first build, then consume the
previous checkpoint with `Some(checkpoint)` on the next edit. `checkpoint.built()`
borrows the exact model, named bodies and immutable recipe definition.
`checkpoint.into_built()` takes that build and discards continuation metadata.

The checkpoint retains profiles, body bounds, construction facts and feature
definitions, not just the last body's mesh. Every saved step must match the
leading input steps, including order, IDs and operation parameters. A mismatch,
shorter recipe, changed format or changed numeric policy rebuilds from the start.
Changing the part's name, description or requested result does not invalidate the
prefix. The complete recipe is still structurally checked before geometry runs.

Only the suffix spends the current request's work allowance. Prefix proofs were
paid for in the earlier request. Numeric limits are not increased. A failed
suffix publishes no partial checkpoint. The caller owns checkpoint retention.
Keep earlier checkpoints to restart before an edited feature. `checkpoint.clone()`
is an immutable fork with constant-time shared ownership, not a deep model copy.
Geometry and topology arenas, construction facts and their closure indexes,
incidence and provenance use persistent ordered stores. A continuation copies
changed tree paths and bounded chunks, without dropping historical entities or
facts. Profile and body-bound maps also share unchanged entries. Public `Built`
metadata and recipe validation still scale with recipe size; this is not a claim
that evaluating every possible suffix takes constant time.
Certified evaluation remains a separate entry and cannot supply an ordinary
checkpoint.

`catallax_app::build_incremental(&recipe, prefix, &mesh_options, &mut decider)`
returns `IncrementalApplicationBody` with `checkpoint`, `display` and `names`.
The application checks topology and derives display from `checkpoint.built()`.
It honors the same aggregate application work guard and caller-owned allowance
as `build`; prefix reuse does not reset or enlarge either limit.

When the previous display is still retained, call
`previous.edit(&recipe, &mesh_options, &mut decider)` to reuse both the
unchanged recipe steps and compatible certified face meshes. This requires the
unmodified previous checkpoint and display. A face is rebuilt when its
definition, sampled boundary, effective tolerance, or earlier shared chords
change. `meshed_faces()` and `reused_faces()` count physical faces before
rational chart cells are merged into logical picking faces. The revision
controller uses its last confirmed result for this reuse, not an unproved
preview or a failed edit.

For edit rebuilds that do not need a certified mesh immediately,
`catallax_app::build_incremental_without_display(&recipe, prefix, &mut decider)`
returns `EvaluatedApplicationBody` with `checkpoint` and the same `names`.
It performs the same exact suffix evaluation and result topology check, without
calling the mesher. Both incremental entries accept the same checkpoints.
`body.display(&mesh_options, &mut decider)` later returns the certified
`Answer<Mesh>`, including its marks, from that retained exact result. It does not
cache the mesh; the caller owns display retention. A display refusal leaves the
checkpoint and names usable and retains the mesher's refusal code.

For an unproved picture, pass the retained `Built` to `catallax_app::preview_body`.
It does not start an application work allowance. If the requested preview cannot
be produced, it tries coarser sampled grids within any caller limit. Invalid
options, cancellation, or a limit too small for the coarsest picture can still
refuse. The revision controller keeps the current preview visible when certified
display refuses and exposes the typed refusal through `Snapshot::status()`.

For a body of the model within a tolerance, `catallax_mesh::preview_body`, and for
a fitted one `preview_numerical_body`, draw each face within the chord target and check that
its triangles cover it once: every chord of its boundary carries one triangle,
on the face's side, every other side joins two, no triangle higher than the
chord target faces against the surface under it, and their area agrees with the
carrier's. Each triangle is compared with the surface, not with the triangles
beside it, so two neighbours that turn back on each other where the surface
itself folds are not looked for. A corner the body's own tolerance allows off a
face is not counted as a fold or a gap. On a surface that closes on itself a
boundary leaves a part on either side: the face is the part its boundary keeps
on its left, and the closed shells of the body are checked for a sense flag that
gives the other one. Where the caller's limits do not reach the chord target, the whole body is drawn at 4, 16 or 64 times it,
under the same checks. A native body can return its drawable faces when another
face fails; a fitted body refuses. Draw the shared edge polylines even when no
face triangles are available. `PreviewMesh::omitted` names every face and edge
of the body that is not drawn, with the reason, and is empty for a whole
picture. A coarser target is logged; neither partial faces nor wire-only previews certify or export the body.

The no-display build and each later display request spend the current caller
allowance without resetting or enlarging it. Without an active caller allowance,
each call has its own `DEFAULT_BUILD_WORK` guard and reports
`application.work-limit` if that guard expires. The eager entry still bounds
build and display together. A successful no-display build does not certify a
display or promise that a later display request will succeed.

SolidDraft should keep the checkpoint with each body handle and pass
`Some(saved.clone())` into the next merged recipe. Keep `saved` for undo, redo,
branch edits and concurrent exact queries. A failed continuation leaves it usable.
`into_built()` also keeps retained checkpoints isolated if the extracted model
is later changed. Conversion and backend integration stay on the caller's side.
None of these build entries requests measurement or comparison. Diagnostic timing remains
opt-in through the existing operation recorder.

The public 320 by 20 by 10 mm benchmark cuts thirty 2 by 4 mm holes, either at the
same position or ten millimetres apart:

```sh
cargo bench -p catallax-features --bench rebuild -- --assert-budget
cargo bench -p catallax-features --bench rebuild -- --incremental --display --assert-budget --verify
cargo bench -p catallax-features --bench rebuild -- --distinct --incremental --verify
cargo bench -p catallax-features --bench rebuild -- --fork --display --assert-budget --verify
cargo bench -p catallax-features --bench rebuild -- --fact-counterfactual
```

The optional assertions keep the 1,000 ms edit budget and the repeated-cut
cut-30/cut-2 ratio at 1.5, comparing the same ten-face operand complexity.
Cut 1 starts from six-face stock and is reported separately.
`--fork` retains every earlier checkpoint and continues a clone for each of the
thirty cuts. Each row's `fork_ms` is the median of five clone samples immediately
before that cut, excluding destruction; `wall_ms` measures its continuation and
optional display separately. Thus cut 1 forks stock and cut 30 forks the
twenty-nine-cut prefix. `--verify` also re-exports retained undo bodies after all
edits and requires their original STEP bytes.
`--verify` compares each prefix's STEP bytes and named
body handles with a full build. `--fact-counterfactual` compares the old graph
walk and the indexed query over the same retained facts. `--recipe` prints either
public recipe for the verification CLI. To include the application entry's
checking, meshing and picking names, run its existing display benchmark with
`--incremental INPUT.json OUTPUT_DIRECTORY REPETITIONS`. Timings and comparisons
belong to these benchmarks, not the part-construction path.


### 6.4 Opt-in certified offset application entry

`catallax_app::build_certified(&recipe, optional_mesh_options, &mut decider)`
uses `catallax_features::evaluate_certified` without changing ordinary recipe
evaluation. The first family is the regular inward normal offset of the
approved right elliptic-cylinder prism, including certified axial planar
trims and a second offset from the retained original definition. The represented
side and shared cap boundaries are real B-splines, not renamed ellipses.
Native containment, closed face membership and transverse whole-line
intersections answer for this prism on the represented geometry, including a
rigidly moved body. `classify_point` and `face_contains` read the represented
section and axial interval only after `SplinePrism::check` proves the complete
body. A line crossing is an exact root of the span's own cubic with its finite
axial height proved, counted once at a join or the seam. A tangent line and a
line overlapping a generator keep `intersect.parametric-surface`. A face with
another trim, a body short of a cap and any proof that does not complete keep
their refusals.

The certified path also accepts union, intersection and subtraction of
independently built inward prisms from the same retained source when their
exact accumulated distance and complete axial interval agree. For example,
one offset of `-1/4` and two successive offsets of `-1/8` have the same target.
Union and intersection return one checked representative with both origin
sets; subtraction returns the proved empty set. Both input proofs remain
dependencies. The representative is checked against the original target with
its actual bound, without adding fit histories or granting a fresh allowance.
Different exact targets remain distinct even when their fit-error bounds
overlap. This is not general nonzero-displacement tolerance snapping.

Outward offsets and general spline booleans remain explicit coverage gaps.

The checked spline-prism display uses outward-rounded interval Taylor filters
with exact-enclosure fallback. Default display and SolidDraft's 2-degree angular
control fit the unchanged 20M application allowance for the equivalent-prism
merge fixture. Angular refinement bounds the represented side's normal over
each complete parameter span, including rounded facet coordinates; planar caps
receive the same rounding check. These are model-relative bounds, separate from
the certificate's error to the original feature definition. Edge-length and
aspect controls retain their existing explicit refinement refusals and
unavailable-control reports.

SolidDraft can request this family's certified viewport through
`build_certified(&recipe, Some(&mesh_options), &mut decider)`, retaining the
existing chord and angle controls. Enabling that caller is a SolidDraft
follow-up, not a change to ordinary exact `build`. No modelling, display,
export or work limit is enlarged. The allowance check is not an interactive
latency claim.

`CertifiedApplicationBody` privately binds its verified `CertifiedBuilt`,
optional display answer/refusal and names to one immutable snapshot. A failed
requested display leaves the valid body available. Its `mass_properties` and
`volume_area_centroid` methods measure the original exact target only when
requested, with accuracy independent of the carrier's local fit tolerance.
References persist through complete origins and edge names, not handle indices.

The [certified verification wrapper](VERIFY-INTERFACE.md#certified-recipe-bodies-opt-in)
contains unchanged recipe/3 and requests display, original-target properties,
field points, certified STEP and a separate scalar-edit rebuild. Only this
opt-in produces manifest/4 with genuine spline tags and complete scoped
certificate/evidence records. Ordinary application builds, SolidDraft conversion
and legacy exchange contracts are unchanged.



## 7. Decision record and remaining open items

Items 7.1 to 7.13 are recorded here so their original questions remain traceable. A settled definition is not an implementation-coverage claim. The product choices for blend overflow, draft retention and scans are settled in their operation sections; remaining carrier and schema work is identified separately. Unfinished carriers, algorithms and proofs do not add impossible-input rules.

### 7.1 Sketch constraints with irrational solutions

Settled in section 2.1.1. The application saves solved algebraic roots with exact selectors. Both kernels read those definitions through the shared algebraic foundation; neither solves the application's constraint system or rounds tangencies.

### 7.2 Fillet and chamfer ends, corners and overflow

Settled for the constant-radius/distance operations in sections 4.5.1 and 4.6. Roll-over consumes neighbours by default and records consumed origins. Explicit setback limits provide keep-neighbours mode. Continuation, spherical fillet junctions and faceted chamfer junctions define ends and corners; hidden sheets trim by regularised material sets. Different radii use ordered steps. A variable-radius operation needs an explicit law and compatible junction schema, rather than changing this operation silently. General canal/corner carriers need certified derived surfaces.

### 7.3 Shell after booleans, and outward shells

Settled in section 4.7. Keep distance from the closed union of kept faces, including boolean splits and merges. Outward shells use offset minus the original and an explicit cutter for openings. Analytic reductions use the algebraic foundation; general trimmed-face metrics, offsets and pipes need further proof and carriers.

### 7.4 Thicken across sharp edges, and both sides

Settled in section 4.9. Local projection sectors fill sharp gaps, overlaps regularise, and boundary rims stay normal-swept. Two-sided material is the union of separately named front and back steps. Algebraic normal equations fit the foundation; general envelopes need derived carriers.

### 7.5 Draft that swallows a face

Settled in section 4.10.1. Retain candidate material components connected to the neutral plane by area, with explicit kept-region points as an override. Swallowed faces disappear with recorded history. Parting-plane draft composes two half-body drafts and a union. Nonplanar parting-line laws require a separate operation. Planar and axial cylindrical cases reduce analytically; general draft needs ruled carriers and certified arrangements.

### 7.6 Sweep paths with corners, helices and splines

Settled for rigid sweeps in sections 2.2 and 4.11.1. Corners turn the profile through the shortest stationary rotation, with a saved axis for a reversal. Helices and rational splines have exact path definitions. General rotation-minimising frames require certified transport; helices also require transcendental functions. These exceed the algebraic foundation. Section 4.11.2 provides numerical guide and twist laws without claiming exact transport. Exact rotating transport remains open.

### 7.7 Loft parametrisation and segment counts

Settled in section 4.12. Use rational arc charts, uniform integer section stations and exact common refinement of loop parameters. Unequal segment counts are valid. Names follow original first-section segments. Exact rational spline carriers and their proof paths must land after the analytic foundation. Version 4 replaces the version 3 arc-length meaning.

### 7.8 Up-to-face and one-sided through-all extrudes

Settled in sections 4.1.1 and 4.1.2. Through-all cuts may be one-sided. Bounded extrusions use the first positive trimmed-face hit or first material crossing for up-to-next. Missing finite caps are impossible end conditions; failure to compute existing hits is unfinished coverage. No unbounded body value is introduced. Analytic limit faces build on the foundation; arbitrary limits and discontinuity curtains may need derived carriers.

### 7.9 Feature patterns

Settled in section 4.13.1 as saved expansion into ordinary steps, with explicit per-instance bindings and order. Expanded operations create their own names. `pattern` keeps its body-copy meaning. No new surface kind is required beyond those needed by the expanded operations. Exact parameter serialization still needs extending for algebraic placements not expressible by existing non-sketch fields; rounding them is forbidden.

### 7.10 Replacing an imported file

Settled in section 4.18.1 as an explicit transactional edit of file hash and every affected reference. Geometric candidates inform an edit but do not establish identity. No kernel rename table or new surface kind is required.

### 7.11 Open scans

Settled in section 4.19.1. `scan_import` produces reference data, never an inferred solid. Reconstruction writes ordinary recipe steps and reports separate directed deviations against the scan. Closed mesh import is unchanged. Triangle reference storage is algebraic; certified deviation to curved reconstructions needs their distance-query proofs.

### 7.12 Refreshing `near` points

Settled in section 3.4.1. Rebuild never changes the saved point. Retargeting is an explicit recipe edit with the usual unique-nearest proof and tie error. Exact trimmed-face distance queries are required, not a new surface kind.

### 7.13 Which piece keeps a split segment's id

Settled in section 3.5.1. The old directed-start piece retains the id; circles use the canonical local positive-u point and counterclockwise traversal. Other ids are saved by the edit. Kernel subdivision keeps the original origin on all pieces and is not an authored split.

### 7.14 B-rep feature geometry bugs

These are valid geometry, not additions to the impossible-input lists. The current B-rep feature implementation refuses them explicitly until the shared exact surface and frame representation is widened:

| Bug | Refusal code | Missing exact geometry |
|---|---|---|
| A valid trimmed horn or spindle torus sheet generated from an arc | `features.unsupported-spindle-torus` | Non-ring torus sheets and their branch predicates |

Finite signed extrusion supports every nonzero rational direction with nonzero sketch-normal component, retaining exact algebraic offsets when its unit vector is irrational. The existing rational construction path remains unchanged. See [signed algebraic extrusion](ALGEBRAIC-EXTRUSIONS.md) for its analytic reductions and sampling limits. A circular sweep reduces to a circular cylinder for a normal direction and an elliptic cylinder otherwise, retaining the original circular boundary curves and cap planes. Squared surface radii remain exact even when their radii are irrational; elliptic reductions retain exact squared semi-axes. Revolve retains analytic planes, cylinders, cones, spheres and ring tori with exact algebraic rotated frames and generated radii. Rational-degree partial turns use exact algebraic sine and cosine within the existing deterministic allowance; full and cardinal turns retain their prior rational representation when applicable. Horn and spindle torus sheets remain outside this coverage. Native field display keeps an explicit coverage refusal for algebraic charts; this construction/query change does not extend that representation. See [algebraic revolutions](ALGEBRAIC-REVOLUTIONS.md) for consumer coverage. Zero degrees is impossible, not an empty partial revolve.

The language still specifies angles as rational degrees. A non-cardinal Pythagorean unit-circle point does not correspond to a rational number of degrees, so it has no exact input spelling in this schema. Supporting explicit rational cosine/sine pairs needs a separately versioned angle representation. An angle that closes no circle is built at such a point near the asked degrees and says by how much it differs ([section 1.3.2](#132-wall-slopes)); no rounded degree value is treated as the exact Pythagorean angle.

Inherited cone/torus boolean gaps and unresolved exact decisions remain unfinished kernel work too. These feature limits do not justify approximate geometry, extra impossible-input rules, or a claim that the complete PRD is implemented.

### 7.15 Distance-feature coverage

This table identifies shared reductions and coverage specific to the ordinary B-rep evaluator. Both evaluators use the definitions in sections 4.7 to 4.9 without changing the recipe format.

| Operation | Implemented input family |
|---|---|
| Offset | Convex planar solids, inward and outward; complete spheres and ring tori; complete perpendicular-capped cylinders inward, and in the B-rep evaluator cylinders between two planar caps at any angle to the axis inward; convex coaxial plane/cylinder/sphere cells outward with complete circular trims and regular ring-torus joins; convex conical cells inward, including disjoint closed cone-plane sections and a coaxial cone-cylinder transition; perpendicular-capped cones and frusta outward with regular ring-torus edge joins and spherical tip joins. The B-rep evaluator also accepts inward offsets of bounded nonconvex planar polygonal solids, including holes and Boolean-trimmed faces, through complete finite nearest-feature arrangements. Through the numerical outcome, convex spline prisms offset inwards with fitted walls (below). Zero distance preserves the input. A consumed inward result is empty. |
| Shell | Bounded planar polygonal solids with resolved open-face references and proved finite nearest-feature arrangements, including reentrant and holed profiles; complete perpendicular-capped cylinders; in the B-rep evaluator, cylinders between two planar caps at any angle to the axis, closed, open at caps perpendicular to a kept wall, or open at the wall beside perpendicular kept caps; complete spherical and ring-torus skins; closed convex coaxial plane/cylinder/sphere cells; closed convex conical cells and their perpendicular opening towards increasing cone radius. Through the numerical outcome, convex spline prisms that keep every side and open at least one cap, and solids of revolution of turned spline spans and disks or annuli across the axis that open in one plane at one end of the meridian, with fitted walls (below). Opening every face is empty. Opposing walls consuming the cavity preserves the solid. |
| Thicken | One convex planar face; one complete cylindrical cap or wall; one complete circularly trimmed cylindrical or spherical band before its radial fold; a complete spherical or ring-torus skin; one complete circularly trimmed conical band before its radial fold, or one perpendicular circular conical cap. One start or end face of a plain polygonal profile extrusion, including a nonconvex boundary and holes, thickens by a straight normal sweep in both kernels. Version 4 also accepts selected convex planar face sets and complete circular cap/wall sets, including coaxial cone-cylinder transitions, where the finite projection sectors are proved. Back sweeps of complete radial skins regularise passage through the radial core rather than clipping to the original body. Finite spherical and conical band folds still refuse. |

Native nonconvex planar erosion keeps the source material outside the complete
finite-boundary distance tubes used by shell construction. Reentrant edge and
vertex envelopes can contribute cylindrical and spherical faces. Plane patches
retain their source origins; new curved patches use the existing round names.
Meeting envelopes are regularised by the arrangement, and a consumed cavity
is empty. The independent field compiler still refuses nonconvex planar offsets.

A planar shell's fast path proves that its minimum kept-plane clearance has a witness in a kept trim. Otherwise the B-rep constructs the closed kept-polygon distance tubes, with semicircular edge rolls and spherical vertex lunes, before intersecting their union with the input. The field evaluates the corresponding face, edge and vertex definitions independently. An untrimmed support-plane clearance alone is never sufficient.

For nonconvex planar shells, finite nearest-face regions, edge sectors and
vertex cones bound the distance generators before their meeting arrangement.
Kept faces can contribute material on both normal sides, including across a
separated-arm gap. Polygonal holes retain their original voids through cavity
consumption. Original source boundaries keep their names on coincident offset
carriers; an `inner.of` name requires a new patch in the source interior.
Construction subdivisions never become final faces or names. The independent
field builds these definitions from its own source skin and whole polyhedra,
not from the constructed boundary.


Both evaluators also accept a convex planar outer envelope pierced by separated
parallel cylindrical through bores. Each complete bore must join the same two
perpendicular end caps. Openings may select either cap, both caps, or neither;
the other outer faces and every bore wall stay kept. The cavity intersects the
inset outer halfspaces with the exteriors of cylinders whose radii increase by
the wall thickness. Every expanded bore must remain strictly inside the inset
outer envelope and strictly apart from the other expanded bores. A consumed
planar cavity preserves the input solid. Inner planes and cylinders use
`inner.of` with their complete source origin sets.

The independent field compiler recovers the planar envelope and complete finite
bore tools from its own recipe history, then constructs its own cavity constraints.
It does not call the B-rep builder or read its topology. Opening a bore wall or an
outer side face, touching or crossing offset envelopes, blind or countersunk holes,
filleted skins and nonconvex outer envelopes are not enabled by this reduction. References
with adjacency filters or a `near` selector over several candidates also refuse;
the filled cap polygons cannot stand in for those finite-face queries.

Conical inward offsets intersect exact parallel supports, retaining only the original positive nappe. Their shared trims are native circles or ellipses. Coaxial cylinder transitions move to the exact new meeting circle; swallowed caps, bands and tips are not replaced by invented faces. Conical band thickening sweeps the finite source domain along its unit normal, including sloping conical rims rather than unchanged planar caps. The field constructs these constraints independently of B-rep topology. Opening a conical shell requires a kept-face projection witness; unsupported openings do not use a sharp support-plane shortcut.

Outward perpendicular-capped cones and frusta directly assemble parallel conical and planar patches, circular torus edge sectors and spherical tip sectors. The field independently unions the source body with finite face normal images, full circular-edge distance tubes and tip spheres. A full edge tube must remain a ring torus; horn and spindle carriers still refuse. A coaxial cylindrical neighbour does not enable its outward joins.

Circular cylindrical cells retain the active lower meridian envelope of perpendicular planes, coaxial cylinders and spheres centred on the common axis. The B-rep checks the complete source trim inventory and traversal, then assembles exact parallel faces and convex circular torus sectors. Spherical caps remain spherical. The field independently unions finite normal images and full circular-edge tubes; a spherical image keeps its polar-angle cone limits. Closed cavities intersect inward convex supports. A single cylindrical or spherical band sweeps its finite source domain, with planar cylindrical rims or conical spherical rims. Noncoaxial, nonconvex and partial circular inputs do not borrow this proof.


A cylinder between two planar caps takes any cap that crosses every generator, provided the caps do not meet inside the cylinder. The solid is then the cylinder's inside between the caps' insides, so the cavity of a shell or an inward offset is the inset cylinder between the inset kept caps, with open faces left in place. It is again such a capped cylinder, built directly with exact circle or ellipse sections, and a void or an opening sews to the input without a Boolean. From any point of the solid, the segment to its nearest point on a kept support must not leave through an open face. A kept wall therefore needs open caps perpendicular to the axis, a kept cap must not lean over an open cap, and an open wall needs perpendicular kept caps. Openings that break these rules need a pipe about the open face's rim and refuse with `distance.cylinder-domain`, as do inset caps that meet inside the inset wall. The field compiler does not take this family.

Convex planar outward offsets directly assemble translated planar patches, cylindrical edge sectors and spherical vertex normal fans. These patches retain source face origins and use the section 4.8 round names. Repeated overlapping boolean unions are not needed to build that boundary.

Version 4 sharp thickening directly assembles the selected outward face images, cylindrical or toroidal edge sectors and complete spherical vertex sectors. Open planar boundaries keep straight normal-sweep walls. A nonconvex cap sweeps its profile edges as one planar side each, named by the cap and the source side face, with no partition faces, no rounding of the open rim and no convex hull. An edge sector ending on an open boundary adds a planar end fan with both incident rim origins, not a spherical lip. The field independently unions finite face images with clipped projection sectors. Back thickening unions the finite inward images and regularises their overlaps; two-sided material remains an explicit front/back union. Version 3 retains its earlier sharp-selection coverage refusal.

Planar front selections must be connected, and a boundary vertex may terminate at most one selected edge sector. Rotational joins require complete circular trims and ring-torus carriers. A rim-cone apex plane crossing a candidate tube still requires a directed-meridian proof and refuses. These checks do not enable outward cylinder offsets.

The certified entry retains its existing inward elliptic-offset prism family and signed definition, spline carrier and local error proof. Ordinary evaluation does not silently substitute this fitted representation. Other spline envelopes and their finite meeting curves remain uncovered. No tolerance, approximation cap or deterministic work allowance changes.

Through the numerical outcome, the application's build shells and insets a prism whose two parallel caps are perpendicular to sides of lines and polynomial Bezier spans, where the exact construction refuses and the section is convex. Such a prism has the same section at every level. From a point of the prism, the nearest point of a side lies in the point's own level. In a convex section, the distance to the boundary is the least distance to the sides' supporting lines. So the material farther than `t` from every side and every kept cap is the section eroded by `t`, between the kept caps moved inwards by `t`. A line side offsets exactly. A Bezier side's offset is the [certified offset net](SURFACE-BODIES.md#certified-spline-offset) of its support, proved free of folds by the [fold test](SURFACE-BODIES.md#fold-test), read at one level and extruded. Each wall is trimmed where it meets its neighbours' offsets, and its ends move onto the corners. For every wall, the result states an upper bound on its distance from the exact offset of its side at the same parameters, within rule T2's fitted target. Each fitted wall is then farther than `t` less its bound from every side, so the cavity stays inside the prism and meets an open cap only in that cap's plane. A shell keeps every side and opens at least one cap. A closed shell refuses, since its cavity is a void, which this construction does not build. A nonconvex section, an offset that may fold, a side whose offset vanishes from the eroded section and an open side keep `distance.unsupported-envelope`.

The numerical outcome also shells a solid of revolution whose faces are turned spline spans (section 4.2) and disks or annuli across the axis, where the exact construction refuses. The nearest point of a full turn about an axis lies in the point's own half plane through the axis. So the material farther than `t` from the kept faces is the turn of the meridian region farther than `t` from the kept meridian spans. The axis is no boundary of that region: where the region reaches the axis, the cavity has a pole of its own. The kept spans run on from a pole of the meridian, and the opened faces are disks or annuli in one plane at its other end, which cuts the cavity. A planar span offsets exactly. A curved span's offset is the certified offset net of the span extruded across the meridian plane, proved free of folds by the fold test and read at one level. Offsets of tangent neighbours meet at the offset of their joint, offsets that cross at a convex corner are trimmed there, and each run ends where it reaches the axis or the opened plane, its ends moved onto those points. Each cavity face states its bound, as a prism wall does. The shell's meridian chain, from the kept spans through the rim in the opened plane and down the cavity, is proved simple: its Bezier spans meet only where they follow each other. A face that meets the axis closes its parameter loop along its pole row (piece 7, [numerical curved-body export](pieces/07-step-export.md#numerical-curved-body-export)). A closed shell, an offset that may fold, a reflex corner of the meridian and any other opening keep `distance.unsupported-envelope`.

Legal geometry still refused includes outward nonconvex planar offsets and nonconvex selected-face thickening beyond the single-face planar routes above, general trimmed curved skins, crossing-cylinder or off-axis cylinder/sphere edge pipes, oblique cylindrical cap joins that need a pipe about an open rim, nonconvex circular cells, open spherical-trimmed shells, oblique outward conical edge carriers, concave conical skins, partial or crossing conic trims, conical tip sweeps, unproved sharp normal-fan arrangements and horn or spindle torus carriers. These are implementation gaps, not additional impossible-input rules. They report `distance.unsupported-envelope`, `distance.planar-domain`, `distance.convex-normal-fan`, `distance.cylinder-domain`, `distance.cone-domain`, `offset.derived-carrier` or `offset.spindle-carrier` as applicable. A missing face reports `reference.lost-face`; a tied nearest planar face reports `reference.ambiguous-face`.

Property integration is a separate coverage boundary. Finite distance-feature faces answer volume, area, centroid and inertia when supported exact boundary antiderivatives or full-ring reductions cover their trims. This includes the circular cylinder offset's full torus sectors. Uncovered curved trims retain `measure.budget-exhausted`; a valid exported offset alone does not prove its mass properties. Measurement remains an explicit query, not part-construction work.
