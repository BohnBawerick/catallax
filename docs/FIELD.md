# Analytic field kernel

[The M18 native-field note](archive/M18-NATIVE-FIELDS.md) records reduced sweep/loft construction, terminal circular smooth-blend queries and their remaining boundary limits.

`catallax-field` compiles version 3 and version 4 recipe stock solids, line/circle/arc sketch profiles, signed extrusions, two-sided and one-sided through-all cuts, full and rational-frame partial revolutions, named hole bands, planar first-hit face/next extrusions, linear and circular body patterns, plane mirrors, and regularised union, subtraction and intersection. It calls no B-rep builder. Sketch validation calls `catallax_features::Profile::new`; hole meridians and planar first-hit arrangements likewise share definition-native compilers. Every parameter and rigid placement retains its exact definition from [RECIPE.md](RECIPE.md).

This is original MIT code. Fidget supplied design ideas, notably fixed-order tapes, independent point evaluation and reusable evaluator storage. No Fidget code or dependency is included. Definition-native display meshing is described below. General fillets, FEA and application integration are not implemented.

Gyroid point queries compile the network definition of RECIPE section 4.16, intersected with the region, with the frame fixed to the part frame. The dimensionless level `c(p)` is a constant or a supported grade (see [Graded fields](#graded-fields)). A non-positive period or coincident grade anchors refuse with `gyroid.impossible`. A constant level at or above `3/2` is the region, and one at or below `-3/2` is empty, because `|g| <= 3/2`. Exact classification reduces each coordinate to an exact rational angle and reads the grade exactly, so a boundary point is proved and never accepted by tolerance. The leaf's value is `(g - c)/L` with `L = 22/a + K`, where `22/a` bounds `|∇g|` from `π < 22/7` and `√3 < 7/4` and `K` is the grade's slope. It is a labelled residual whose magnitude bounds distance from below, not a distance. Fast evaluation uses fixed polynomials rather than a platform math library.

Mesh point queries compile the closed mesh of RECIPE section 4.19 through `Plan::compile_with_files_checked`, which takes the source bytes keyed by SHA-256. Without the bytes, `Plan::compile_checked` refuses the step with `field.recipe`. The mesh is validated once, when it is read, with no tolerance: every triangle has area, every edge has one use in each direction, every vertex has one fan, no two triangles meet away from what they share, and the winding number is zero outside and one inside. A point is classified by counting signed crossings of the `+x` ray from it, moved by `(0, ε, ε²)` for an infinitesimal `ε`, so a ray through an edge or vertex needs no retry and no threshold. A point on a triangle is a boundary point. Orientation signs use a binary64 filter whose bound covers the rounding of the inputs. It applies only when every coordinate's nearest binary64 copy is an exact zero or a normal number, so its relative error is at most 2^-53, and when every difference and magnitude lies in `[2^-300, 2^300]`, so no product underflows or overflows. A coordinate that rounds to zero or a subnormal, any other out-of-range input, and any sign the filter does not decide are computed in exact rational arithmetic. Reading, validation, point queries and moments charge their work to the caller's decider and stop at its allowance or deadline. The value is true signed distance: the exact squared distance to the nearest triangle, found through a bounding-volume tree with rigorous box and plane lower bounds, enclosed through its square root. A ray from a boundary point stays `Indeterminate`. A lone mesh's volume, centroid and inertia are exact rationals, summed over the signed tetrahedra its triangles span with the origin. A mesh inside a Boolean has no interval mass coverage yet and refuses with `field.print-coverage`. The leaf registers no named field face; the `mesh` name is selected in the B-rep.

Fixed rational-spline sweeps with polygonal profiles compile to a patch shell. The field proves that each knot span advances strictly along the sketch normal, builds the swept sides from the profile and spline controls, and closes the ends with exact polygon caps that keep holes and islands.

Ruled and smooth lofts of parallel polygons use a patch shell when the field proves monotone height and convex sections throughout each span. The field refines the saved segment correspondence before interpolating sections. Coaxial circle lofts with more than two stations use rational quarter-circle patches when the interpolated heights are monotone and the radii stay positive. Smooth lofts use natural interpolation at the saved, uniformly spaced stations.

Two nonparallel polygon sections can use a patch shell when an affine correspondence and a positive symmetric Jacobian prove an embedded spatial volume. Parallel sections with a corresponding Bézier roof and straight chord use exact polynomial sides and planar Coons caps. The field requires a monotone roof projection, an interior on one side of the chord and convex cap sections.

These constructions reuse the [whole patch shell](archive/M42A-FIELD-FILLETS.md#step-72-whole-patches-in-a-field-solid). It classifies points by signed ray crossings and bounds the true distance to the nearest face through Bernstein subdivision. It recognizes exact hits on polygon caps. A curved-face query whose distance interval reaches zero can remain `Indeterminate`. Patch shells currently provide neither named field faces nor mass properties.

Lattice point queries compile the periodic beam definitions of RECIPE section 4.15, intersected with the region. Constant, linear and supported face-distance grades use exact rational squared-distance classification and a labelled Lipschitz-scaled residual `(β - ρ)/(1 + K)`, not true distance; `K` is exact when the anchors differ along one axis and a rational upper bound otherwise. Cell indices retain arbitrary precision. The support-chart display cannot cover periodic beams; the separate `printing::mesh_plan` path produces their watertight STL and OBJ outputs directly from the field. Ordinary solid-only STEP refuses an envelope-only lattice or gyroid. The explicit stand-in exchange below keeps surface-envelope and mass geometry separate.

### Graded fields

The lattice radius and the gyroid level both support the clamped linear grade `v(p) = v0 + clamp(((p - f)·(g - f))/|g - f|², 0, 1)(v1 - v0)` of RECIPE section 4.16, in part coordinates. Anchors are never body bounds, so an upstream size edit does not move them. Reversing the anchors with the endpoints gives the same function. Equal endpoints compile to the constant they equal, so such a grade takes every constant route, bytes and limits, and is never held to the graded subset below.

A terminal field stage accepts linear anchors in any direction if they are distinct and meet the family limits. The slope is `K = |v1 - v0|/|g - f|`. A lattice radius needs positive endpoints of at most a quarter of the cell size and `K <= 1/2`. A gyroid level needs endpoints in `[-1/4, 1/4]` and `K <= 1/10` per millimetre. These bounds apply to the full saved ramp. The oblique slope check compares squared rational quantities, including at equality. The stage uses `lattice.grade-range-unsupported` or `gyroid.grade-range-unsupported` for a grade outside the limits. Lattice point queries retain their wider linear grade coverage. Coincident anchors refuse with `lattice.impossible` or `gyroid.impossible`.

A graded level is affine between its anchor planes, where `g - c` has the Hessian of `g`. A box in one piece of the grade, between the planes or wholly beyond one, uses the second-order expansion with the piece's gradient. A box across an anchor plane uses the range of `g` less the exact clamped range of the level, never a second-order bound across the kink. `grade_range` returns that exact clamped range over a rational box. The [prepared box classifier](#prepared-box-classifier) returns the interval state of a rational box, `Unknown` for a box holding material and void.

A face-distance grade selects faces of an axis-aligned block or rectangular extrusion with `FaceRef`s. In the region, the nearest point on each selected rectangle is the orthogonal projection, so the minimum inward plane distance is the exact distance to the selected faces. A single face uses the existing linear ramp from that face into the body. For multiple faces, interval classification accounts for switches in the nearest face, including ties. Mass integration uses the affine derivative only where one face or clamp holds over the whole box.

The grade varies from `near` on the selected faces to `far` at `span` millimetres and keeps `far` beyond that distance. Use a positive span and the same endpoint and slope limits as linear grades, with `K = |far - near|/span`. Equal endpoints take the constant route after face selection. In recipe/5, `"faces": [{}]` selects the entire skin. A `face` origin pattern can select a named face in earlier formats. The compiler resolves the references again after a body edit.

Unsupported region geometry refuses with `field.grade-face-coverage`. A reference that selects nothing refuses with `field.grade-face-missing`, and a `near` selector that ties refuses with `field.grade-face-ambiguous`. The existing export and mass limits still apply to each plan.

Point and radial grades take a distance from a fixed centre or a fixed line in part coordinates. Both use `start` at and below `r0` and `end` at and above `r1`. Between them the slope is `K = |end - start|/(r1 - r0)`. The same family endpoint and slope limits apply. The radii must satisfy `0 <= r0 < r1`, and a radial axis direction must be nonzero. Invalid distances or directions refuse with the family's `impossible` code.

Point classification compares exact expressions in the distance. Box classification encloses the projected squared distance and its square root. Mass integration uses the gradient and Hessian of the distance on smooth ramp cells and a mixed-cell bound at the axis, centre or clamps. Preview, export and mass use the same grade. Point and radial grades on gyroid sheets still refuse with `gyroid.unsupported`.

## Watertight field printing

`catallax_field::printing::mesh_plan` accepts a plan, explicit output tolerance, cell and vertex limits, and the caller's decider. It supports primitive solid cells, analytic constraint cells, certified convex planar profile extrusions and periodic beams composed by the existing Boolean tape. Other leaf definitions refuse with `field.print-coverage`; no B-rep builder is used.

### Constant lattices and gyroids

A body filled with one constant lattice of a named cell, or with one constant network gyroid, prints from values and not from signs (`printing/conforming.rs`). The rest of this section describes the route of all other plans: graded fields, custom cells, sheets, and bodies with surfaces other than planes, cylinders, cones, spheres and tori.

A beam's distance function and a gyroid's wave function are interpolated linearly on a conforming grid of tetrahedra. The error of an interpolant goes with the square of the cell size, so the number of cells goes with the inverse of the accuracy and not with its inverse square. The grid is Tucker's reflected triangulation with its even vertices on the lattice nodes. Its faces lie on the planes that bisect the beams of a named cell, so joins between beams cost no smaller cells. A grid line that lies close to a body face parallel to the cells is moved onto it, and such faces and their edges are exact. The cells are made up to 1.7 times smaller if that brings all those faces close to a line. Any other face, a round wall or a slanted one too, is interpolated apart from the pattern and cut against it in each tetrahedron, so the rim stays sharp. Tetrahedra are bisected (Maubach) where the error bound asks for it.

The beams are interpolated a little thicker, by the amount that keeps the volume of a straight beam on that grid, and less where cells are halved.

The two-sided distance is proved for the body and not for the mesh. If `|F - G| <= e` for the defining function `F` and the interpolated `G`, and every point with `|F| <= e` reaches a point where `F` is lower by `e` and one where it is higher by `e` within the distance `d`, then each surface is within `d` of the other. Boxes prove this with one direction for all functions that can matter in them, and equal places in the pattern share one proof. Where the body only touches itself or its own outside, the mesh is checked to stay out of the box.

Material thinner than the accuracy, or a gap that thin, may be missing from the mesh: a sliver where a beam runs along the skin of the body, or the last of a sharp edge. Every point of the mesh is still within the accuracy of the true surface. A beam that comes no deeper into the body than a quarter of the accuracy is left out whole, and so is a loose piece whose mean thickness is under half the accuracy. A minimum detail smaller than the accuracy lowers these sizes with it. A place that cannot be proved either way goes to the route below, and if that cannot prove it either, the refusal `field.print-unresolved` gives its position.

The mesh is closed because it bounds a set that is cut alike from both sides of every grid face. It does not intersect itself because no vertex lies nearer to a grid vertex than a fixed share of an edge, which leaves every piece larger than binary32 rounding can turn over.

### Other fields

Interval classification excludes boxes proven wholly inside or outside. Primitive queries use their local frame before evaluating squared radii, avoiding cancellation from expanded world-coordinate polynomials. Beam intervals use cached coefficients and outward-rounded expanded beam bounds. The Boolean traversal skips operands that cannot change a proven result.

Printing classifies primitive and analytic cell leaves only when the ordered traversal visits them. It does not dispatch a field-worker batch for each box.

Planar extrusion coverage reuses the field's exact convex-plane certificate. Every profile vertex must lie in every oriented halfspace before printing treats the extrusion as their intersection. Concave, holed and curved profiles are not accepted by this route.

Corner membership reuses strict leaf states from the interval query at that same exact point. Only unresolved or unvisited leaves need exact classification. Regularised Boolean contacts still use the authoritative evaluator's active-face, planar-sector and transverse-boundary witnesses. Printing does not evaluate discarded distance bounds or analytic normals; its facets retain their existing outward-orientation check. This reuse is local to printing and does not change field mass classification.

Every remaining boundary box reaches one common grid size `h`. Six conforming Kuhn tetrahedra divide each grid cube. Exact corner membership supplies the crossing edges, whose midpoints define the triangles. A crossing between material and non-material supplies a real boundary witness in that cube. Every unresolved cube must be a mixed cube or a direct neighbour of one; otherwise the algorithm refines rather than dropping the unresolved geometry. The resulting two-sided boundary distance is at most `4h`, which must not exceed the requested output tolerance. This is a distance certificate, not a claim of topology equivalence to features smaller than that tolerance.

Before publication, every mesh edge must have two oppositely oriented incident facets and every vertex link must be one cycle. The uniform grid uses exactly representable binary32 STL coordinates, so its encoding adds zero error. `write_stl` writes unit outward normals. `write_obj` writes the same vertices and facets for display. Both writers buffer output in 64 KiB chunks and return sink errors at the failing write. The original recipe remains the definition, and neither writer provides support-chart face-picking metadata.

The verification CLI accepts `catallax-print/1` through `print`, or through `field` when an explicit print wrapper is supplied. See [VERIFY-INTERFACE.md](VERIFY-INTERFACE.md#field-printing). P6's enclosing shell uses explicit region Booleans, not a substitute implementation of the separate shell operation.

The CLI's [fine cubic lattice route](archive/milestones/4.3-printing.md) certifies material correspondence for Boolean expressions over constant axis-aligned cubic lattices, blocks and vertical cylinders. It clips and triangulates rational planar polygons, then certifies that rounding to binary32 preserves the mesh's orientation and separation. The manifest's `deviation_bound_mm` adds the field approximation and `encoding_rounding_bound_mm` contributions and must meet the requested tolerance.

The fine route's `cells` counts interval proof boxes and clipping work items under the same cell cap. Those items include region intersections, support and polygon generation, and edge subdivisions. The request's `work.used` counts charged operations, including those visits, Boolean proof walks, direction tests and mesh qualification. The standard verification target is 20M work units and the allowance is 100M.

At 0.01 mm, the full P6 release regression counted 429,232 cells and charged 84,746,348 work units. Binary32 rounding contributed about 0.000000752343 mm to the total deviation bound of about 0.009997891320 mm.

The dedicated benchmark builds with `cargo build --release -p catallax-field --bench printing -j 1`. Run its `target/release/deps/printing-*` executable with a `catallax-print/1` request, an external output directory and a positive repetition count. It records compilation, meshing, file STL, file OBJ and compile/mesh/write milliseconds in `samples.json`, plus separate in-memory STL and OBJ serializer-only milliseconds that are excluded from the complete-request total and checked byte-equal to the file output, with the unchanged 100M verification work allowance, requested controls, cell count and mesh counts. It writes the final STL and OBJ through plain `File` sinks like the verification adapter. Pin baseline and candidate executables to the same allowed core, retain both byte streams, and alternate order. Measure the complete public request with the verification driver's matched pairs as well; neither lower work nor mesh-only timing proves the complete 1000 ms wait target.

### Prepared box classifier

The opt-in `printing::adaptive` request retains emitted-cell error bounds and
stage-specific failures with a separate unvalidated coarser choice. Its successful
material-topology coverage is currently limited to a single convex block; general
lattice and sheet print topology remains refused. See the
[M19 increment](archive/interface-changes/2026-11-11-adaptive-print-and-sheets.md) for the
conforming grid, worker accounting and open exits. Explicit positive-level sheet
gyroids now support exact field queries through two existing network fields;
this does not enable uncertified sheet export.

`printing::BoxClassifier::new(plan, dec)` prepares every live leaf once. `classify(lo, hi, storage, dec)` then returns `Inside`, `Outside` or `Unknown` for the closed rational box from `lo` to `hi`. `Inside` and `Outside` are proofs about every point of the box. `Unknown` is a box the classifier does not settle; it is never a guess. `printing::classify_box` prepares a classifier for one box and gives the same answer. `printing::bounds` returns the exact bounds of the material that the print grid covers. These are PLAN M13 step F6, the groundwork for the cut-cell grid of M16 and for M19.

The classifier never refuses for coverage. Primitives, analytic cells, convex planar profile extrusions, lattices and gyroids keep the print certificate's interval rules, so a box gets the same answer it got before F6. Every other leaf is settled through its carrier polynomials. The kernel's exact ray query already rests on one fact about such a leaf: its membership changes only on the zero sets of its carriers. A box on which every carrier keeps one strict sign therefore lies in one connected piece of their complement, and one exact point query at its lower corner gives its state. A carrier's sign is proved when its plain interval range or its mean-value range `p(c) + ∇p(box)·(box - c)` excludes zero. A box outside the leaf's certified bounds is outside the leaf. A revolution uses a tighter enclosure built from its profile's axial and radial extents; display and print bounds do not change. A closed mesh is settled when the box meets none of its triangles' boxes, again by one exact winding number, and a patch shell when it meets none of its faces' boxes (each polygon's vertex box and the control hulls of each patch span's 64 cells).

Each answer depends only on the plan and the box. One classifier is shared between workers by reference, and each worker brings its own `BoxStorage` and decider, so 1, 2 and 4 workers return the same list. Print and mass still prepare their original coverage and still refuse other definitions with `field.print-coverage`.

`cargo build --release -p catallax-field --bench box_classifier` builds a shared-machine report. Run the `target/release/deps/box_classifier-*` executable with a recipe and a cell count per axis. It tiles `printing::bounds` with boxes and prints the inside, outside and unresolved counts, the preparation time and the time per box with 1, 2 and 4 workers. It fails if any worker count changes an answer. Its times are not the starred quiet-machine measurement of the 2 microsecond P4 target.

### Terminal lattice output

`lattice_stage::Stage::export` uses a separate candidate mesh and distance proof when the requested accuracy is below the minimum-detail grid floor. The candidate is a conforming rectilinear Kuhn grid with exact corner membership and bisected crossing edges. Its initial grid is finer near the bounding clip planes. Failed proof patches seed local coordinate-plane refinement; propagation keeps adjoining cells conforming. Later geometry refinement still respects the minimum-detail floor.

The certificate covers both directions independently. For mesh-to-boundary distance, each triangle patch lies between translated boxes proven inside and outside the field. The translation's Euclidean length is at most the reported bound. For boundary-to-mesh distance, interval exclusion covers the entire field box; every remaining box must lie within the bound of one actual mesh triangle. Convex combinations of certified corner-to-triangle witnesses cover the box. Search heuristics choose witnesses only; they cannot accept a distance. Candidate, failed-attempt and certificate cells all count against the supplied cap. No partial mesh is returned.

For intersections of axis-plane cells and one constant cubic lattice at the origin, boundary-to-mesh coverage uses complete two-dimensional charts instead of subdividing the volume. Each support plane spans the body's other two bounds. Each grid line that can intersect the body's box contributes four quarter-cylinder charts. Rational floor/ceiling bounds enumerate the lines; the circle uses `x = r(1-t²)/(1+t²)`, `y = 2rt/(1+t²)` on `0 <= t <= 1`. Monotone endpoint evaluations enclose every point of each arc with outward intervals. Strict interval exclusion removes only patches wholly inside or outside the final field. All remaining chart boxes need the same certified corner-to-triangle witnesses as volume coverage. Closed child domains cover each subdivided parent, and every visited patch counts against the existing cell and work limits.

This route shifts the candidate grid origin by exactly one quarter of its coarse edge on each axis, without moving the field, clip planes or requested tolerance. Signed axis permutations give the same cubic beam set. Translated or non-axis-aligned lattices, non-constant grades, non-planar supports and non-intersection definitions retain the general coverage method and original grid phase. S1's convex profile extrusions at depths 10 and 15, radii 1 and 1.5, certify at `1/10` mm within 2,000,000 cells, 1,000,000 vertices and 100M work units, including preview work. The caps and requested accuracy are not relaxed.

A lattice or gyroid whose grade has anchors along one part axis always uses this separate candidate mesh and proof, in `Stage::export` at every minimum detail and in `printing::mesh_plan`, because the uniform grid would need a quarter of the accuracy over the whole surface. The minimum-detail floor still limits later refinement. Graded lattices use the general coverage method. States D0, D1 and D2 of the V7d design, their cyclic permutations and translations certify at `1/10` mm, and D0 also at `1/2` mm, inside the 2,000,000-cell, 1,000,000-vertex caps and one 20M-unit application allowance that covers compilation, preview, export and labelling. Constant lattices keep their existing routes and bytes.

### Terminal gyroid output

`Stage` also takes a `GyroidSpec`, with the same settings, refusals, preview and labelled output as a lattice. The stage's terminal rule covers both fields: a body holding either refuses a second, and a recipe step that reads either refuses as CAD after the field. A gyroid box bound is a second-order expansion about the box centre: the centre's value and gradient, plus `k²(Σ rᵢ² + Σ_{i<j} rᵢ rⱼ)` for half-widths `r` and `k = 2π/a`. The field's Hessian has spectral norm at most `(2 + √2)k²`, and the certificate uses `H = 7k²/2`.

An intersection of axis planes and one gyroid uses two gyroid-specific steps. For mesh-to-boundary distance, a facet is first moved both ways along the gyroid gradient at its centre. The moved triangle's bound takes the centroid's value, the gradient's extreme over its corners and the Hessian bound over the corners' distance from the centroid. Axis-aligned boxes would need subdivision to clear a tilted surface, so they remain only the fallback.

Boundary-to-mesh distance uses separation instead of nearest-triangle witnesses. The candidate mesh bounds a polyhedral solid `S`, so a segment from a point of `S` to a point outside it meets the mesh. The part of a grid tetrahedron on one side of its patch lies in the hull of its corners and patch vertices. Interpolation over a hull of radius `R` errs by at most `H R²/2`, and each patch vertex is within `l/512` of its bracketing pair on an edge of length `l`. With `η = H R²/2 + L l/512`, a point of the clean zone with `g < c - η` is in `S`, and any point with `g > c + η` is not. The clean zone is the union of grid cells strictly inside the clip planes. Each interval box that can hold a boundary point must then give every such point a step inside `S` and a step outside it, each shorter than the bound. A wall point steps along the gradient at the box centre. A step toward the clean zone is clamped per axis, and a face point leaves `S` by a step past the plane. A box where `g` rises away from one clipped corner that is not inside the network holds no solid, so a boundary point in it belongs to a neighbouring box. This settles a level set that touches a clip corner from outside the material.

The route also accepts unrotated block regions. `printing::mesh_plan` takes it for a gyroid at an accuracy of one hundredth of its period or finer, where a uniform grid would exceed the caps. It adds one candidate-grid line next to each clip plane, so that a sharp tip where the wall crosses a clip edge stays within the bound. It keeps the unshifted grid phase. Other regions keep the general volume coverage, which may refuse at the caps. States G0, G1 and G2 of the V7c design certify at `1/10` mm within 2,000,000 cells, 1,000,000 vertices and 100M work units, including preview work. The bound is a proof, not a sample: it does not establish exact topological equivalence with the implicit solid, and no Euler characteristic is claimed.

A clipped gyroid can be truly disconnected. At period 10 and level `1/2`, the box corner `(-10, 10, 15)` of `[-10,10] × [-10,10] × [-5,15]` holds a separate piece of size `5/6` mm, because `g >= sin(π(a + b + d)/5)` for inward offsets up to a quarter turn. The stage refuses such a body as `field.print-disconnected`. It neither drops the piece nor reports a connected mesh.

A graded level takes the same steps with `c` read as the level's unclamped affine extension. The route requires the plan's exact bounds, which contain the clip box, to lie between the anchor planes, so `g - c` is smooth with the Hessian of `g` and equals the gyroid's own residual throughout the clip box. Its gradient bound is `L = 22/a + K`. A graded gyroid also keeps a coarse candidate pitch of at most one thirty-second of its period, so a coarse requested accuracy still meets the curvature bound. States G0, G1 and G2 of the V7d design, with their cyclic permutations, certify at `1/10` mm, and G0 also at `1/2` mm, within the same caps and allowance.

The existing closedness, vertex-link and single-component gates still apply. Non-self-intersection follows from the conforming tetrahedral construction. `printing::mesh_plan` retains its original uniform-grid route and bytes for every plan without a fine gyroid or an axis graded field.

Call `Output::labelled_stl(self)` on the successful stage output to write `catallax-print-stl/1`. It labels that same proven mesh, retains the exact requested accuracy and caps, and returns the metadata-rounded verdict with the bytes. It does not remesh through another route. The certified geometry and verdict are private; `Output::mesh()` and `Output::verdict()` borrow them read-only. A caller may clone the ordinary mesh for editing, but cannot put it back into a certified output.

The axis-aligned cubic and gyroid previews sample the existing tentative field on their own bounded grid, at a pitch that resolves the smallest beam radius or one eighth of the gyroid period. It remains `Proof::Unproved`; its `max_deviation` is a sampling scale, not a proven distance bound. Other lattice previews retain the interval-driven route. Preview geometry never supplies an export certificate.

## Field moments and mass stand-ins

`catallax_field::mass::properties` measures the original field definition, not a print mesh. It accepts separate `Accuracy` values for volume, centroid and centroidal inertia, a classified-cell limit, and the caller's decider. Units are mm³, mm and mm⁵ for unit density. Existing `catallax_measure::Accuracy` width semantics and defaults are unchanged.

Constant cubic grids aligned with the model axes, Boolean axis boxes and z-parallel cylinders use analytic columns. Each nearest-grid sector has `0 <= u <= v <= size/2`. Its lattice is the union of vertical disks `u² + v² <= radius²` and horizontal intervals with half-height `sqrt(radius² - u²)`. Certified endpoint ordering partitions the Boolean definition into admitted columns. Inner-coordinate antiderivatives are exact; the remaining coordinate uses eighth-order Taylor integration with an interval ninth-derivative remainder.

Consecutive admitted intervals and adjacent bands with identical membership are merged before differentiation. Interior subdivision walls cancel symbolically rather than introducing false interval dependencies. Every Taylor enclosure is intersected with an independent material-density box enclosure before refinement priority is chosen. Unproved endpoint order retains the complete density enclosure and subdivides; it never assumes a trim topology.

An intersection of axis-aligned blocks or axis prisms with one gyroid, or with one axis cubic lattice whose radius has an axis grade, uses monotone graphs. Blocks split at the grade's anchor planes, then until the leaf is classified or one smooth expression `F` defines it over the block: the gyroid's `g - c` on one piece of the grade, or the distance to one grid line, proven nearest throughout the block in exact rationals, less the radius. When one partial derivative `F_d` keeps its sign over the block, its material lies on one side of a graph `d = ζ(e)` of the other two coordinates, and each column's inner integral is an exact polynomial of `ζ`. Over a cell whose root stays strictly inside its column, the outer integral is the midpoint rule with error at most `A (M₁₁ w₁²/24 + M₁₂ w₁w₂/16 + M₂₂ w₂²/24)`, where `M` bounds the integrand's second derivatives over the cell from implicit derivatives of `ζ` and `F`'s interval derivatives over the root's range. The root at the cell centre comes from interval Newton steps. A cell whose root leaves its column keeps exact moments of its certain material and a density enclosure of the rest; a block that never becomes a graph keeps the density enclosure. Every graph enclosure is intersected with the independent density enclosure, and sums are exact fixed-point integers. Refinement splits the cross axis with the larger error term. The V7d states meet volume `1/100` mm³, centroid `1/1000` mm and inertia `1/10` mm⁵ widths within 2,000,000 cells, containing the independent references of the design.

Other definitions retain admitted-box integration. Admitted boxes contribute exact rational coordinate moments. Each unresolved box admits any density between zero and one, giving outward bounds on volume, first moments and second moments. Exact axis-aligned source planes partition the initial domain, and closed-box admission ignores only zero-volume boundaries.

Both methods prioritise the largest unresolved coordinate-moment enclosure and propagate rational bounds through division by volume and translation to the centroid. Zero volume has no centroid or inertia. The cell limit counts classified boxes or analytic intervals, including initial partitions. Every requested width must be reached; refinement exhaustion reports reached bounds instead of changing an accuracy or discarding unresolved material. If the initial partition cannot be completed, no full-domain property enclosure is reported.

The rational surrogate target is a coordinate-moment proposal inside the integration enclosures, not a measurement of STL facets. The box method integrates admitted material plus half the density of each unresolved box; analytic columns use moment midpoints. Exact achieved surrogate properties still need separate enclosure-inclusion checks. Cubic cells use the reduction to three periodic grid-line families; generic cell templates retain their segment evaluator.

The opt-in `catallax-stand-in/1` verification wrapper constructs one central unit-density box or a symmetric pair in rationalised principal axes. Cross-axis second moments determine two dimensions directly; exact volume determines the third, and the parallel-axis theorem determines pair separation. No satellite-mass convergence loop is used. Exact achieved properties and the principal-frame residual are checked before export. Targets not represented within the strict 1e-9 mm⁵ inertia comparison refuse with the achieved residual.

STEP contains a `SHELL_BASED_SURFACE_MODEL` envelope and separate `MANIFOLD_SOLID_BREP` proxy bodies under a mixed `SHAPE_REPRESENTATION`. The envelope is surface geometry, not another mass solid. Sum volume properties over the proxy solids only. Surface-envelope faces must not enter that integration, even when an importing library can integrate a closed shell. No density or material property is attached. These bodies are mass proxies, not printable lattice geometry or a boundary conversion.

The exchange-deviation bound also propagates through convex-box symmetric-difference bounds to volume, centroid and inertia enclosures. Every exported proxy enclosure must lie wholly inside the original field enclosure. A point estimate alone cannot certify STEP rounding. This opt-in adapter writes 32 significant digits rather than weakening the inertia allowance; ordinary STEP export keeps its existing 17-digit default.

The region-substitution envelope is covered only for positive lattice or gyroid occurrences; the B-rep kernel carries a gyroid by its region envelope exactly as it carries a lattice. A negative operand in subtraction reverses containment and refuses with `field.stand-in-envelope-coverage`; the field itself can still classify and measure that definition. The adapter checks the exact surrogate and the STEP-rounded exchange against the field enclosures before it writes `answer.step`. Mass proxy bodies are not clearance geometry and need not reproduce the envelope's outline.

Option A is this massless-envelope, unit-density exchange. Density-weighted interior bodies and material/density metadata, option B, are future work and are not accepted by this wrapper. Measurement runs only when explicitly requested; ordinary recipe construction does not integrate field moments or run comparison/timing tools.

Prior art informed the separation rather than supplying code: [nTop's simplified body representation](https://support.ntop.com/hc/en-us/articles/7170769142291-How-to-export-a-Simplified-Body-Representation-of-Implicit-as-a-CAD-part), [OCCT's unit-density volume-property contract](https://occt3d.com/dev/doc/refman/html/class_b_rep_g_prop.html), and [SMLib's geometry-native mass integration](https://smlibpy.classcad.ch/docs/analysis). Field interval exclusion follows the independent-evaluation approach discussed by [Fidget](https://www.mattkeeter.com/projects/fidget/) and [libfive](https://libfive.com/), without using their implementations.

Analytic column integration follows the dimension-reduction idea in [Saye's implicit quadrature](https://math.lbl.gov/saye/research-quad.html). Its Taylor remainder uses interval derivatives, not convergence between two sampled answers. [Taylor models](https://www.tuhh.de/ti3/rump/intlab/demos/html/dtaylormodel.html) motivate preserving dependencies, and [Johansson's rigorous integration](https://arxiv.org/html/1802.07942) motivates retaining a direct enclosure beside a higher-order certificate. No external quadrature implementation or runtime dependency is included.


## Shared algebraic definitions

The evaluator uses the 2026-10-22 shared algebraic foundation, including the existing profile-sweep consumers. Rational definitions retain the existing arithmetic path. Rational oblique circular extrusions use elliptic-cylinder supports, not a circular-cylinder distance formula. The trimmed-distance API below supplies certified metric bounds on valid analytic definitions; support residuals retain their separate conservative semantics.

Store the same exact `Surface`, `RealPoly`, frame and dimension definitions as B-rep. Widen polynomial constraints, gradients and cached ray coefficients together. Keep the rational sign path for rational coefficients; use the shared decider for algebraic signs, zero coefficients and support comparisons. Normalising a polynomial by its first syntactic coefficient is invalid if that expression might be zero. Certify the first nonzero coefficient before division. Equal support equations do not remove nappe or trim constraints. Definition keys may permit safe work sharing, but unequal expression keys cannot prove different sets.

Retain exact coefficients, reuse compiled rational enclosures, and enclose algebraic coefficients under the caller's policy for proven queries. Keep separate rounded caches for fast queries. Preserve input order and complete result-bit equality across thread counts. The fixed 192-bit baseline is an initial enclosure precision, not an equality proof or a universal accuracy promise. Algebraic predicates need deterministic refinement/work accounting. An unfinished proof returns the existing unresolved query outcome or a specific propagated failure, never `Boundary` from an interval containing zero. Compilation must validate defining invariants before publishing a plan. Checked compilation and query entrypoints must accept the shared deterministic policy; convenience entrypoints may use its documented default. Do not introduce a separate field-only proof budget.

Algebraic rigid transforms preserve metric distance. An affine stretch used to turn an elliptic cylinder into a circle does not. New elliptic-cylinder/extrusion queries need a certified closest-point calculation on their actual trimmed boundary, or conservative distance bounds with unresolved upper distance. A raw implicit polynomial has no automatic 1-Lipschitz property: either prove a Lipschitz bound on the query region and scale the residual bound accordingly, or return a zero distance lower bound. Do not label that residual `TrueDistance`, and do not reuse the round-solid metric formula for oblique caps.

Add cross-kernel fixtures for 45-degree revolve, extrusion along `[1,0,1]`, oblique circle extrusion and algebraic-radius arcs as both evaluators gain those operations. Compare exact supports, trims, orientations and origin sets, then certified metric enclosures. A mesh sample agreement remains a display check and cannot certify 1 nm.

## Query contract

| API or result | Meaning |
|---|---|
| `Plan::compile`, `compile_checked` | Check the recipe, construct exact supporting surfaces, then compile a separate evaluation tape. The checked variant uses the caller's decider; unsupported operations and impossible dimensions return named refusals. |
| `Plan::compile_with_files`, `compile_with_files_checked` | Build `import_mesh` from its bytes (see the mesh paragraph above). Admit immutable STEP sources through the shared import route, then retain finite planar or axial analytic field definitions, complete sphere or torus primitives, trimmed spheres and tori of a body of revolution, flat bilinear spline patches as planes, saddle roofs by their exact quadric, and file face names. Queries discard the import model. Wider curved trims and source families retain typed coverage refusals ([subset](archive/interface-changes/2026-11-11-field-step-import-subset.md), [spheres, tori and cones](archive/interface-changes/2026-11-11-step-spheres-tori-and-any-cone.md), [bodies of revolution](archive/interface-changes/2026-11-12-field-step-revolved-spheres-and-tori.md), [flat spline patches](archive/interface-changes/2026-11-12-field-step-flat-spline-patches.md), [saddle roofs](archive/interface-changes/2026-11-12-field-step-saddle-roofs.md)). |
| `mass::volume` | Independently integrate one retained planar or axial field cell, sphere or torus to the requested quantity Accuracy. Other definitions retain `mass::properties` and its general integration controls. |
| `Plan::fast` | Tentative scalar display/filter value. `true_distance_formula` identifies the underlying analytic formula, not a floating-point accuracy certificate. |
| `Plan::unproved_preview` | `Plan::fast`'s formulas on the processor's own square root, returned as a separate `UnprovedValue` labelled with its `PreviewHardware`. Display only: it may differ from `Plan::fast`. Processor bits agree under the [binary64 conditions](ARCHITECTURE.md#work-and-determinism); no export, proven measurement or proof route may call it. |
| `Plan::unproved_preview_batch` | Threaded F4 evaluation with reusable `UnprovedBatch`, private worker registers and input-order `UnprovedValue` results. Same scalar bits on this machine at every worker count. All results are discarded on failure. The same unproved-only fence applies. |
| `Plan::proven`, `proven_checked` | Exact rational/algebraic predicates, outward-rounded binary-ball evaluation and explicit result semantics. Input coordinates are exact `RPoint3` values in millimetres; the checked variant propagates numeric refusals under the caller's policy. |
| `Plan::transformed` | Compose a validated exact rigid pose into supports, constraints, metric placements and face records using the caller's decider. |
| `Plan::prepare_distances` | Prepare reusable compact analytic chart covers from recipe bounds and trim predicates. No B-rep is built. |
| `Plan::closed_face_query_checked` | Refine named-face membership at a closed trim contact using certified transverse support sectors; preserve numeric refusals and unresolved tangencies. |
| `distance::Prepared::{point_to_face, face_to_face, point_to_boundary}` | Outward-rounded minimum-distance bounds with exact admitted witnesses, an explicit convergence flag and deterministic refinement limits. |
| `Plan::visit_candidates` | Definition-native rational candidates paired with their current `FaceId`. Visit completion and point membership are separate claims. |
| `Plan::result_face` | Current candidate handle at a registry index; construction history and unused leaves return `None`. |
| `Value::TrueDistance` | Enclosure of true signed Euclidean distance to a primitive or analytic draft boundary, including certified unions of retained components. Negative inside. |
| `Value::Residual` | Enclosure of a sweep support residual or a min/max Boolean expression without a distance certificate. It is not Euclidean distance. |
| `DistanceBound` | Bounds on unsigned geometric distance to the result boundary, separate from the field value. Infinity means unbounded, not a measured tolerance. |
| `Location` | Proven interior, exterior or boundary; `Indeterminate` when an exact trim or the local Boolean proof cannot settle the query. |
| `Direction` | Componentwise enclosure of a unique outward unit normal at a certified boundary point, `Ambiguous` at a sharp or unresolved configuration, `Undefined` elsewhere. |

Convenience compilation and queries use `Decider::default()`. If a convenience proven query cannot finish a numeric proof, it returns `Indeterminate`, an entire residual interval, unbounded distance and an ambiguous direction. `proven_checked` and `face_query_checked` instead preserve the specific numeric refusal. No unresolved sign becomes a boundary classification.

The empty solid has no boundary. Its unsigned distance is positive infinity and its location is `Outside`. A Boolean zero is not automatically a boundary. In particular, two blocks meeting only on a plane have an empty regularised intersection, even though their max residual is zero on the contact plane. Compilation proves that intersection empty when opposite coincident primitive halfspace constraints exclude any common interior. Exact expression identities also fold empty results. The contact plane is never a face of that empty result.

Compilation supports every listed Boolean combination without a geometric construction failure. That does not make this a complete classifier for all degenerate regularised zero sets. `Indeterminate` is an unresolved query, not a geometric refusal, a tolerance-based coincidence or a proven answer. Callers must not promote it to one.

## Why the distance bounds hold

For a box, let `q_i = max(-p_i, p_i - size_i)`. Its signed distance is the norm of the positive components of `q`, plus `min(max(q_i), 0)`. Thus a box corner uses Euclidean distance, not the maximum plane residual.

A sphere uses `norm(p) - radius`. A ring torus uses `sqrt((sqrt(x²+y²) - major)² + z²) - minor`.

For a capped round solid, reduce to `(rho, z)`, where `rho = sqrt(x²+y²)`. The meridian side is the segment joining `(base_radius, 0)` and `(top_radius, height)`. The nearest side point is its clamped orthogonal projection. The cap candidates are the nearest points on the two radial disk segments. The minimum of these three distances is the true unsigned boundary distance, including points beyond cap rims and cone apices. Exact cap and side predicates supply its sign. Equal radii give the same definition as a capped cylinder. Rotational symmetry justifies the meridian reduction, and exact rigid motions preserve distance.

Each primitive signed distance is 1-Lipschitz. Minimum, maximum and negation preserve that property, so the compiled Boolean residual `f` is also 1-Lipschitz. Every genuine boundary point `q` of the regularised result satisfies `f(q) = 0`, even though regularisation may remove other zeros. Consequently `abs(f(p)) <= norm(p-q)`. Taking the infimum gives a proven lower bound on distance to the result boundary.

For an enclosed residual `[lo, hi]`, the lower distance bound is zero if the enclosure contains zero, otherwise `min(abs(lo), abs(hi))`. An uncertified Boolean expression has positive infinity as its upper distance bound. We do not compose primitive upper bounds through arbitrary booleans: hidden or removed source faces make that unsound. At a certified boundary point the distance is exactly zero. True-distance queries return both finite distance bounds when representable as doubles. An overflowed endpoint remains an honest outward infinity.

These lower bounds alone support certified exclusion and filtering, not proximity or clearance below a threshold. Prepared trimmed-face queries supply finite upper bounds from certified points on surviving faces. A small residual still does not prove closeness, and neither API constructs offsets or certifies a 1 nm hand-off.

Analytic draft cells measure distance to their surviving trimmed facets and edges, or to the axial meridian and cap disks. Internal plane-subdivision seams are not boundary geometry. Retained connected interior components have no hidden shared facet. Outside all components, the nearest boundary belongs to one of them. Inside one component, a segment to another component crosses the containing component's boundary first. Their signed minimum is therefore true Euclidean distance. The compiler records this certificate only for the separated components proved by draft, and preserves it through tape compaction and rigid copies. An arbitrary Boolean union gets no such certificate.

### Boolean draft input

The field reconstructs a planar draft input from its own definitions before moving its carriers. A temporary named expression preserves differently named creators even when the evaluation tape shares their equal geometry. Each Boolean subexpression propagates origins only where it has a surviving boundary. Exact plane-cell labels recover physical patches; connected coplanar patches union their origins. This does not rewrite historical recipe operands or expose their hidden construction faces.

Through-all tools receive construction clips outside a conservative finite source domain. No such cap may survive on the reconstructed boundary. Moved degree-two subdivision points do not constrain a physical edge as extra vertex fans. Swallowed-face history retains the complete physical source origin set. Cached geometry resolves current copy bindings through the nearest complete origin suffix, preserving older instance distinctions.

Planar draft references resolve physical patches before adding their coactive
aliases. `touching` uses shared source edges; `near` compares exact squared
distances to closed trimmed faces, including holes and edge minima. Topology
filters run first, and equal nearest distances are reference errors. Selecting
one split piece never moves another piece merely because it shares an alias.
Convex extracted skins retain the direct halfspace path, including non-simple
vertices that need no moved-fan construction.

A nonconvex planar skin goes through the arrangement in both evaluators. Each
vertex there is the direct intersection of three plane carriers, so a later
predicate sees its exact zeros at any angle. A vertex is not proved again on the
carriers that define it. A further carrier through a vertex is still proved.

Distance to such a cell settles no tie. Each face and edge gives bounds on its
squared distance, and the true minimum lies between the minimum lower and upper
bounds. A foot strictly inside a tile gives its carrier's distance, and a foot
strictly outside every tile leaves the face to its physical edges. A foot that an
enclosure cannot place has its carrier's distance below and the distance to an
unresolved tile edge above, because that edge lies in the face and these two meet
where the foot lies on it. A point at equal distance from two walls, or with a foot
on a trim, therefore proves no exact zero. The location stays exact and the value
stays a rigorous enclosure. These facts keep a concave L bracket within the 20M
application allowance at ordinary draft angles. They change no allowance or work
charge.

A `near` filter also resolves on a plane-capped axial cylinder whose caps are
perpendicular to its axis. A cap is the closed disc and the wall is the closed
cylinder between the two cap planes, so a point past the rim is nearest the rim,
not a carrier. Squared distances compare exactly, using
`(rho - radius)^2 = rho² + radius² - 2*sqrt(rho²*radius²)`. The nearest physical face
is chosen before its aliases, and equal minima are reference errors in both the
B-rep and the field. Other curved arrangements and `touching` on curved sources
remain unsupported.

A chain of subtractions of complete cylinders from a convex planar target drafts
the target and subtracts the same tools again, in recipe order. One tool may cut
several bores. The bands of one bore must share one wall and hold the axis across
every interval between the caps, so no floor is left in the part. All bores must
cross the same two caps. Each finite cylinder between those caps must stay strictly
inside every other halfspace of the source and drafted envelopes: wall values are
affine along the axis, so strict inequalities at both rings cover the whole height.
Each pair of parallel axes must lie strictly further apart than the two radii,
proved exactly on the squares. An exact contact refuses and a smaller gap of any
positive size stands. The tools stay in the field's own tape. The proof reads recipe
faces and exact leaves, and each unchanged wall keeps its name. A contact, a
crossing, a selected bore or cap, an oblique neutral plane and any other curved
source remain unsupported.

A union of a convex planar target and one complete cylinder standing on one of its
caps drafts the target and unites the same tool again. The tool's end must lie on
the cap and its axis along pull. The disk it stands on must stay strictly inside
every other halfspace of the source and drafted envelopes, at the cap only: a
convex envelope lies below its cap, so a drafted plane's extension above the cap
bounds nothing and may cross the boss. The joined disk stays interior, the named
cap stops at it and the wall and end keep their names. A contact, a crossing, a
selected wall, end or cap and an oblique neutral plane remain unsupported, and so
does a tool sunk into the target, although the B-rep sees only its ring and answers.

One such boss and one such bore may share a target, in either history order: the
walk reads back through the subtraction and the union to the same planar target.
Each passes its own proof, and their footprints must also lie strictly apart, proved
exactly as for two bores. Clearing every wall says nothing about that gap. Parallel
walls so separated never meet, so the tools commute: the boss is always united first
and the bore subtracted after, whichever came first in the recipe. Several bores
beside a boss remain unsupported.

A bore newer than the boss may instead run through it. Its axis lies inside the
boss's wall, and that selects the second proof: the bore's footprint must lie strictly
inside the boss's, again exactly on the squares. Its tool must hold the axis from the
far cap to the boss's end, not only to the shoulder, so a floor in either material
refuses. The tool then cuts the united boss as it did in the recipe. The boss's end
keeps its name with the bore's mouth in it, the shoulder stops at the boss alone and
no disk remains across the joint. A bore older than the boss stops under it, so it
must still pass the separation proof, and a contact or crossing of the two walls
refuses.

One countersunk through hole, alone, stays too. Its tool holds one cone, and the
narrowest cylinder is the hole's wall. Any wider band must lie wholly beyond the cap
the cone opens on, as a hole's entry does, so it bounds no source material. The cone
must be coaxial with the wall, and their shared ring must lie strictly between the
caps. The wall's rings pass the ordinary clearance, and the wider mouth ring then
passes the same exact test against every other plane of both the source and the
drafted envelope. Each radius is affine along its band, so those rings cover both
bands, and the cone's extension past either ring bounds nothing. Past the shared
ring the cone's own band must hold the axis up to the cap, and short of it a band
of the wall must. A recipe hole defines both bands from one station, so that station
is the shared ring. A tool built by Booleans has no such definition, so its ring is
compared exactly with its bands' ends, and a ledge refuses. The tool then cuts the
drafted target as it did in the recipe, and the wall and cone keep their names.

Drafted planar caps can extend and trim an unchanged cylindrical side. Their
heights are affine over the exact radial disk; nonnegative thickness clips its
footprint. Cap intersections are native circles or ellipses, with an exact chord
or rim-contact vertex when required. A tangent contact joins the side's annular
boundary into one wire rather than declaring a convex solid non-manifold.

The independent field stores this family as a bounded analytic conjunction,
not a true-distance certificate. Its native cap and side candidates use the
same defining height laws. Rigid copies preserve that chart and its strict
off-axis witness; candidates bind by the complete support polynomial, not roles.
The rational-candidate API retains its algebraic-placement refusal. Multiple
interacting curved components still need a reconstructed curved arrangement.

### Boundary candidate identity

One origin can label several trimmed pieces on different supports. Native candidate visitors carry the exact face-registry handle, not a name that the consumer must resolve back to one representative. Comparison retains every current candidate for a shared origin and queries the candidate belonging to each sample. Replaced faces are sampled through their current primitive, sweep or draft definition, never through a historical primitive constructor.

Draft trim and sampling domains match complete origins rather than roles alone. Disconnected coplanar faces from different creators can both have role `end` without acquiring one another's domains. Handles remain local to the immutable plan; only recipe origins are persistent names.

Named-face queries need membership and an outward direction, not a distance.
For a sole result leaf, the leaf's membership and named trim prove ownership
without evaluating the full field metric. A strict interior point of a
polyhedral draft boundary tile also has that tile's stored outward plane
normal. Tile edges retain the general ray proof; Boolean roots retain their
global ownership and coactive-support checks.

Prepared minimum-distance queries classify algebraic points and normal germs
against the draft definition. Named polyhedral trims retain the complete
cached origin, including copied bindings. Their convex tile inequalities also
exclude interval chart cells outside that named patch, even when an unrelated
coplanar face or edge crosses the same carrier. These query caches share the
physical tile definitions across aliases; they do not build B-rep geometry.


### Profile sweep certificates

Sweeps use conservative residuals, even when a particular profile could reduce to a stock solid. Each supporting plane, cylinder, sphere or torus contributes its unsigned distance to the untrimmed surface. A cone contributes `abs(rho - slope * abs(z)) / sqrt(1 + slope²)` in its unit-axis frame. This is a 1-Lipschitz lower bound to the double-cone support; it does not select a nappe or replace the profile trim. Take the minimum over all supports and give it the exact solid-membership sign. Every genuine sweep boundary belongs to at least one support, so this signed residual is continuous and 1-Lipschitz, including across a change of membership. It can vanish on inactive supports inside or outside the solid. Its absolute value is a certified distance lower bound, never evidence of proximity. The upper distance bound is infinity except at a certified boundary point.

For an elliptic cylinder with orthonormal transverse axes `e1`, `e2`, semi-axes
`a > b > 0` and `d = p - origin`, use
`abs(sqrt(((b/a) * dot(d,e1))² + dot(d,e2)²) - b)`.
The transverse linear map has operator norm one, so this residual is
1-Lipschitz and vanishes on the exact support. It is a conservative distance
lower bound, not the nearest distance. Exact profile projection still selects
the swept material and the original oblique caps.

Extrusion projects a query along its defining vector back into the sketch plane, then tests exact odd-loop membership and the signed blind interval. Through-all omits both interval caps and subtracts that infinite tool from the target. It has no construction caps or arbitrary extent. Revolution projects to the meridian using the exact square root of squared radial distance, tests both radial sides of the profile, and applies the cardinal angular sector for partial turns. Profile boundary predicates retain circular arcs rather than replacing them with chords. Shared `Decider` signs settle algebraic meridian and ray-crossing expressions; an exhausted exact decision produces `Indeterminate`, not a guessed sign.

Named holes compile each cylindrical or conical band into a convex analytic cell with exact axial constraints. Planar face/next extrusions intersect their original infinite profile sweep with the union of the active first-hit columns. Construction cells outside the profile cannot contribute result geometry. One `end` origin can name several limiting supports and discontinuity curtains; a named-face query searches that origin's candidate domains rather than treating one support handle as its complete meaning.

Curved face/next caps compile the same certified construction sets without reading B-rep topology. Rectangular stock-quadric caps use a uniform quadratic entry or exit branch. Coaxial annular torus caps use a finite profile sweep and the exact torus: subtraction for entry, intersection for exit. The radial and axial proof keeps every artificial construction cap out of the result. The torus contributes only the extrusion's `end` origin, not target origins. Unsupported torus sections and spline pairs remain named coverage gaps.

Cells use the minimum unsigned distance to their supporting analytic surfaces, signed by exact membership. Their residual is conservative, not true distance to the trimmed cell. Unbounded halfspaces have no finite sample sphere. One-sided through-all uses such a halfspace at the sketch plane, without a finite artificial end.

Exact body copies map cell constraints and finite sample-sphere centres with `Isometry`, including plane reflection. Radii and metric bounds are unchanged by these orthogonal maps. Copied face records retain their wrapped recipe origins.

A hole's result snapshot includes target-face candidates as well as drill parts. Subsequent copies therefore retain wrapped origins for unchanged target faces; candidate membership still requires the exact surviving-domain query.

Full turns omit cap names and axis segments that sweep no area. At 180 degrees, caps connected along an axis segment expose both `start` and `end` names over the merged domain. Consecutive collinear or cocircular segments expose every merged segment origin over the maximal side domain. Face queries check that domain as well as the supporting equation, including the correct branch of a revolved surface.

The supported rational subset and `features.unsupported-*` refusals match [RECIPE.md section 7.14](RECIPE.md#714-b-rep-feature-geometry-bugs). Legal algebraic placements, non-cardinal cap frames and generated irrational round-surface radii remain explicit unfinished geometry, not impossible inputs.

### Patterns and mirrors

Each copy composes an exact inverse isometry into the seed leaves' metric and trim evaluators. Supporting surfaces, constraints, gradients, display caches and names move together. A circular pattern uses `k * angle` about the authored axis, not a total angle or a rounded quaternion. Reflection uses the rational plane formula for normals of any nonzero length. Isometries preserve primitive and certified draft distance formulas and sweep residual bounds. A newly introduced union of pattern copies still has ordinary Boolean residual semantics.

Copy zero keeps its origins. Later pattern copies and mirror images wrap each source origin with their creating step and `copy.instance`. Every copied subgraph reads a snapshot of its seed's face candidates, independent of evaluation-leaf sharing. The registry retains removed candidates, but selectable ownership follows the actual result body. Thus coincident copies keep all authored names, while a symmetric mirror without its original exposes only the image's wrapped names.

Feature-pattern editing saves ordinary operations through `catallax_app::pattern::expand_feature`; the field compiler needs no feature-pattern opcode. The rational candidate-sampling APIs still report their algebraic-placement limitation when a transformed candidate has no native rational coordinates. That limitation does not round the field's geometry or change its proven query semantics.

### Elementary fillet regions

Plane-plane line contacts reduce to exact cylinder strips, and so does a straight generator between a cylinder and a plane parallel to its axis. There the section follows the cylinder's arc from the edge to its contact, not a straight line. A plane meeting a perpendicular cylinder at a ring reduces to a torus strip. The field resolves the source supports from recipe origins and classifies their material sector with exact positive-infinitesimal rays. It constructs no B-rep. Each rolling-ball section retains its circular arc, then extrudes or revolves the enclosed edge region. Convex regions subtract material; concave regions add it.

Finite straight runs use independently resolved source-edge intervals and transversal planar ends. An oblique end plane leans past the vertex at a contact rail, so the region's span widens to the furthest rail station. Between two planes each section lies in the triangle of its edge point and contacts, so the region of a run between planes lies in the convex hull of those six points at its two end stations. Another support with all six strictly on one side, or whose bounds miss their box, is proved clear of the region even where it crosses the complete cylinder, as the far walls of a pocket do. A face of one block of a union cannot bound the body inside a hull that the other block, a certified convex leaf, holds, so such a buried face is cleared too. Coplanar faces of two leaves report one edge once per face pair; an all-edges selection keeps one run per edge. Every requested reference must resolve a sharp input component. The blend origin uses the input edge name, not the radius or a generated handle. The retained definition includes both supports, their orientations, the selected carrier, radius, material side and contact rails; rigid transforms move that definition with the field.

Under the default corner policy, three selected line runs meeting at one point form a corner. See the [recipe reference](RECIPE.md#453-curvature-continuous-fillets) for the field rules for curvature corners. When their three planar supports are independent, every run is convex or every run concave, and the ball centre lies behind the vertex along every edge, the shared `CornerDefinition` places the centre at distance `r` from all three supports, inside the material at a convex corner and outside it at a concave one. The field then also subtracts, or at a concave corner adds, a six-plane cell, less that ball: the three supports, and the three planes through the centre normal to the edges. That cell is the positive cone of the contact directions at the centre, clipped to the supports; the directions are the outward normals at a convex corner and the inward ones at a concave corner, which is the convex corner of the complement. Testing a dot product against each normal gives the same region only for perpendicular supports, where the cell is the cube spanned by the centre and the vertex. Inside the cell the three strip regions remove only points outside all three cylinders, so the union of strips and cell-less-ball is exactly the rolling-ball removal, and the sphere face carries the `corner.vertex` origin of the three source faces. A mixed junction of one concave run and two convex runs, whose shared face is normal to the concave run, follows RECIPE section 4.5.1 ([4.2a](archive/M42A-FIELD-FILLETS.md) step 4): the concave strip forms first, each convex strip stops where the concave strip's contact crosses the shared face, and a ring sector about the concave strip's centre line rolls on the shared face and the concave blend between them, with the `corner.vertex` origin. Any other three-run junction returns `fillet.unsupported-corner`; four or more runs at a point remain unfinished coverage.

Edges the elementary route skips or refuses compile as rolling-ball path pieces of [4.2a](archive/M42A-FIELD-FILLETS.md): a plane with a cylinder in any pose, a cone, a sphere or, for named edges, a torus normal to the plane, straight runs between parallel cylinders, straight runs that share one name, and straight strips whose centre is irrational. Named runs that end at a tangent neighbour compile as straight pieces and ring sectors that meet at junctions, and in recipe version 3 a straight convex run that ends at cylindrical end walls runs past its rails and is cut by them. The field derives each ball path from the two supports, their ball sides and the radius. The piece's region is its fan of exact Voronoi walls less every ball, classified exactly on circles and lines and by a whole-interval cover on ellipses; a membership the cover cannot settle is `Indeterminate`. Its value is a residual. Every other support must be proven clear of the piece's box, or of each panel's box for a closed path, or the step refuses with `fillet.unsupported-overflow`. A concave ring between a plane and a perpendicular cylinder that another support reaches takes the rim route of step 4: when every such support is the side of a hole whose mouth lies in the plane, one `rim::Rim` piece holds the whole ring, its ball dropping onto each mouth's edge where the plane contact would fall inside it (P5 at radius 2). A piece whose face lies on a ring torus, a sphere or a cylinder registers it as a named face under the piece's name; the face's equation, which has the sign of the path's separation, settles the side of each ray from a point of the face away from the walls, so the plan answers `Boundary` there. Pieces on a horn or spindle torus, an ellipse path, a saddle or a rim register none. Off every ball, a point on one wall of a piece lies on the support that wall meets, and the region is the support's side that holds the balls, so the support's equation settles each ray there; on a plane support the piece gives the plan its plane. Where every leaf with the point on its boundary is one side of the same smooth surface, the plan reads the two sides along its normal. For distance witnesses, a registered face's nearest point in closed form (`Extrema_ExtPElS`'s forms for a sphere, cylinder or torus) is a face point by construction where every clip of the piece is positive, so an irrational torus needs no rational point.

Step 3 adds quadric pairs for named edges: two cylinders, cones or spheres about one axis (a circle in the meridian half-plane, with the closed forms of a circle), and a cylinder with a second cylinder or a sphere off its axis (a ring, a loop, or two equal cylinders crossing in two ellipses), parametrized by the cylinder's angle with one square root. An edge with no rational point is probed for its material at an algebraic point. An all-edges selection still skips these pairs.

Step 5 lets a chain roll over an earlier straight fillet strip, whose face is a cylinder about its centre line. Version 4 continues the chain from a plane across the strip's face, which is tangent to it, as a ring sector about that centre line: the circle where the plane's offset meets the strip's cylinder offset by the ball radius toward the centre line, a ring, horn or spindle by the radii. A straight piece of such a chain may also end at a plane normal to it through its end, as an elementary strip does. A plane tangent to the strip's cylinder passes through the sector's box but only touches its region, which lies inside the solid cylinder. An arc on a strip's face is probed for its material at a rational point of the arc. A ball as wide as the strip keeps its centre on the strip's centre line, so the sector is one ball and its face a sphere: the separation is the ball's own, and the fan is the corner cell between the plane, the plane through the centre and the strip's cylinder. A ball wider than a strip of its own convexity cannot roll onto it, and RECIPE section 4.5.1 takes the cliff rule: a straight run between planes stops there, runs on to the plane normal to it that holds the other rail's end, and the narrower strip, which lies past the cliff, cuts the extension; the clearance leaves that strip to the cut. A straight run between planes whose two feet reach the two rounds of an earlier mitre together, each exactly as wide as the ball and with its axis through the ball's centre, stops there: by RECIPE section 4.5.1's material-set rule the ball swallows the mitre, and the field closes the run with the trihedral corner of its two planes and the plane the rounds roll on, the cone of the three directions at the centre short of the three planes, less the ball. The corner registers its sphere face under the corner's name. Every other face must stay clear of the corner's cube. A ball outside the strip's cylinder, a convex chain over a concave strip or a concave chain over a convex one, rolls round the strip's outside on a ring sector whose centre circle has radius `R + r`. The strip's two faces cross that sector's fan, and their leaves bound the body there, so the box test cannot clear them. They are cleared instead by showing that the fan is all material (convex) or all air (concave): every other face clears the box, the strip runs at least `r` past the plane, so the body can change inside the fan only across the strip's two faces, which cut it into at most four connected cells, and one exact rational probe in each nonempty cell settles it. Where the strip ends at the plane, its cap lies in the plane, and an arc there is probed with the cap in place of the plane face's own leaf; a chain also goes on along a coplanar face of another leaf, such as the wall's x_max face beside the base's, as the B-rep merges such faces. Every patch of a chain keeps the name of the selected edge it continues, as RECIPE section 4.5.1 asks. A ball narrower than both rounds of an earlier mitre rolls over it: past the straight run's end, which becomes a junction, its centre follows the quarter ellipse where the two rounds' offsets meet, from that end to the mitre's apex. The offsets are two equal cylinders on meeting axes, as in a crossing, so the ellipse lies in the mitre plane and every station is rational in the half-angle. In the corner's frame the fan is exact: two polynomial walls say that the point's section lies between the two contact rays, and with the ball side of both rounds and two sign walls they bound it. No closed form gives the nearest station, so membership near the band and distance take the panel cover, and the band registers no face. Its region lies inside both rounds' solid cylinders, so the run's planes and the plane the rounds roll on, each tangent to one of them, only touch it. A straight piece's box is its axis-aligned hull, which a wide strip in a rotated pose makes loose; a plane face with every vertex of the piece's section prism on one closed side is clear of it too. An `"all"` selection after an earlier strip takes every sharp run of every support pair through the same chain; tangent faces give no run, so the strip's rails drop out. Three runs that end at one point, each between two of three planes with orthogonal unit normals and all of one convexity, close with the trihedral corner of the three planes less the ball, and each run ends one radius short of the vertex at a junction with it. A seam between two rounds of an earlier mitre that the selection also holds lies inside the cell of the corner that swallows that mitre, so it gets no round of its own; any other pair the chain cannot section keeps the refusal. A straight rolling piece's registered cylinder counts as an earlier strip, so a later fillet rolls over a chain of rolling pieces too. At a point where such a piece's face meets its end plane, a ray's side is read from both equations, and a junction or box side clears the piece's face when every vertex of its section prism lies beyond it. Rolling pieces that register no face stand for no source face, so the chain's runs must keep their boxes apart from those pieces' boxes. Every other route still refuses a body with rolling pieces, and so does a chamfer.

Step 6 adds a plane normal to a torus's axis, for named edges. In the meridian half-plane the torus is a circle about the core circle's point, so the plane's offset meets the torus offset by the ball radius in circles about the axis, one on each side of the core circle, or in one circle where the offset plane touches the offset tube. Each edge is a ring piece on its side's circle, with the circle's closed forms; its meridian wall is the offset tube's normal line through the station, which passes through the core circle's point. Another plane keeps its refusal.

With `corner: "smooth"`, a convex planar two-strip four-face fan uses exact
analytic cells instead of rational profile sections. The active A/B/C
offsets determine one sphere. Its missing A/C side continues as a
full-radius cylinder away from B, clipped by the actual D wall. Angular
halfspaces and the outgoing normal planes bound the strip cells; subtracting
their cylinder interiors and the sphere from its positive cone gives the
regularised removed regions. Both the sphere and the continued cylinder
carry the original four-face `corner.vertex` origin.

The input is certified as a convex planar intersection. Prism halfspaces
come from `Feature::convex_planes`: an extrusion start carrier's natural
normal can point inward. The ball must lie in every outward input
halfspace, and the wall must transversely close the outgoing sheet.
Algebraic contact coordinates require no fitted profile frame on this path.
Unproved smooth terminations and mixed higher-contact fans refuse rather
than falling back to the cliff policy.

A fully selected planar four-face fan uses the shared mathematical
`PlanarFan` offset definition, without reading native faces or trims.
Concurrent offsets give one spherical polygon. Otherwise the feasible
triple-contact vertices give two spherical triangles and their shared pair
gives a finite cylindrical sheet. Each incoming strip is capped at its
assigned contact vertex. Exact angular halfspaces bound the normal cones;
the original source clips the regularised removed cells. The two spheres
and internal sheet carry the original four-face `corner.vertex` origin.

The complete affected corner cell lies in the ball with diameter from its
contact centre to the original vertex. The bridge's cells lie in the convex
hull of the two endpoint balls. Exact support-function inequalities prove
these bounds clear of non-incident outward input halfspaces. Redundant
incident constraints must lie in the contact normal cone. Mixed partial
network junctions and nonconvex network inputs retain explicit refusals.
Shared sphere/cylinder cap planes are auxiliary partitions: queries above,
below and on the true surface must not expose them as material boundaries.


The sweep residual and conservative distance bounds above still apply.
This is not a new true-distance formula. Filtered references, horn or
spindle tori, neighbour roll-over and general corner patches remain
unfinished coverage. The profile-based route still requires rational
section coordinates. Its native display of two or more meeting strips
exceeds the default refinement limit, and field mass properties do not yet
cover extruded strip regions. An unproved continuation returns a typed
coverage refusal, not an impossible-geometry claim. Independent P3 point
and face queries cover convex removal, concave addition and blend origins.
Application display and sampled whole-part comparison remain gated by
periodic trimmed-face meshing.

### Spline fillets in comparison

`Plan::compile_for_comparison` can prove one convex fillet between adjacent
sides of an unrounded, two-section ruled loft on the selected result's
lineage. The sections must be single polygons with the same number of
sides and the same frame rotation. Supply one edge reference that names
both side roles and omit the `near` and `touching` selectors. The spline
route closes at the original caps. Ordinary compilation and selections
outside this scope use the regular fillet route. A valid empty selection
preserves the input body.

The rounded shell proves membership and exposes its blend origin and
distance range through `Plan::spline_blend_origin` and
`Plan::spline_blend_distance`. Mirrors and patterns that copy a rounded
spline shell refuse with `field.spline-copy`. Copies of unrounded lofts
support field queries and drop the loft side names. A later fillet using
those original names returns `fillet.lost-edge`. See [the loft proof and cap
cuts](archive/M42A-FIELD-FILLETS.md#step-74-the-swept-ball-distance).

## Exact signs and surface directions

Each primitive is an intersection of the exact polynomial inequalities of its supporting surfaces and caps. Tori use the ring-torus quartic, not a squared equation interpreted without its ring-radius restriction. A cone's cap inequalities select the intended nappe. Rational evaluation settles rational primitive signs, including exact boundary points, without a numerical tolerance; algebraic coefficients use certified shared decisions.

For a Boolean point on a source boundary, strict interior/exterior logic settles unambiguous cases. Remaining cases use exact polynomial ray germs. Substituting `p + epsilon*d` into each support polynomial yields degree at most four. The first nonzero coefficient gives its sign for every sufficiently small positive epsilon. Stock-solid predicates use that coefficient directly. Sweep trims evaluate at an exact rational displacement proved to stay in every support polynomial's initial sign cell: if `c_k` is the first nonzero coefficient, choose `0 < epsilon <= min(1, abs(c_k)/(abs(c_k) + sum_{j>k} abs(c_j) + 1))` across supports. The leading term then strictly dominates the tail throughout that interval. This displacement is a certified germ, not a sampled geometric tolerance. A ray confined to a true boundary is not counted as interior.

When every vanishing constraint of every boundary leaf is planar, the classifier covers the complete local plane arrangement. Nonzero constraints keep their signs near the point. Coincident planes are one plane, regardless of normal orientation. One plane has two open sides; multiple planes divide the direction sphere into chambers. Each chamber meets a vertex formed by two nonparallel planes. Certified perturbations to both sides of every incident line visit all adjacent sectors at both ends of that vertex axis. Each perturbation preserves the first nonzero coefficient's sign under the shared decider. Interior and exterior chambers prove boundary; uniformly interior or exterior chambers prove `Inside` or `Outside`. This removes buried meeting faces and cancelled common supports, including their edges and corners, without interpreting a zero residual as boundary.

For other configurations, a fixed order of active face normals and 26 rational coordinate directions searches for both an interior and exterior germ. Finding both proves the point is a genuine boundary point. Failure to find both proves nothing and returns `Indeterminate`. In particular, outside straight rays alone cannot remove a curved cusp.

Normals come from exact supporting-surface gradients, not finite differences. Interior/exterior germs orient them in the final body, including subtraction's reversal. Distinct active directions, zero gradients, cap rims and corners return `Ambiguous`, never a tie-selected branch normal. Normalisation uses certified binary square-root and division enclosures.

## Face names and trimming

`Plan::faces` is an immutable source-face registry outside the optimised tape. It holds each recipe `Origin` and exact world-space `Surface`. `select` resolves an origin, not an instruction index. Geometrically identical leaves may share evaluation work without sharing or losing their names. A union of identical solids keeps both sets of selectable origins. Subtraction can fold to empty without deleting its source names from the registry.

Registry entries are candidates, not a claim that all their geometry survives. `face_query` checks the supporting equation, source primitive domain, result classification and orientation. It returns `NotOnFace` for removed or out-of-trim points. Distinct active supporting surfaces at a Boolean trim intersection can return `Indeterminate`; mere contact with a support is not proof of a surviving face patch. Primitive edge/corner incidence remains selectable with an ambiguous normal. Coactive names on a common surviving support provide the merged face's origin set. This crate does not construct maximal B-rep faces, edge graphs or split components.

Named ownership also follows each intermediate Boolean result, not just the
final boundary. A source patch buried or clipped away at one step cannot regain
its name when a later operand supplies a coincident carrier. Shared boundary
predicates retain alternative paths through reused operands; copies remap the
seed snapshot's predicates with its geometry. Lattice clipping inherits the
region snapshot's predicates rather than restarting from its source faces.
Ordinary queries, closed-contact sectors and cached display membership use the
same ownership rules. The scalar tape still shares equal geometry, and the
B-rep builder is unchanged.

`closed_face_query_checked` checks every candidate for the selected origin and
refines each indeterminate candidate separately. Two transverse smooth supports
or exact planes admit a complete first-order arrangement. The proof visits every
open sector in the selected carrier's tangent plane. Repeated projected lines
are enumerated once, but every full normal still bounds the exact perturbations.
A source boundary, surviving intermediate boundaries and a result-material
transition prove an open named patch approaching the contact. Exhausting a
complete arrangement can instead prove absence, including a consumed sharp
circle. Any mutually tangent supports, or more than two supports with a curved
carrier, use the curved proof even when the selected face is planar. Distinct
source roles sharing a carrier and singular supports remain unresolved.

At a tangent seam, transverse trim signs can make the other tangent supports
irrelevant. Universal Boolean bounds leave their signs unknown and prove an open
source patch approaches the contact. Exact enclosure of a complete ring-torus
tube in a tangent plane, coaxial cylinder or coaxial sphere also fixes strict
carrier signs away from their contact circle. Meridional departure is proved
separately; tangent-plane samples alone never decide those signs. This dominance
proof requires one Boolean polarity for the source leaf, and every intermediate
named boundary must survive.

When trim dominance supplies no witness, separated second-order normal graphs
can admit tangent patches through exact polynomial parabolic germs. Feature
germs use a positive rational step below every carrier's exact Cauchy bound,
then classify the exact point on that feature. This is not a spatial tolerance.

Curved absence needs a complete support-constraint definition, pairwise distinct
projected tangent lines for transverse restrictions, and a strictly definite
own-relative quadratic height difference for every other tangent graph in every
sector. A nonzero sampled difference and negative discriminant supply a uniform
angular separation, so higher-order terms cannot reverse the support order.
Semidefinite null directions, parallel projected restrictions and unresolved
classifications cannot prove absence. They can hide positive-area cuspidal
patches even when every sampled ray is outside.

An exact positive witness remains valid when other sectors are incomplete.
For both linear and curved contacts, a single global Boolean source polarity,
composed with the authored source material side, also certifies its outward
direction: an unvisited sector cannot reverse it. Extrusion caps derive that
side from their Start/End role and extrusion parameter, independently of the
shared carrier normal. The Boolean polarity bits are compiled once per leaf
and reused by contact proofs. This proves direction only after a surviving
patch witness; it does not make the constraint family complete or permit an
absence conclusion.
Mixed source polarity retains an ambiguous normal. Draft tile domains retain
their ordinary named-face proof: carrier sectors alone do not identify the
selected coplanar tile. This does not enable unproved shell constructions.

When ordinary and contact proofs remain unresolved, bounded planar extrusion
faces and native polyhedral tiles can supply an independent finite-domain
certificate. Their authored loop/tile edges add proof-only cuts to the planar
section arrangement; these cuts also enter the exact Cauchy step bound.
Root and historical normal germs, together with the explicit source name,
label every open cell. Only membership-changing edges form the closed named
region. Construction seams and isolated carrier strata do not create patches.
The proof requires complete primitive, uncapped-cell, planar-extrusion or
physical-polyhedron carriers for every participating source. Unsupported
sources or intersections retain the unresolved result.

Exact containment in a complete closed region proves presence, not absence
when a region could not be constructed. Source physical normals and a single
Boolean occurrence polarity certify direction separately. Immutable regions
are cached per face; numeric refusals remain retryable, and rigid transforms
replace world-coordinate caches. Neither the generic Draft fallback exclusion
nor the shared-carrier role guard is relaxed.

Definition-native planar shell compilation can separately prove an entire Round
or RoundCorner name absent. It intersects the generator's nearest-feature
halfspaces with every bounded convex source cell and checks exact affine rank.
Only proved empty 3D interior in every intersection supplies this certificate;
any undecided intersection preserves the generator. A lower-dimensional
polyhedron lies in a plane, while a positive-radius cylinder or sphere contains
no planar open patch. Their intersection therefore cannot carry a 2D face.
The absent domain records that global name proof without changing scalar walls.

Nonconvex kept-face prisms use whole polyhedral field leaves. Convex terms remain
internal membership data, not independently named or exposed leaf boundaries.
Only finite physical faces determine boundary membership. Auxiliary facets stay
unnamed, and the source extraction and contact-provenance guards are unchanged.

An Inner origin identifies a new offset patch in the source interior. Existing
source boundary patches keep their source names when an offset carrier
coincides with them. If exact source-vertex signs prove the entire bounded
planar source lies on one side of an Inner plane, that plane has no
source-interior patch and its Inner domain is absent. A genuine parallel image
crossing the source remains eligible. Mixed or undecided signs do not supply
this certificate. This changes named ownership only, not scalar material.

Strict `Inside` or `Outside` at a retained historical boundary node excludes
that named patch before contact analysis. Alternative ownership paths must all
be excluded; `Boundary` and `Indeterminate` never prove presence. Rotational
projection sectors retain their clipped node before union with adjacent normal
images, so a later boundary cannot restore a buried part of their full carrier.
The exclusion reuses existing tape locations and changes no geometric predicate.

A `FaceId` is local to the plan that returned it. Persist the `Origin`, not this handle, and resolve it after rebuilding.

## Distance features

Offset, shell and thicken compile their analytic reductions from the field's own constraints and face registry. No B-rep builder is called. The exact family and refusal boundaries are listed in [RECIPE.md section 7.15](RECIPE.md#715-distance-feature-coverage). Boolean and cell values remain labelled residuals; a successful compilation does not turn them into true-distance formulas.

For separated parallel through-bore shells, the compiler reads the planar source
boundary and proves each recipe tool covers both perpendicular caps. It constructs
the inset planar cavity minus expanded cylinders, then subtracts that cavity from
the original field. Inner planes and bore walls retain `inner.of` source names
through thickness edits. Cap openings and strict bore/wall clearance follow the
same finite-distance domain in section 7.15; no B-rep fallback is used.

`Plan::select` prefers a live result support carrying an origin before falling back to an older registry candidate. An offset can therefore keep an origin while replacing its support, without resolving a later face query to the discarded input surface.

`Plan::visit_distance_candidates` is a query-only sampling API for comparison tooling. Its callback receives `(RPoint3, FaceId)` and the caller checks that exact current candidate, rather than resolving a possibly shared origin again. It splits rational planar grids at field-native leaf bounds and cylindrical rational charts at result-box crossings. This supplies candidates for narrow shell rims, inner walls and short clipped cylinder patches that a fixed primitive grid can miss. Every candidate still needs the ordinary exact trim, origin and normal checks. A root enclosure chooses a rational sample; it never becomes a geometric acceptance tolerance or a boundary approximation. Compilation and point evaluation do not run this sampler.

## Trimmed minimum distances

`catallax_shapes::distance` bounds minimum distance on planes, cylinders, cones,
spheres, tori and elliptic cylinders. Rational quarter-circle charts cover seams
and poles without an angle approximation. Frames and dimensions may be algebraic.
Elliptic distances use the actual orthonormal frame and semi-axes, not a circular
distance after an affine stretch. Cones retain only their declared nappe.

Every live parameter cell has an outward-rounded spatial box. The minimum box
separation is a lower certificate. Exact carrier projections also provide support
lower bounds, with a scaled Lipschitz residual for the ellipse. Upper certificates
come only from exact points admitted by the trim adapter. The search refines low
distance cells and admitted witness cells so outside cells touching a trim edge
cannot indefinitely prevent better witnesses on its surviving side.
For ellipse semi-axes `a >= b`, the function
`b * (sqrt((x/a)^2 + (y/b)^2) - 1)` is 1-Lipschitz in its orthonormal transverse
frame and vanishes on the support. Its absolute value is therefore a distance
lower bound, not an ellipse distance formula.

`catallax_measure::distance::PreparedFace` uses analytic face bounds, certified
boundary-loop traces and exact `face_contains`, including holes and closed edges.
A connected cell with an excluded centre is discarded only if its whole spatial
cover avoids every boundary loop. The field adapter instead uses its own recipe
profiles, support constraints and Boolean ray germs. If only one source leaf is
on a boundary, all other source memberships are locally constant. Evaluating the
Boolean tape with that leaf inside and outside proves whether its face survives,
without rebuilding radial roots for normal germs. Joint boundaries retain exact
ray proofs. Interval constraint signs prove constant trim membership over cells.
Buried tangent sources cannot supply witnesses at isolated contacts; nearby
open-face witnesses approach their surviving closed trim boundaries.
Neither adapter uses display triangles as its distance proof.
Only face entries owned by the compiled result receive distance domains.
Reusing a coincident evaluation leaf does not reactivate discarded copy names;
such registry-only handles report `field.face-id` from the distance API.
Canonical public names retain the plan's generated-domain role for trim
predicates; renaming a revolved cone cap does not turn it into an angular cap.

Planar faces trimmed by lines and circular arcs use a complete finite-region
minimum for point queries. The plane projection is a witness only when it lies
in the closed region; otherwise the minimum ranges over finite segments,
authored circular sweeps and their endpoints. Even-odd membership includes
nonconvex boundaries, holes, disconnected regions and Boolean-cut rims.
Exact witnesses and outward-rounded distance bounds retain the requested width,
with no parameter cells visited.

The B-rep adapter reads physical trim chains. The independent field intersects
its own active supports with each named plane, splits line and circle sections
at ownership transitions, and labels their two sides with exact material germs
and historical source-domain predicates. Coplanar names keep their distinct
finite regions. No B-rep topology or display triangles enter this proof.
This replaces the previous separated-through-bore cap specialization.

The field reconstructs complete finite regions only on demand. Before that
work, an existing admitted witness at distance at most the requested width
already supplies a complete enclosure from zero to that distance. Otherwise
the finite-region minimum or general search proceeds. Successful finite-region
proofs are cached for the prepared plan; numeric failures remain retryable.
Reconstruction uses the caller's decider and operation allowance. It does not
spend work on unused planar faces during ordinary domain preparation.

Straight-edge planar face pairs test finite vertex-to-face minima, segment-plane
crossings and interior segment-to-segment minima. Disjoint coplanar patches
therefore have their finite gap, not zero. Circular-arc face pairs retain the
certified general search. General conic and spline planar trims keep the existing
query path and coverage limits. Shell construction separately requires the
complete finite nearest-feature meeting arrangement described in section 7.15
of RECIPE.md; unproved meeting envelopes retain `distance.unsupported-envelope`.

Complete circular cylinder bands also skip the general search for point queries.
`PreparedFace` recognizes a cylinder face whose two loops are single closed rim
circles that are coaxial, perpendicular to the axis and of the cylinder radius
at distinct heights. Its distance is `sqrt((rho - r)^2 + dh^2)`, with `dh`
measured to the nearer rim height. The corresponding complete circular-cap
formula is `sqrt(h^2 + max(rho - R, 0)^2)`.
These formulas measure finite closed faces, not infinite supports, including
rim and axis ties. The lower bound encloses the exact distance and the upper
bound comes from an exact witness; `Bounds::cells` is 0.
`shapes::distance::Finite::point_distance` also returns the nearest `Branch`
(interior, rim or axis). The planar metric above handles line and circular-arc
holes and seams; other curved trims retain the general search.
`cargo bench -p catallax-measure --bench distance` prints cells and latency
against that search.

`PreparedFace::parallel_face_to_face` answers two planar faces whose supporting
planes have exact rational frames and parallel normals. The plane gap is a
global lower bound. Exact dyadic grid centres over both faces' overlapping boxes,
coarsest first and at most 85, are probed; a point admitted by this face's exact
trim whose perpendicular translate the other trim admits attains the gap, and
each probe counts as a visited cell. Holed or filleted caps therefore answer
their gap without a parameter search. Without such a witness, including faces
whose projections do not overlap, the finite `face_to_face` dispatcher answers.
Straight-edge planar regions use the direct finite minimum; other pairs retain
the general search. Disjoint patches never return an unattained plane gap.
Curved faces refuse `measure.nonplanar-face`, other planes
`measure.nonparallel-faces`, and inexact frames `measure.irrational-plane`.
`catallax_measure::entity_pair` measures curved faces and edges from exact
stationary pairs instead, and delegates parallel planar faces to this method.

`Options::width` requests an enclosure width, not geometric acceptance.
`max_cells` limits refinement, not direct finite-face certificates. A direct
proof can converge without parameter refinement, but still respects the
operation work allowance. An unfinished search returns the attained bounds with
`converged=false`; `upper=None` means no admitted witness was established.
`face_to_face` measures the minimum distance, not Hausdorff distance. These queries
do not replace `measurement::measure_face` or its whole-face definition metric.

Analytic query coverage does not add missing recipe emitters. Oblique circular
extrusion still reports `features.unsupported-elliptic-cylinder`. The elliptic
distance regressions construct exact B-rep circle loops and an independent
native profile/sweep definition directly; they check the Euclidean metric and
the excluded extension beyond the end trim without enabling that recipe feature.

The sampled comparison uses prepared field bounds when the residual alone has
no finite upper, and prepared B-rep bounds when a support projection misses its
trim. `Report::sampled_distance_upper` includes forward mesh error. It is finite
only when every checked distance has a finite upper. Agreement remains sampled;
the comparison accuracy, mesh controls and numeric budgets are unchanged.
After a required trimmed witness settles proximity, later mesh vertices try
incident witnesses before repeating the signed field query. This changes proof
order, not acceptance: every early upper still comes from an exact surviving
boundary point, and a miss retains the original distance and gap checks.
Reverse membership uses the model-bound `PreparedFaceQueries` batch described
in [the Boolean query contract](pieces/05-boolean-engine.md#points-and-bodies).
Its certified trace-box reuse is opt-in; construction keeps its existing query order.

The reverse pass keeps every native field candidate. If a selected B-rep face
still lacks sampled origin or direction coverage, triangle centres supply
additional search hints, not certificates. Each hint is projected onto the
field's own carrier and must pass the same exact surviving-trim, B-rep distance,
origin and direction checks. Names only order the search. This supplements
finite sampling for thin Boolean faces without weakening any earlier finding.
An exact trim-admitted zero-distance hit ends the distance search because no
later candidate can improve it.

An empty B-rep needs an independent field emptiness certificate, not a lack of
boundary samples. `Plan::prove_empty` propagates native source boxes through
the Boolean tape, then evaluates primitive polynomial enclosures over the whole
result box. Strictly separated signs can prove exclusion. Unbounded boxes,
unsupported classifiers and inconclusive enclosures remain unresolved. This is
a query-only proof and adds no work to compilation or part construction.

## Nearest named face

`Prepared::nearest_face(point, options, dec)` answers which named face is nearest
to any point: inside, outside or on the boundary. This is F8 of PLAN M14, the
ownership query for loads, supports, picking and the proof light. Every answer
is proved. `Ownership::Proved` carries a certified owner. `Ownership::Refused`
is a typed refusal, `field.ownership-ambiguous`, never a guess. The query uses
no hardware preview arithmetic. The unproved processor and graphics-card route
that the M14 decision permits is not part of this query; it waits for the F4
and F5 evaluator.

The candidates are the surviving result faces, grouped by origin in registry
order. Refinement runs in stages of 2, 16, 128 and 1,024 cells per registry
face; `NearestOptions::max_cells`, 1,024 by default, ends the schedule. The
default `width` is 1 nm, the modelling tolerance. Each stage takes the
certified `point_to_face` bounds of every remaining name. It then drops every
name whose lower bound exceeds the smallest upper bound. When one name remains
and it has an admitted witness, that name is the owner. When the last stage
ends, or every remaining enclosure has reached `NearestOptions::width`, the
remaining names are the refusal's contenders.

A face with no admitted witness also gets a source-face lower bound. The
registry keeps candidates that the Boolean history buried. P3 keeps the boss's
bottom disk, which lies inside the block's top plane. Trim cells are excluded
only where every other constraint keeps its sign, and the edge fillets' carriers
touch that plane along lines. So the buried disk's lower bound stays at its
carrier distance, zero on the top plane, and it would block every top-face
owner near a fillet. A face's surviving region lies inside its own primitive's
face. The distance to that source face is therefore a lower bound. Its search
excludes cells by the face's own primitive constraints only. It never supplies
an upper bound. It applies to primitive and cell leaves; other leaf kinds keep
the trimmed bound alone.

A proved owner reports:

- its name, the registry face whose witness attains the upper bound, and the
  distance enclosure;
- the exact witness point on the owner's trimmed face;
- the unit direction toward that witness, enclosed component by component, or
  `Undefined` when the witness is the query point. It encloses the vector to
  the admitted witness only and carries no uniqueness or angular-error
  guarantee. At the centre of a spherical face, opposite witnesses are equally
  near;
- the limiting name: the excluded name with the smallest proven lower bound,
  with the bounds that excluded it. It sets the margin. It is not a certified
  second-nearest name. Exclusion stops refining a name once its lower bound
  passes the owner's upper bound, so another excluded name with a larger lower
  bound can be nearer;
- the margin, half of the limiting name's lower bound minus the owner's upper
  bound. Distance to a closed set is 1-Lipschitz, so the difference of two such
  distances is 2-Lipschitz. Every point closer than the margin therefore has
  the same owner. The margin is a proven lower bound on the distance to the
  nearest ownership border, not that distance.

A refusal reports its contenders with their bounds and the spread: the largest
upper bound minus the smallest lower bound. The spread bounds how far apart the
contenders' distances can be. A point on an edge shared by two names refuses.
So does every point whose nearest boundary point is that edge, such as the
wedge outside a convex edge; those ties are geometric, not numerical. Equal
minima are refusals here as they are for the recipe's `near` filter.

`prepare_nearest` prepares the exact planar trim of every surviving plane face
before the stages. Without it, `point_to_face` on a plane face takes a different
route once an earlier query has cached that face's planar region, so its bounds
could depend on query history. `nearest_face` calls it first. A caller that
shares one `Prepared` between workers calls it once beforehand, so the logical
work of each query does not depend on which worker prepared a region first.
Answers, refusals and work counts are then the same with 1, 2 and 4 workers.
No clock decides an answer.

Coverage is that of the distance domains: planes, cylinders, cones, spheres,
ring tori and elliptic cylinders. Spline carriers and horn or spindle torus
sheets refuse at `prepare_distances` with `shapes.distance-uncovered`, and an
unbounded result refuses with `field.distance-unbounded`. Options with a
nonpositive width or fewer than two cells refuse with `field.ownership-options`.
Exhausted work keeps `numbers.operation-budget`.

`tests/nearest_face.rs` checks the query against the B-rep built from the same
recipe. Surface points are area-weighted random points of the B-rep display
mesh, at least 0.05 mm from every edge polyline, projected onto the B-rep
face's exact carrier; the owner must be a name of that face. On each B-rep edge
between differently named faces, a point 0.005 mm into each adjoining face,
half the display tolerance, must be owned by that face, so an ownership border
crosses within the tolerance of the edge. On P3, 1,000 surface points and four
points on each of the 23 edges give 1,184 of 1,184 owners and 92 of 92 edge
points, with identical answers and work at 1, 2 and 4 workers. The largest
query used 6,062,192 work. P2, P4 and P1 pass the same check with 200 surface
points and two points per edge. The full run is ignored by default; a smaller
P3, P2 and P4 sample runs with every check.

One limit stays open. A buried candidate is never proved empty, only kept away
by its source-face bound. A point close to a buried source face therefore
refuses, with that candidate as a contender without an upper bound and no
spread. P3's interior point (20, 15, 9.5) is 0.54 mm from the buried boss disk
and about 8 mm from any surviving face, and it refuses. P1 edge points in the
plate's top plane keep the buried flange bottom as an extra contender in the
same way. A proof that a registry face is empty would remove these refusals.


## Whole-face definition measurements

`catallax_field::measurement::measure_face` takes a B-rep `Model`, a topology
`FaceId`, an optional `FaceDefinition`, `MeasurementOptions` and the caller's
`Decider`. This checker is separate from `Plan` and its model-wide field.
`FaceDefinition::Fillet` holds a `CentrePath` and rolling radius.
`FaceDefinition::Offset` holds the original analytic supporting surface and
unsigned offset distance. A missing record declares an exact face and returns
`[0, 0]`. Callers retain these records alongside their named faces; the checker
does not infer a feature definition from the finished B-rep.

`FaceDefinition::from(&elliptic_offset_record)` converts a validated
`EllipticOffsetDefinition` into the offset checker's original support and
nonnegative distance. It borrows the record, so the producer retains its
inward/outward branch. The unsigned deviation check does not verify that branch,
the construction's finite domain or the validity of an eventual fitted carrier.

For a fillet, the checked function is `abs(distance(p, centre_path) - radius)`.
The two outward-offset rolling supports define the centre path. Points on the
fillet face are not themselves at the rolling radius from both supports.
For an offset the function is `abs(distance(p, original_support) - distance)`.
These are Euclidean distances to the declared definitions, not polynomial
residuals, Boolean min/max values, display chord errors or distances to the
finished part's boundary.

`FaceMeasurement.lower <= sup(face deviation) <= FaceMeasurement.upper`.
The upper endpoint is the face's local tolerance in millimetres. The record also
reports `converged`, live covering `cells` and exact trimmed-face `witnesses`.
`converged` means the enclosure width met the requested width, not that the
geometry met a manufacturing target. A 100 nm target is `0.0001` mm.

### Whole-face proof

Certified traces of every boundary arc bound the linear chart coordinates of
compact planar, cylindrical, conical and elliptic-cylindrical faces. A linear
chart coordinate cannot have a strict interior extremum on these supports.
Periodic coordinates cover a full turn. Spheres and tori use complete supporting
charts. This rectangle covers the whole face, including boundaries and holes.
It may include trimmed-away regions, so its upper bound can be conservative
even after refinement. The report does not claim trim-optimality.

Each parameter cell has a certified centre point and a uniform spatial radius
`E = L_u * width_u / 2 + L_v * width_v / 2`. The constants bound the Euclidean
norms of the chart derivatives everywhere on the covering domain:

| Supporting surface | `L_u` | `L_v` |
| --- | --- | --- |
| Plane | 1 | 1 |
| Circular cylinder | radius | 1 |
| Cone | slope times maximum absolute axial coordinate | `sqrt(1 + slope²)` |
| Sphere | radius | radius |
| Ring torus | major plus minor radius | minor radius |
| Elliptic cylinder | major semi-axis | 1 |

Angles use radians in this formula. The implementation stores turns and encloses
the conversion with a proven pi ball. An orthonormal surface frame preserves
these derivative bounds. Integrating the two derivatives proves that every
point of the cell lies within `E` of its centre.

Distance to a set and `abs(distance - radius)` are 1-Lipschitz. The centre's
outward-rounded deviation enclosure plus `E` therefore bounds every point in
the cell. The maximum cell upper endpoint bounds the whole face. Samples alone
never supply this upper certificate. Exact support identities instead prove a
constant deviation over the whole support, including every possible trim.
They cover rolling cylinders, rolling tori, parallel plane offsets and
concentric circular, spherical and toroidal offsets.

The lower endpoint comes only from exact points on the actual trimmed face.
Refinement projects candidate witnesses onto the support and checks exact trim
membership before using their distance bounds. A point in a hole or on a
trimmed-away support cannot raise the lower endpoint. Refinement visits the
largest upper bound first, keeps a fixed tie order and intersects each child's
upper certificate with its parent's. More cells cannot worsen the bound.

Lines and circles have analytic path distances. `CentrePath::Arc` retains the
model's exact carrier, selected branch and endpoints. Certified trace-piece
boxes cover the entire arc, including non-conic degree-four intersections.
Minimum box-distance lower bounds and distances to certified path witnesses
bound closest distance from both sides. Elliptic-cylinder support distance uses
the same argument after orthogonal projection onto its transverse ellipse.
`path_segments` controls this independent path refinement.

The checker uses 128-bit outward binary balls and exact rational endpoints.
The default requested width is `1e-7` mm, with at most 4096 live face cells and
64 subdivisions per path trace piece. A cell limit returns the attained bound
with `converged=false`, never an invented precision. Non-compact or degenerate
chart covers and invalid controls return `field.face-measurement`; numeric,
intersection and exact trim-query refusals propagate. No B-rep fillet or offset
is constructed, and no tolerance cap or merge policy is applied.

### Signed normal-offset spline sweeps

`measurement::measure_elliptic_offset_sweep` checks a `BSplineSurface` against
its retained `EllipticOffsetDefinition` and exact axial interval. This interface
uses the definition's signed normal branch, unlike the unsigned analytic
support checker. It covers a whole degree-(3,1), unit-weight composite-Bezier
sweep on `[0,4] x [0,1]`; cropped domains and detached control columns refuse.

The checker reconstructs exact endpoint positions and tangents on every
normal-offset quarter chart, verifies the cubic Hermite controls and recomputes
whole-span fourth-derivative interpolation bounds. It takes no producer error
estimate as input. The shared parameter cover proves both directions of
boundary coverage, including periodic closure. Positive Bernstein curvature
coefficients and open derivative half-planes prove a regular embedded convex
cross-section, with a single tangent winding. Inward offsets must remain inside
the original ellipse's regular normal neighbourhood.

`OffsetSweepMeasurement` reports the conservative `[lower, upper]` enclosure in
millimetres, complete span count and `converged`. Non-negativity supplies the
current zero lower bound; the upper bound covers every span, not sample points.
The checker streams one span at a time. Unsupported carriers, inconsistent
interpolation, a wrong branch or a forged seam use `field.offset-spline`;
numeric refusals propagate. This result is not a body certificate: common cap
curves, changed cap domains, local limits and outward material correspondence
must also be checked before publication.

## True-distance queries for certified offset prisms

`CertifiedPrismField::new(&CertifiedBuilt, &mut Decider)` verifies and borrows
the immutable geometry-bound body. `proven_checked` answers at an exact
rational point against its retained original normal-offset product solid,
not the fitted carrier. It returns `Value::TrueDistance`, location, unsigned
distance and a unique, ambiguous or undefined direction as appropriate.
Empty material has infinite distance.

In the transverse plane the nearest point on an ellipse is selected through
the unique regular multiplier above the minor-axis singular value. Exact axis
branches handle the interior medial set instead of choosing a root by a
rounded sign. The regular inward offset shifts that genuine signed distance.
Combining it with the exact axial interval gives side, cap, edge/corner and
interior distances for the nominal product solid. Subtracting the offset from
an ellipse's implicit residual is not an alternative distance proof.

`face_query` additionally checks the selected nominal face and surviving
boundary. A point on the approximate spline does not thereby become an exact
nominal boundary point. The verified body's separate local/whole error record
relates these two geometries; it never changes the field query's scope or the
1 nm modelling tolerance. This API does not widen the ordinary recipe `Plan`
compiler into general offset/fillet coverage.

## Definition-native display

`catallax_field::display::mesh_plan` consumes a compiled `Plan`, `Options` and
the caller's `Decider`. It never constructs or meshes a B-rep. The returned
`Mesh` contains binary64 positions, triangles tagged with field `FaceId`s,
visited-cell work and a proven two-sided `max_deviation` in millimetres.
`Mesh::write_obj` writes the display artifact. It is not an exportable solid,
and adaptive trim cells and differing refinement levels need not sew watertight.

`mesh_plan_reported` performs the same work with non-charging `Diagnostics`.
The report survives a refusal and records full-request work per shared support,
per-face query costs, cell counts and maximum depth. It is an executed prefix,
not partial geometry. Unreported meshing allocates no diagnostic arrays.
`FaceId::index` maps a display handle to this plan's registry; it is not a
persistent name. See [VERIFY-INTERFACE.md](VERIFY-INTERFACE.md#field-display)
for support sharing and cost aggregation. Work counters require an active
`with_operation_budget` scope and are zero outside it.


The default tolerance is 0.01 mm, with at most one million distinct vertices
and two million visited parameter cells. Planar charts accept rational nonunit
spans, including 45-degree chamfer planes whose unit tangents are irrational.
Other chart kinds retain their existing frame and dimension requirements.
Unsupported frames and surfaces return `field.display-unsupported`. A result
without a certified compact domain returns `field.display-unbounded`; invalid
controls return
`field.display-options`. Limits and unresolved refinement return
`field.display-budget`, with visited cells and maximum depth per support.
Coordinate range or rounding failures return `field.display-precision`.
The unproved preview also returns `field.display-trim-obstruction` before any
traversal when it proves that the unused half of a capsule wall's cylinder
crosses a planar support where no display vertex can cover it.
No refusal switches to the B-rep.

### Coverage and deviation proof

Primitive dimensions, profile bounds, sweep extents and exact rigid transforms
give a result bounding sphere. Union takes the larger finite bound,
intersection takes either available bound, and subtraction keeps its target's.
The display covers every candidate support within that sphere. Coincident
supports share a chart cover, so coactive recipe names do not duplicate area.

Each source leaf also supplies a conservative spatial box from its dimensions,
profile and sweep. Cells outside every coactive source box are rejected before
trim queries. These are defining bounds, not fitted boxes or sampled extents.

Project these boxes onto a planar chart's two axes, or a cylinder chart's
height axis, before subdivision. For a nonunit planar tangent, divide its
projection by its squared length to obtain chart coordinates. The hull of the
coactive source projections still covers the entire named support domain.
Every leaf also uses its own box to prove regional absence, including leaves
unrelated to the candidate face.

For a rational planar tangent `v`, let `s = v·v` and `n = sum(abs(v_i))`.
Use its unit vector when `sqrt(s)` is rational; otherwise use `v*n/s`.
The latter has length at least one, preserving the global parameter extent,
and its L1 norm `n²/s` bounds physical displacement. Planar second derivatives
remain zero. Zero or degenerate spans refuse rather than dividing by zero.

The cached extruded-profile membership check does not interpret semantic
`Bevel` aliases. Display resolves those names through the exact retained
feature definition with the same decider and work allowance, rather than
treating an unsupported cached role as proof that the face is absent.
Other cached role decisions are unchanged.

Chart coordinates are enclosed directly with outward binary64 interval
arithmetic and cached rational-frame enclosures. Quarter-circle cosine and
sine use their exact monotonicity on each parameter interval, including the
sphere's `[-1,1]` latitude chart. An exact centre point is constructed only
when a membership or boundary witness requires it.

Circular coordinates use rational quarter-circle charts
`((1-t²)/(1+t²), 2t/(1+t²))`. Their speed is at most 2 and their acceleration
norm at most 8. Products give uniform first- and second-derivative bounds for
each supported surface. For a parameter rectangle with spans `du,dv`, linear
triangle interpolation differs from its exact chart by at most
`(Huu*du² + 2*Huv*du*dv + Hvv*dv²)/8`. Exact conversion residuals add the
binary64 vertex-rounding error. These bounds cover whole triangles, not samples.

Planar caps bounded by coaxial circular supports and parallel planes use
four radial quarter-circle charts. A conservative source-box L1 radius covers
their entire domain. A squared-radius cylinder may have a rational nonunit
radial frame. For its squared norm `n` and L1 norm `s`, `n/s` is a positive
lower metric bound and `s` is an upper bound. Exact rational norms replace
both bounds when available. The parameter extent divides the source radius
by the lower bound; physical chord bounds multiply by the upper bound.
A constraint proved equal to a coaxial cylinder restricts
to `A*r²+B`; exact radial endpoint signs classify its open cells, and rational
roots become subdivision cuts. This equality is established from the complete
support definitions, not fitted from samples.

Rational chart coordinates also restrict each rational trim polynomial exactly
to the parameter rectangle. Clearing products of `1+t²` preserves signs because
these denominators are strictly positive. Identically zero restrictions prove
coincidence on the chart. Tensor-product Bernstein coefficients certify strict
signs on an open rectangle, including aligned zero edges. Proposed rational
linear or quadratic parameter rails are checked against every coefficient in
the other parameter before becoming subdivision cuts. Higher-degree or
unsettled restrictions retain the existing certified subdivision path.

One proven-positive regional constraint excludes an analytic `Cell`, which is
an intersection of inequalities, just as it excludes a primitive. Profile
`Feature` leaves retain winding-based classification; an arbitrary positive
support does not exclude a concave profile. All these regional proofs retain
the existing tolerance, vertex, cell and request-work controls.

For a radial cell, the emitted triangles form the chord trapezoid of an
annular sector, or a fan when the inner radius is zero. Every point of that
trapezoid has the form `r*((1-s)*c(u0)+s*c(u1))` for an intermediate radius
and angle fraction; the converse construction maps each sector point into the
trapezoid. The quarter-circle acceleration bound therefore gives two-sided
set distance at most `r_max*du²`, where `r_max` bounds the physical radius,
including radial-frame scale. No radial subdivision is required merely
to reduce this bound. This is a set-distance certificate, not an interpolation
claim at matching chart parameters. Exact coordinate-rounding residuals are
added as for other charts. Degenerate fan triangles are not published.

Other sign-stable cells split according to curvature contributions rather
than physical edge length, so straight cylinder generators need not subdivide
with their curved direction. Unsettled trims retain witness-radius refinement.

Outward polynomial ranges determine which leaf constraints can change sign
over a chart cell. Identical supporting constraints remain exactly zero.
Exact leaf membership, field face membership and result-oriented normal queries
settle sign-stable cells. A sample is used only after this regional proof.

For a rational support reference point `a`, cache the exact polynomial
`Q(d) = P(a + d)` once and evaluate it on outward enclosures of `box - a`.
This preserves every sign and zero while removing the dependency cancellation
of expanded terms such as `x² - 2*a*x + a²`. A nonrational reference uses
the original coordinates. Coincidence checks and exact point predicates keep
the original definitions; no surface or trim is moved by this evaluation frame.


Boundary queries reuse regional strict interior/exterior classifications,
which remain constant under a sufficiently small ray from the cell's interior
witness. Only boundary or unresolved registers need the field's exact
infinitesimal ray predicates. Opposite proven interior/exterior rays establish
a genuine boundary point and orient its normal. No metric calculation on
unrelated leaves is needed to prove that boundary point.
For an unresolved leaf, exact strict membership at the witness can likewise
settle both infinitesimal directions without a polynomial ray expansion.
This witness-local state is discarded at the next cell and never promoted to
a regional trim or coverage proof.

A leaf's proved location is cached with its open parameter rectangle.
Descendants reuse it only when their open interiors lie inside that rectangle.
This reuses interval proofs and sign-stable membership, never unproved point
samples. Fixed traversal order makes this regional simplification independent
of worker scheduling.

On a planar chart, exact coincident support identities also define two open
normal half-regions. When every other support of a leaf has a fixed nonzero
sign on the open cell, its two infinitesimal material sides are constant there.
Certify that pair with the exact ray predicate and cache it with the rectangle.
The evaluation tape represents both side predicates as reduced ordered Boolean
diagrams. Variable order is operand identity, then germ kind. Strict material
states are constants; unresolved predicates are variables.

An unresolved operand shares one variable across the two sides only when every
support polynomial has an exact, nonzero restriction to the candidate plane.
The complete affine pullback is computed in rational arithmetic. Its zero set
has no open planar patch, so any remaining boundary there belongs to that
operand's own carrier charts. A zero or unproved restriction retains separate
germ variables; coincident membership is never equated without a proof.

Union, intersection and subtraction combine canonical predicates, including
negation for a cut. Equal canonical side expressions prove that this plane has
no exposed open patch, even when the common material predicate varies over the
cell. This prunes the patch without claiming that its entire region is inside
or outside. Nodes and apply results are shared across neighbouring cells in a
request-local arena. Construction and apply operations check the unchanged
shared numeric work policy.

Opposite constant side expressions prove a wholly exposed planar patch.
Unequal unresolved expressions still require trim refinement or a certified
witness; inequality alone is not an exposure proof.
The chart already lies exactly on the common plane, so the split is by its
two infinitesimal normal directions, not by a rounded spatial offset.
Closed-inside membership alone is insufficient: an exterior cap also has
`f = 0` on its exposed patch. No `sup(f) <= 0` result alone removes
a patch. Shared cell edges retain the closure coverage described below.

Display witnesses for rational extrusions of polygon loops and full circles
use native rational projection, exact odd-loop membership, cap and segment
tests. Their ray displacement uses the same all-support coefficient-dominance
proof as the shared exact-real feature predicate. These caches borrow the
defining loops and do not change field query APIs. Arcs, revolutions and
nonrational placements retain the shared exact-real predicates.

A plane constraint on a planar chart is affine. Its four exact corner values
prove a strict sign on the open rectangle when they are weakly of one sign
and not all zero. Zero endpoint pairs classify aligned edges exactly.
On cylindrical and radial cap charts, exact Bernstein signs of the angular
derivative prove when the projected circular coordinate is monotone on a cell.
Height or radial position is affine, so the same corner argument then applies.
Cells spanning an unproved angular extremum retain interval refinement.
No arbitrary near-zero value is treated as an aligned edge.
Axis-aligned affine trim roots become exact chart cuts, rather than being
approached indefinitely by midpoint subdivision. The same rule applies to
axial plane trims of cylinders.

Open cell interiors are disjoint. Their shared edges have no area, and the
closure of an exposed open patch covers its limiting edge points without
adding another area patch. A regularised solid's boundary is the closure of
its exposed two-dimensional support patches. Thus rejecting an absent open
cell does not lose an isolated trim edge, and emitting the closed triangles
does not double count area at an aligned cell edge.

For an unsettled trim cell, enclose its distance from the exact chart centre
by `R = sqrt(sum_i max(abs(lo_i-centre_i),abs(hi_i-centre_i))²)`, rounded
outward. Refine until `R` is at most half the requested tolerance. When that
centre is a certified surviving boundary point, publish it as a mesh vertex
and triangulate the cell as a fan.

Every true boundary point in the cell is within `R` of this mesh vertex.
Conversely, every fan triangle lies in the convex hull of corners and centre,
each within `R` of the true boundary witness. Convexity of Euclidean balls
therefore bounds the whole displayed fan, not just its vertices. Vertex
rounding adds its exact residual as before. Using this radius rather than
the full cell diameter sharpens the proof without changing the requested
tolerance or its half-tolerance rounding reserve.

A cell without such a witness may be omitted only when
an existing mesh vertex is proved within the requested tolerance of its
entire spatial cover. Otherwise it is refined or refused. This also prevents
an unseen small component from silently disappearing. The union of accepted
cells and certified vertex covers gives the two-sided boundary distance bound.
This display certificate is distinct from whole-face feature-definition
measurements and does not establish a 100 nm fillet construction tolerance.

## Determinism and storage

Compilation follows recipe order. Equivalent leaves and elementary Boolean identities are folded deterministically. Unreachable instructions are removed while the face registry remains intact. Evaluation follows the resulting topological tape order. Hash iteration, point reduction, scheduling and random seeds do not change a proven answer. Checked operations honor the caller's wall-clock deadline and may return a numeric refusal; default convenience queries have no wall-clock deadline.

The proven evaluator uses exact rational/algebraic predicates and initial 192-bit `catallax-numbers::Ball` metric enclosures. Algebraic coefficient enclosures and signs use the caller's numeric policy. Endpoints pass through `Interval::from_rational` for outward rounding. It calls no platform square root or transcendental function. Enclosures can widen at extreme scales; there is no hidden 1 nm assertion. Exact predicates still distinguish features smaller than a double's spacing.

The fast evaluator uses fixed scalar arithmetic and a bit-seeded, fixed-iteration software square root. It has no JIT, SIMD-dependent path, fused operation or platform maths call. NaN and infinite inputs are rejected. Arithmetic outside its finite range reports `field.fast-range`; callers can use the proven path. Returned zeros and interval endpoint zeros are canonical positive zero. Square roots of constant definition values are taken once when the plan is built, with the same software root, so the returned bits do not depend on that caching.

The unproved processor preview, `Plan::unproved_preview`, is the one exception the [hardware preview decision](archive/ARCHITECTURE-before-checkpoint-3.md#unproved-hardware-preview-evaluator-decision-of-2026-11-10) allows. It runs the same tape and leaf formulas with the processor's square root for each point and keeps the same refusals and zero canonicalisation. Its sign agreement with `Plan::fast` is development evidence from sampled points, not a certificate. The `unproved_preview` integration test fails if any workspace library source outside the plan and unproved batch modules names it or `UnprovedBatch`, so export, proven measurement and proof routes cannot reach it; `cargo bench -p catallax-field --bench fast_preview` reports sign agreement on 2,000,000 points of P1 and P3, every disagreement with the proven location at that point, and shared-machine times that are never a timing pass. It also compares threaded results against scalar F4 on the same point sets at 1, 2, 4 and 8 workers, counting bit and sign mismatches. The F4/F5 timing passes belong to M26. The [R7 finding and non-finite policy](ARCHITECTURE.md#work-and-determinism) state the processor bit guarantee's limits, the leaf-result refusal boundary and the deliberate positive-infinity empty-set sentinel. The hosted `field processor bits` workflow compares a fixed corpus on x86-64 and aarch64; it is evidence for those configurations only.

`Workspace` reuses tape registers. Fast scalar evaluation allocates nothing after the registers have warmed up. Proven arithmetic still allocates exact integers and binary balls as needed. Polynomial ray coefficients use fixed-size arrays over cached terms.

Field requests share one processor pool sized by `available_parallelism()`. Point batches, display interval ranges and chart vertices, print box leaves and STL normals, and independent distance and measurement arithmetic use this pool. Workers share an immutable `Plan` and own scratch registers. The coordinator retains proof decisions, request caches, mesh indexing and output order wherever the next step depends on an earlier result. A single analytic answer may have no independent work to split. No pool is created per request or per batch. If worker threads cannot start, execution remains synchronous.

`workers::with_workers(n, run)` limits a request to at most `n` workers and restores the previous limit on return or unwind. Zero returns `field.workers`. The default uses all available processors, without a fixed core-count ceiling. Nested work inside a pool job runs synchronously, so it cannot multiply the requested concurrency. `fast_batch`, `proven_batch`, `proven_batch_checked` and `face_batch_checked` preserve input order. The unproved processor preview uses the same pool; `unproved_preview_batch_default` selects all available workers. Empty batches are valid. Checked batches return a typed refusal without exposing partial output.

A checked numeric batch processes fixed waves of at most 256 input items. The coordinator splits the remaining request cap equally between input items, giving one extra unit to each of the first remainder items. This partition depends on input order, never worker count. Each share is single-use and starts with cold proof caches. Each checked point or face query pays one cancellation checkpoint before its geometry calculation. Workers record their reservations and stop when their share is exhausted. The sum of their caps equals the remaining request allowance, so concurrent numeric work cannot duplicate that allowance.

The coordinator charges every share's accepted reservations in input order before admitting results or allocating retries. Unused units remain available. An item that exhausted its share discards its value and retries in input order against the remaining request cap. The failed attempt stays charged. A retry whose next reservation cannot fit latches `numbers.operation-budget`; checked batches expose no partial output. Every accepted reservation, including failed attempts and retries, counts toward the one request cap. Request identity prevents admitting a recorded result into another request. Under an existing operation allowance, the legacy `proven_batch` keeps its original scalar proof-cache sequence and work accounting, while independent polynomial arithmetic uses the pool. Without an operation allowance, it distributes points across workers.

Existing scalar mesh decisions retain their request caches and charging order. Pure interval arithmetic, polynomial construction, chart coordinates and facet normals make no numeric reservations on workers. They cannot use an unproved preview value as proof. Their outputs return to the coordinator in input order. This keeps mesh budgets, canonical vertex indices, refusal order and file bytes independent of scheduling. See the [R4 decision](archive/prototypes/field-threads.md).

## Running and checking

```sh
cargo run -p catallax-field --example query -- part.json 3 2 2
cargo test -p catallax-field -p catallax-recipe
```

The example reads a real recipe, prints tentative and proven answers, resolves named faces and checks scalar/batch agreement. Exact coordinate arguments accept the recipe number grammar.

Acceptance tests cover every stock solid against independent exact `catallax-shapes` surface definitions, known rational and irrational distances, capped and expanding frusta, rigid placements, all booleans, surviving and removed names, reversed tool normals, sharp edges and apex ambiguity, degenerate regularisation and large-coordinate cancellation. Sweep tests cover rectangles, circles, slots, holes and islands, oblique line extrusions, revolved hollow rings and cones, 90/180/270-degree turns, cap merging, infinite through-all cuts, B-rep origin availability and specific shared refusals. Both proven queries and tentative sweep values have complete result-bit equality across one, two and four threads. The R7 workflow adds cross-architecture processor bit checks. Representative end-to-end performance has not been measured here. There are no throughput or interactive-budget claims.
