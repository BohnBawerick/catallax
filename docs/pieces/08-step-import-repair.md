# Piece 8: STEP import and bounded gap repair (contract)

Status: `catallax-import` implements the reader, body construction, repair policy and change records described below. The file-carrying feature and application build entries evaluate `Operation::ImportStep` for one solid, with saved approvals and declines, retained source-relative face tolerances and immutable source verification. SolidDraft preview, persistence and checked-export integration remain separate companion work. See the [local-tolerance contract](../archive/interface-changes/2026-11-02-planar-import-local-tolerances.md) and its [source-incidence extension](../archive/interface-changes/2026-11-12-planar-source-incidence-repair.md).

## Application roundtrip slice

`crates/catallax-app/tests/import_roundtrip.rs` exports a 2 × 3 × 5 mm block and a radius-3, height-7 mm cylinder with `catallax-step::write_step`, then calls `catallax-import::propose`, `apply` and `rebuild` and `catallax_app::build_incremental_with_files`. These entries already existed; this slice adds application-level acceptance evidence, not another importer or a new wire format.

Both sources need no repairs and produce no derivative. Exact carrier, edge-curve and vertex coincidence queries compare the application body with the source primitives. The checks also require sound topology, the file's face origins, matching exact bounding boxes, overlapping volume enclosures narrower than 0.000001 mm³, and a valid checked STEP re-export. Import movement is zero for these fixtures. The source export's reported bound remains a separate quantity and is not inferred from volume agreement.

Display is checked through the application entry at kernel defaults and at SolidDraft's automatic coarse, standard and fine controls, with chord height `0.002 × body diagonal × {4, 1, 0.25}` mm and a 15-degree surface-normal bound. Every face must meet both requested bounds within the existing application work guard. This tests Catallax's controls, not SolidDraft's f32 conversion, rendered viewport or complete application workflow. No outside STEP fixtures are used.

Still refused or unproven by the clean roundtrip slice: splines, curved gap repair and multiple solids in one recipe import step. Spheres, tori and cones of any semi-angle now build (see the surface list below), but this slice does not exercise them. The lower-level importer can return separate bodies; the recipe application does not merge them. Seam exchange contracts and field construction from imported faces are unchanged.

SolidDraft uses `propose` for the preview and `apply` for the repair record, saves unchanged source bytes and their SHA-256 plus the recipe decisions, and supplies those bytes through `ImportFiles` to `build_incremental_with_files`. It must use each proposal's exact `question` string for saved decisions, not construct its own gap-index spelling. `rebuild` checks the persisted repair record on reopen. Recipe values are `decline` or `accept:<tolerance-mm>:<approver>`. Automatic repairs save no acceptance; user acceptance applies only to asked seam proposals.

## Nonzero planar repair qualification

`crates/catallax-app/tests/import_step.rs` exercises nonzero repairs through proposal, application, serialized recipe and repair record, rebuild, cold application rebuild, retained-checkpoint display and checked STEP output. Cases include a 0.004 mm automatic repair, the inclusive 0.01 mm cap, a just-over-cap saved approval, a 0.02 mm saved approval, saved declines, and the inclusive tenth-of-feature limit with a just-over-limit approval refused.

Seam-only repair records use `catallax-import-repair/2`. Each changed convex planar face has an enclosure of its two-sided Hausdorff distance to the complete source trimmed face. The proof checks straight-edge incidence, planarity, ordered strict convexity and complete polygon coverage. Exact vertex-to-trim distances provide lower witnesses. Distance to a convex polygon is convex, so the same witnesses bound every triangle in a complete fan in both directions. This is not a relabelled vertex displacement or carrier-plane residual. Faces with holes, nonconvex covers or unproved adjacent feature bounds refuse rather than acquire a certificate.

The attained upper bound is the local tolerance. It must fit the approved file limit and a tenth of a conservative nearest-feature bound, including narrow skew faces and source/repaired neighbours. A user can approve a larger file limit, not override the feature limit. Bounds are remeasured against the original source after all repairs, never summed or clamped.

`Built::import_record(step)` retains the source-bound record with its immutable import body and recipe, including checkpoint reuse. Rigid placement preserves distances. These records do not certify later modified faces, a whole solid against an intended design, display rounding or exported output. STEP's existing error report remains relative to the repaired model. To bound output against a source face, a consumer needs the applicable source-face record, output correspondence and the separate output bound.

The standalone persisted-artifact smoke approved a 0.02 mm seam and reread the saved recipe, unchanged source, `/2` repair record and derivative. It produced four exact `[0.02, 0.02]` mm face enclosures, a six-face, twelve-triangle OBJ and a checked STEP re-export with zero output error against the repaired model. The separate approval regression grants 0.03 mm while requiring the attained face bounds to remain 0.02 mm. These are API and artifact checks, not SolidDraft viewport or independent OpenCASCADE validation.

## Inconsistent planar source data

The recorded repair entry also repairs straight planar faces whose boundary vertices do not lie exactly on their declared planes. It first tries refitting planes without moving vertices, then exact shared-vertex projection. Changed faces need complete convex covers and source/result neighbouring feature proofs. Every final bound stays within 0.01 mm and a tenth of the feature size. Curved dependencies, nonconvex or holed covers, inconsistent vertex constraints and over-cap bounds refuse with named stages and measured bounds where available.

These repairs use `catallax-import-repair/3` and an explicit `projected_vertex_boundary/1` source definition. The immutable original vertices and finite line pieces are bounded separately against both that projected patch and the result. Records distinguish source-data discrepancy, two-sided geometric deviation, vertex movement and the direct bound over all source constraints. The [interface extension](../archive/interface-changes/2026-11-12-planar-source-incidence-repair.md) defines those fields and migration. Exact predicates stay unchanged. The shared builder retains the separate bounded spline-edge repair and body marks described below. Both paths reserve limb-based exact-arithmetic work; no allowance is raised.

## Supported first path

Files: AP203/AP214/AP242 `MANIFOLD_SOLID_BREP` with one `CLOSED_SHELL`, `BREP_WITH_VOIDS`, and `SHELL_BASED_SURFACE_MODEL` containing open or closed shells, in millimetres, inches or metres (exact conversion).

Surfaces: `PLANE`, `CYLINDRICAL_SURFACE`, `CONICAL_SURFACE`, `SPHERICAL_SURFACE`, `TOROIDAL_SURFACE`, `DEGENERATE_TOROIDAL_SURFACE` and `SURFACE_OF_REVOLUTION`. Curves: `LINE`, `CIRCLE`, `ELLIPSE`, `HYPERBOLA`, `TRIMMED_CURVE` over any of these, and `SURFACE_CURVE` or `SEAM_CURVE` read through their 3D curve (parameter-space curves are ignored). A `CONICAL_SURFACE` at exactly 45 degrees in a degree context is built exactly as declared. At any other semi-angle, in degrees or radians, tan(semi-angle) is irrational, so no decimal rim away from the placement plane lies exactly on the declared cone. Such a cone is built through the face's axial rim sections, including partial circles, or through its rim and its apex. The apex is a `VERTEX_LOOP`, or the end of a seam on the axis. The slope per retained axis multiple is rational. A raw axis with an irrational length remains exact; the native physical slope divides by the exact square root of its squared length. The whole-face deviation from the declared cone is certified. Endpoint heights, circle projection bounds and positive spline control hulls bound the finite trim domain. The largest radial miss at either domain end gives the upper bound. For exact coaxial rim witnesses, the lower bound is an end's distance to the declared double cone: the smaller of its misses from the two nappes' lines in the meridian plane, times cos(semi-angle). Rounded noncoaxial rims use a zero lower bound and must pass numerical boundary admission if exact incidence fails. The cone is accepted automatically only when the upper bound fits the 0.01 mm automatic cap and a tenth of the face's nearest feature. The feature bound includes the physical axial span, nonzero rim radii and nonzero trim endpoint chords. Numerical cone continuation validates the native carrier and a finite periodic chart strictly above the apex. Its residual allowance is the cap or tenth-of-feature limit minus the fitted-carrier deviation; both allowances are recorded. The deviation is recorded in `face_tolerances`. Beyond either limit the file is refused as `not_solid`, with both bounds in the detail. A sphere or torus face whose bounds reduce to seams, or to one `VERTEX_LOOP` on the surface, is the complete surface. Circles on spheres and tori are checked exactly in any pose: a torus holds parallels, meridians and the slanted circles that touch it twice. A `VERTEX_LOOP` elsewhere is refused. Several `MANIFOLD_SOLID_BREP` entities import as separate bodies, which acceptance test 2 needs. Bounded rational spline extrusions and B-spline revolutions read as exact tensor surfaces. Other swept profiles, offsets and assemblies still reach typed refusals where their reader or admission path is missing. Catallax's own exporter marks no `FACE_OUTER_BOUND`, as STEP allows. A face with no marked outer bound takes its single bound as the outer boundary. On a plane whose bounds are all straight polygons, the bound enclosing the largest area is the outer boundary; tolerant healing, direct edits and numerical import use this rule, and a bound whose role it cannot fix keeps its written direction. A cylinder bound that walks its seam both ways around a hole the seam crosses splits into chains by their end points. Decimals read as exact rationals; no float enters a decision.

Face keys are the `ADVANCED_FACE` entity names, as in `docs/RECIPE.md` section 4.18.

Exact import treats rounded coordinates as derived values. A straight edge on a curved face whose written line misses its two carriers, or an elliptic arc on a curved face, is rebuilt as their exact intersection within 1 nm of both its ends, and its vertices likewise. `open_step` takes the rebuild when its strict build of a single solid refuses; see [rounded incidence on curved faces](../evidence/rounded-curved-incidence.md).

Numerical admission takes an elliptic arc on a plane or a circular cylinder, such as the mitre where two rounds meet; its use on a cylinder carries a fitted u/v curve. See [app-written rounded top](../evidence/app-written-rounded-top.md).

Numerical bodies with plane, cylinder, cone and retained ring-torus faces and line or circle edges export through the analytic STEP writer.
Cone pcurves retain axial height as their STEP v coordinate, following OCCT's `GeomConvert_Units::DegreeToRadian` conversion to generator distance on import.
The writer checks the actual decimal placement and semi-angle against each emitted pcurve and edge.
Semi-angle rounding is recorded in radians separately from length errors, with the maximum distance from both endpoints of the enclosed source angle to its written decimal.
Cyclic ordering of a periodic loop preserves the two seam uses on reversed cone faces.
A loop traced from a cylinder's, cone's or elliptic cylinder's seam backwards would lie wholly at u ≤ 0, where OpenCASCADE's face check rejects the face. Such a face is built again with each loop starting one turn up, so its pcurves stay in the chart's natural turn [0, 2π). Each later trim and native u/v curve follows from that start.
Complete circular rims of a cylinder join through a derived seam. Rounded decimals leave a rim coaxial with its wall and of its radius only within a small distance. A rim is accepted where its radius difference, its centre's distance from the axis and its tilt times its radius are each at most the admission tolerance, and the seam's anchors lie on one generatrix within the same distance. Numerical admission then measures the actual gaps.
The output remains marked approximate, with its numerical checks and `complete_body_bound=unestablished` retained.
Retained native B-spline trims on cones refuse with `numerical.native-cone-domain-unverified` until complete positive-height and periodic-domain checks cover those finite curves.

Retained ring tori use their original angular surface definition. Finite charts must stay below one turn in each coordinate, or provide a rectangular single-period cell with explicitly paired opposite seam uses. Holes must lie strictly inside each identified period. Every repeated edge needs opposite uses translated by a complete parameter period; a valid first seam does not authorize other wrapped contacts. More general periodic trim layouts remain unverified. Circular rim pairs with matching retained phase anchors can acquire a recorded `paired_torus_iso_circle/1` seam, without moving the source vertices or curves. The writer rotates only the closed walk to preserve OCCT's two seam-chart selections.
Horn and spindle sources retain `import.toroidal-sheet-unverified` on this higher-authority path; selecting only an outer sheet would discard original geometry. Arbitrary native trims retain `numerical.native-torus-domain-unverified`. These are certificate limits, not diagnoses that the source surfaces are invalid.

The separate tolerant native projector retains the source surface and original parameter units. Authored PCURVE hints select the containing source span at each sampled station. An unusable optional hint, including one that cannot compile, preserves the previous fit; work and deadline refusals remain hard failures. Required 3D curve and surface compilation still propagates its own refusals. Cached torus and conic-extrusion guesses initialize projection when needed, including spindle inner-sheet and signed-offset alternatives. Admission still uses the actual evaluated sample, uncertainty, residual and convergence record, not the guess or a closest-distance claim.

Native projection tries the closed-form inverse on unwrapped planes, cylinders, cones, spheres and tori after checking the source seed. Direct samples share the angular enclosures across coordinates. A candidate must still meet the original enclosing residual test. Closed trims on periodic surfaces keep both iterative seam anchors: snapping a reconstructed full-turn cone rim to exactly one period can make the default STEP transfer reject its shared edge. Newton's method stops at a foot point. That is a sample within the stopping width of the target, or one where the part of the target's offset along the surface, read from the frame of finite differences at the sample, is no longer than that width. The chart's binary64 enclosure settles that test where it can, and the sampled frame decides the rest. A seeded projection returns the foot point its seed's run reaches, and that run follows a step into the knot span that holds it. Projections with no seed, and seeds whose run reaches no foot point, keep the parameter grid, Newton updates, line search and least sampled residual; each chart's run there stays in its chart. Finite chart limits do not need an origin sample or Jacobian to define the search envelope. A body reads every face's surface before it fits any face, so a surface that cannot be read refuses the body before its other faces are fitted. A bit-identical line-search location reuses the best sample while still checking the deadline.

Sampled projection, fit, sewing and STEP trim reconstruction use the same Rust math routines for norms and planar trace trigonometry on Linux and macOS. A one-bit difference in a residual can change which Newton step is retained, affecting work and exported parameters. The platform-independent residual regression pins these bits without changing the exact enclosures or promoting sampled results to certificates.

For an offset of a regular ring-torus basis, the native source equation keeps the signed minor coefficient `r + d` in the original UV. It does not construct an equivalent checked torus, fit a replacement surface, reverse the chart or acquire an embedding certificate. Horn/spindle bases retain their oriented derivative-normal expression. These equations do not change tolerance limits or the existing RationalPatch proof.

Tolerant STEP export keeps `FILE_DESCRIPTION` short and stores the complete evidence in ordered `CATALLAX_REPORT_JSON` comments. Concatenating their payloads reconstructs the JSON report, including per-entity tolerance, repair and check records; JSON slash escaping prevents embedded names from opening or closing STEP comments.

### Curves and surfaces built where faces meet

A solid with an ellipse, a hyperbola or a torus is built from where its faces meet. The written curve only picks which part of the meeting curve is meant. Each edge that is not already exact on both faces takes the one intersection component that stays within 1 nm of the whole written edge. Each corner is then proved on all its edges and faces. If any edge or corner has no such answer, nothing is rebuilt and the file is judged as written. A hyperbola is only read this way, so one that is not where its cone and flat meet is refused.

- **Rings that touch themselves.** A `DEGENERATE_TOROIDAL_SURFACE` with its outer part selected reads as the outer sheet of the ring. So does a `TOROIDAL_SURFACE` whose tube is as wide as its major radius, or wider by at most 1e-12 mm. The inner part is refused, and so is a face of the outer part that reaches the ring's axis, where it has no smooth surface: a face is taken only as the band between two rims about the axis. Such a ring is compared with flats and cylinders about its own axis; any other neighbour leaves the pair undecided.
- **Revolved arcs.** A `SURFACE_OF_REVOLUTION` over a circular arc reads as the sphere, ring or outer sheet it is. The arc must lie exactly in a plane through the axis, with its centre on the axis or on the arc's side of it. An arc with its centre past the axis sweeps a pointed shape that the kernel has no surface for. Files of either kind open approximate.
- **Hollow solids.** Each hollow of a `BREP_WITH_VOIDS` is proved inside the outer shell and outside the other hollows.

Where a [refit through written vertices](#refit-through-written-vertices) cannot hold a vertex or an edge, a second attempt places it the same way on the refitted faces. See [the evidence](../evidence/step-curves.md).

### Multiple numerical face bounds

The retained analytic admission path accepts multiple interior face boundaries
through the shared numerical builder. Holes must be disjoint, strictly interior
and not nested. Complete planar circular outer rims and holes receive continuous
projected-disk clearance checks under the stated tolerance. For a cleared
complete circular hole next to a boundary with circular arcs, see the
[arc nesting check and refusal limits](../evidence/numerical-circular-hole-nesting.md#the-decision).
See the [finite-arc nesting check](../evidence/numerical-finite-arc-nesting.md#what-decides-nesting)
for planar bounds without a complete circle.
General curved parameter walks retain their sampled checks.
The [N02 interface note](../archive/interface-changes/2026-11-14-numerical-trim-sewing.md)
records the original clearance rules and evidence names.

### Surface bodies

`StepFile.surface_models` retains surface models separately from `StepFile.solids`.
Each surface model builds as `BodyKind::Surface`, with each shell in its own lump and no assertion of enclosed material.
A closed shell declared inside a surface model stays a surface body.
Boundary edges have one use; interior edges have two opposite uses.
Surface validation checks boundary cycles, edge connectivity, vertex fans and the Euler characteristic with boundary components included.
The display mesh must match the B-rep boundary segments, so permitting an open sheet does not permit missing display facets.

Surface bodies support area, bounds, edge queries, display, picking and STEP export through the ordinary entries.
Volume, solid centroid, inertia and mass properties refuse with `measure.not-solid`.
Boolean operations refuse with `boolean.not-solid` before identity, empty or separated-operand shortcuts.
Solid-field compilation refuses with `field.import-domain`.
STEP output uses `SHELL_BASED_SURFACE_MODEL` with open or closed shell entities determined from actual edge use, and reports zero solids for a surface-only body.
The command manifest reports `result.kind: "surface"`.

The lower-level file entry keeps mixed solid and surface inputs as separate typed bodies.
A recipe that collects both kinds returns a surface boundary collection without asserting combined material; selecting a source solid still returns that solid.
Surface models do not enter solid seam-closing or binary-noise repair.
The numerical fallback refuses a continuation that would omit a surface model rather than return only its sibling solids.

A surface model whose strict build refuses, for example on a vertex its rounded decimals put off its face, is healed as a solid is. Where healing leaves one shell whose only open issue is its boundary, the opener admits that sheet numerically as a surface body. It does so after the exact source repairs and left-out faces have had their turn, so a body either of those took keeps it. Numerical admission checks one use on each boundary edge and two opposite uses on each interior edge, so an overused edge still refuses. It measures every vertex, edge and face copy under the import caps, or keeps the tolerance the file records where healing changed nothing. The body keeps the surface tier and its source name. A sheet with spline parts the analytic family refuses goes on to the spline family. See the [interface note](../interface-changes/2026-12-17-numerical-surface-models.md).
The geometry admission and tolerance requirements for each face remain in force.
Acceptance entries are `catallax-import --test surfaces`, `catallax-app --test surface_import`, and the surface command case in `catallax-cli --test verification`.

### Spline source recognition and preview

`read_step` and `read_step_with_decider` additionally read simple and complex knot-bearing B-spline curves and surfaces, positive rational weights, and Bezier, uniform and quasi-uniform encodings.
Exact rational knot extraction clamps the active domain without fitting or rounding source definitions.

For `SURFACE_OF_REVOLUTION`, the reader follows the STEP swept-curve and `AXIS1_PLACEMENT` fields.
An omitted axis direction defaults to z.
Four rational quadratic spans rotate each meridian control through one turn.
The rotation weights multiply the meridian weights, and the meridian knots remain unchanged.
A positive rational rescaling sets the largest axis component magnitude to one.
The four angular spans then stay within 120 degrees, and each rotation weight stays between one and four.
This avoids rounding an irrational unit axis or introducing extreme weights from an arbitrary direction magnitude.
The angular coordinate is a positive reparameterization of a full turn, so the source surface orientation is preserved.
The generating curve's parameterization remains the surface's v coordinate.
Control generation, weight multiplication and knot copying use the caller's allowance and deadline.
This exact carrier conversion supplies no face or solid certificate.

Solid construction separately certifies supported finite edges, complete embedded patch boundaries, topology and self-intersection.
General spline trims and unproved supports remain unsupported certification coverage.

### Measured source incidence

`measure_incidence` measures the entities named by a saved first-incidence refusal against the unchanged source.
Endpoint checks enclose the largest endpoint distance to the retained source curve.
Analytic support checks enclose the largest curve-to-support distance over the finite source feature when its complete parameter interval is known, or over an explicitly labelled enclosing carrier otherwise.
These quantities do not certify distance to a trimmed face or exported output.
Bernstein control hulls bound whole parameter cells; evaluated points supply lower witnesses.
The result records the attained bounds, their scope and whether the measurement width converged.

After an exact incidence refusal in a spline-bearing solid, `build_solid` may construct an exact planar derivative. The file entry also checks analytic sibling solids independently when the file contains splines.
This path requires planar supports with certified straight boundaries after repair. An exact finite-segment proof checks boundary orientation, hole containment and positive feature separation. During a retry with joined bounds, the proof permits one shared endpoint on a face if every segment on that face was already straight and all its vertices stay fixed under projection. The proof checks for overlap at the contact and requires positive separation between the other nonadjacent segments.
Shared vertices are projected to the exact common intersection of their adjacent planes.
The repair refuses new vertex mergers or unproved identity between distinct source edges.
Each shared spline is projected to its adjacent planes with unchanged knots and positive weights.
A positive line-image certificate permits a zero source parameter derivative at a span endpoint without admitting a reversal or constant span.
Exact homogeneous subdivision bounds its pointwise displacement against the complete retained source curve.
Line-segment and vertex displacement bounds are recorded separately.
Every attained bound must fit the existing 0.01 mm import cap and one tenth of the certified neighbouring feature size, including a conservative margin for the source-to-result displacement.
A separate certificate must bound each original vertex-to-curve gap within the import cap when both pieces move.
Planar projection/RREF, rational displacement-net subdivision, square-root enclosures, straight-image certificates and boundary predicates reserve the numeric layer's limb-based arithmetic cost before computation. Fraction comparisons reserve their cross products. These stages share the existing operation allowance and refuse when it is spent.
The derivative must pass the existing exact incidence, self-intersection and solid checks before admission.

Admitted bodies carry `import.incidence-repair` and `import.incidence-vertex-repair` distance marks for affected source entities.
Their JSON definitions name the solid and entity, the canonical source-geometry hash, attained deviation enclosure, approval cap and certified feature bound.
The source file and its recipe hash remain unchanged.
These local edge and vertex records are distinct from `face_tolerances` and do not claim a whole-face Hausdorff certificate.
Exact facts describe only the exact derivative.
An unsupported repair returns `incidence_gap` with its measured source bounds, missing certificate and any later strict solid refusal.

`catallax_mesh::preview_step` retains the exact source definitions and SHA-256 and returns an explicitly unproved `PreviewMesh` keyed by STEP entities, with shared edge samples and trimmed faces. It cannot supply a solid certificate, checked STEP or print mesh. Existing repair and recipe-publication gates are unchanged. See the [source and preview contract](../archive/interface-changes/2026-11-07-step-spline-source-preview.md) for supported encodings, refusal boundaries and verification.

### Tolerance-bearing source topology

`tolerant::read_step` retains the supported reader's source geometry in a shared vertex/edge graph without requiring exact incidence, loop order or solid closure.
The returned `TolerantFile` is source topology awaiting healing and validity checks; it grants no solid admission or exact-model extraction.
Each vertex and edge stores an individual numerical tolerance in millimetres.
`ToleranceOptions` defaults to an initial 0.0000001 mm and a maximum 0.01 mm; callers may state other nonnegative initial values under a positive cap before reading.
These controls describe local topological uncertainty, not a geometric movement or whole-body deviation certificate.

Growth follows [OCCT BRep_TVertex::UpdateTolerance](https://github.com/Open-Cascade-SAS/OCCT/blob/V8_0_0/src/ModelingData/TKBRep/BRep/BRep_TVertex.lxx) and [BRep_TEdge::UpdateTolerance](https://github.com/Open-Cascade-SAS/OCCT/blob/V8_0_0/src/ModelingData/TKBRep/BRep/BRep_TEdge.lxx): an entity's tolerance never decreases.
Every actual increase records its source entity, before/after values and named cause.
Growing an edge also grows either endpoint whose tolerance would otherwise be smaller, recording the triggering edge.
The complete update is prepaid against the active work allowance before its first write, and a cap or work failure preserves the previous graph.
An over-cap requirement refuses the update rather than clamping the recorded value below the requirement.
Any tolerance growth explicitly marks the body as repaired; zero growth establishes neither validity nor exactness.

The `catallax-import-tolerances/1` record saves controls, every current vertex/edge value and ordered growth history, scoped to the immutable source SHA-256 and body name.
`tolerant::reopen` rereads those exact bytes and reproduces the changes, including endpoint propagation, then compares the complete record.
Recognition retains the caller's Decider and deadline.
Reopen prepays the complete saved inventory and history, including quadratic work for variable-length numeric text, before parsing it.
Saved values use canonical integers or fractions; exponent notation is rejected before it can expand into a large integer.
The replay compares current entity values and history with explicit work charges, without constructing a second full record.
Changed or renumbered sources require separate correspondence and never inherit these bindings automatically.
This storage API does not add geometry-reading families or assign body tiers.
The existing certified and numerical import entry points retain their current behavior.

The default open shares one immutable Part 21 document between checked and native admission. Its header, SHA-256 and entity numbers stay tied to the source graph. Each route uses its existing unit rule when converting a recorded tolerance to millimetres.

### Transactional source healing

`tolerant::healing::heal` prepares a separate candidate from a `TolerantFile`.
Its stages are sewing, wire, face, shell and solid, in that order for each body.
The input graph and its immutable source SHA-256 remain available through `HealedFile::source`.
`definition` exposes the derived source definition; it does not construct an admitted solid.
`report` lists topology changes, measured local distances, checks actually passed and unresolved conditions.
Any topology change or tolerance growth sets `approximate`, including an orientation-only repair. The marks of a file are put right before this ([the weight of any solid](../evidence/one-weight.md#method)), so healing turns only what its own sewing needs.
Later admission and STEP consumers must preserve that mark.

The stage order follows [OCCT ShapeFix_Shape](https://github.com/Open-Cascade-SAS/OCCT/blob/V8_0_0/src/ModelingAlgorithms/TKShHealing/ShapeFix/ShapeFix_Shape.cxx), [ShapeFix_Wire](https://github.com/Open-Cascade-SAS/OCCT/blob/V8_0_0/src/ModelingAlgorithms/TKShHealing/ShapeFix/ShapeFix_Wire.cxx) and [BRepBuilderAPI_Sewing](https://github.com/Open-Cascade-SAS/OCCT/blob/V8_0_0/src/ModelingAlgorithms/TKTopAlgo/BRepBuilderAPI/BRepBuilderAPI_Sewing.cxx), with explicit candidate publication and the caller's cap.
The implemented repair family is conservative:

- Sewing pairs mutually unique free line edges on different faces of the same shell. Both finite endpoint correspondences must fit the cap; the final source-to-retained carrier projection checks also bound slightly skew line segments. Identical circle and ellipse carriers sew only with identical endpoints and the same finite traversal, including reversed endpoint order. Complementary arcs never match. A later vertex join that changes a sewn conic's finite domain refuses the complete candidate. Other nonlinear boundaries, ambiguous matches, different shells and different bodies remain separate.
- Wire connection first measures every declared adjacent gap and closure before applying endpoint joins. A disconnected ordering may instead use a unique walk through shared vertices, recording changed order and reversed uses. Small finite line intervals at or below the initial tolerance may be removed only when all incident supports are planar and every bound retains an edge. The measurement uses the original finite line, even after earlier joins. A closed circle is not a small line merely because its endpoints coincide.
- Planar line boundaries receive finite segment crossing/touch and orientation checks. Shell checks find connected components and consistent opposite edge uses, reporting open, nonmanifold or nonorientable cases. A closed planar candidate may have its whole orientation reversed from its signed polyhedral volume.
- The orientation check needs to know which bound is outer. A `FACE_OUTER_BOUND` says so. A lone `FACE_BOUND` is the outer boundary, as the reader and the strict build take it. Among several unmarked polygonal bounds the outer one is the only one of largest projected area. Where none is known, no bound is reversed.

These operations retain source surfaces, line carriers, spline definitions and retained vertex coordinates.
They change explicitly recorded topology uses and orientation, rather than refitting source geometry.
Curved incidence, curved finite embedding, multiple-bound containment and cross-face validity remain named unresolved checks where the implementation cannot establish them.
Positive signed volume alone never grants solid validity.
A candidate with unresolved checks is available to the subsequent surface/solid tier consumer; this API itself assigns no tier.

Before publication, the healer checks every original vertex against its final retained target, every original line endpoint against its original carrier, and each original finite line interval against its incident source planes.
It also measures replaced finite line intervals against the retained carrier and removed small lines against their final retained vertex.
These final checks include source geometry removed from active uses, so sewing cannot hide a bad discarded carrier.
All required local tolerance maxima and edge-to-endpoint propagation are gathered and checked against the cap before ledger updates.
The ledger records committed increases; the separate measurements establish their geometric need.
These checks do not establish complete trimmed-face or whole-body source deviation.

Cap, topology, deadline or work refusal discards the complete private candidate, including earlier tentative repairs.
The caller's source graph and tolerance ledger remain unchanged.
`attempt` additionally returns the original typed refusal, failed stage/body and work spent on completed and partially failed stages, without exposing candidate geometry.
Preparation, all five stages and publication share the active allowance; a standalone call installs the unchanged 20M allowance.
Scans of cross-body change and issue logs prepay every potentially visited entry, including entries rejected by the body filter.
The final deadline checkpoint runs after the result fields are constructed.
`tolerant::reopen` also checks the deadline after its final saved-field comparison.

`HealedFile::tolerances` describes the derived graph's entity values and history.
The tolerance record alone cannot reconstruct topology changes; retaining the healing report and immutable source is required.
The report is an observation of these repairs, not an independently trusted solid certificate or a new persisted application format.
The existing recipe repair/approval path retains its own source-bound records and policy.
The [healer measurements](../archive/research/tolerant-import-healing/README.md) retain the actual fixtures and real-file outcomes.

### Per-body opening tiers and source replay

`tolerant::opened::open_step` first retains the immutable parsed graph, source units and body declarations. Each body is decoded only when its construction begins. `TolerantBody::declaration` identifies a deferred root; its decoded shell, vertex and edge tables are then empty, not a claim of empty geometry. `materialize` decodes that body under the caller's allowance without changing the retained declaration.
`open_step_placed` takes a pose as well. `ParsedStep::placed` turns and shifts every point and direction of the graph in exact arithmetic before a body is read, writes out the placement axes the file leaves to their defaults, and keeps parameter curves and the parents of replicas in their own frames. A pose is applied after the assembly placements below. No later stage knows of the pose. A coordinate that no decimal equals is kept as a fraction and rounded to binary64 only when a STEP file is written.

### Bodies in their assembly's place

A STEP file writes a part once and states apart from it where the part goes. Reading a file, by `ParsedStep::read` or by any opening or import, runs `ParsedStep::assembled` first, which follows those statements and gives the readers a graph with each body in its place. No later stage knows of an assembly.

- The walk starts at the products no usage places, and goes through usages, mapped items and relationships of representations, to any depth up to 256. A relationship is taken in either order of its two representations and of its two frames. A usage whose context record is missing takes the relationship between the same two products. Representations that place others without any product are followed too. A drawing or view that shows a part does not place it. A usage that states no position leaves the part at its parent's origin.
- Each occurrence of a body has one home. A plain relationship says that two representations describe one thing, so a product has all it reaches over them, except along a line of usage: there the nearer product has the shape, and the used one where both are as near. A product that nothing uses adds no body that another product places. Records that state one place for one usage, in any number and of any kind, are one occurrence, and a mapped item or a relationship that states another place is another. Two used products that share a shape are two bodies.
- A body placed once keeps its entity numbers, so names saved before stay good. A body placed again is another body, with numbers after the file's last, in the order of the walk. Its colours and layers go with it.
- All bodies get the length and angle units of the first one. Bodies in different units used to be refused.
- A mirrored or scaled copy has no frame in STEP, so the mirror and the scale go into its numbers: a mirrored frame keeps two axes and turns the third, faces on splines and swept surfaces change sense, and every boundary runs the other way. Curves given in a surface's parameters are left out of such a copy and derived again.
- A turn whose frame has directions of rational length is exact. Any other becomes the nearest rational turn, within 1e-15, and the body moves by that exactly. A direction within 1e-14 of a coordinate axis is that axis.
- What the file says of a part in the part's own coordinates goes with it: notes and saved views, datum target frames, construction geometry and the centre a writer checks a part by. These are in representations of their own, and belong to the part whose shape or definition the file relates them to. A part placed several times has them at its first place. Those of an assembly, or of parts in different places, stay as written.
- The placing records are then taken out, because they would place the bodies twice. A file whose bodies are all in place already is read as it is.
- A position that cannot be read, a usage whose records state two positions, and an assembly that contains itself, with or without a product above it, refuse the file and name the record.
Each `BodyOutcome` reports `ValidSolid`, `RepairedSolid`, `TolerantSolid` or `SurfaceBody`, with an explicit approximation flag and actual refusal/check history.
`BodyView` distinguishes a checked model, a separately checked numerical B-rep, native sampled geometry and retained source surfaces.
Neither native sampled geometry nor retained source surfaces expose an exact `Model` or a conversion to certified solid authority.
An already admitted surface model retains its existing checked surface B-rep and surface kind.
The broad surface tier therefore does not itself assert finite embedding, closure or material; the view and recorded checks determine the available operations.

The default opens every body as a tolerant solid first. That costs a little for each edge, whatever the shape, while a proof can cost anything. The whole-file and strict per-body checked admissions then run on what the allowance has left, and a body they admit drops its tolerant solid. Work the proofs run out of does not exhaust the request, because every body already has its answer.

The opening's reader takes the source's own forms in binary64: every elementary curve and surface, splines in any knot encoding, polylines, composites, extrusions, revolutions, offsets, replicas, trims and bounded surfaces. It checks the same discrete topology and the same 17 stations on each edge use as a measured native pass does, and in both the widest gap between them is looked for as often as the forms of the edge and the face can differ. Every trace comes from the 3D curve: the surface's nearest point to each station, found by Newton's method, which on a spline starts in each span whose box of control points could hold a nearer point. A file's u/v curves are not read, so none is kept unmeasured. What binary64 loses is added to each distance, and those distances are the body's tolerances. They are measured and not proved, and the evidence says at how many points. No distance is too wide to state. The evidence names such a body with `binary64-pass`. The reader compiles no native carriers. `TolerantImport::compile_carriers` does, on the allowance of the display or export that needs them. See [every body opens](../evidence/open-every-body.md).
Checked body retries decode the shared source through the existing analytic adapter before healing and numerical admission. Native fitting instead retains the original carrier graph. Deferring source decoding must not replace recognized checked-body geometry with unrecognized retained carriers.
After strict refusal, default source-import healing uses cap-certified point/line and line/plane incidence. The exact squared-distance comparison must prove correspondence within the caller's maximum. A nonzero incidence records that cap as a conservative proven upper bound, labelled `exact-squared-cap-upper-bound`; exact zero stays zero. It is not a measured residual or tightened deviation bound. Both candidate and original-source incidence checks retain their cap proofs. Sewing, wire repair, actual source-to-candidate movement checks, shell and solid checks, publication and native fitting are unchanged. Explicit checked opening, direct healing and parts built from scratch retain tightened bounds.
`tolerant::admission::import_step` is the measured native admission: it encloses every sample, cuts crossings, rebuilds traces and repairs pole boundaries. It validates an authored pcurve against the sampled edge and surface before retaining it, and rebuilds the trace of one that does not match.
Wire ordering and connection, capped sewing, shell incidence, native curve/surface fits and boundary repairs operate on private body candidates. A refusal discards that candidate and its tentative evidence, not successful siblings. Native bodies retain stable `source_index` bindings. Optional stricter proof can upgrade a completed native candidate under the remaining ordinary allowance, but cannot discard it. A topology or 3D geometry repair remains approximate after an upgrade. Refused stitches retain the original source surfaces; a checked surface proof cannot publish the refused candidate as a solid.

After successful native fallback, `BodyOutcome::refusal` is empty. `checked_refusal` retains the earlier checked-tier failure separately, and `upgrade_refusal` records a later optional proof failure.
`NativeBodyFailure` records the native attempt's first failing stage, original typed refusal and body work. Bodies that cannot start after request exhaustion are marked `request_limit`. Native admission shares the request's allowance between the bodies of each round. Each pass tries the bodies in source order. A body may spend an even share of the work left for the pass after subtracting the work earlier bodies gave back. A body that runs out of its share gives its work back and is tried again in the next pass. After a pass that ends no body, each remaining body may spend all that is left and gives it back if it runs out. A round switches to trying its remaining bodies without shares once it has given back more than four times its starting allowance. When a later round remains and another body could still be admitted in it, a body that runs out of all that is left gives that back too, so the later round still runs. So a body that never finishes does not end later bodies with `request_limit` ([evidence](../evidence/p12-curve-fit.md#fair-sharing-of-the-native-allowance)). Resource refusals are not geometry diagnoses. `BodyOutcome::first_blocker` and the census observer's per-body `first_blocker` describe the active blocker. A successful source repair clears it and the current `refusal` and `upgrade_refusal`. The earlier checked refusal remains in `checked_refusal`, and `OpenedStep::tolerant_admission` retains the native attempt history.

Missing or inconsistent pcurves are reconstructed from the 3D curve, with vertex incidence measured separately. Plane projections preserve B-spline knots and weights; analytic conics preserve their angular parameterization, including reflected UV frames. Other traces use sampled adaptive UV reconstruction at the initial precision and refuse unresolved reconstruction rather than claiming a complete deviation bound. Wire reconnection first tries a unique existing vertex walk. Adjacent finite-curve crossings can be cut at a uniquely measured intersection within the sewing/repair cap; ambiguous crossings refuse. This is not a general nonadjacent-wire arrangement algorithm. Missing pole edges are inserted only after measuring a collapsed surface-parameter gap, with explicit topology, pcurve and repair records.

Crossing candidates must identify the same finite parameter pair; equal XYZ at different parameters refuses rather than choosing a retraced subpath. Pole alignment remeasures changed final UV endpoints against both the 3D curve and topology vertex. Samples retain the final curve residual and a separate endpoint vertex residual; entity tolerances include both incidences. Recognized line previews use repaired endpoints in millimetres, not parameters of the original scaled STEP vector.

Sphere charts bound latitude by a 96-bit interval enclosure of the angular quarter-period, matching the [canonical spherical parameter domain](https://occt3d.com/dev/doc/refman/html/class_geom___spherical_surface.html). Latitude is not a periodic sheet. At a collapsed chart direction, native projection can step along the remaining live parameter direction; the existing residual-decreasing line search and convergence threshold still decide acceptance. This prevents a bad source trace from rebuilding on an unrelated latitude branch or leaving projection stuck at a pole.

Finite self-loop curves must have measured endpoint incidence and close within the initial entity tolerance before admission or sewing; a repeated topological vertex is not closure evidence. All assigned 3D angular contexts are resolved before interpreting source geometry. Disagreeing radians/degrees contexts refuse with `import.tolerant-ambiguous-units`; per-representation angular evaluation and export are not implemented.

`TolerantSolid` means these recorded local and topology checks passed. It does not establish whole-domain embedding, global self-intersection absence, outward material orientation or a complete source-to-body deviation bound. Natural edgeless faces must close both parameter directions, including collapsed pole rims; one closed spline direction does not cap an open tube. `open_checked_step` uses certified and numerical admission with the [source repairs below](#exact-source-repairs-after-a-strict-refusal).

`TolerantImport` exposes immutable source declarations, native curve/surface evaluators, sampled UV trims, entity tolerances, repairs and checks. `catallax_mesh::preview_tolerant_body` samples those carriers into an explicitly unproved display mesh. It samples through `DisplaySurface` and `DisplayCurve`, which evaluate the carrier's charts in binary64 with a running rounding bound and enclose only a sample binary64 cannot place within 1e-8 mm; admission and fitting keep the enclosing `NativeSurface` and `NativeCurve`. Trims are read point by point along each edge, so a record with too few samples for a many-turn thread does not lose a turn; chords that bend away from their edge in a face's chart are split in both faces; and each drawn face is checked to cover its boundary once. How the display tells which part of a turning surface a face covers, opens it and checks its shell is in [the display note](../evidence/approximate-display.md). On a face with a retained native surface its chord and angle targets are measured on the carrier, so a vertex admitted off a face is drawn where it was admitted and does not drive refinement; a boundary sample farther from the carrier than the chord target plus the tolerance recorded for its edge and end vertices refuses the preview. Native STEP export rebuilds topology and preserves source carrier definitions, labels, schemas and the source occurrence graph. Whole-document export refuses incomplete native admission. Selected-body export returns a `NativeStepFile` containing body-local bytes, source-root bindings and export checks, with a fresh product frame rather than assembly placement. Shared source edges receive separate emitted topology and pcurve associations for each body; wrapped 3D bases cannot pull in sibling-only surface associations. Consistent nonlinear source pcurves are retained; reconstructed traces carry their measured correspondence and parameter conversion.

Native files have a short approximate `FILE_DESCRIPTION`. Concatenate the payloads of the ordered `CATALLAX_REPORT_JSON` comments and decode JSON to recover the repair/check record; JSON slash escapes prevent source strings from terminating those ignored STEP comments. Body-local exports include only the selected body's geometry, tolerances, repairs and checks, plus source-wide authority limitations.

`OpenedStep::export_step_document` writes the default selector's actual certified, numerical or native body views, without another admission. The selected body artifacts keep their own dimensional contexts and are referenced through representation maps from the source bodies, which are in their assembly's place. The source's products stay, and its usages and placement transforms are not written, since no body needs them. The result records source body identities, emitted geometry roots and per-body authority separately; it does not promote an approximate body to certified authority.

When extended admission upgrades a native prototype to numerical, selected export tries to keep that upgrade within the document allowance. It makes the choice per prototype in document order. STEP number reservations preserve instance numbers and confer no selection priority. See the [selection limit](../evidence/p22-numerical-spline-family.md#final-production-replay) for the effect of that order on later promotions.

When a writable native alternative is available, selected export can retain it if the upgrade does not fit the document allowance, the numerical writer exhausts its private allowance during build or readback, exact atlas winding is unproved, or the numerical writer reports a decimal representation limit. Discarded alternatives give back their work. Other writer refusals propagate. The reported tier and proof describe the prototype actually written.

Whole-source selected export requires a retained parsed graph and every source prototype reachable from a product-bound shape representation. A free representation does not establish product or occurrence coverage. Any unreachable prototype or body with only retained source declarations refuses the document atomically. Body writers, source-graph composition and serialization use the caller's existing export allowance. The public `repeated_placements` control covers one part placed three times in millimetre and metre source contexts, which opens and exports as three bodies, plus a valid but detached body that must refuse whole-document export.

A body's units come from the representations that directly contain it, and conflicting length units for the same body refuse. Bodies in different units are read in those of the first, and an assembly's frames are read in the units of their own representation. A body in no representation retains the globally unambiguous-unit requirement. Native body-local export selects a context matching its compiled geometry units rather than the first source context.

Default controls remain 0.0000001 mm initial entity tolerance and a 0.01 mm sewing displacement cap. Native measured entity tolerances may grow beyond that cap and are reported individually; this is not the fixed-cap checked policy. The library introduces no implicit native work allowance. The existing census observer still applies a shared 20M opening allowance and records exhausted work separately from geometry refusals.
Output slots are reserved before optional admission work.
A body-local budget/deadline refusal discards that private candidate and leaves its immutable source declaration. Completed siblings and native bodies awaiting optional proof remain usable.
An `Ok` result can therefore contain retained surfaces. For want of work a body stays one only where the tolerant pass itself runs out. Proofs that run out do not mark the request exhausted.
Callers must handle body views explicitly instead of interpreting success as solid admission.
Source hash mismatch, unreadable document/schema data and ambiguous geometry units remain document-level typed failures. A readable body declaration can remain retained when its own topology or geometry construction refuses.
Existing recipe construction and proposal/approval entries retain their explicit checked contracts; this default changes the opened-import consumer, not certified model construction.

`OpenedStep::saved_controls` saves the original `catallax-import-tolerances/1` source record.
`opened::reopen` verifies that record against the immutable source, rejects a purported source record containing later tolerance growth, then reruns the selector with the recorded controls and the caller's step identity.
It introduces no healed-body codec or cached-model promotion.
The replay and reconstruction share one active allowance.
The normal 0.001 mm gap fixture saves/reloads its controls and reproduces an approximate six-face, twelve-edge, eight-vertex body with identical repair history.
The bodies of an assembly are admitted one by one, never as one file: a part that is not exact does not cost the others their proof, and one that is hard to prove does not spend their work first.

All entity keys remain scoped to the original source SHA-256 and body; changing or renumbering a file still requires the separate verified correspondence/replacement path.

#### Spline retries in opened STEP

Both `open_step` and `open_checked_step` finish the established admission passes for all bodies before retrying eligible spline offset fits. The adaptive offset pass finishes before the extended pass considers unresolved bodies with closed spline rims, B-spline edges on cylinders or axial ellipse extrusions. A declined attempt refunds its work. Work caps and geometry refusals can leave later bodies eligible for a retry. A wall-clock deadline ends the pass.

The retry can fit eligible polynomial and rational spline bases, including ruled bases, with bounded local refinement. A revolution can replay a matching legacy certificate. Otherwise its nonzero offset must certify on a meridian strip. The same exact rotations act on the original and fitted meridians, preserving the proved position bound over the sweep. The bound is recorded as the face deviation in `face_tolerances`. Trim and topology admission still require their own checks.

Within a body, direct bases and meridian strips with exactly matching fit inputs share a certificate. The inputs are the reconstructed basis, signed distance and target tolerance. Reusing a refunded fit restores its charge once in the admission that uses it, including for legacy certificates. The retry skips known failed global fits. An exact zero normal rules out adaptive retry for that input. When a closed rim has an interior anchor that precludes a different lift, the extended pass keeps the original fit refusal.

The extended pass can derive a shared seam for two circular rims that wind in opposite directions on a rational atlas. Before accepting a fitted full turn, it proves that the active chart boundaries define the same rational curve, for authored and derived seams alike. If that proof fails or runs out of work, opening keeps its earlier result. On a cylinder the extended pass can fit a B-spline pcurve to a spline edge. The single-sheet width and paired-cell checks specific to these fits apply only to trims fitted by cylindrical projection. A fitted inner loop still needs to land on the outer loop's angular sheet.

An axial `ELLIPSE` extrusion can enter numerical admission as an elliptic cylinder. Each of its two rims must be a single closed ellipse edge with an elementary trim. Both rim vertices must lie on one line parallel to the extrusion axis, and the wall must use the shared seam twice. The same rule applies to authored and derived seams. Split rims need checks over their constituent arcs and a seam that preserves their vertices. Planar cap clearance uses disks to bound complete ellipses, so overlapping enclosing disks can prevent the check from proving clearance even for disjoint holes. D-shaped cap exteriors also fall outside the check.

If a body needs the extended writer for one of these additions and also contains a cone, opening keeps the earlier body tier. See the [P22 evidence](../evidence/p22-numerical-spline-family.md#batch-3-periodic-trims-and-axial-ellipse-extrusions) for measured results and open cases.

The census observer separates supported source retention, admitted solid tiers and independently checked exports.
Its source inventory coverage flag is the frozen source-inspection result at the identical source hash; incomplete representation coverage is never promoted to a complete-source solid file.
Retained source surfaces without an admitted B-rep receive no checked STEP or valid-solid credit.
All admitted bodies share one separate 20M export allowance, and actual written bytes are independently checked with the pinned OCCT builder protocol.
The tier collector also caps each producer and independent reader at 6,144 MiB by default, using the shared RSS guard. Timeouts, memory terminations and process failures remain unmeasured rows rather than geometric losses. An unmeasured baseline pass prevents acceptance.
A producer crash after its complete opening checkpoint also retains that opening verdict; only the unfinished export is a process error.
The observer separately reports files with at least one individually valid exported solid and strict complete-source/all-export coverage. Strict source coverage requires an occurrence-preserving whole-document export, including when every prototype obtains a higher checked tier. Isolated prototype exports do not establish source occurrence coverage. Historical prototype-valid totals remain a separate comparison. A valid sibling counts for existence even if another root fails. Incomplete export observation makes the observed count a lower bound; zero observed solids is then unknown, not a negative verdict on skipped siblings. Raw-root validity, emitted root topology counts and default occurrence-transfer validity are separate observations. Neither these checks nor the OCCT reference's default transfer plus ShapeFix establishes a common tolerance or source-fidelity result.
The independent reader also traverses the emitted product-bound representation graph and checks every claimed body root against it. A valid detached body can receive prototype/existence credit, but not strict complete-source credit; a generic successful root transfer does not override missing occurrence reachability.
Builder processing can heal internally; neither unhealed validity nor complete source fidelity follows from that result.
Each native root records expected and inspected parts. A converter exception can leave later parts uninspected, so completed producer export does not establish completed raw validation. Such roots, raw-reader timeout/OOM and missing results appear as unknown or observed lower bounds. Non-budget whole-document export refusals before the body loop are counted separately before considering any selected-body fallback.
The [frozen tier census](../archive/research/step-census-opened/README.md) owns the measured counts, producer and limitations.

`collect --tier-baseline PRIOR.csv` additionally pins a hash-matched prior census for per-file tier comparison. Recorded tier totals are compared separately from solid coverage, including co-occurring checked-count loss and tolerant-count gain while a file stays full. Missing tier inventories or changed body inventories produce explicit unknown comparisons. Historical aggregate totals establish neither body-identity correspondence nor a lower bound on same-body demotions.

### Exact source repairs after a strict refusal

Both openers give strict, healing and numerical admission priority over these repairs. Default opening also runs native admission and its checked upgrades first. With work left, either opener can retry a solid from a repaired copy of its source definition. The source bytes and retained declarations stay as written. A successful strict retry can replace a sampled native solid with a checked solid. If the retry refuses, the previous body representation remains available. `BodyOutcome::source_repairs` lists the changes used by the admitted body.

- **Touching bounds.** Bounds that touch at single vertices can be joined into a loop that visits each contact twice. ISO 10303-42 allows an edge loop to visit a vertex twice and requires separate face bounds to have no shared vertex. The join preserves the direction of each edge use. The repair leaves the face as written if two bounds touch twice, the bounds form a ring, or three passes meet at one vertex. Joining bounds alone preserves geometry and yields a non-approximate `RepairedSolid`. The strict retry can also apply the [bounded incidence repair](#measured-source-incidence), which marks the result approximate.
- **Patch short of its trims.** A spline face with one four-edge bound, whose patch corners miss the face's vertices, may have its patch continued past its knot range. The end span's polynomial is taken over a longer interval by de Casteljau subdivision at a parameter past the end, in exact weighted coordinates, so the patch is unchanged on its old range. The repair finds exact rational roots of the weighted boundary equations. Both boundaries must reach a face vertex exactly at the same parameter. A side moves at most a twentieth of its original end span. A direction the file declares closed, or a weight that would not stay positive, is not continued. The continued strip is not source geometry, so the body is an approximate `RepairedSolid`.
- **Left-out faces.** A body that ends with only its retained source surfaces can be built as an open surface body of its other faces. The retry omits a face when its surface has no checked mapping (`import.geometry-mapping-required`), when its own reading refuses as unsupported, or when a strict refusal names the face. Each strict refusal of the smaller body that names another face leaves that face out too, for up to 8 builds. The result is a checked `BodyKind::Surface` body, and each left-out face is listed with the refusal that named it. Both openers try leave-out last, on bodies that still have only retained source surfaces.

- **Two-axis extension.** If neither pair of boundary curves reaches the corners, eliminate v from the weighted corner equations. Try the rational u candidates against both v ends. Keep only a rectangle matching the four original corners, under the same original-span limits.
- **Closed spline charts.** After ordinary spline admission fails, a clamped chart with matching end controls and weights can rotate at a full-multiplicity knot on a trim. This changes only the affected face's chart. Numerical admission checks the replacement; it does not reinterpret authored parameter curves.
- **Manifold part and sheets.** A face with a singly used edge cannot belong to a closed subset. Remove such faces until no more are forced out. Publish a solid only if the ordinary builder accepts the remainder and every separated face builds as a named surface. The selected document maps all those bodies to their original prototype. A surface model whose declared closed shell actually has boundary edges can instead be checked as an open sheet. It never becomes material.

See the [fixture results and census controls](../research/step-import-repairs/README.md) for the orientation controls and seam case.

### IGES source recognition

`read_iges` and `read_iges_with_decider` read IGES 5.3 manifold solid B-rep objects into the same `StepFile`, so `build_file`, its exact incidence checks, the self-intersection check and every builder refusal are shared. `import_iges_bodies` checks the saved hash, reads the file, checks self-intersection and builds, as `import_step_bodies` does for STEP, including its separately recorded bounded spline-incidence path. The recipe step `import_iges` (RECIPE.md section 4.18.2) goes through `apply_source` with `SourceFormat::Iges`, so gap proposals (`propose_source`), saved decisions, repairs, recorded face tolerances and the STEP derivative are those of a STEP import. A persisted IGES record replays through `rebuild_source` with `SourceFormat::Iges`; `rebuild` is its STEP form, so no replay guesses the format from the bytes or their name. Face keys are directory-entry sequence numbers such as `D17`; edges and vertices are named by their list and index, such as `D3:5`.

Read: 186 with no voids, 514 form 1, 510, 508, 504 and 502 form 1; surfaces 190, 192, 194, 196 and 198 in forms 0 and 1, and 128; curves 110, 100 and 126; 116 points, 123 directions and 124 transforms, chained up to eight. Loops run with the face on their left about the surface normal, so a face against its surface (shell flag 0, or a 186 flag 0) reverses them. Parameter-space curves in loops are not read; the model-space curve decides. A vertex use among a loop's edges is a degenerate edge, such as a sphere pole between two uses of its seam, and bounds nothing. A two-point degree-one 126 with equal weights is a line. A 194 at exactly 45 degrees is the exact 45-degree cone; any other angle is a degree semi-angle, built through its rims as for STEP. Lengths convert to millimetres exactly from the unit flag or name (inch, millimetre, foot, mile, metre, kilometre, mil, micron, centimetre, microinch); a model-space scale other than 1 is `UnknownUnit`.

A file with no 186 is read from its shells and trimmed surfaces. A 514 outside any solid is a surface model, closed for form 1 and open for form 2. Each 144 or 143 (with its 141 boundaries) is a face named by its own entity, such as `D15`, bounded by the model-space curves of its 142 or 141 boundaries: 110, 100, 126 and nested 102. A 144 with no outer boundary curve is bounded by the four boundary rows of its 128's whole domain. Pieces chain by exact endpoint equality in composite order, whichever way each is written; a gap is `NotSolid`, and a zero-length line is left out. Faces share an edge when their pieces are the same exact curve between the same two points. A face takes its side from the corner order of a whole rational patch or the exact signed area of a planar loop; otherwise its loops run with the face on their left about the surface normal. A bilinear patch whose net is a parallelogram with equal weights is read as its plane when the trims are not the whole patch. Faces are turned so each shared edge is used once each way. A closed group is a solid, turned outward when a scratch build proves its volume negative, and an open group is a surface model. An edge used by more than two faces is `Unsupported`. A written 126 parameter range inside its knots restricts the curve. See [the P18 evidence](../evidence/p18-iges-exchange.md).

Faces sew only within their scope: the file's top level, one group (402 forms 1, 7, 14 and 15) or one subfigure definition (308). An entry listed by a group or definition is read only through it, and a definition only through its instances (408). `read_iges` places each instance's shells and sewn bodies by the instance's exact rigid motion, its 124 matrix after its translation, and keys them with the instances they are read through, innermost first, such as `D41/D15`. `read_iges_assembly` reads the same scopes as products and occurrences: each definition is one product named by its NAME and shared by its instances, each group a product named by its NAME property, and the root an assembly named by the file's product identification holding a part of the top-level geometry. Occurrence poses are exact rational rotations and translations in millimetres. A group or definition with no shells or faces, such as one of wireframe or notes, is no product and no occurrence. A file with a 186 is one part. `read_iges_names` returns body names by body key: the NAME property (406 form 15) of the 186, 514 or first 143 or 144 of a body, or else the name of its nearest named group or definition.

`read_iges_styles` returns face colours and levels by face key: the face entity's directory colour and level, or its surface's. Standard colours 1 to 8 and 314 definitions (percent) are exact; a level is its number, the first of a 406 form 1 list. `read_step_styles` returns face colours from `STYLED_ITEM` and `OVER_RIDING_STYLED_ITEM` on faces, which must match on both sides, and layers from `PRESENTATION_LAYER_ASSIGNMENT`, keyed by face entity name.

Typed refusals: `Unsupported` names the entity and IGES type for other entities and forms, a 186 with voids, an open shell inside a 186, a transform that is not exactly orthonormal, a topology entity with a transform, and a 100 arc whose radius is not rational. A 408 whose scale is not exactly 1 or whose matrix is not exactly orthonormal is `Unsupported` naming the 408, as is a 308 with a matrix, a 402 group with a matrix and a group or instance nested deeper than eight; `read_iges_assembly` also refuses a 408 that reflects. A file with no 186, 514, 143, 144 or 408 instance of them is `Malformed`. Non-ASCII text is `Malformed` before any column is read, and every count in the file is checked against the parameters its entity holds, with checked arithmetic, before anything is allocated or indexed from it. Files from other writers often carry binary trigonometric noise: an OpenCASCADE cylinder's seam vertex at `y = -7.3e-16` is `not_solid`, and a matrix entry of `2.4e-16` is `Unsupported`. Neither is moved; curved repairs with recorded local tolerances are separate work. See [the interface note](../archive/interface-changes/2026-11-11-iges-import.md).

### IGES surfaces of revolution

A surface of revolution (type 120) turns its generatrix about its axis line, counter-clockwise about the line's direction, from its start angle to its terminate angle; its parameters are (generatrix parameter, angle). Strict reading reads one only by exact identity, for a line, circular arc or rational B-spline generatrix in one half-plane bounded by the axis. A line parallel to the axis is a cylinder and one perpendicular to it a plane; an arc centred on the axis is a sphere and any other arc a ring torus, when the radius is rational. Any other generatrix, an oblique line or an arc of irrational radius among them, is the exact rational B-spline revolution of its curve. A generatrix whose own data disagree, such as an arc whose ends are not equidistant from its centre, is refused with the disagreement measured, and so is one that leaves its half-plane.

The swept range is kept. Every trim of a face must lie inside it, decided with certified angles; a sweep whose written angle falls short of its trims is refused with the shortfall measured. A written angle never states a full turn exactly, because 2 pi is not a decimal, so a sweep is a full turn only when its angle is decidedly at least 2 pi.

A face's side comes from the surface's parameters, not from the written direction of its loops, because IGES bounds a trimmed surface by the interior of its loops in the parameter domain whichever way they run. A loop that does not go round the axis takes the sign of its parameter area. On a full turn, loops that are whole parallels cut the surface into bands along the generatrix, and the face takes every other band: the one choice that leaves no band empty and none open at a generatrix end that is not a pole. A parallel through a generatrix end is decided exactly. A loop through a pole on the seam of a full turn, a trim that is neither a parallel nor a meridian, and any choice that is not unique are refused.

### Explicit IGES repair route

Each trimmed or bounded surface is read first into a source-keyed intermediate: its support, or strict reading's refusal of it, and each boundary entity with its trim preference, its model-space and parameter-space curve entries and its model-space pieces in written order, unchained. Strict reading converts each surface as soon as it is read and refuses with the same refusal, in the same order, as before. The intermediate is also the input of `catallax_import::iges_repair`, the only route by which an IGES file is ever repaired.

`open_iges` takes the bytes, their SHA-256, a name and an `IgesRepairPolicy` (`catallax-iges-repair-policy/1`): the selected `operations`, a `source_displacement_mm` limit on any movement against the original source (above rule T3's automatic 0.01 mm it is the caller's opt-in, at most 0.1 mm), a separate `representation_error_mm` limit, `beyond_resolution` and the `approver`. `IgesRepairPolicy::strict()` selects nothing. A file that reads exactly is returned exactly under any policy. Without a selected operation the strict refusal is returned unchanged: nothing is inferred from a file's extension, an earlier refusal or STEP's automatic cap. With one, the file is read scope by scope as strict reading reads it, and each connected component of trimmed surfaces, those that share a piece exactly, is read exactly, repaired, or refused with its diagnostics. Only exhausted work, a malformed file, an invalid policy, or declared B-rep topology (type 186, which is never sewn) that does not read is an error.

The record (`IgesRepairRecord`, `catallax-iges-repair/1`) keeps the source name and hash, the policy, the exact units, the stated resolution (global parameter 19, which describes the writer and grants nothing), and each component's faces, outcome (`exact`, `repaired` or `refused`), refusal, measured trim gaps and movements. A trim gap names its face, its boundary with that boundary's curve entries and trim preference, the two pieces, both points and a certified decimal enclosure of the distance. `reopen_iges` opens a record's source again under its own policy and requires the same record. `import_iges_repaired` builds an opening with no refused component, as `import_iges_bodies` builds a strict read; bodies from repaired components carry `import.iges-repair` marks holding their movement records, so no answer presents them as the exact source.

The `reconcile_constraints` operation repairs a surface of revolution whose own data disagree or whose sweep falls short of its face's trims. An arc whose ends are not equidistant from its centre gets the centre that keeps both ends: on the axis when the written centre is on it, so a sphere stays a sphere, else the point of the ends' bisector nearest the written centre. Moving an end instead is a candidate only when it stays rational. The smallest movement wins, and two candidates further apart than the caller's limit are refused as ambiguous. A sweep short of its trims is extended to them, rounded up so the extended sweep holds them decidedly, and to a full turn when a trim is a whole parallel. Each change is bounded against the written source: the arc's distance from the written circle through either end, and a sweep's extension as the surface's reach from its axis times the added angle.

The `close_trim_gaps` operation closes gaps between trim pieces on their written curves. Gap points that touch, with every piece end at them in the component, form a cluster, and all its ends must move to one point. The candidates are the cluster's own points and the meeting points of its line pieces. A candidate is feasible when every end is already there or lies on a line through it, so the line is extended or trimmed along itself and keeps its direction; no other curve moves. Exactly one candidate must be feasible: none means no construction on the written curves closes the gap, and two are a choice the file does not make. Every use of a shared piece moves with it. Each moved piece is recorded as an edge movement of its largest end displacement, and each moved point as a vertex movement. In case 3845 the short segment's two uses each extend 0.01 mm along their line to the corner where the box's other pieces meet. Rule T4 stores 0.011 mm, which is within the 0.02 mm vertex cap but over the automatic 0.01 mm edge cap, so the caller must opt in to at least 0.011 mm and allow movement beyond the file's 1e-6 mm resolution.

Every movement is then held to the policy. Movements of one entity add up, so the total is bounded against the original source. The total must be within `source_displacement_mm`, and rule T4's stored value, 1.1 times it, within rule T3's cap for its class: 0.01 mm for an edge or face and 0.02 mm for a vertex, or the caller's opt-in above 0.01 mm. A movement beyond the file's stated resolution, or any movement in a file that states none, needs `beyond_resolution`. Rule T5 must hold for every moved face, piece and vertex: each trim piece that shares no point with it is proved, by boxes, further away than twice its stored movement. So a short feature beside a closed gap refuses the repair rather than being merged into it. The repaired component must then read strictly, pass the self-intersection check, and build in a scratch model with a positive volume for each solid. Any failure refuses the whole component, which keeps strict reading's refusal and the reason the repair failed, and nothing of it is committed.

Every caller reaches the route through the same policy. `apply_iges_repair` returns an `Imported` as `apply_source` does: bodies keyed by their source names, and a `RepairRecord` of format `catallax-iges-repair/1` whose `iges_repair` holds the IGES record. `rebuild_source` replays such a record from the source alone, by reopening it under the record's own policy and requiring the same record, so movements are measured afresh against the original source and never compounded. A recipe's `import_iges` step saves the policy as `repair` (RECIPE.md section 4.18.2), and the evaluator, the field compiler and the verification interface all run it through `apply_iges_repair`. A repaired body is built exactly by the strict builder; no recorded tolerance is admitted for it.

A repaired body is exact but marked. The STEP writer writes it like any body; the file cannot hold the marks, so the record beside the recipe keeps them. The IGES writer refuses it with `UncertifiedModel`, as it refuses every marked body, rather than write a derived part as if it were exact source. OpenCASCADE 8.0.1.1 reads the STEP exports of both repaired P18 cases as valid closed solids, of volume 6000 and 6733.852203712 mm^3, without healing. Catallax's own STEP reader rereads the box; the dome's sphere face is split at its seam on export, and the strict reader does not yet decide that the two halves do not overlap, as for an exact hemisphere with no repair.

### Binary-noise cleanup

Files written from binary floating point put a seam vertex at `y = -7.3e-16` or a rotation entry at `2.4e-16` where the writer meant zero, so their exact reading refuses: a vertex off its curve (`not_solid`), a flat off its own vertices (`planar_repair_not_verified`), a rotation that is not exactly orthonormal (`Unsupported`), or a self-intersection. Where a solid has no gap to close, its edges are checked against their faces before any face pair is proved, so a rounded file reaches the cleanup before near-tangent pairs can spend the work allowance. `apply_source` (and so `apply`, `rebuild_source` and the recipe import steps) then tries a cleaned reading of the same bytes. Every decimal written with at least ten significant digits is replaced by the simplest rational within a relative `1e-12` of it when that rational's denominator is at most 10,000; shorter decimals are taken as written, and values that are not near a simple rational, such as `0.7071067811865476`, are unchanged. The cleaned file must then pass every exact check of an ordinary import: incidence, self-intersection, gap policy and the scratch rebuild.

The movement is proven for the whole file. A changed length moves a face by at most its change; a changed ratio turns a direction whose squared norm is at least a quarter of the file's shortest by at most eight times the change over that quarter, across at most four times the largest magnitude read. The sum must be at most the 0.01 mm automatic cap and a tenth of the file's conservative feature size (the shortest edge chord or radius). Files with spline data are not cleaned. Every face is then listed in `face_tolerances` with that outward-rounded upper bound, a lower bound of zero and the automatic approval, and the cleaned file is the derivative, which `rebuild_source` reproduces. Otherwise the exact refusal stands. The exact reading always comes first, so a file that imports exactly is never cleaned.

A cleanup that follows a refused planar repair is taken only when the cleaned file needs no planar repair of its own.

### Refit through written vertices

Some rounded files hold no simple number to clean back to, such as a hex standoff whose corners are irrational. When the exact reading and the cleanup both refuse, `apply_source` refits a STEP file's solids of planes, cylinders, cones, spheres and tori with straight, circular, elliptical and hyperbolic edges. A first attempt keeps every written vertex, and a second lets go of those that no refitted flat or cylinder can hold. Each flat that misses its vertices goes through them. Each cylinder that misses its vertices keeps its direction, or takes that of its own straight edges and rims, and moves its axis and squared radius until all of them lie on it. The lines and circles between them are rebuilt. A cone, sphere or torus never moves.

Closeness admits nothing. Each rebuilt edge is proved on both its ends and on every face that uses it in rational arithmetic, and the solid then passes the ordinary face-pair and topology checks. The movement of each whole face is bounded from its carrier's and its boundary's movement. It must stay within the smallest length uncertainty the file states (`UNCERTAINTY_MEASURE_WITH_UNIT`), 1 nm, and a tenth of the solid's shortest edge chord or radius. A file that states no length uncertainty is not refitted. The written file is tried first, then the cleaned one, whose own movement counts towards the same limit.

Each face that moved is listed in `face_tolerances` with its bound and that limit. There is no derivative unless the file was also cleaned: a refitted cylinder's radius may be the root of a rational, which a STEP decimal cannot hold, so `rebuild_source` repeats the refit from the source. Source comparison treats a refitted solid as unverified geometry. `propose` still reports the planar refusal for such a file. The [evidence](../evidence/public-part-rounding.md) lists the files this opens.

## Manufacturing information

`read_step_pmi(bytes)` returns a `StepPmi`. Its `pmi` field holds the items,
part notes and saved views. Faces use the same `ADVANCED_FACE` entity keys as
geometry import of the same bytes, such as `#17`. The reader converts recognised
length units exactly. The supported encodings are listed in the
[STEP writer contract](07-step-export.md#manufacturing-information).

A multi-part file gets one combined report. The reader validates PMI within
each owning part, then assigns unique item names across the report before
resolving saved-view membership.

A dimension's nominal is the value the file states, in millimetres or degrees.
To compare it with geometry, measure the imported body with
`catallax_step::pmi::nominals`.

A dimension with the `theoretical` note reads as basic (`Limits::Basic`). A
diameter on a feature that carries the attribute `hole depth` with the value
`through` reads with `Size::through` set.

`StepPmi::skipped` gives the entity, type and reason for each unsupported or
malformed item the reader detects. Examples include an angular size, a
dimension along a path, a reference dimension, a common datum, or a control
with an unsupported modifier or a non-face attachment. The reader also skips
semantic text with an unknown variable name or an attachment to the whole part
or a PMI item. A datum needs a `DATUM_FEATURE` naming its faces. If a defining
target is invalid, the reader skips that datum and controls that depend on it.
A composite requires an unambiguous ASME Y14.5-2018 declaration on its part.
If the frame is refused, its lower segment is skipped with the upper.
A datum skipped because its faces already carry a datum does not reserve
its letter. A later datum on a different feature can define that letter.
The standalone reader refuses only unreadable Part 21 input.

`Pmi::views` contains one view per supported `CAMERA_MODEL_D3` in a draughting
model. Each view lists its camera and the resolved items its callouts present.
Membership lists each item once, even when multiple associations resolve to it.
Associations can name the callout or one of its occurrences. A callout can
present several items, including a datum through its datum feature and a
composite through either segment. `StepPmi::graphics` keeps callouts with no
semantic match or with unread semantic associations. These records include
polylines and annotation planes in part millimetres, any resolved face
attachments, recorded equivalent Unicode text and view names. A geometry-only
association attaches a callout to its faces without adding a semantic item.
Membership uses each view's own plane and length units. If a view supplies
local planes for a callout and none can be read, the view omits the callout
even when the model lists it directly. Other views can still show it.

The reader supports plain `DRAUGHTING_MODEL` and `DRAUGHTING_CALLOUT` records,
with plain `ANNOTATION_CURVE_OCCURRENCE` records pointing to a
`GEOMETRIC_CURVE_SET` of polylines. An `ANNOTATION_PLANE` uses a `PLANE`
carrier. A view can omit its geometry map or list one identity map of an
`ADVANCED_BREP_SHAPE_REPRESENTATION` with matching length units. The reader
diagnoses unsupported carriers, clipped cameras, and off-centre or rotated
windows.

The first accepted camera with a given name keeps it. A blank camera name
uses the draughting model's name, then `View #n` with the camera's entity
number if the model name is also blank. Repeats take the lowest free suffix
` (n)` starting at 2. Authored camera names take precedence over fallback
names and suffixes.

PMI text and assembly product and occurrence names support Part 21's
`\PA\` through `\PI\` code-page directives for ISO 8859-1 through 8859-9.

A face usage must name its own aspect, through a representation of the
aspect's part, and faces that representation holds; members of a pattern
belong to the same part. Datum carriers follow the AP242 rules: a `DATUM`
has an empty name and is not product definitional, a `DATUM_FEATURE`, a
placed target and its face feature are, and a datum reference compartment
has an empty name, no description and no identifier and is not.

`read_step_assembly` groups semantic items by the one part their links reach and
checks their attachments on that part. Assembly geometry discovery skips
shape definitions for properties such as datum target parameters. Each
part's `skipped` list reports items with zero or multiple leaf owners, since
an assembly has no PMI list of its own. The lists also report omitted saved
views and graphics. Use `read_step_pmi` for the file's presentation.

`cargo run -p catallax-import --example step_pmi -- part.step` prints the items,
views, retained graphical callouts and diagnostics. Its summary counts each
position frame as one tolerance.

## Editing manufacturing information in place

`patch_step_pmi(bytes, Option<&PmiEdit>)` copies the input byte for byte when the
edit is `None`. The supported edit, `PmiEdit::ToleranceValue`, changes the
magnitude of an `ItemKind::Tolerance` to a positive value in millimetres. Look
up the item name in the owning part's `StepPmi::sources` and pass that source
entity as the edit's selector.

An edit requires UTF-8 Part 21 text with one `DATA` section and an unshared,
plain `LENGTH_MEASURE_WITH_UNIT`. The new magnitude must have an exact decimal
in the original unit. The patch replaces the magnitude reference, removes the
old measure and gives the new measure a fresh entity number. It copies the
remaining bytes, including unrelated assembly, colour, annotation and opaque
records.

The patch checks dependencies of the tolerance and its attachments, including
representations explicitly linked to an attached property and their nested
members. A control reached only through a shared datum reference stays
outside the edit's scope. The patch refuses with `step.pmi-patch` if a reached
record may retain the old value or cannot be checked. Examples include graphics,
undecodable text, unclassified representation-item values and unsupported
representation or relationship types. The refusal identifies the dependent
record.

Dependent text and length measures are compared by absolute magnitude within
the file's length precision. The patch tries each supported reading of an
ambiguous number. When it recognises the written unit, it tries the matching
scales, including conversions declared in the file. With no readable unit it
tries the original tolerance unit, STEP SI metre scales, inches, feet, mils,
microinches and declared conversion-based length units. Literal `#id`
references are exempt.

Read-back must match the requested edit and preserve the other PMI on the
edited part. The standalone reader must also return the same saved views,
graphical callouts and diagnostics.

## Immutable source

The file bytes are stored unchanged and addressed by `sha256`. The recipe step keeps `file` and `decisions`. A repaired derivative is a separate artifact derived from (source hash, approved change record); it is never written back over the source and can be rebuilt from the two inputs. A hash mismatch is a recipe error, not geometry.

## Repair policy

Measurement comes first. A gap is a pair of boundary features (edge/edge or vertex/vertex) that the file declares as distinct but that are within distance `d` of each other. Distance is computed exactly or with a certified enclosure; a bound that cannot decide against a threshold counts as uncertain.

| Case | Action |
|---|---|
| `d <= 0.01 mm`, both features on one shell, closing joins two faces of that shell, and the move is below one tenth of the nearest-feature size | Repair automatically, record it |
| Features on different shells or bodies, any `d` | Never merge. Bodies stay separate, even at 0.005 mm |
| The gap is an opening (a boundary loop of a face with no neighbouring face, an open shell, a hole) | Never close automatically, even at 0.005 mm. Ask |
| `d > 0.01 mm`, or `d` or the nearest-feature size is uncertain, or identity or opening intent cannot be established | Ask. Proximity and any AI suggestion are not permission |
| Declined | The source bytes are never modified and no derivative is made. The decision is saved as `decline` so the question is not re-asked for the same bytes. The solid that has the declined gap stays open and is not built; it is reported in `left_open`, and the application must tell the user so. This is a documented limit, not a returned original body |

An approved out-of-policy proposal is still validated deterministically after the move: closed, non-self-intersecting, oriented, connected, and the measured maximum movement must not exceed the approved tolerance. Failed validation rejects the repair and leaves the original.

## Change record (`catallax-import-repair/2`)

The recipe `decisions` saves answers under the proposal's exact `question`, `repair:<sha256-prefix>:g<gap-index>`. The JSON change record is kept beside the recipe so reopening restores it.

```
{
  "format": "catallax-import-repair/2",
  "source": {"name": "...", "sha256": "..."},
  "derivative": {"sha256": "..."},
  "changes": [{
    "id": "g0",
    "entities": ["#12", "#40"],
    "kind": "seam_close",
    "bounds_before": [[x0,y0,z0],[x1,y1,z1]],
    "bounds_after":  [[x0,y0,z0],[x1,y1,z1]],
    "max_movement_mm": "0.004",
    "tolerance_mm": "0.01",
    "reason": "boundary gap below automatic cap",
    "approval": "automatic" | "user" | "declined"
  }],
  "face_tolerances": [{
    "solid": "#178",
    "face": "#40",
    "deviation_lower_mm": "0.004",
    "deviation_upper_mm": "0.004",
    "approved_tolerance_mm": "0.01",
    "feature_size_squared_mm2": "100"
  }]
}
```

Distance numbers are decimal strings; `feature_size_squared_mm2` is an exact rational string in square millimetres. `max_movement_mm` measures repaired vertex displacement, not whole-face deviation. A `user` approval records the approver identity the app supplies and the approved tolerance. `face_tolerances` lists only nonzero changed-face deviations and rim-built cones; it is empty for clean imports without such cones and for declined solids. Rebuild verifies every bound and the derivative hash. Old `/1` records are not accepted as `/2` evidence: reapply the saved source and decisions, then persist the newly verified record.

## Acceptance tests (public synthetic fixtures)

1. A box whose two faces miss by 0.004 mm at one seam repairs; movement at most 0.004 mm; record written.
2. Two boxes 0.005 mm apart import as two bodies; no record of merging.
3. A box with a 0.005 mm slot through one wall stays open; the question is asked.
4. A 0.02 mm gap and an undecidable gap each ask; decline returns bytes-identical original geometry and no derivative.
5. Approve an over-cap gap: record survives save and reopen, and rebuild from (source, record) reproduces the derivative hash.
6. Unsupported entity: refusal names the entity; nothing is partially imported.
7. Controls: 1 and 2 and 4 workers, cold and warm cache, a scaled and transformed copy, and exact ties at 0.01 mm (accepted) and just above it (asked). Existing 1 nm, 100 nm, 1 micrometre and tenth-of-nearest-feature limits stay unchanged.

Tier when built: FULL SIX for interpretation and numerics; dialog-only changes SINGLEPAIR.

## File ownership needed

`catallax-recipe` (consumer of `ImportStep`), `catallax-topology` (shell construction), `catallax-app` adapter entry points (L03), cache mechanics (L04), and a new `catallax-step` reader module. SolidDraft: import/repair dialog, change-record viewer, decline path.

## Implemented repair scope

`propose` and `apply` in `catallax-import` repair straight planar incidence as described above and measure straight seams between planar faces as follows.

- A gap is a set of straight boundary edges used once with no opposite use, paired within a search radius (default 1 mm) by opposite travel and endpoint distance. Pairs sharing a point form one gap. Distances are exact squared rational distances; the shown bounds enclose their square roots at 1e-12 mm.
- A gap is an opening, always asked and never closed, when any of its boundary edges has no partner within the radius, or when a pair's faces are exactly anti-parallel (closing would fold them onto each other). A thin plate with one edge face missing is such an opening. Accepting an opening proposal is refused; only a decline is accepted.
- Automatic closure needs a seam, a distance of at most 0.01 mm inclusive and a squared distance times 100 not above the conservative squared feature size of the faces involved. Feature size includes straight-edge lengths and nonincident vertex distances to supporting edge lines of proven convex polygons. Missing feature evidence asks. Final whole-face bounds must also meet the feature limit, even with user approval.
- The repair moves whole vertices of one side onto their partners and refits each planar face through its moved vertices, which must stay exactly coplanar. Both sides are tried. The side that changes fewer surfaces wins, then the smaller movement. So a seam closes by extending faces along their own surfaces where possible. If neither side works, `validation_failed` and nothing is built.
- The repaired solid is rebuilt in a scratch model, checked for closed, sound topology and positive volume before it is built for the caller. Self-intersection is tested exactly (see below) on the exact-incidence source or the certified incidence candidate and again on every repaired solid.
- Recorded body bounds cover the solid's vertices; they ignore curved bulge. Movement is the largest vertex displacement, rounded up at 1e-12 mm. Separate source-relative whole-face distance records use the convex-cover proof above and the same outward rounding.
- Curved gaps are out of scope for the first path. A gap that involves a curved edge or face is refused with `not_solid` or `validation_failed`, never guessed at. The message names the faces and edges involved, and the gap id once one is assigned. This is a documented limit.
- A decline leaves that solid open and unbuilt: it is reported in `left_open` and not built, the source bytes are never modified, and the application must say plainly that the solid was left open. This is a documented limit.
- A solid with no gap or incidence repair is built as written. Separate solids are never joined, so bodies 0.005 mm apart produce no proposal.

### Self-intersection

`check_self_intersection` and the build entries compare every pair of faces of one solid and refuse with `self_intersecting`, naming the solid and the first pair of faces, or with `self_intersection_not_verified` when a pair cannot be decided. A pass means every pair was decided. Separate solids are never compared with each other.

The rule is the same for every kind of face. Two faces intersect when their carrier surfaces meet in a curve and a positive-length piece of it lies in both closed faces and in the interior of at least one; or when the carriers coincide, the faces look the same way and their interiors overlap. Contact along a shared edge, at a single point (including a sphere tangent to a face) and back-to-back coincident faces facing opposite ways are allowed. A cylinder wall that meets its own cap along their common circle passes. A boss whose ring is a hole boundary of the face it stands on passes. A boss standing on a whole face with no hole for it is refused, because its ring lies in that face's interior.

Planar faces with straight edges are compared exactly in rational arithmetic. Every other pair (cylinder, 45 degree cone, sphere, torus and any face with a circular or elliptical edge) goes to the certified intersection engine, after pairs whose proven boxes are strictly apart are set aside and after the outline test below. The engine returns the curves where the carriers meet. Each curve is cut where it meets the edges of either face, one exact point inside every piece is found, and its membership in both faces and on their boundaries is decided with exact or certified answers. No floating-point value decides any step. An engine answer that is not exact is treated as undecided.

Two faces of an extruded part meet in a flat question. A wall is a plane, cylinder or extruded spline ruled along an axis, and seen along the axis it covers a piece of a flat curve over a range of heights. A cap is a planar face square to the axis. Such a pair is clear when the heights do not overlap, or when the flat curves have no common point but one where the edges standing on it belong to both faces. The curves are kept apart by exact convex hulls of pieces of lines, circles, ellipses and Bezier spans, split at rational points until a line separates each two. A corner that no rational number holds is kept in a small rational square and known by an exact comparison. The test only ever proves a pair clear. A pair that crosses, touches between corners or is not of this kind goes to the engine. The numerical admission does not use the test, since it proves as many pairs as a fixed allowance reaches and a cheaper proof would change its answers. [`prism`](../../crates/catallax-import/src/prism.rs) holds the test and its argument.

Not verified, with the pair and the reason named, and never a pass: a face with no boundary on a plane, cylinder or cone; coincident carriers facing the same way where a region is bounded by curved edges; a boundary edge that lies in both carriers and meets the meeting curve without matching it; any pair the engine refuses or cannot make exact; and a solid whose faces cannot be set up for the engine. An intersection found for any pair wins over an undecided pair. A solid with an undecided pair is refused, so it cannot be imported until the pair is decidable.

Not fixtured: a repair that itself creates an intersection. The repaired path shares the checker, and no fixture forces such a repair.

## Selecting one source solid

`ImportStep` and `ImportIges` accept an optional `source_solid` string. Call
`catallax_import::SourceFormat::solid_entities(bytes)` to list the keys and use
its returned length as the solid count. STEP keys are solid entity references
such as `#150`; IGES keys are solid directory references such as `D301`.
Store a key with the original file's SHA-256. It identifies that source entity,
including when several solids share faces. It is neither a face-set fingerprint
nor an ordinal, and is not an identity across changed source bytes.

```json
{
  "id": "body_one",
  "op": "import_step",
  "file": {"name": "reviewed.step", "sha256": "<original source SHA-256>"},
  "source_solid": "#150",
  "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}
}
```

The evaluator runs the existing source import and repair decisions, then selects
that entity before collecting solids, placing the result and creating its
checkpoint. `Built::import_solids(step)` contains only the selected entity and
its placed lumps. Face origins keep their original source keys. Repair evidence
still covers the original file, including decisions about its other solids.
An unrelated declined solid does not prevent selection of a closed solid, but
missing required repair decisions and invalid source geometry still refuse
through the shared importer. Selecting a declined solid returns
`import.left-open`; an unknown key returns `import.source-solid`.

Applications can build one recipe and `EvaluationCheckpoint` per listed key
using the same original bytes, hash and reviewed decisions. Pass each checkpoint
to `evaluate_incremental_with_files` when adding downstream features. Changing
the selector invalidates prefix reuse. Omitting the selector retains the existing
whole-file behavior and omits the field from serialized recipe bytes. Rust callers
constructing either operation directly must supply `source_solid: None` to retain
that behavior.

`import_edit::replace_step` refuses a hash-changing replacement of a selected
import with `import.replace-source-solid`. Its replacement proposal has no
explicit new solid selector, so carrying an old entity key into different bytes
could select another solid. Rebuilding with the same source hash remains allowed.
