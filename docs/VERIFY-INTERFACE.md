# Deterministic verification exchange

`catallax-verify` is an opt-in command. `exact-brep` and `catallax` retain every behavior in [JUDGE-INTERFACE.md](JUDGE-INTERFACE.md), including their wall-clock deadlines. This contract does not replace that exchange.

## Commands and framing

The [13 November bounded-answer contract](archive/interface-changes/2026-11-13-bounded-answers.md) adds the public `verification::operation_result_summary` serializer and advertises `catallax-operation-result/1` in `about`. Its `proof` is `proven`, `bounded` or `refused`. Bounded records include the named rule, preset level and measured bound against the kept definition, with exact rational strings and explicit units and scope. `Status::Bounded` and optional `bounded` records in geometric manifests and STEP summaries preserve this distinction. Existing adapters do not produce bounded results yet. Their existing manifest and artifact bytes are unchanged; no request can select a rule or override a level.

Recipe and question STEP exports of partial oblique cylindrical fillet ends carry `step.approximate-pipe-end` when their end parameter maps are qualified numerically.
These manifests set `exact: false` and `step.approximate: true`; `step.deviation_scope: "certified-components-only"` restricts `max_deviation` to the bounded fitting and rounding components.
They carry no complete-body bound or `bounded` evidence record.
The STEP header marks the parameter maps approximate and omits the global uncertainty entity.
The recipe verification adapter also records the requested distance tolerance in `step.requested_tolerance_mm`.

Build with `cargo build --release -p catallax-cli --bins`. `catallax-verify about` prints protocol versions, sources, kernel identity and the default work allowance. `catallax-verify stream` reads one UTF-8 JSON object per line on stdin and flushes one response per line on stdout. EOF shuts down the process. Each line is a complete independent request. Diagnostics go to stderr. A worker processes requests in order; independent workers may process different requests concurrently.

```json
{"format":"catallax-request/1","source":"question","problem":{"format":"exact-brep-question/2","id":"box","operands":{"a":{"shape":"block","size":["1","2","3"]}},"steps":[],"result":"a"},"out":"/tmp/box-proof","max_work":100000000}
```

All fields except `max_work` are required. Unknown envelope fields are invalid. `out` names an owned artifact directory; the command replaces `manifest.json`, `operations.json`, `question.json`, `answer.step`, `answer.igs`, `display.obj` and `print.stl` there. A refusal removes stale geometry artifacts. Never assign the same output directory to concurrent requests. `max_work` is an unsigned 64-bit integer; zero is valid and refuses on the first work checkpoint. The default is 100,000,000.

Sources:

| Source | Problem format | Result |
| --- | --- | --- |
| `question` | `exact-brep-question/2`, `exact-brep-question/3` | Full geometric manifest and optional STEP. Parse all legacy fields, but ignore `limits.deadline_ms` during evaluation. Version 3 holds the STEP file to the seam contract, as `catallax-step/1` does. |
| `recipe` | `catallax-recipe/3` through `catallax-recipe/6` | Build through `catallax-features`, summarize topology and export STEP with default export options. See [Numerical STEP output](#numerical-step-output) for numerical routes. Recipe properties are not measured by this adapter. A result with fitted rolling-envelope faces instead answers with the certified manifest/4 record described under [Certified recipe bodies](#certified-recipe-bodies-opt-in), because manifest/3 promises exact geometry. |
| `recipe` | `catallax-step/1` | The recipe source's ordinary evaluation of the wrapped problem, with its STEP file held to the seam contract. See [Seamed STEP output](#seamed-step-output). |
| `recipe` | `catallax-general-sweep/1`, `catallax-numerical-recipe/1` | Approximate STEP from a sweep definition or a saved numerical recipe. See [Numerical STEP output](#numerical-step-output). |
| `recipe` | `catallax-numerical-step/1` | Explicit positive `tolerance_mm`, numerical admission and approximate STEP, with the source's checks and the tolerance the file records. See [Numerical STEP output](#numerical-step-output). |
| `recipe` | `catallax-stand-in/1` | Explicit field-moment measurement and an opt-in massless surface envelope plus unit-density STEP solids. This does not convert the field boundary to B-rep. |
| `compare` | `catallax-recipe/3` through `catallax-recipe/6` | Run `catallax-compare` with its default options. Report sampled `agree`, `disagree` or `unresolved`, findings and unsupported operations. No STEP output. |
| `compare` | `catallax-fitted-compare/1` | Compare the fitted sweep and its certified display against the authored motion. See [Fitted sweep comparison](#fitted-sweep-comparison). |
| `field` | `catallax-recipe/3` through `catallax-recipe/6` | Independently compile the field plan and build its native bounded display mesh in `display.obj`. Report candidate source-face count, proven emptiness and `face_measurements.display`. No B-rep builder, STEP or volume measurement. Unsupported operations and geometry retain their specific refusal codes, with no display fallback. |
| `print` | `catallax-print/1`, or an unwrapped recipe using default print options | Qualify a B-rep tessellation for ordinary parts or a field mesh for native-field definitions. Write binary `print.stl` and matching `display.obj`, with a two-sided file-to-definition bound and file-bound metadata. No STEP output or silent route fallback. |
| `iges` | `catallax-iges/1` | Build the recipe through `catallax-features` only, then write `answer.igs` with the existing IGES writer. Report the writer's actual bounds, units, topology counts and artifact identity as `iges`. No STEP, display, mass or property request. |
| `name-edit` | `catallax-name-edit/1` | Rebuild `recipe` and `edited_recipe`, resolve every original result-face origin and physical-edge name, and check the independently compiled field registries. Report `name_edit`; no STEP or display. |
| `recipe`, `field`, `compare` | `catallax-import-recipe/1` | A recipe plus immutable embedded STEP text. Source admission is shared. Field queries and display retain independent finite analytic definitions. Requested comparison also checks containment samples and volume enclosures. |

A new source implements one evaluation adapter returning a manifest. External corpus adapters export Python `load(Path)` and yield `{"source":...,"problem":...}` records. These adapters are trusted executable code selected explicitly with `--adapter`. Data files cannot select executable adapters.

`catallax-import-recipe/1` contains exactly `format`, `recipe` and `files`. `files` maps SHA-256 strings to complete UTF-8 STEP or ASCII IGES text, for `import_step` and `import_iges` steps. Every supplied hash is checked against the decoded bytes. The recipe retains its ordinary `import_step` file references, poses and saved repair decisions, and an `import_iges` step's explicit repair policy. File names are labels, never paths opened by this adapter. The field currently admits polygonal planar parts, one cylindrical or conical wall capped by perpendicular circular disks, a pointed cone with one disk, and a complete sphere or torus. Cones at any semi-angle use the shared importer's rim-built cone. Unsupported finite trims, including trimmed spheres and tori, return `field.import-domain`; spline faces return `field.import-spline` with M10, and unsupported source families return `field.import-unsupported`.

For these wrappers, the comparison manifest adds `comparison.import_agreement`. It records 125 exact containment samples, `brep_volume_mm3` and `field_volume_mm3` with rational `lower` and `upper`, and `volume_difference_upper_mm3`, `volume_difference_allowed_mm3` and `volume_agrees`. The default volume difference bound uses relative `1e-12` or absolute `1e-30` cubic millimetres, whichever is larger at the certified volume magnitude. Both complete enclosures must fit that difference bound. Refused or unresolved checks cannot produce agreement. This sampled comparison is not a global containment certificate. Portable replay retains the embedded source and original work allowance. See [the field import contract](archive/interface-changes/2026-11-11-field-step-import-subset.md).

### Fitted sweep comparison

`catallax-fitted-compare/1` contains exactly `format`, an ordinary
`recipe`, and a positive exact `tolerance_mm` string for the B-rep fit.
The recipe result is a single sweep with sketch and path inputs. The
verification command uses the existing 0.01 mm comparison accuracy and
0.005 mm display chord tolerance. It shares the request work allowance
across fitting, admission, independent source evaluation, meshing and
comparison. The driver accepts fitted wrappers with `auto` or `compare`.

An answered `catallax-manifest/3` has `exact: false` and a
`comparison` object with `proof: "fitted-sweep-distance"` and
`verdict: "agree"`. It records the number of covered faces and display
vertices, the modelling tolerance and comparison accuracy, and three
rational bounds in millimetres. `source_upper_mm` is the maximum whole-face
bound between the authored and fitted surfaces in either direction.
`display_upper_mm` is the largest fitted surface-to-mesh bound.
`composed_upper_mm` is the maximum per-face sum of those two errors.
A refusal carries the kernel code, and the operation log records the
work and any completed stages. The command writes the manifest, operation
log and replayable question. See the [coverage and proof
notes](archive/interface-changes/2026-11-22-fitted-sweep-comparison.md).

### Field printing

#### Current exchange

`catallax-print/1` contains `format`, a complete `recipe`, and a positive exact `tolerance` string in millimetres. Optional `max_cells` and `max_vertices` default to 2,000,000 and 1,000,000. An unwrapped recipe sent to `print` uses 0.01 mm accuracy and those same caps. Optional `route` is `brep` or `field`. Without it, ordinary recipes use B-rep; result dependencies containing lattice, gyroid, smooth-blend or mesh-import definitions select field before construction. There is no retry through another representation. The wrapper sent to `source: field` forces native-field printing and rejects an explicit B-rep route. Optional `certified: true` consumes `evaluate_certified` model evidence on the B-rep route.

The manifest's `printing` object records the selected route, requested accuracy, configured caps and applicability, units, coordinate encoding, actual counts, achieved `deviation_bound_mm` and separate completeness, topology and orientation statuses. B-rep printing reports zero cells and `cell_cap_applicable: false`; the vertex cap still applies. Refusals retain settings but no achieved bound or usable partial file. Successful artifacts are approximations, so `exact` is false. `files` binds both artifacts to their SHA-256 and byte lengths. `face_measurements.display` describes the same encoded qualified mesh.

B-rep printing tessellates proven faces and finite trims with shared edge vertices. It composes the complete model bound, tessellation error and binary32 rounding. Encoded edges must pair oppositely and every vertex link must be one cycle. Exact whole-motion separation certificates prevent self-intersections and sheet mergers during file rounding. Outer and cavity orientations retain the producer's material sense. A preview or display mesh alone is not print evidence. See the [interface fragment](archive/interface-changes/2026-10-26-certified-brep-print.md) for the proof and versioned 80-byte STL header, exact accuracy encoding, conservative bound arithmetic and consumer requirements. The matching OBJ embeds full metadata in its leading comment.

On the field route, `cells` counts all visited octree cells across refinement attempts. The mesher still uses a uniform finest boundary cell size `h`, a certified `4h` bound and exactly representable binary32 vertices, except for a gyroid at one hundredth of its period or finer and for a lattice or gyroid graded along one part axis. Those use the adaptive candidate mesh and independent two-sided certificate of [FIELD.md](FIELD.md#terminal-lattice-output), with every candidate, failed and certificate cell counted. Adaptive field cells and actionable trade-off estimates remain separate implementation lanes. Native-field qualification is not satisfied by a B-rep print.

Unsupported definitions, unresolved membership, work exhaustion, incomplete coverage and unproven file topology or encoding refuse explicitly. No partial STL is published. Print settings do not enlarge modelling tolerances or work allowances. The driver retains the existing field timing target for print requests and compares STL bytes, manifests and OBJ.

`parts --print-tolerance 0.5` adds a separate `print` request and response to every target row, keeping that explicit output tolerance in the report. Without the option, the existing three-adapter scoreboard is unchanged. The allowance is shared only within each request and remains the caller's supplied `max_work`.

#### Remaining approved print work

The [print policy](ARCHITECTURE.md#preview-display-and-exports) also requires adaptive field cells and trade-off reporting. The table below retains the complete decision, including the B-rep qualification and metadata now implemented above. Its estimates and adaptive-cell requirements are not claims of current support.

| Required contract | Meaning |
| --- | --- |
| Route and scope | Ordinary parts print from tessellated proven B-rep faces and finite trims; field parts use adaptive certified cells. Report the route explicitly, never silently fall back between them. A native-field qualification case still requires field output. |
| Output controls | Default accuracy remains 0.01 mm, cell cap 2,000,000 and vertex cap 1,000,000. Resolve defaults before the request and report all effective controls on success and refusal. The cell cap counts all visited refinement cells across attempts; mark it not applicable on a B-rep route without cells. Keep work allowances separate and unchanged. |
| B-rep proof | Prove complete two-sided file-to-definition coverage and composition of model, tessellation and file-coordinate rounding error. Validate oppositely paired edges, connected cyclic manifold vertex links and material/cavity orientation in the emitted coordinates. A certified binary64 display mesh does not automatically certify binary32 STL. |
| Field proof | Retain certified error for each accepted cell size, complete boundary coverage and conforming coarse/fine transitions. Reusing the present `4h` bound cannot justify a larger cell that exceeds the chosen accuracy; a tighter local certificate is required. Preserve components and cavities, including between initial samples. |
| Result record | Separate requested accuracy, achieved certified bound or diagnostic/unfinished status, completeness, topology and orientation status. Record route, units, coordinate encoding and rounding bound, preservation policy, effective caps, applicability and actual cells/vertices/facets. A coarser choice is certified at its chosen accuracy, never relabelled 0.01 mm. |
| Capacity refusal | Name the limiting stage and cap; retain actual counts and deterministic work. Report estimated total cells/triangles, peak bytes and elapsed-time ranges at the requested accuracy, a coarser candidate estimated to fit, and the higher-cap cost of retaining accuracy where supported. Identify other vertex/work blockers. If no fitting candidate or credible estimate is established, explain why. |
| Estimate provenance | Label estimates separately from actual counts, lower bounds and certificates. Use bounded coarse traversal with unresolved regions and refinement overhead for cell demand, live data-structure counts for peak memory, and named implementation/machine throughput calibration for time. State uncertainty or `unavailable`; neither estimates nor wall time decide geometric success. Estimation stays within the existing request allowance. |
| User choice and publication | A suggested accuracy or cap requires an explicit new request, never a silent retry. Preserve the initial request and the replacement choice. Publish only after complete file proof; a refusal leaves no usable partial or stale print artifact. No minimum-component filter or deletion-based simplification. |
| File metadata | Embed chosen accuracy and cell cap in 3MF metadata, OBJ comments or a versioned binary-STL 80-byte header with units. Retain the full record in a manifest bound to the file bytes. STL standardizes neither units nor accuracy, so document the header and manifest consumer contract. If chosen values cannot fit losslessly, offer another format or refuse that encoding, not truncate or omit them. |

The B-rep and file metadata field names and bytes are specified by the [implementation fragment](archive/interface-changes/2026-10-26-certified-brep-print.md). Requested `tolerance_mm` and achieved `deviation_bound_mm` remain distinct. The 1 nm modelling tolerance, approximation target and geometry caps, and the 1M scoreboard, 20M application and 100M verification-request allowances are unchanged.

### Seamed STEP output

`catallax-step/1` contains exactly `format` and `recipe`. `recipe` accepts an ordinary recipe, a face-check, an import wrapper, a standalone sweep definition or a saved numerical recipe. Other fields, or another source, are `invalid-question` with `cli.step-wrapper`. The build, work allowance, manifest format and file bytes are those of the unwrapped problem. The written file must meet ND12 of [the judge interface](JUDGE-INTERFACE.md): every face not on a `PLANE` places each edge on itself through a `PCURVE`, an edge a face uses twice is a `SEAM_CURVE` with a pcurve for each use, and a `VERTEX_LOOP` bounds only a sphere. An answered manifest's `step` object adds `"seams": "required"`. A file that breaks the rule is refused with `step.seam-unsupported`, whose detail counts the failing faces by surface type, and no `answer.step` is left. Certified fitted results are checked after their own writer runs. `about.seamed_step` advertises the version. The unwrapped recipe keeps its bytes, including files that break the rule. See [the interface note](archive/interface-changes/2026-11-11-step-seam-contract.md) for the measured coverage.

### Numerical STEP output

`catallax-numerical-step/1` contains exactly `format`, `recipe` and `tolerance_mm`, a positive rational string in millimetres. The recipe may be an ordinary recipe, an embedded import wrapper, a standalone sweep definition or a saved numerical recipe. Another source, unknown controls or an invalid tolerance returns `invalid-question` with `cli.numerical-step-wrapper` before geometry work. The adapter validates the wrapper tolerance before recipe evaluation and shares the request's unchanged `max_work` across construction, source conversion, numerical admission, STEP writing and actual file reread.

The separate `catallax-numerical-manifest/1` record uses `status: "answered"`, `proof: "numerical"`, `exact: false` and `category: "approximate"` on success. `result` holds topology counts. `numerical.source` retains the preset tolerance, checks and repairs of the body. Each check applies to its recorded scope. `numerical.written` is what the file records of its own values: `recorded_tolerance_mm`, the body's largest entity tolerance plus the rounding error of the written numbers; `rounding_error_mm`; and the `largest_errors` and `levers` that error is made of. The export does not measure the written values, so `numerical.written` holds no samples. See [the check-once note](archive/milestones/3.0A-check-once.md). The generating problem remains in `question.json`. `work_stages` records recipe, numerical admission and STEP/reread work.

In CLI numerical evidence, a `whole-range-bound` check records a proof for one edge use. Its `parameter_range` gives the two interval endpoints as rational strings in traversal order. Its `upper_mm` is a rational string bounding the gap to the face copy over that interval. Pointwise `samples` checks keep the evaluated parameters, `distance_upper_mm` values and `sampled_max_mm`.

For an ordinary recipe or import wrapper, the verifier runs the existing evaluation first and charges it in full. For plain and seamed requests that is the loft cut preflight and then the exact build. For the explicit wrapper it is the wrapper's own build. With an empty attachment map, the explicit wrapper sends a sweep recipe to sweep admission by its text. For other recipes it tries the legacy numerical Hole path before exact evaluation. A nonempty attachment map sends the wrapper through exact evaluation without the legacy Hole probe. A numerical route starts only after that evaluation refuses. One decision, shared by the three request forms, chooses the route from the refusal. An answer of that evaluation is returned unchanged, and so is every refusal the decision does not name, with its manifest format, stage, step, operation log and work.

Some refusals name the evaluator the step needs. `deform.requires-numerical-evaluation` and `form.requires-numerical-evaluation` hand the request to the retained numerical evaluator when the selected result reads a bend, a twist or a form. `sweep.requires-numerical-evaluation` and `loft.requires-numerical-evaluation` hand it to sweep admission. That covers helical, guided and twisted sweeps and rail-guided lofts, and a loft cut whose exact prefix stops at its rail-guided loft. Sweep admission evaluates import steps with the same embedded files as the exact request, including steps outside the selected result. An unused attachment does not prevent sweep admission.

Where the explicit wrapper's initial sweep preparation stops at a bend, twist or form the selected result reads, and the exact evaluation would have reached that step too, the wrapper asks the retained evaluator and reports its verdict. The exact evaluation stops earlier where a step ahead of it needs the sweep evaluator, or is a path that preparation leaves to its sweep and the exact evaluator refuses. Then the wrapper starts no replay and reports the refusal of sweep preparation. So the three request forms agree: a sweep step after the selected bend, twist or form is refused at that step, and one of those after a sweep is refused at itself. A successful replay publishes the selected body in the numerical manifest. If the exact evaluation stopped at a bend, twist or form outside the selected result's ancestry and replay refuses at that same step, the verifier restores the exact response, refunds the replay charges and keeps the attempted operations in the log. Any other replay refusal is reported in the numerical manifest. A request whose selected result reads no bend, twist or form keeps the exact refusal without a replay. An unrelated bend, twist or form ahead of a loft cut still gives `catallax-manifest/5` with stage `source-build`. The retained evaluator and the verifier ask the same fillet eligibility decision, and the evaluator preserves any diagnostic for unsupported controls.

A refused fillet or terminal Hole can get one retry with a fitted construction. The fillet retry needs a selected result that reads the fillet, or a bend, twist or form, and reads no field step. It does not run in a recipe with a step that needs sweep admission, which the retained evaluator cannot build. It never follows a refusal of the selection or its radius laws, which both constructions resolve alike: `fillet.lost-edge`, `recipe.ambiguous-reference`, `fillet.ambiguous-edge`, `fillet.invalid-law-endpoint`, `fillet.conflicting-radius-laws` and `fillet.incompatible-radius-laws`. It also never follows a fillet whose controls the fitted construction refuses before it builds: a radius that is not positive, station limits on the neighbours, a smooth corner, or a radius law without two positive ends. The Hole retry applies to plain and seamed requests. The Hole must be the last step and the selected result, with one flat through placement and no head. The recipe must have no materials, field steps or references to embedded sources. The exact builder's `hole.non-positive-diameter` and `hole.zero-direction` refusals are final. A retry that answers returns the numerical manifest and commits its charges after STEP export and reread succeed. A retry that refuses during construction, admission or export restores the original refusal, step, format and charged work. The operation log keeps the attempted operations, a refused tolerance or export check among them, and the work summary records the refunded charges. A retry that spends the allowance returns the numerical manifest with `numbers.operation-budget`. The Hole retry does so only once its construction has taken the stock. That retry builds the stock again, and the construction then checks that the stock is an annular cylinder with two bevels. A stock of another family is a refusal of the Hole operation in the log, `hole.numerical-stock`, and the original refusal stands. It also stands, with the charges refunded, where the allowance runs out before the construction has taken the stock. I/O failures propagate to the caller.

`numerical.admission` appears on answers of these routes and of saved numerical recipes. Its `verdict` is `"admitted"` and `largest_entity_tolerance_mm` reports the largest stored tolerance. Answers the explicit wrapper gave before these routes keep their manifest fields without it: standalone sweeps, sweep recipes with an empty attachment map, Hole builds and exact-body conversions. For a deformation, `numerical.deformation` gives the proved `face_upper_mm` and `edge_upper_mm` by stable entity key. The reference is `warped-input-geometry`. These rational bounds cover each entire fitted face or edge against the warp of the geometry supplied to that step. An exact input body is embedded before the warp, and the embedding can replace traced edges with fitted cubics. The deformation bounds cover the refit alone and exclude any earlier embedding error, accumulated error across steps and STEP rounding. `work_stages.recipe` includes the refused exact evaluation, the retained numerical construction and its admission.

The plain and seamed `catallax-general-sweep/1` envelope contains exactly `format` and `definition`. The explicit wrapper continues to read only the envelope's `definition`. Its definition supplies `tolerance_mm`. Ordinary sweep, guided loft and through-hole recipes use the numerical builder's default of `0.01 mm`. The explicit wrapper requires a tolerance and uses it for its sweep and hole builds. For a standalone sweep definition, the wrapper and definition must declare the same value.

Retained-body and sweep STEP routes refuse with `field.stand-in-export` when the selected result depends on a field stand-in. In particular, an explicit sweep request that selects a lattice refuses because the swept solid is only the lattice's envelope. This is the one answer of the earlier wrapper that changed: its file held the solid envelope, not the selected lattice. The application can still build the envelope. The exact and terminal numerical Hole routes keep their recipe-wide stand-in checks.

`catallax-numerical-recipe/1` documents can be submitted directly, inside `catallax-step/1`, or as the recipe in `catallax-numerical-step/1`. The verifier replays the source, sewing and edits under the request's work allowance. Saved recipes export at the final admitted body's tolerance. Retained bends, twists and fitted fillets export at the body's T2 tolerance. For either route, the explicit wrapper refuses with `numbers.numerical-tolerance-exceeded` if a stored entity tolerance exceeds `tolerance_mm`. Otherwise the smaller of the body's tolerance and the wrapper's tolerance caps STEP scalar rounding and appears in the manifest. The file records uncertainty separately.

The STEP object names `answer.step`, its SHA-256 and byte count, approximate category, required seams, tolerance, completed file checks and separate length, direction-ratio and optional native spline parameter/weight rounding errors. `complete_body_bound` is `"unestablished"`. The written file also says numerical and approximate. The writer performs no healing. Raw OpenCASCADE import and edit acceptance require an independent check on those bytes. For application builds, see the recipe reference for [Booleans](RECIPE.md#44-boolean), [fillets](RECIPE.md#45-fillet) and [chamfers](RECIPE.md#46-chamfer) after a numerical fillet. Existing exact requests retain their contracts and refusal codes.

An ordinary recipe or `catallax-step/1` request whose exact writer refuses `step.unsupported-geometry` tries a numerical route under T2 while sharing the request’s allowance. The CLI uses the fit target `max(1e-6 mm, 10 x eps)` with tightening to `L/100` near small features down to the T1 floor, and stores the class cap `max(1e-5 mm, 100 x eps)` as the STEP body tolerance. The numerical STEP loft cut uses the same T2 policy. It applies to one closed shell of planes and rational patch or atlas faces with at most one hole each, bounded by finite line, native spline, patch-section or patch-pair edges. Traced edges become fitted cubics with one fitted native UV curve per spline face. The manifest keeps its exact-request format but is answered with `exact: false` and a `step.numerical-approximate` mark. Its `step` object adds `approximate: true`, `category: "approximate"`, `proof: "numerical"`, the tolerance, file checks, source evidence, the written record, the native trim count and the rounding fields above, with `complete_body_bound: "unestablished"`. The operation log keeps the exact `step` refusal before `numerical-step` and `numerical-step-reread`. A body outside that family keeps the exact refusal; a numerical refusal inside it replaces the exact one and leaves no file. See [the interface note](archive/interface-changes/2026-11-16-numerical-step-embedding.md).

Refusals keep this numerical manifest format with `proof: "refused"`, null result/evidence/STEP and no partial or stale `answer.step`. If a request using the numerical manifest exhausts its allowance, the format stays the same and the code is `numbers.operation-budget`. If publishing the request records fails, the verifier removes the STEP file. The legacy loft cut and exact-writer embedding keep their existing files on that I/O error. The driver accepts this wrapper, compares actual STEP bytes, and replays its portable question with the original work allowance. `about.numerical_step` and `about.numerical_manifest` advertise both versions.

### IGES output

`catallax-iges/1` contains `format` and a complete `recipe`, with optional `tolerance` (an exact positive-or-zero string in millimetres), `scale_digits` (an integer) and `units` (only `"mm"`). Omitted controls use the `catallax-iges` defaults. Unknown fields, a different units value or a recipe that does not parse are `invalid-question`. The adapter builds B-rep only and runs the library writer once, with the request's unchanged `max_work` shared by the build and the export proof. It adds no display, mass, STEP or comparison work.

An answered request writes `answer.igs`. The manifest's `iges` object records the file name, `bytes`, the `sha256` of the written bytes, `units`, the requested `tolerance_mm` and `scale_digits`, and the writer's `IgesReport`: `max_deviation_mm`, `trim_deviation_mm`, `scale`, `coordinate_bound_mm`, `solids`, `faces`, `edges`, `added_edges`, `vertices` and `added_vertices`. Bounds are exact rational strings. `exact` is true only when the built body carries no approximation marks and the proven deviation is zero. `result` and `properties` are null.

Typed writer failures keep their own refusal codes: `iges.invalid-options`, `iges.invalid-topology`, `iges.uncertified-model`, `iges.unsupported-surface`, `iges.unsupported-curve`, `iges.unrepresentable-definition` and `iges.tolerance-exceeded` (proven and requested bounds in the detail), plus the shared work refusal `numbers.operation-budget`. Build refusals keep their step and code. Every refusal removes a previous `answer.igs`, and a refused request never publishes a partial file. A failure to read or write an artifact is an I/O error of the process, not a refusal: the stream command exits without a response for that request, and any partial `answer.igs` is removed.

The portable `question.json` replays through `catallax-verify replay` to the same manifest, work and operation outcomes, and the same file bytes at any worker count. `control-catallax.py` accepts `catallax-iges/1` wrappers (or `--source iges` on a plain recipe), compares `answer.igs` bytes in strict comparison, and applies the 1000 ms requested-click target. The writer supports the surface and curve kinds in its crate README; wider coverage arrives through the library without changing this adapter. An independent OpenCASCADE read of the file remains the external check in `crates/catallax-iges/tests/readback.py`; no importer is part of this adapter.

### Field mass stand-ins

`catallax-stand-in/1` contains `format`, a complete `recipe`, and required per-quantity `accuracy`:

```json
{"volume":{"relative":"0","absolute":"1e-9"},"centroid":{"relative":"0","absolute":"1e-9"},"inertia":{"relative":"0","absolute":"1e-9"}}
```

These are explicit measurement requests in mm³, mm and unit-density mm⁵, using the existing `Accuracy` width rule. Optional `max_cells` defaults to 2,000,000. Unknown fields, including density and material settings, are invalid. The request retains the ordinary complete-operation work allowance.

The field integrates coordinate-moment enclosures independently of print meshes. Lattices, gyroids and their supported linear grades are covered; a gyroid is carried by its region envelope exactly as a lattice is. A closed-form one/two-box proposal must match exact target volume and centroid, remain below 1e-9 mm⁵ target inertia residual, and fit wholly inside the field's proven enclosures after STEP rounding. A failed comparison refuses with the reached residual (`stand-in.inertia-not-matched`), the unmet target enclosure (`stand-in.properties-not-matched`) or the unmet exchanged enclosure (`stand-in.exchange-not-enclosed`). Both comparisons finish before `answer.step` is written. No envelope-only substitute is published.

An answered nonempty request writes `answer.step`. `stand_in.field_properties`, format `catallax-field-mass/1`, contains rational `lo`/`hi` endpoints for the original field's volume, centroid and full centroidal inertia tensor. `field_accuracy` records the request. `surrogate_properties` contains exact model properties; `exported_property_bounds` additionally covers STEP exchange deviation. `within_field_enclosures` is true only after interval inclusion. The top-level `exact` is false because this is a mass stand-in, not a boundary conversion.

`step.surface_envelopes` counts the massless surface model; `step.solids` and `stand_in.mass_bodies` count only unit-density proxies. Consumers must sum solid volume properties without integrating surface-envelope faces. A closed-shell integration API does not itself guarantee that distinction. No material or density metadata is exported. Density-aware option B is future-only work.

The stand-in adapter writes 32 significant digits and still requires complete exported-property inclusion in the field enclosures. This precision choice is local to `catallax-stand-in/1`; ordinary recipe STEP output retains its existing default and bytes.

Region substitution must be a proven outer envelope. Negative lattice or gyroid occurrences in Boolean subtraction are unfinished stand-in coverage and refuse with `field.stand-in-envelope-coverage`, rather than erasing material from the envelope. Refinement-budget refusals retain full-domain moment bounds and report the reached widths where a positive field volume is already certified.

This is an explicit output adapter. Ordinary application recipe edits do not measure field mass, compare kernels, or collect proof timings.


### Parameter-edit names

`catallax-name-edit/1` contains `format`, `recipe` and `edited_recipe`, both complete recipes. Result and ordered step IDs and operation kinds must stay fixed. An unchanged input is `names.no-edit`. All four builds share the request's unchanged deterministic allowance.

`name_edit.status` is `passed`, `failed`, `waiting` or `invalid`, with `gate: "brep"`. `brep.status` gates edit survival independently of `field.status`; a field feature gap cannot hide a completed B-rep check. Face references resolve by origin containment, including split pieces and merged origin sets. Physical-edge names retain their pre-merge construction pairs as specified in RECIPE.md section 3.3. Edge references resolve against both incident faces' complete origin sets, never coordinates or arena handles.

`brep.faces` lists every unique original face origin with `name`, `before`, `resolved` and `status`. `brep.edges` lists every unique original physical-edge construction name with the same fields and `published_after`. An origin or edge name is `survived` when it still resolves under its published name, `renamed` when an edge reference still resolves but its canonical published name changed, and `lost` when nothing resolves. No coordinate search guesses a replacement for a lost origin. `brep.summary.faces` and `.edges` count unique names by these statuses; `faces_checked` and `edges_checked` count physical input entities. Missing references, renamed edge publications and unnamed physical entities fail the B-rep check.

`field.status` and per-phase `field.names` report whether each B-rep result origin has a current independent field registry candidate. History-only entries do not qualify. This is not a field-boundary or edge-incidence certificate; sampled geometry comparison remains separate. Build refusals appear in `waiting` with kernel, before/after phase, code and detail. A field refusal makes `field.status` waiting without changing a completed B-rep status. B-rep refusals include the exact step ID and operation and keep the gate waiting. Invalid envelopes and structural recipes report `invalid`. Request exhaustion remains a refusal under the shared allowance.

### Field display

`field` runs the field's own `catallax_field::display::mesh_plan` path. The CLI
does not dispatch on feature kinds or obtain a B-rep answer. A future field
feature supplies its definition and certified native display path through the
field library; the verification adapter does not change.

An answered request writes `display.obj`, including an empty mesh for a proven
empty result. Its manifest adds `face_measurements`, format
`catallax-face-measurements/1`, with empty `faces`, null `edit` and `display`:

| Display field | Meaning |
| --- | --- |
| `first_mesh_ms` | Elapsed request recipe processing, field compilation and native meshing, through the first complete display mesh. Same start and completion boundary as the B-rep face-check clock. |
| `file` | `display.obj`, the actual binary64 display geometry. |
| `vertices`, `triangles` | Actual mesh counts. |
| `chord_tolerance_mm` | Requested display tolerance, currently 0.01 mm. |
| `deviation_bound_mm` | Proven two-sided upper distance between the mesh and the field-defined result boundary, including trim coverage and coordinate rounding. Exact rational string in millimetres. |
| `coverage` | Diagnostic description of that certificate. |
| `cells` | Deterministic visited parameter-cell count. |

The clock excludes writing OBJ, response transport and UI presentation, just
as the B-rep clock excludes summary, export and presentation. This is not
time to a rendered application frame. The display bound is not a whole-face
fillet construction measurement; empty `faces` does not certify a fillet.
`exact` describes the field definition, not the triangle approximation.

Meshing adds an executed field `display` operation. Invalid controls refuse
with `field.display-options`; unsupported native charts or exact frames use
`field.display-unsupported`; missing compact bounds use
`field.display-unbounded`; resource/refinement limits use
`field.display-budget`; coordinate range or rounding failures use
`field.display-precision`. Numeric refusals propagate. Every refusal removes
`display.obj` and `answer.step`. Elementary fillets compile independently;
unsupported contact domains retain their specific construction refusals.
No partial mesh, B-rep fallback or sampled deviation estimate is published.

Executed mesh attempts also publish `display_diagnostics`, format
`catallax-display-diagnostics/1`, even on a shared numeric-budget refusal.
This is an observed prefix, never partial geometry or a distance certificate.
`total` and `common` contain `cells`, `max_depth`, `decisions` and `work`.
`work` is accepted complete-request work; reading a counter charges nothing.
`common` covers preparation and shared indexing not assigned to a support.
Decisions count the executing caller's decider, as in the operation log.

`supports` groups coincident source faces. Each entry has registry `faces`,
`origins`, `total`, and included `classification`, `queries` and `emission`
stage costs. Count shared support work once. `faces` records each source
registry handle and origin, shared `candidate_cells` and `max_depth`, and
its executed boundary `queries` cost. A coactive name may have no separate
query when another name already proved the same patch. Face query costs are
included in support query costs, not added to them. All these observations
are deterministic and remain part of independent-worker comparisons, except
the stage clocks below.

`compile` records the request's field compilation with `decisions`, `work`
and `wall_ms`; it precedes the mesh attempt and is not part of `total`. Every
cost record, `compile` included, adds `wall_ms`: the observed elapsed time of
the same operations its counters describe. The clocks nest exactly as the
counters do, and `common.wall_ms` is the remainder of `total.wall_ms` after
the support totals. Reading a clock charges no work and decides nothing, so
`display.obj` bytes, work and every counter are the same as without it.
Clocks are observations: exclude every `wall_ms` in `display_diagnostics`
when comparing runs, as the driver does.


The driver accepts `--source field` for recipe inputs. `compare` excludes
`first_mesh_ms` and the diagnostic stage clocks but compares display
certificates, work for identical builds, strict `display.obj` bytes and strict
STEP bytes. `field-stages PARTS_JSON` prints the stage table of a `parts`
report: compile, common preparation, trim classification, boundary queries
(the exact checks that decide which face a patch shows), emission, remaining
cell work and the mesh total, each with its clock and work, then
`first_mesh_ms` and the response.
Its `--label` states the measurement claim, by default "shared machine, not a
timing pass".


### Building without measurement

Library callers use `catallax_cli::build_question(&question, &mut decider)` for
question inputs, or `catallax_features::evaluate(&recipe, &mut decider)` for
application recipes. Both return the body and its owning model without computing
proven volume, area or centroid. Neither writes output files.

Request properties later through `catallax_measure::volume`, `area`, `centroid`,
`inertia` or `mass_properties`, passing that model and body with the requested `Accuracy`.
Measurement borrows the model, so a measurement refusal does not discard the
built body or change its construction marks. `build_question` uses the caller's
decider policy, not the question's legacy deadline or output settings.

The question adapter retains its existing measurement defaults. To build through
the verification CLI without measurement, set `"measure":{"properties":[]}` in
the question. Requested measurements use the same enclosure algorithms as the
legacy command. The legacy command and `answer`, `answer_since` and
`answer_deterministic` retain their existing requested-property behavior.

Question sources can explicitly request `"measure":{"properties":["inertia"]}`.
The returned `properties.inertia` is a symmetric 3-by-3 matrix of `{lo,hi}`
enclosures, about the centroid at unit density, in model axes and length units
to the fifth power. Empty bodies return null. Unrequested inertia is omitted.
The default remains volume, area and centroid; existing answers do not compute
second moments or consume an inertia budget. Recipe and comparison outputs are unchanged.

## Response and geometric manifest

A `catallax-response/1` object has `manifest`, `work`, `wall_ms` and the additive `operation_log` field. Consumers must tolerate additional response fields. `work` contains `used`, `limit`, `exhausted`, `refunded` and `uncharged`. `refunded` counts the work of optional exact attempts that refused and gave their charges back, so it is outside `used` and outside the allowance. Every such attempt in the request is counted once, including one made by a batch item that is later discarded. `uncharged` counts exact arithmetic that is priced at the decider's rate and not charged: what `used` would have risen by had it been charged. It is outside `used` and outside the allowance too, and it never makes a request refuse. The number types count ball and rational arithmetic outside decisions. Request work totals exclude the cost of filling shared memos that charge no request. `wall_ms` is measured elapsed time and never changes an outcome. Work counts are deterministic for the same kernel build, input and allowance. They may change when the implementation changes.

The geometric manifest is `catallax-manifest/3`. For question sources it retains the fields and meanings of manifest/2. Recipe sources return `status`, `exact`, `result`, `marks`, `step`, `refusal` and `kernel`; omitted properties mean unmeasured. A comparison returns `comparison` instead of geometry. `comparison` contains `verdict`, sample counts, ordered findings and `not_comparable`. Findings contain `code`, `detail`, `pass` and diagnostic exact-coordinate `witness`, `brep_faces`, `field_faces` and `gap` strings. These are sampled display checks, never global geometric certificates; `exact` is false for this source. Free-text details and witness formatting are diagnostic.

A manifest that answers for a recipe, on any route and in any wrapper, gains `built_angles` when a taper, draft, hole cone, revolve or circular pattern is not built at exactly the angle asked for ([RECIPE.md section 1.3.2](RECIPE.md#132-wall-slopes)). Each entry has the `step`, `asked_degrees` and `difference_degrees`: a lower and an upper bound, in decimal degrees, on the built angle less the asked one. The field is absent when every angle is built as asked. `exact` describes the body at its built angles.

`comparison.sampled_distance_upper_mm` serializes the library's
`Report::sampled_distance_upper` as an exact rational string in millimetres
or `null`. See [comparison coverage](COMPARE.md#background-comparison-prerequisites)
for which samples contribute and when the bound is absent.

The surface vocabulary is `plane`, `cylinder`, `elliptic-cylinder`, `cone`, `sphere`, `torus`, `rolling-pipe`. The curve vocabulary is `line`, `circle`, `ellipse`, `parabola`, `hyperbola`, `intersection`. Elliptic cylinders use their own tag when their builders land. Parabolas and hyperbolas retain their own tags and finite trimming topology. No old tag is remapped. New analytic kinds require another version change; unknown library kinds must not be published under a convenient existing tag.

An ordinary recipe whose result is the checked exact oblique cylindrical draft returns `catallax-manifest/5`. This preserves the manifest/3 recipe record fields and permits genuine `bspline` surface and curve tags in `result`; it does not carry the tolerance-certificate fields of manifest/4. `about.exact_ruled_manifest` advertises the version. Existing analytic results, field displays, comparisons and refusals retain their existing formats. The exact ruled model has three faces and two physical rings; STEP has four faces after splitting the periodic side into two open rational charts, with shared cap rows and a separately bounded file displacement. See [the interface note](archive/interface-changes/2026-11-04-oblique-cylindrical-draft.md) for coverage and SolidDraft consumer limits.

A fillet result whose spline faces are all exact rolling-pipe bands, at least one of them on a cone, also returns `catallax-manifest/5`. The cone's rail is a row of its band's rational carrier: a genuine `bspline` curve with no fit, so it needs this exact vocabulary rather than manifest/4's certificate. Results with only cylinder bands keep manifest/3. See [the interface note](archive/interface-changes/2026-11-07-oblique-cone-bands.md).

A fillet result with a whole exact band over a mitre, whose other spline faces are all exact rolling-pipe bands, also returns `catallax-manifest/5`. The band is a rational surface of its own kind, so it takes the `bspline` surface tag rather than `rolling-pipe`. Its rails and end section keep their `ellipse` and `circle` tags. See [the interface note](archive/interface-changes/2026-11-08-fillet-rolling-mitre.md).

An ordinary version 4/5 rational loft with a checked retained cell cover also uses `catallax-manifest/5`: its spline surfaces and boundaries are exact recipe geometry, not fitted geometry needing a manifest/4 tolerance certificate. Analytically reduced lofts retain the ordinary analytic format. Logical picking topology stays separate from STEP-only chart regions; see [the loft interface](archive/interface-changes/2026-11-10-rational-loft-atlases.md) and [documented budget limits](LOFT-CASES.md).

A fixed polygon sweep along an admitted rational spline also uses `catallax-manifest/5` when it retains nonanalytic atlas faces. Its controls represent the exact saved translation law. Logical picking names and STEP chart regions keep the same contracts as lofts. See [fixed spline sweeps](archive/interface-changes/2026-11-11-fixed-spline-sweeps.md) for the embedding certificate and typed coverage refusals.

An ordinary recipe whose result contains checked exact linear-radius contact
bands also uses manifest/5, with genuine `bspline` surfaces. The complete-band
check binds the retained law to its physical rails, circular ends, apex and
material orientation. Identity with that definition gives zero model
representation displacement; this is not a sampled field measurement or a
manifest/4 certificate. STEP uses the same rounded controls for each surface
and its boundary curves, with matching unit-parameter pcurves. A zero end adds
one file-only constant boundary curve at the existing apex, counted in
`step.added_edges`; it adds no native vertex or selectable model edge. Scalar
constant-law reductions keep their existing analytic result formats. See the
[construction interface note](archive/interface-changes/2026-11-07-linear-variable-fillet-construction.md).

`numbers.operation-budget` is a whole-request refusal. It clears partial geometry, marks and STEP output. No deadline refusal originates in this command. Structural input errors have status `invalid-question`; a panic has status `internal-error`. A worker I/O error exits nonzero and is an infrastructure failure. External termination or machine resource exhaustion leaves an incomplete request, never a geometric refusal. A verifier must fail correctness validation for an internal error, missing response or nonzero exit, even if another build fails the same way.

## Operation log

`operation_log` and `operations.json` contain the same `catallax-operation-log/1` object. Its `status`, `refusal` and `marks` describe the final published outcome. `operations` is an execution-ordered array, not a list of planned steps. Failed operations appear once; later operations that never ran do not appear.

| Field | Meaning |
| --- | --- |
| `sequence` | Zero-based position in execution order. |
| `kernel` | `brep` or `field`, the implementation that executed the step. |
| `id` | Original operand or recipe step ID. Publication stages reuse the result ID. |
| `operation` | Recipe operation name, question shape or boolean kind, or `measure`, `summarize`, `step`, `face_measure`, `display`. |
| `status` | `answered`, `refused`, or `interrupted` when unwinding prevented completion. |
| `decisions` | Counts from that operation's executing decider, or null for interruption. `total`, `filter`, `refined`, `exact`, `coincident_exact`, `coincident_separation`, `coincident_fact`, `not_exact`, `refused` retain the numeric library's meanings. `max_bits_high_water` is that decider's cumulative precision high-water mark, not a local maximum. |
| `work` | Complete-request counters `before`, `after` and their difference `used`. Observing them charges no work. |
| `marks` | Result marks, including inherited marks, using the manifest mark schema. An empty array is not a local-tolerance certificate. Publication marks also appear at the log root. |
| `local_tolerances` | Null unless this is an opt-in `face_measure` operation. That operation carries an array containing its face's definition-deviation certificate, as described below. Marks and STEP deviation are not relabelled as local tolerances. |
| `refusal` | Null or an object with stable `code` and diagnostic `detail`. |
| `wall_ms` | Observed operation time. Exclude it when comparing deterministic logs. |

Instrumentation covers each executed B-rep recipe step, each field compilation step, question operands and booleans, and B-rep publication stages. Comparison sources include the build steps they execute, but comparison sampling remains accounted in the response's whole-request `work` and `wall_ms`, not attributed to a recipe step. Validation and internal deciders can also charge work outside the listed spans. Do not sum span counters as a substitute for whole-request accounting. A comparison's existing unsupported-operation preflight may return before executing any step.

The log records decision settlement counts, not expressions or proof certificates for individual numeric calls. It does not recompute decisions to obtain diagnostics. Recording is disabled outside the verification exchange and adds no work charges. No numeric precision, geometry, outcome or STEP export option changes.

A budget refusal discards published geometry and marks as before. The log keeps its executed prefix for diagnosis, with the final `numbers.operation-budget` refusal at its root. Prefix marks do not authorize publishing a partial body. A panic remains `internal-error` even when interrupted operations were recorded.

## Certified recipe bodies (opt-in)

An existing `catallax-request/1` with `source:"recipe"` can carry a
`catallax-certified-recipe/1` problem. The nested `recipe` is unchanged
`catallax-recipe/3` through `catallax-recipe/6`, read under its own version's rules.
Ordinary recipe, question, comparison and face-check inputs retain manifest/3 and
their existing semantics, except that an ordinary recipe whose result has fitted
rolling-envelope faces answers with manifest/4. `about` advertises the additive
`certified_recipe` and `certified_manifest` versions without changing its default.

The public [certified recipe example](../.claude/skills/verify-catallax/references/examples/certified-recipe.json)
constructs the approved oblique-circle/clip source and its inward elliptic
normal-offset prism. Run the raw example through `control-catallax.py run`;
the adapter selects `recipe`. The wrapper contains:

| Field | Contract |
| --- | --- |
| `recipe` | Required recipe/3, recipe/4 or recipe/5 object. |
| `outputs.mesh` | Optional `{chord_tolerance,max_vertices}`; writes `display.obj`. Chord tolerance is in mm and concerns the represented model, not its exact target. |
| `outputs.step` | Optional `{file_tolerance,decimal_places}`; writes `answer.step` only after certification. The nonnegative tolerance bounds file-to-model distance in mm. |
| `properties` | Optional `{relative,absolute,inertia}`; nonnegative requested enclosure widths. `inertia` defaults false. |
| `field_points` | Optional array of exact three-component points in mm. An empty array requests no field output. |
| `edit` | Optional `{step,parameter,value}` scalar edit, using the existing face-check edit contract. Rebuilds a separate snapshot; does not mutate the initial body or its artifacts. |

`outputs` itself is required and may be `{}`. Numeric inputs use recipe `Number`
syntax, including exact rational strings. Unknown wrapper/option fields are
invalid input.

Only this opt-in problem and a fitted ordinary recipe produce `catallax-manifest/4`.
Its `result` uses the existing analytic kind tags plus genuine `bspline` surface and
curve tags.
The first supported spline body has one side, two complete planar cap disks,
two shared physical ring edges and no model vertices. Its finite spline domain
and knots are reported in `certificate.spline`; `u=0` and `u=4` identify a C1
closed boundary, not an extra physical model edge. Each cap and side region
records its actual face, origins, complete trim domain and evidence binding.

The complete `certificate` reports revision, representation, target and scope
identities; exact regions and local exceptions; the evidence dependency graph;
proof kinds; the decide-once branch/evidence records; and any proved uniform
signed-distance bound. Exceptions retain their measured enclosure, source,
hard limit and proved neighbouring edge/face size lower bounds. Settings record
the separate 1 nm modelling tolerance, 100 nm engineering target, 1 micrometre
kernel cap and 10 micrometre import cap. A missing uniform metric is null, not
zero. `exact` requires an entirely exact region cover and no bounded decisions;
an empty marks array does not establish it. These wire records report checked
claims: hashes and parsed JSON alone never confer geometric authority. Replay
the retained recipe and recheck geometry to reproduce that authority.

Requested consumers return separate `display`, `properties`, `field`, `step`
and `edit` objects with `status:"answered"` or `"refused"`; unrequested consumers
are null. A consumer refusal preserves the complete valid body and names. A
whole-request `numbers.operation-budget` refusal instead retains manifest/4
but clears geometry, certificate, consumer results and output artifacts. Panics
and I/O failures retain the existing infrastructure/error rules.

Display face groups and STEP `file_region` names are `face_<snapshot handle>`.
Their region records distinguish represented-model chord/file errors from
composed output-to-original-definition bounds. File accuracy never enlarges a
kernel tolerance. STEP uses actual degree-(3,1) B-spline surfaces and their
shared rounded boundary curves; export-only vertices/edges are reported
separately from model topology. Unsupported certified export coverage refuses.

The spline prism's one model side is two file faces. `step.regions` has four
rows: the two caps, then two rows with the same `face` and `model_region`, named
`face_<handle>_patch_0` and `_patch_1`. Those two carry an exact `file_domain`,
`[["0","2"],["0","1"]]` and `[["2","4"],["0","1"]]`, whose union covers the
side. `step.added_vertices` and `step.added_edges` are both 4. The patches are
export topology only: `result` stays 3 faces, 2 rings and 0 vertices, and a patch
has no native name or geometric authority.

Properties and field queries concern the retained **original definition**, not
the fitted carrier. Properties retain outward decimal enclosures and must meet
their requested width without adding the carrier error. Field results report
true signed distance, location, unsigned distance and normal/ambiguity.
Certificate, field and output-error endpoints are exact rational strings;
unbounded field endpoints are `"infinity"` or `"-infinity"`, never JSON null.
The property DTO retains its existing outward-decimal representation and units.

Edited results include their new certificate, names and origin/edge-name matches
for old references. Handles are snapshot-local; inspect all matches rather than
assuming a surviving reference means an unchanged handle or a unique match.
`replay:"question.json"` names the portable request including its work allowance.
For deterministic comparison, exclude diagnostic clocks and build identity as
before, but compare certificates, knots, domains, consumer outcomes, names and
artifact bytes.


### Fitted rolling-envelope bodies

The full P5 housing is the second certified family. Its fillet continues over
four countersink mouths as four torus pieces and four rational B-spline faces.
An ordinary `source:"recipe"` request answers this body with manifest/4, with a
default STEP request of `{"file_tolerance":"1/10000000","decimal_places":15}` and a
volume, area and centroid request of `{"relative":"1/1000000000","absolute":"1/1000000000"}`.
The opt-in wrapper gives the same record for a recipe/4 problem, with the caller's outputs.

`exact` is `false`. `certificate.regions` has one region per model face. Only
the four `rolling-envelope` regions carry an `exception`, each naming its checked
carrier bound, its hard limit and proved lower bounds on the neighbouring edge
and face. An exact face beside a carrier reports
`domain.kind:"exact-surface-with-fitted-trims"` and `fitted_trim_bound_mm`, since
its surface is exact while one of its boundaries is a carrier row.
`certificate.spline` lists each fitted surface, and `retained_target.kind` is
`rolling-envelope-junction`.

`step.regions` gives each region its own `file_to_definition_bound_mm`: the file
bound plus that region's own carrier or trim bound. A body-wide value stays in
`step.file_to_definition_bound_mm`. No `answer.step` appears unless the whole file is
proved within `file_tolerance`; otherwise `step` refuses with
`step.tolerance-not-reached` or the first budget refusal, and the certified
body stays answered. `display` bounds concern the represented model, as for the first
family, and an envelope face reports `AngularDeviation` as an unavailable control
because its grid certifies position only.

`properties.values` enclose the original definition, measured as the unfilleted
base plus the exact ring, and contain nothing from the carrier.
`CertifiedApplicationBody::mass_properties`, used for `inertia:true` here,
returns `measure.unsupported-surface` because definition-only inertia is
unavailable. For model-based calls, see
[measurement coverage for fitted blends](pieces/06-measurement.md#fitted-rolling-envelope-blends).
`field_points` refuse with `field.certified-prism-branch`.

## Whole-face local tolerances

The `recipe` adapter also accepts a `catallax-face-check/1` problem. It wraps an
unchanged recipe with typed per-face definitions and an optional scalar
parameter edit. Requests without this wrapper keep their existing fields,
work, geometry and STEP bytes. Neither the legacy exchange nor recipe/3 changes.

This portable question exercises a cylinder side as the rolling surface between
two perpendicular planes whose outward unit offsets meet on the z axis:

```json
{
  "format": "catallax-question/1",
  "source": "recipe",
  "max_work": 100000000,
  "problem": {
    "format": "catallax-face-check/1",
    "recipe": {
      "format": "catallax-recipe/3", "name": "rolling-cylinder",
      "steps": [{
        "id": "tube", "op": "cylinder", "radius": "1", "height": "3",
        "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}
      }],
      "result": "tube"
    },
    "definitions": [{
      "face": {"step": "tube", "role": {"side": {"segment": "wall"}}},
      "definition": {
        "kind": "fillet", "radius": "1",
        "path": {"kind": "line", "origin": ["0", "0", "0"], "direction": ["0", "0", "1"]}
      }
    }],
    "options": {"width": "0.0000001", "max_cells": 4096, "path_segments": 64},
    "edit": {"step": "tube", "parameter": "radius", "value": "1.1"}
  }
}
```

Save it outside the repository and use `catallax-verify replay FILE --out DIR`
or the driver's `run` command. The initial face has zero deviation, not a null
tolerance. The edit rebuilds the recipe and resolves the same origin references
on the edited result. It reports names after the edit, not a second measurement
with an implicitly changed definition.

`definitions` must be nonempty. Each `face` is a recipe `OriginPattern`; every
matching result face receives that definition. Empty selections and duplicate
definitions of one face refuse with `cli.face-definition`. Exact faces need no
record. Definitions are:

| `kind` | Fields and checked definition |
| --- | --- |
| `fillet` | `path`, positive `radius`. Check `abs(distance(point, path) - radius)` over the whole face. The path is the ball-centre path, not either original rolling support. |
| `offset` | `original`, non-negative `distance`. Check `abs(distance(point, original) - distance)` against the original analytic support, not the whole solid's boundary or Boolean residual. |

Path records use these exact fields:

| `path.kind` | Fields |
| --- | --- |
| `line` | `origin`, nonzero `direction`. The whole line. |
| `circle` | `center`, `normal`, positive `radius`, perpendicular `reference`. The whole circle. |
| `ellipse` | `center`, `normal`, perpendicular `major_direction`, `major`, `minor`, with `0 < minor < major`. The whole ellipse. |
| `edge` | `between`, two origin patterns resolving exactly one edge in the result. Uses its exact carrier, selected branch and arc endpoints. |
| `intersection` | `surfaces`, two exact supporting-surface records already at the outward offset; `component`, the zero-based curve component in deterministic intersection order; optional exact `from` and `to` points. Absent endpoints select the whole closed curve, or the complete line for a line component. Non-closed arcs otherwise require their endpoints. |

Supporting-surface records use `kind` with these fields:

| `original.kind` or `surfaces[].kind` | Fields |
| --- | --- |
| `plane` | `origin`, `normal`, perpendicular `reference` |
| `cylinder` | `origin`, `axis`, positive `radius`, perpendicular `reference` |
| `cone` | `apex`, `axis`, positive `slope`, perpendicular `reference` |
| `sphere` | `center`, positive `radius`, `axis`, perpendicular `reference` |
| `torus` | `center`, `axis`, `major`, `minor`, perpendicular `reference`, with `0 < minor < major` |
| `elliptic_cylinder` | `origin`, `axis`, perpendicular `major_direction`, `major`, `minor`, with `0 < minor < major` |

Points and directions are arrays of three recipe-number strings. All dimensions
and controls use exact recipe numbers; limits are positive integer counts.
Unknown fields refuse. The wrapper is available only through `source=recipe`;
the B-rep builder supports elementary cylinder and torus fillet strips but still
refuses unimplemented general contacts and offsets. Declaring a measurement
definition does not construct a new feature.

The successful manifest adds `face_measurements`, format
`catallax-face-measurements/1`:

- `faces` lists each measured topology-local `face`, its complete resolved
  `origins`, definition `kind`, `deviation_mm.lower` and `deviation_mm.upper`,
  `local_tolerance_mm`, `converged`, covering `cells`, exact `witnesses` and
  diagnostic `coverage`. Bound endpoints and the local tolerance are exact
  rational strings in millimetres. `local_tolerance_mm` is the upper endpoint.
- `display` reports observed `first_mesh_ms` from request recipe processing
  through the first complete B-rep display mesh, plus `vertices`, `triangles`
  and `chord_tolerance_mm`. It excludes definition checking, the edit rebuild,
  summary, STEP export, transport and UI presentation. Display chord tolerance
  is not the definition tolerance.
- `edit` is null or contains `step`, `parameter`, canonical `value` and a
  `resolved` entry per declared reference. Each entry has `reference`, `status`
  of `resolved` or `missing`, and all matching edited `faces` with their
  complete origins. The edit must name an existing scalar step parameter.
  Geometry is rebuilt through the normal recipe evaluator.

`options` is optional and defaults to the values in the example. `width` is the
requested width of the worst-deviation enclosure, not a geometric acceptance
threshold. A cell limit returns a valid bound with `converged=false`. Upper
certificates cover complete supporting chart rectangles, which may include
trimmed-away regions. Lower bounds use exact witnesses on the actual trimmed
face. See [FIELD.md](FIELD.md#whole-face-definition-measurements) for the
derivative-cover and closest-path proofs and propagated refusal limits.

Each measured face adds an executing field `face_measure` operation whose
`local_tolerances` contains that face's certificate. Unrelated operations retain
null. The measurement is not a tolerance-core cap or merge decision, and it does
not turn sampled cross-kernel agreement into a whole-part distance certificate.

`first_mesh_ms` is an observation. Exclude it, operation `wall_ms`, manifest
`stats` and build identity when comparing deterministic runs. Retain every
geometric certificate, origin, work count and strict STEP byte.

## Application-exported questions

An application writes a UTF-8 JSON object with exactly these four fields:

```json
{"format":"catallax-question/1","source":"recipe","problem":{"format":"catallax-recipe/3","name":"exported-block","steps":[{"id":"base","op":"block","size":["4","5","6"],"pose":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}}],"result":"base"},"max_work":12345678}
```

`source` is one of the exchange adapters above. `problem` is the complete original input, with its original IDs and selected result. `max_work` is the original unsigned 64-bit allowance and is required, including when zero. The format contains no machine-specific output path, expected answer, timestamp or executable selection.

`catallax-verify replay QUESTION.json --out DIR` reads this format, binds the artifact directory and executes the same adapter as `stream`. Every completed exchange also writes its portable question to `question.json`. The batch driver's `run` and `pair` read portable questions and preserve their recorded allowance instead of substituting the command's default. A failing feature can be exported as a prefix only if the application originally ran that prefix; changing the evaluated recipe can change work and outcomes.

Replay equality means the same published geometric manifest, strict STEP bytes and complete-request work count on the same kernel revision and allowance. Wall times are observations, not part of equality. Application command history, screenshots and UI state remain the application's responsibility.


## Work policy

Each `Decider` and `Work` cancellation checkpoint costs one unit. Accepted arithmetic reservations also cost their existing deterministic `Work` amount. These charges share one thread-local request scope across every decider, including deciders created by recipe and comparison evaluators. Failed reservations latch exhaustion. The top-level publisher checks that latch even if a lower layer catches a refusal. Existing per-decision precision and work limits still apply.

Each request evaluates on a fresh thread with an 8 MiB stack inside its persistent worker process. That thread alone charges work, fills the request's proof caches and changes the model. The kernel's other threads compute ahead of it on copies, and it adopts their records in order at the charge the work would have cold ([RUN-AHEAD.md](archive/RUN-AHEAD.md)). The manifest, the operation log, the work count and every file byte are the same at any thread count. The STEP export uses every available core; `catallax-verify --threads N stream` or the `CATALLAX_THREADS` environment variable forces a count, and one thread starts no worker. `CATALLAX_RUN_AHEAD=loops` also hands the Boolean's loops to the other threads, which is slower today and off by default. Thread teardown discards thread-local intersection caches, so a previous request cannot change expression sharing or charged work. Driver workers are separate processes that answer separate requests. A worker pinned with `--cores` has one core, so its kernel has one thread; unpinned workers get an equal share of the allowed cores each, recorded as `kernel_threads` in `config.json`. Wall time includes thread startup and teardown. Only complete external artifacts are cached between requests. This policy bounds accounted work, not CPU instructions or maximum elapsed time. Uninstrumented arithmetic between checkpoints may still be slow. Those are performance bugs to measure, not grounds for a time-dependent geometric answer.

## Driver and evidence

The executable `.claude/skills/verify-catallax/scripts/control-catallax.py` documents commands through `--help` and subcommand `--help`. It supports `doctor`, `run`, `compare`, `report`, `pair`, `legacy`, `parts` and `cleanup`, each with JSON output. Inputs and evidence are runtime paths. The repository contains no private corpora.

Cache keys include executable SHA-256, source, canonical problem, allowance and request version. Entries contain input, response, manifest, optional STEP and file hashes. Hash validation precedes reuse. Completed entries are checkpoints; an interrupted request is recomputed. Runs preserve input order and duplicate occurrences. `--fresh` bypasses reuse for independence and load tests. Cached wall times are labeled and must not be treated as fresh measurements.

`compare` checks identical ordered inputs, geometric manifests excluding `stats`, build identity and opt-in `face_measurements.display.first_mesh_ms`, and exact STEP bytes. Refusals remain visible by stable code. `report` separates outcome counts from slow cases grouped by operation, operand kinds and outcome cause. These groups identify follow-up profiling work; they are not measured call-stack attribution.

`pair` keeps both binaries alive, pins them to the same core, alternates AB and BA, records one warmup then repeated uncached pairs, and retains every response. Each pair records `load_average_before` and `load_average_after`; these are the operating system's one-, five- and fifteen-minute averages, not per-process CPU measurements. `legacy` measures the original process-per-question path. Record affinity, build hashes, machine contention and full elapsed run time alongside results. Compare correctness before interpreting timing deltas.

## Target-part scoreboard

```sh
python3 -B .claude/skills/verify-catallax/scripts/control-catallax.py parts parts \
  --binary target/release/catallax-verify --out /tmp/catallax-parts \
  --max-work 1000000 --core 2 --occt-python /tmp/occt/bin/python --json
```

Use an allowed core from `doctor`, or omit `--core`. Install `cadquery-ocp` in a scratch virtual environment outside the repository for `--occt-python`. A missing binding is `step.binding-unavailable`, not a passing check. OpenCASCADE never runs inside the kernel or becomes a runtime dependency of Catallax.

`parts` reads every recipe recursively in filename order and writes `parts.json` with format `catallax-parts/1`. Each row retains the relative `recipe_file`, SHA-256, name, and complete independent `recipe`, `field` and `compare` responses, including work, wall time, refusal codes and operation logs. All three adapters run even if one refuses. The report is checkpointed after each completed row; its request, response, manifest, log, portable question and any STEP remain under `cases/`. Runs are fresh, not cached.

`parts/edit-checks.json`, format `catallax-part-edits/1`, is a specification rather than a recipe. Its `cases` map relative recipe filenames to edits with `step`, a nonempty `path` of object keys or array indices inside that step, and an exact numeric string `value`. The report rebuilds the complete edited recipe through `name-edit`, saves its full exchange artifacts under `edit/`, and adds `edit_check` to the row. P0/seam changes cylinder `a` height 10 to 12, separating merged caps; P1 changes boss radius 8 to 9; P2 changes chamfer setback 1 to 0.75; P4 changes shell thickness 2 to 1.5. Other rows report `names.no-edit-specified`. `edit_failures` counts failed or invalid checks and makes the command exit nonzero. Waiting checks stay visible without claiming the roadmap exit.

Configured name-edit checks run and checkpoint before display or sampled comparison. The top-level `edit_checks` map retains each completed check even if an unrelated geometry row is still running. Report `status` is `running`, `completed` or `interrupted`; partial reports do not imply completed geometry coverage. When request exhaustion removes the nested naming report, the checkpoint retains the refusal and first `blocked_operation` from the operation log. The allowance is unchanged.

`parts --edits-only` runs only configured edits, without display, STEP or comparison. Repeat `--part RELATIVE.json` to select recipes; every explicitly selected recipe must have a configured edit. Its report has `scope: "parameter-edit names only; no geometry scoreboard"`, empty `cases` and `columns`, and the checkpointed `edit_checks`. In this mode `edit_failures` counts every non-passing B-rep check, including waiting, and makes the command exit nonzero. The separate `name-stability.yml` workflow runs complete P1/P2/P4 edits at 100M work units. It does not raise the 1M geometry scoreboard allowance or qualify latency, display, STEP or SolidDraft interaction.

For each exported STEP, a separate process opens the file in OpenCASCADE, transfers its roots, checks validity without repair, compares unique face count and records imported volume. The STEP hash and binding version accompany the result. `step_check.status=passed` covers import, topology and face count only. The recipe adapter does not measure kernel volume; `volume_comparison` explicitly reports `step.kernel-volume-unmeasured`. No volume-deviation or full target-part acceptance claim follows from a passing import. No STEP is `step.no-export` with its build refusal, not a silently skipped part.

For a decimal-collapsed planar wire gap, or a planar step or wedge narrower than
the shortest readable edge, the exact model and its manifest counts stay unchanged
while STEP topology is repaired within the existing tolerance.
Only such exports also write `step-regularizations.json`, format
`catallax-step-regularizations/1`. It records the file's `faces`, `edges`,
`vertices`, total `max_deviation_mm` and a `regularizations` array of model face,
edge and merged-face handles with each whole-gap displacement bound and the
`removed_faces` and `removed_edges` that repair took out of the file. A repair
that follows another can name a face or edge an earlier repair made in the
writer's copy rather than a model handle.
Bounds in this diagnostic sidecar are exact rational strings. The scoreboard
uses its exported face count for native import, otherwise the model face count.
Stale sidecars are removed with stale geometry on rebuild or refusal.
The standalone OpenCASCADE regressions in `tools/step-regressions` run in the
required `check` workflow, including the captured slot cut, its earlier union
prefixes, axis/order variants and resolvable-gap controls.


The report labels machine load and affinity. Shared-machine observations are not quiet-core speed evidence. `application_check` remains `parts.application-loop-required`; the scoreboard does not pretend to have edited a part in SolidDraft. Sampled comparison still is not a global geometric certificate. Nonzero exit reports invalid input, internal error, proven comparison disagreement, a failed STEP import or a failed/invalid name edit; ordinary coverage refusals, waiting edits and unresolved comparisons stay visible without making report generation fail.

`.github/workflows/parts.yml` runs this report on `main` and relevant pull requests at a fixed 1,000,000-unit allowance and uploads the full bundle, even on failure. It is a diagnostic workflow separate from the full-suite `check` gate. Checkpoint reports use the same explicit allowance so a coverage refusal is never mistaken for impossible geometry.

### Released-tool head-to-head

`control-catallax.py head-to-head` adds a development-only `catallax-head-to-head/1` report beside the existing scoreboard. It uses the `catallax-cli` example `head_to_head`, not an application or kernel runtime entry with added measurement. The [rerun guide](../.claude/skills/verify-catallax/scripts/head-to-head/README.md) defines installation, pinned reference release, authored P0–P5 scripts, matched pairs, phase scopes and independent property and STEP checks.

The raw report retains construction, complete recipe edit, display, requested measurement and export phases, refusal timing or its explicitly scoped upper bound, work and operations rebuilt. Missing reference work counters remain null. It preserves incorrect answers, failed commands, incomplete requests, missing names and unavailable checks rather than omitting targets. OpenCASCADE independently constructs the reference geometry; its numerical comparisons and sampled membership checks are diagnostics, not kernel certificates. A completed report is not a claim that every target built or met its click budget. `correctness_failures` makes detected property, STEP, membership and name failures return a nonzero command status while retaining the report.


## Independent recipe-prefix construction

`catallax-verify [--threads N] steps RECIPE --max-work UNITS` emits
`catallax-independent-steps/1`. It builds every body-valued prefix separately
in each kernel, with that unchanged allowance per prefix and kernel. Rows
retain reference steps, built face candidates, empty status, deterministic
work and the original typed refusal with the first blocked step. No B-rep
result is converted into the field answer. This table is construction
coverage; it makes no sampled or global agreement claim. Imports need source
bytes through the library `independent_steps` API; this file-only command
supplies none. See [the M18 note](archive/M18-NATIVE-FIELDS.md).
