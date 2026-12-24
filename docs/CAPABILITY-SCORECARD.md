# Capability scorecard

This document sets the rules for measuring what Catallax can do. The unit is a specified job completed correctly. The 61 lines of [COVERAGE.md](COVERAGE.md) stay as the index, and the published recounts and the D1 series stay as they are. Half points are retired as the engineering progress measure. They remain in COVERAGE.md as a public comparison.

The tooling is in [tools/capability](../tools/capability/README.md). The line register is [tools/capability/contract/register.json](../tools/capability/contract/register.json).

## Why the unit changed

A 0.5 on the rubric can mean a working special case or a general library with one refusal left. An accurate refusal, a timeout, a wrong solid and an untested domain can leave the same score. The rubric gives a public API, a family of algorithms and a drawing integration one vote each, and nobody sampled a workload to set those weights. So the rubric cannot say whether a week of work moved anything. The v0.7.0 census is the example: 255 more files opened as complete solids, and not one of them reached a checked export.

The scorecard counts jobs instead. A job either passed every check its manifest declared before the run, or it did not, and the reason it did not is kept.

## Jobs, variants and cells

A job is one immutable request with its preconditions, its intent (positive or negative), the observations it must produce and how they are judged. A base shape and its required transforms or edits form one family, and every variant must pass for the job to pass. The per-variant verdicts are kept so pose sensitivity stays visible. Many samples of one surface, many bodies in one file or many copies of a box are one job, not many.

Each job belongs to one primary capability line and one cell. A cell is one combination of operation, input family and difficulty (ordinary, boundary or near-degenerate, compound or edited). The register declares every cell of a line before any job is scored. Secondary tags may let one line read another's results, but a job is never scored twice.

Every job is frozen in a manifest before the run, with its inputs or generator parameters, the truth and how it was derived, tolerances, the expected witnesses, work and time budgets, provenance and licence. The SHA-256 of a job's canonical JSON is its replay key. The manifest has its own digest, and every record names both.

## Verdicts

Each job gets exactly one verdict:

| Verdict | Meaning |
| --- | --- |
| pass | The kernel answered every variant and every declared check passed. |
| wrong | The kernel answered and at least one check failed. For a negative job, the kernel accepted input it should have refused. |
| refusal | The kernel refused a feasible positive job, or refused a negative job with a code other than the one specified. A later stage of a workflow or exchange job that refuses, such as Catallax's own reread of its export, also makes the job a refusal. |
| limit | The work allowance or the memory guard stopped the job. |
| timeout | The wall-clock deadline stopped the job. |
| crash | A panic, an internal error, a nonzero exit, a signal or a missing response. |
| unjudged | The kernel answered, but a declared check did not run, could not decide, or the harness failed. |
| not run | No record exists for the job. |

A check records pass, fail, refused or indeterminate. Refused means the stage the check covers was refused by the kernel. When variants disagree the verdict is the worst one, in the order of the table after pass: wrong, crash, timeout, limit, refusal, unjudged, not run. Missing evidence never passes. A record without one of the declared checks is unjudged, so an empty list of failures cannot count as a pass.

A refusal on a feasible input never earns a pass. A negative job passes only when the kernel refuses with the named code and writes no output. Accepting an infeasible input is a wrong answer.

Each count row prints P/N together with every other verdict. U is the number of unjudged and not-run jobs. The evidence bounds are P/N to (P+U)/N, and evaluated coverage is (N-U)/N. These bounds describe this manifest only. They are not confidence intervals and say nothing about files or parts outside it.

## Lines

A line's number is the unweighted mean of its cells' pass fractions, printed with the worst cell and the raw counts. The pooled pass fraction is printed beside it. With 90 of 100 box jobs and 1 of 10 spline jobs passing, the balanced figure is 50%, the pooled figure is 82.7% and the worst cell is 10%.

A declared cell with no jobs is unmeasured, not 0 and not 100. Any unmeasured cell withholds the line number. The scorecard then shows the measured cells and names the missing ones. A line with no populated cells is listed as unmeasured. The register freezes the roster, and only a new register version can change it.

The seven user areas are reported separately. There is no overall percentage.

## Three views

The scorecard keeps three views and never averages them.

1. **Kernel operations.** One job is one operation on prepared input.
2. **Complete edit workflows.** A job runs a part through build, validate, select or edit, regenerate, display, export, reopen and consume, as far as its contract promises. The view prints cumulative survivors per stage and the pass rate among the jobs that entered each stage. Name and reference survival are reported separately. A later failure does not erase an earlier stage that was proven on its own.
3. **File exchange with named readers.** For each file the view shows admission of the original, independent fidelity checks, export, Catallax's own reread and each named external reader, raw and healed. A compatibility claim for a named reader needs that reader. A reader result cannot by itself grant or remove geometric truth.

## Blocking and promotion

A wrong answer or a crash blocks promotion whatever the averages say. Comparing two revisions pairs jobs by ID and digest on the same manifest. The comparison prints gained passes, lost passes, changed failures and the first failing stage of each changed job. A new wrong answer or crash blocks promotion. A lost pass, or a previously passing job that is now unjudged, blocks it unless a [trade-off entry](BUILDING.md#replacing-older-methods) explains the loss. Work rises above 10% on paired jobs are listed for review.

Known failures stay visible with their witnesses and unchanged expected truth. A wrong result is not safe because it is known. Historical results are never backfilled as measured scores, and the old recount stays beside the new series.

## What counts as a correct answer

Each check records its oracle, method, scope, measured value with units, budget, maximum error and witness. The required evidence is fixed in the manifest before answers are collected.

| Job | Evidence for a pass |
| --- | --- |
| Exact or constructed geometry | Independent rational, implicit or closed-form evaluation, the expected components, trims, orientation and incidence, and operation-specific witnesses. For intersections every branch, isolated point, overlap, endpoint and both inclusions. A small residual on the curves returned cannot detect a missing loop. |
| Approximate geometry | An independent interval enclosure, or adaptive subdivision with a certified remainder, on both directed distances and on the normals or curvatures the job requires. Dense samples can show a failure. They cannot certify a global maximum, so a sample-only result is a separately labelled sampled check. |
| Solid operation or edit | An oriented closed manifold where required, positive material, correct shells, voids and components. Local cuts and signed membership on both sides of changed faces, volume, centroid and inertia where known. An edit must change the intended region, keep unaffected material and keep specified references. |
| Real STEP import | The source parsed independently for units, products, placements, occurrences, bodies and trims. Properties recomputed on the admitted body without using kernel-reported numbers. Structure, topology and local witnesses must agree. Properties are necessary when they can be trusted, never sufficient. |
| Export and round trip | The original, the written file read by a different implementation, compared with the original truth, and separately Catallax's own reread. The Part 21 graph and decoded geometry are inspected before any healing. A reader and writer that agree with each other cannot pass on a self round trip alone. |

Rules for oracles:

- A check must not call the code under test. Reading the kernel's output files is allowed. Calling a kernel function to decide whether its own output is right is not.
- Two front ends to OpenCASCADE, such as OCP, CadQuery or an OpenCASCADE-backed translator, are one reader family, not two votes.
- For generated cases a sound analytic proof plus the mandatory structure checks decides correctness. A failed third-party read then marks interoperability red without overturning the analytic result.
- For real files of unknown geometry the claim is narrow and named, such as "inventory, placements and sections verified", with a separate unknown-global-fidelity flag. No credit is given for unverified global equivalence.
- A sound counterexample outranks any majority. When checkers disagree without one, the job is unjudged and its artifacts are kept for a minimized regression.
- When only a healed read matches, the result is recorded as recovered, not as raw fidelity.
- A tessellation is never independent proof of exact geometry.

## The independent oracle

The checks live in [tools/capability/oracle](../tools/capability/oracle). They are Python standard library code that reads the kernel's output files and never calls Catallax. The oracle is a reader family of its own, separate from OpenCASCADE. `VERSION` in its package names it, every record carries it, and two scorecards graded by different oracles cannot be compared.

| Check | What it decides |
| --- | --- |
| `kernel-properties`, `kernel-topology` | The kernel's reported volume, area, centroid and inertia enclosures against the closed-form truth, and its reported topology counts. |
| `step-structure` | Units, solid and void counts, closed shells, the recorded uncertainty and, where required, pcurves on seam edges, read from the Part 21 graph by the oracle's own parser. |
| `step-mass` | Volume, area, centroid and inertia integrated from the exported exact faces with Green's theorem, at two quadrature resolutions, against the truth within the frozen budget plus the file's curve tolerance. |
| `step-closure` | The flux of the constant fields through every shell is zero and the three volume integrals agree. |
| `step-orientation` | Points just inside and outside each face, along its outward normal, are in and out of the truth solid. |
| `step-containment` | Fixed witness points well inside and well outside the truth are classified the same way by ray parity on the exported B-rep. |
| `ssi-coverage`, `ssi-spurious`, `ssi-topology`, `ssi-accuracy` | Every corpus truth branch and point is covered, nothing lies off the truth, components and free ends match, and output points lie on both exact surfaces. |
| `display-mesh`, `names`, `self-reread` | The display mesh volume and vertices within the proven deviation of the truth, edit names kept, and Catallax's own reread of its export. |

The integrator evaluates planes, cylinders, cones, spheres, tori, linear extrusions of circles and ellipses, and lines, circles, ellipses, parabolas, hyperbolas and B-spline curves. Any other entity makes the check indeterminate, so the job is unjudged, never passed. The integral is a converged numerical evaluation of exact geometry, not an interval enclosure, so these records say `certified: false`.

Closed-form truths come from [solids.py](../tools/capability/oracle/solids.py): regions of segments, arcs and ellipses swept as prisms, revolutions and sectors, with moments from Green's theorem, and set operations for membership. Truth never comes from Catallax output. The oracle's own tests check it against the step-conformance parts' published truths and against planted defects.

## Tolerance contract

Lengths are in millimetres, angles in radians, mass properties at unit density, and transforms in a declared right-handed frame. Exact inputs are stored as integers, rationals or decimal strings.

Analytic jobs require exact identity where it is promised. Otherwise each budget is frozen before generation. For ordinary synthetic solids between 1 mm and 100 mm the starting budgets are 1e-6 mm for lengths, 1e-6 rad for normal angles, and max(1e-10 L^k, 1e-8 |reference|) for scalars, where L is the declared characteristic length and k is 2, 3 and 5 for area, volume and unit-density inertia. Dimensional budgets scale with similarity transforms. Near-zero features get smaller local budgets, and topology is checked on its own. Fit and offset jobs use the error they request, and stricter existing gates stay.

An external file gets a per-case budget from the trusted uncertainty of its source, its rounding and its intended use, with a fixed maximum. Above that maximum the job is a tolerant recovery job, not a loose exact pass. An exporter's inflated tolerance is never the acceptance budget.

For a measured error interval [lo, hi], hi at or below the budget passes, lo above the budget fails, and anything else is refined up to the frozen work cap and then left unjudged. A query inside its specified boundary band must give the named boundary answer or a bounded answer. A guess of inside or outside is not a pass.

## Corpus and controls

The manifest records input bytes or the generator version, parameters and seed, the truth implementation and its version, provenance, licence, cell, difficulty, tolerances, witnesses and budgets. Truth is derived from dimensions, never from the last release's output. Minimized bug cases are kept for good. A valid but difficult case needs a feasibility witness before anyone may call it impossible.

Variants use base, translated, rotated and scaled poses and representation-equivalent forms. The matching property laws are checked: distance scales by s, area by s squared, volume by s cubed and inertia by s to the fifth about the moved centroid.

Splits between regression and held-out jobs follow shape lineage, not files or poses. A held-out job used to tune a fix becomes regression evidence.

The harness must show that it can fail. A defect control mutates a known good output, for example by removing one occurrence, inverting a void, flipping an inner trim, shifting a hole without changing its volume, swapping inch and millimetre units, detaching a pcurve, inflating the recorded tolerance or forging a reported property. An equivalence control makes a change that must still pass, such as splitting a seam, reparametrizing a curve with its sense corrected or renumbering entities. The harness must reject every applicable defect, name the stage that caught it, and accept every equivalent form. An oracle change gets a new version, and both revisions are regraded with the same oracle.

## Historical receipts

Existing receipts are ingested read-only and labelled historical: the P1 census of the Phase 6 baseline and v0.7.0, the 26 edit chains of the v0.7.0 comparison and the SSI corpus scores. They are not fresh runs of this suite. The first acceptance test of the reducer is that it reproduces these receipts exactly:

- P1, same 3,000 inputs and source hashes: 2,469 files full in both runs (841 checked, 1,616 invalid after the builder, 8 export refusals, 4 memory stops), 261 newly full (255 invalid after the builder, 3 export refusals, 2 timeouts, 1 memory stop), 6 lost full (all opening timeouts) and 264 full in neither. All 822 baseline passes survive and the 19 new passes were all full before and failed the builder.
- P1 at v0.7.0: 841 of 3,000 reach a checked export, 841 of 2,730 admitted files convert, and 841 of the 2,706 OpenCASCADE cohort count toward D1, 1,189 short of its 2,030 target.
- Edit chains: Catallax passes 20 of 26 (11 of 13 P0 to P5 chains, 0 of 3 phase 2 targets and 9 of 10 census parts).
- SSI corpus as given: 63 of 119 answered, 63 of 95 evaluable pairs and 24 of 119 blocked by input handling, with no wrong answers.

## Tiers

| Tier | Jobs | When it runs | Where | Budget |
| --- | --- | --- | --- | --- |
| Fast | 64 positive jobs in 172 variants, 8 defect controls, 3 equivalence controls | Every pull request and every push to main | GitHub-hosted, one job | About 4 minutes after the build |
| Nightly deep | The fast jobs plus slow, spline and full-corpus jobs | On a schedule and by manual dispatch | GitHub-hosted, sharded | About 30 minutes |
| P1 census | 3,000 private STEP files | Only on request | A private host | About 12 hours |

[generate.py](../tools/capability/generate.py) writes both manifests from closed-form truths and the vendored corpora, and a test fails when the committed manifests differ from what it writes. [run.py](../tools/capability/run.py) drives `catallax-verify stream` and the SSI runner, grades every variant with the oracle, writes one record per variant and keeps the kernel's answers, so `--regrade` can grade them again with another oracle version without running the kernel.

The fast tier covers S1, S2, F1, F4, F5, E1, E4, E5, X2, I1, I2 and I4, each in base, turned and scaled poses (four poses for SSI pairs), plus four edit chains through build, edit, regenerate, display, export and reopen. Its controls run on the outputs of the same run, so they add no kernel time. On a 4-core machine the kernel work takes about 100 worker-seconds and the whole run about one minute.

The nightly tier adds the slow Steinmetz intersection, the spline STEP imports and the other 107 pairs of the SSI corpus, fetched at the pinned commit whose case hashes [data/ssi-corpus-index.json](../tools/capability/data/ssi-corpus-index.json) records. It runs in four shards on GitHub-hosted runners after one build job, then merges the records into one scorecard and pairs it with the previous night's. Deep-only jobs get a 120-second deadline, which the 100M work allowance reaches first on a GitHub-hosted runner, so whether a job ends as a limit or a timeout does not depend on the host's speed. A run on GitHub-hosted runners took about 10 minutes: 7 for the build and under 3 for each shard. The slowest job that reached its work limit took 59 seconds.

Two SSI cases state a nominal answer that their written input does not have. For `c2n_quartic_contact_parabola` the oracle proves it: both written sheets are graphs over the same affine grid, and after dyadic splits every Bernstein coefficient of their exact rational gap is positive, the smallest being 2263/409600000000000000000. Only an empty answer passes that job. For `y23_t6_ex4_tangential_point` the written patches are about 5.9e-17 apart, which no sampled check here can settle, so the manifest marks the case disputed and its checks stay indeterminate. Runner input refusals, such as closed spline directions whose written end rows differ, are also unjudged, never passed.

The fast tier is a shadow check. It does not block a merge, and the paired comparison with the latest main run is shown in the job summary. It qualifies to become a required check after ten consecutive main runs in which every control behaves, every job keeps its verdict and the run stays within its budget. A maintainer makes it required; the suite does not.

```sh
cargo build --locked --release -p catallax-cli --bin catallax-verify -p catallax-intersect --example ssi_case
python3 -B tools/capability/run.py tools/capability/manifests/fast.json --binary target/release/catallax-verify \
  --ssi-runner target/release/examples/ssi_case --out "$OUT/run" --workers 4 --controls
python3 -B tools/capability/capability.py reduce tools/capability/manifests/fast.json "$OUT/run/records.jsonl" --out "$OUT/card"
```

## The P1 census profile

The full P1 census is a replayable, versioned profile, [tools/capability/census/p1.json](../tools/capability/census/p1.json). No release rule, schedule or pull request starts it. It runs when someone asks for it, with the command below on a private host that holds the sources, and takes about twelve hours.

The profile pins the source-hash manifest, archive and selection hashes, and the parameters the Phase 6 baseline and the v0.7.0 recount set by editing scratch copies: no practical work cap (`u64::MAX` for opening and for the aggregate export), a 600-second deadline per file covering opening, export and the independent check, one kernel thread, the 6,144 MiB memory guard, and a fresh OpenCASCADE reference probe per file with its own 600-second deadline. The observer takes the work limit as `--work-limit=N`; its default is unchanged. The frozen collector is never edited: `p1.py` applies the documented Phase 6 changes to an in-memory copy and stops when any of them no longer matches exactly once.

```sh
python3 -B tools/capability/census/p1.py select --members ARCHIVE_DIR --out SOURCES
cargo +1.99.1 build --locked --release -p catallax-import --example opened_import
python3 -B tools/capability/census/p1.py run --sources SOURCES --observer target/release/examples/opened_import --out ROWS --observers 4
python3 -B tools/capability/census/p1.py merge --rows ROWS --out results.csv
python3 -B tools/capability/census/p1.py compare docs/evidence/v0.7.0-p1.csv results.csv
```

`merge` writes two files. `results.csv` keeps the published columns, so the D1 series continues unchanged. `exchange.csv` holds the file-exchange verdict below for every file.

`select` recovers the 3,000 sources and checks every hash. `run` writes one row per file atomically, so a stopped run resumes where it left off, and `--shard K/N` splits the run across hosts. `merge` refuses rows written under another profile version and anything but the exact 3,000 model IDs and source hashes. `compare` prints the same paired transition and population tables as the historical receipts. Publish only model IDs, hashes and counts.

A change to any recorded parameter is a new profile version. Rows from two versions never merge, and a comparison across versions says so.

### File-exchange rule

The strict raw OpenCASCADE builder check also rejects most of OpenCASCADE's own re-exports of the files it reads as valid solids, while very few of those re-exports fail its default transfer. A check the reference kernel's own writer fails cannot be the pass predicate for exchange. A file passes the file-exchange rule ([exchange.py](../tools/capability/census/exchange.py)) when all of these hold:

1. Catallax admits the complete source.
2. The export is the source document with every occurrence and placement.
3. The same default OpenCASCADE transfer, with no explicit fix, succeeds on the source, on Catallax's export and on OpenCASCADE's own re-export of the healed source. Each gives a valid whole, valid solids and no free non-solid topology.
4. Catallax's export matches the source within a budget frozen from the source alone: the same numbers of solids and cavities, volume and area, two-sided boundary deviation and fixed inside/outside witnesses.

A source the default transfer cannot read is not applicable. A failed OpenCASCADE re-export, a timeout or a fidelity measurement that did not finish is unjudged, never a pass. Explicit healing is reported for the source and the export with their tolerance growth, and never credited. The length budget is the largest of ten times the source's largest vertex or edge tolerance, 1e-6 of its bounding diagonal, and 1e-6 mm. Volume and area budgets follow from it and the source area, as `p1.json` records.

The raw builder result stays beside the rule as a named portability stress test. It is the `catallax_checked_solid` column of `results.csv`, the published D1 series, which stays unchanged. Neither a healed read nor a raw failure on its own establishes geometric fidelity.

## Bar status of the 61 lines

The register gives each line one of three marks:

- **M**: the full bar is missing today. The bar below is proposed.
- **B**: a bar is written but needs a bounded domain, tolerances, a fixture list or an oracle before it can be run.
- **T**: the bar can be tested as written or through the contract it cites.

| Mark | Lines |
| --- | --- |
| M (24) | C1, C2, C3, C4, C10, C11, I2, I5, I6, S1, S2, S4, F1, F2, F3, F11, X1, X2, X3, X4, X5, X6, Q2, Q3 |
| B (35) | C6, C7, C8, C9, C12, I1, I3, I4, S3, S5, S6, S7, F4, F5, F6, F7, F8, F9, F10, E1, E2, E3, E4, E5, E6, E7, E8, E9, X7, X8, Q4, Q5, Q6, Q7, Q8 |
| T (2) | C5, Q1 |

A line is full under these rules when every mandatory positive, transform, edit and negative job in its frozen deep matrix passes, along with its named regressions. That means no wrong or refused feasible jobs, no timeouts, no unjudged results and no skipped cells, and any required external evidence exists. Legacy bars keep their stronger obligations, including census, integration and resource gates. This is finite conformance on a stated matrix, not proof for any geometry. Nothing here promotes the public rubric.

## Proposed full bars for the 24 lines without one

These are proposals for the owner to adopt or change. They set what the deep matrix must contain. The short names below mean:

- **P** profiles: line polygons, circular arcs, ellipses and rational spline profiles, simple and with an inner loop where feasible.
- **A** analytic surfaces: plane, cylinder, cone, sphere and torus.
- **R** spline patches: planar and non-planar, rational and polynomial, single and multiple spans, trimmed and periodic where applicable.

"Check the solid" means the independent material, topology and edit checks of this document, not a non-empty result.

| Line | Who needs it and what half credit hides | Proposed full bar |
| --- | --- | --- |
| C1 | Exact design curves. Conic intersection tests do not cover construction, trims or singular inputs. | Construct lines, circles, ellipses, parabolas and both hyperbola branches in local and moved frames. Trim, reverse and intersect them with known lines, including tangent and disjoint cases. Keep exact implicit loci, endpoints, orientation, tangents and root multiplicity. Reject degenerate axes. |
| C2 | Editable freeform curves and faces. An example that uses rational definitions is not an exactness test. | Curves and tensor-product surfaces of degree 1 to 5 in each active direction, with unit and unequal positive rational weights, repeated knots, clamped and periodic. Match independent homogeneous de Boor or Bernstein values and one-sided derivatives exactly at rational endpoints, knots and interior stations where defined. Test continuity. Reject invalid knots and zero denominators. |
| C3 | Stock solids, analytic holes and turned faces. Stock solids hide seam, pole and carrier errors. | Every A surface and the elliptic cylinder, full and trimmed, in tilted frames, across seams, sphere poles and the cone apex. Match implicit equations, parameter inversion modulo periods, normal orientation and exact known plane sections. Singular normals are reported as undefined. Reject invalid radii. |
| C4 | Sketch geometry; the solver and UI are separate. Supported constrained examples do not cover both branches. | Lines, arcs, tangent arcs, trims and 2D fillets on line and line, line and arc, and arc and arc, in both senses, inner and outer, with multiple solutions. Select by the declared side or pick. Check endpoints, radius, tangency, closed-loop area and that an edit can be reversed. Refuse an impossible radius without changing the sketch. |
| C10 | Skins and sweeps. Progress on guided lofts does not move the score. | Skin 2, 3 and 5 open and closed sections with zero, one and two compatible rails. Sweep open and closed P sections along straight, arc, spline and helical paths. Check stations, rails, the specified frame, boundaries, seam continuity and the absence of folds. Diagnose incompatible rails. |
| C11 | Finishing boundaries. One rational extension says nothing about projection branches. | Trim and extend conic and spline curves and A and R faces to known boundaries. Project lines, conics and splines normally and along a direction onto A and R surfaces. Return every specified branch across seams with correct extents and bounded pullback. Keep the original domain and promised continuity. Tell a miss, a tangency and an ambiguity apart. |
| I2 | Intersecting design and freeform faces. A spline top cut is a narrow proxy. | Cross each R kind with every A surface in both orders. Include empty, transversal, tangent, multi-loop, boundary and seam, isolated contact and coincident subsets where feasible. Return all correct components and only those, with paired pcurves, endpoints, orientations and certified residuals. |
| I5 | Trimming and selection. Curve-surface evidence hides gaps in curve-curve intersection. | Lines, conics and splines pairwise in 2D and 3D, and each against A and R. Test skew curves, repeated roots, endpoints, overlaps, spans inside a face, trimmed-away and empty results. Match complete parameter sets, multiplicity, overlap intervals and spatial witnesses. |
| I6 | Section cuts for drawings and machining. An inclined plane is not a curved sheet. | Plane, cylindrical and R cutters on analytic, spline and mixed solids with cavities and disjoint components. Check exact section curves where representable and certified curves otherwise, loop nesting, contact and cap orientation, section areas and the mapping to original faces and edges. Require kernel curves, not mesh contours. Q7 owns use in the application. |
| S1 | Starting a part. All five primitives exist but nobody grades where they stay valid. | Construct the block, cylinder, sphere, cone and frustum, and ring torus at small, ordinary and large scales in arbitrary placements. Check the solid, analytic carriers, seams and poles, exact section profiles, bounds, volume and centroid. Reject nonpositive dimensions and inadmissible degeneracies. |
| S2 | Adding and removing material. Supported conic cases do not show that set operations are right. | Every unordered pair of S1 solids under union, intersection and subtraction in both orders. Disjoint, nested, coincident, partial, tangent and face-sharing configurations, including skew axes. Match regularized set membership, components and voids, section loops and volume identities. Empty results and non-manifold contacts follow the declared regularization contract. |
| S4 | Working with several bodies. Shared STEP definitions are not a copy or edit test. | Create parts with 2, 3 and 10 bodies, copy them, move and rotate copies independently, combine selected subsets and edit one copy. Check occurrence transforms, shared against independent identity, the exact resulting material, unaffected siblings and stable selections after replay. |
| F1 | Prismatic features. All three extent types exist but profiles that interact are not graded. | Every P profile with blind, unequal two-sided and through-all extents, as new body, add and cut where applicable, in both directions, in oblique frames and on several target bodies. Check the solid, swept area times depth where applicable, entry and exit sections, retained holes, target selection and depth edits. Reject a zero extent. |
| F2 | Turned parts. Full and partial examples hide axis and seam handling. | Every P profile with full, quarter and non-quadrant partial revolutions in both senses, including off-axis, touching-axis and valid holed profiles. Check the solid, an independently integrated volume, meridians, radial caps and full seam closure. Reject profiles that cross the axis and overlap themselves. |
| F3 | Repeated holes and features. Successful instances do not prove handedness or regeneration. | Linear patterns in one and two directions, full and partial circular patterns and mirrors, of bodies and of cuts. Counts 1, 2 and 7, rotated frames, touching and separated instances. Check the exact multiset of transforms, handedness, no duplicate instance at 360 degrees, the material union, count and spacing edits, and refusal of invalid counts. |
| F11 | Profile support across features. Selected examples hide missing combinations and can double count. | All ellipse and polynomial and rational spline rows of F1, F2 and F6, including mixed boundaries and inner loops, plus every P profile with taper, sweep and curved or next-face extents. Reuse the primary job results. No duplicate jobs or points. |
| X1 | Delivering a usable STEP file. Named successful exports hide invalid geometry and missing occurrences. | Export every generated S1 to S4 class and mixed edited fixtures, including cavities, seams, trims, shared instances and unit changes, in each claimed STEP writing profile. Require independent truth for the file graph and the material, Catallax's own reread, a drift check on a second write and read, and at least one corroborated independent downstream read without repair. Publish compatibility per reader. Require no loss on D1. |
| X2 | Opening real solids. Admission and a successful onward transfer are conflated today. | Pass the independent AP203, AP214 and AP242 matrices for solids, multiple roots, tolerances, placements, rational geometry and voids, plus a frozen panel of real files with known truth. For the legacy parity constraint, admit complete-source solids on all 2,706 fixed reference IDs with corroborated inventory and local fidelity on each and no known wrong material, and keep the D1 checked-export floor separately. Report the other 294 files without changing the cohort. This is a proposed full benchmark, not today's D1 goal and not proof of whole-file equivalence. |
| X3 | Legacy IGES clients. More entities and styles do not prove both directions work. | Read and write trimmed analytic surfaces including spheres and tori, rational curves and surfaces, revolutions, open and closed shells, several bodies, colours, layers and units. Include all seven P18 files. Check geometry, trims, topology and attributes independently, through read, write and a read by another implementation, and through Catallax's own reread. |
| X4 | Controlled repair. An accepted gap may close the wrong feature. | Inject gaps, reversed loops, short edges, seam errors and mismatched trims at 0.5, 1 and 2 times each declared repair limit. Restore the known original within budget when the repair is unique. Keep nearby holes and voids, log displacement and changed topology, and refuse ambiguous or out-of-budget repairs. Require X2's real-file parity on pristine and repaired inputs together, and report unassisted and repaired results separately. |
| X5 | Printing and downstream meshes. Carried-forward evidence hides format and scale errors. | Decode STL (ASCII and binary), OBJ and 3MF independently for curved, holed and multi-component parts. Require the correct scale under the declared unit convention, orientation, watertight components, chord and angle bounds, and the transforms and materials each format promises. Invent no metadata for STL. |
| X6 | Using a scan or mesh as material. Admitting a closed mesh does not make it editable. | Import closed oriented convex, concave, multi-shell, cavity and multi-component triangle meshes through each advertised input format. Check the solid against the polyhedral volume, winding and local sections, then cut it and reopen it. Classify open, inverted, non-manifold, self-crossing and zero-area inputs explicitly. Fill nothing silently. |
| Q2 | Mass and balance for manufacturing. A few volume results can hide centroid and inertia bugs. | S1 solids, composites, off-centre holes, cavities, several parts and exact rational test patches. Check area, volume, centroid and the full symmetric inertia tensor including products, about the centroid and about a displaced origin, and the parallel-axis, rotation and similarity laws, against independent integrals. Tell per-body values from the aggregate, and refuse mass properties of an invalid solid. |
| Q3 | Containment for machining and picking. Sampled membership misses boundary misclassification. | On S1 to S3 solids and on cavity and disconnected controls, probe interior, exterior and void points, points on faces, seams, edges and vertices, and signed offsets at 0.5, 1 and 2 times the tolerance. Require exact classification outside the boundary band and the prescribed boundary or bounded answer inside it, the same under every pose and ray direction. |
