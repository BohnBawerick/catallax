# STEP export blind tests

The blind tests use `docs/pieces/07-step-export.md`, the judge file contract, and the public interfaces of pieces 1 to 5. The loopless-face import regressions additionally use pinned OpenCASCADE through the configured direct translation, which bypasses caller-side processing, sewing and SameParameter; internal repair inside the reader remains unproven.

## Commands

Run the enabled exporter tests, private tests and implementation-independent checks:

```sh
cargo test -p catallax-step --release
python3 crates/catallax-step/tests/verify_exact.py
```

The required CI job discovers all `tools/step-regressions/test_*.py` with
`cadquery-ocp==8.0.1.1.0`. Complete-face and band checks cover spheres, tori,
cylinders, both frustum directions, rational poses, reversed through-hole
walls, enclosed cylindrical voids and algebraic countersinks.
`test_partial_periodic_trims.py` adds a public cylinder/sphere intersection,
touching branch vertices, a closed cylinder/sphere branch, spherical lenses at
identity and a rational pose, and a public block/cylinder union whose two
cylinder band seams each meet two cut vertices. An L-shaped prism minus a ball
at two poses checks that an interior pole moves onto an export-only cap, a
ball cut by a plane passing 1e-15 from both of its frame's poles checks the
retry on the perpendicular frame, one octant of a ball at two poses checks
that a pole on a trim gets another sphere frame, and a dimple touching the outer
boundary of a reversed planar face checks that the split planar loop starts at
its repeated vertex. Each
of these imports the file through two procedures: raw translation and the
standard reader. Each procedure must give a
valid shape with one solid, the expected face, edge and vertex counts, and a
converged adaptive volume within the diagnostic tube of the expected volume.
The raw procedure is the configured direct `StepToTopoDS_Builder`
translation. It bypasses caller-side processing: it never calls `TransferRoots`
or `ProcessShape`, and it keeps SameParameter and max precision off. Internal
repair inside the reader remains unproven. Two scenes in the same file pin the
legacy fallback and check only the export: a transverse ball frame whose pole has no membership
certificate still answers within the request allowance with no added edges, and
touching spherical trims keep a file with no pcurves.
`test_p3_round_charts.py` exports the public P3 filleted boss at both junction
radii and checks raw and standard validity, finite face parameter domains, one
STEP face per source face, converged volume against an independent construction
and three section probes that move with the edit.

`test_step_import.py` reads files through `check-step.py`, which uses only the
standard reader with its default processing. That check requires a valid
shape and the expected number of distinct faces across the whole shape. It
does not count solids or translate raw, and it reports the kernel volume
comparison as unmeasured. The tests also check the regularization report: the
gap's reconnection and the two wedges it leaves, and that the raw translator
then reads a valid solid. The parallel-gap cases compare the
standard reader's volume with 168 within 1e-9. On the full slot-cut capture,
which no longer keeps a sliver, the slot's two partial cylinder chart edges are
written.

The Rust `ribbon` target builds exact plate-and-flange steps and checks that a
step at or below the 1e-7 mm floor is removed from the file, including one rounded
to zero length, with its displacement bound and removal counts reconciling the
report with the unchanged model. It also covers a step above the floor, uniformly
tiny bodies at scales 1e-30 and 1e-20, a width over a tenth of the length, a thin
plate, a wall with a hole, the smaller-wall choice and a shell with a vertex loop.

`test_narrow_steps.py` replays three captured SolidDraft recipes, in
`crates/catallax-cli/tests/fixtures/soliddraft-narrow*.json`. At e79835b each
writes the supplied SolidDraft STEP bytes apart from the product name. Width 120
and the last width below the floor must read as nine faces through both the raw
and the standard reader, at their expected volumes and within the reported
deviation of the exact volume. The first width above the floor stays at eleven
faces. That file and copies of the width 120 recipe scaled by 1e-20 and 1e-30 must
match SHA-256 values pinned from e79835b.

The Rust `wedge` target builds recipes for a plate whose front leans forward
under an inset flange and for a plate whose side leans out under a flange along
it. It checks that both wedges close, one after the other, and that a three-sided
wedge leaves with its moved wall, with displacement bounds and removal counts
reconciling the report with the unchanged model. It also covers wedges just above
the floor and a uniformly tiny leaning plate at scales 1e-30, 1e-20 and 1e-8.

`test_wedge_steps.py` replays the SolidDraft GUI-framed bracket and the same
bracket without its bore, in `crates/catallax-cli/tests/fixtures/soliddraft-gui-*.json`,
and the first union alone. Each must read as one valid solid through both the raw
and the standard reader, with the face count and the volume, to six decimals, of
the same bracket drawn with exact frames: 15 faces and 170521.057873, 14 faces and
174366.367281, and 8 faces and 168000. The reports must reconcile with the exact
face and edge counts. The exact-frame brackets, `soliddraft-flush-*.json`, and the
two ribbons `test_narrow_steps.py` collapses must match SHA-256 values pinned from
e7f307b.

The Rust `partial` target preserves the 100,000,000-work request allowance,
the legacy encoding of unresolved subprecision trims, and whole-export legacy
topology for mixed conical scenes in both body orders.

Run **all tests**, including the eight cases retained behind individual ignore reasons:

```sh
cargo test -p catallax-step --release --no-fail-fast -- --include-ignored --test-threads=1
```

Seven intersection bodies remain ignored with historical fixture-refusal
reasons; their annotations
are not proof that the boolean engine is absent. The scale-family body remains
ignored because its greedy corner matcher rejects a valid one-to-one assignment
at generated index 17. This publication does not repair these exclusions.

Ignored tests still compile in normal CI. The six independent checks exercise
the STEP reader, de Boor evaluator, rational distance inequalities, quaternion
formula and topology fixtures. An ignored test is not a passing exporter test.
The report distinguishes the original inclusive failures from supplemental
direct intersection and fitting observations.

Every default-budget `export` call also runs the same model, bodies and options
with `max_precision_bits: 64` and `max_work: 0`. This applies to every export
that its test reaches, including each generated family iteration. The original
inclusive run stops the scale family at its first failing assertion and cannot
construct the boolean-dependent intersection fixtures. The zero-work run may
answer within tolerance, answer with the distance mark, or refuse atomically.
Default-budget calls must still answer.
Zero-work answers use the shared text, rounding, topology, vertex-distance and
surface-distance checks, plus 1,000 exact samples per spline span against both
of its model supports. Added seam geometry and ring origins are checked too.

## Coverage

| Contract cases | Test target | Checks |
| --- | --- | --- |
| 1 | `contract` | Default options, exact header and fixed entities, all fourteen entity counts, 170 total entities, corners and exact report |
| 2 | Every export via `common::reader` | Consecutive IDs, existing references, depth-first first-visit numbering, no unreachable entities; unselected store entries do not change output |
| 3 | `tools/step-regressions/test_periodic_bands.py` | Complete cylinder/frustum bands, ring and seam pcurves, outward and reversed-hole orientations |
| 6 | `contract` and `tools/step-regressions/test_periodic_bands.py` | Cone apex starts the band seam, no vertex loop, rounded angle; raw import of pointed cones and drill tips |
| 4, 5 | `tools/step-regressions/test_loopless_faces.py` | Full sphere and torus raw import, poles, seams, validity and analytic volume at two poses |
| 7 | `contract` | Apostrophe, backslash, BMP and supplementary Unicode, control characters, empty name, literal escape-looking text and syntax-looking strings |
| 8 | `contract` | Empty list, empty bodies, mixed empty and solid bodies |
| 9 to 11 | `contract` | Ordered bodies/lumps/shells/faces/bounds/coedges, void reversal, touching lumps with shared PointIds but separate STEP points, shared sphere surface and circle |
| 12 | `deviation` | Five-digit thirds require a distance mark; seventeen digits meet the default tolerance |
| 13 | `deviation` | Named quaternion pose plus 1,000 random rational poses and sizes; independently computed corner positions and plane normals |
| 14 | `deviation` | Exact `10^30` dimensions, inexact `10^30/3`, and 1,000 random posed sizes across scales `10^-30` through `10^30` |
| 15 | Every export and `deviation` | Rational vertex errors and incident plane/cylinder/sphere distances; cone and torus distances by proven balls; 1,000 posed/scaled primitives including both frustum directions and added vertices |
| 16 | `intersections` | Near-tangent irrational lines and coaxial irrational circle centres remain analytic; Steinmetz ellipses remain shared analytic curves |
| 17 | `intersections` | Crossing cylinders and offset cylinder/sphere branches; clamped spline structure, endpoint decimal equality, closed flags, per-edge spline ownership, 1,000 exact samples per nonzero span, default and `10^-12` tolerances |
| 18 | `intersections` and every default export's zero-work companion | 64-bit runs with 10,000 or zero work meet tolerance, return a distance mark with a valid bound, or return `step.budget-exhausted` or an unchanged registered piece 1/2/4 refusal code without altering output |
| 19 | `contract`, `intersections` | Repeated exports and eight cloned-model threads compare bytes, reports and marks, including fitted branches |
| 20 | `contract` | Expired deadline returns `numbers.deadline` without altering output, or exactly the normal bytes/report/marks |
| Refusals and other rules | `contract`, `refusals` | `step.io-error` with exact error detail after immediate and partial writes; `intersect.unsupported-curve` propagated unchanged and atomically; zero digits clamp to one; uncertainty rounds upward; body marks are not copied into exporter marks |

Branch-node regressions preserve the existing shared physical vertex; periodic chart cuts may add other vertices and seams. Surface and curve definitions are matched to the source model, with ordering and sharing checked by IDs, not just aggregate counts. Loopless torus seams carry two pcurves on their unchanged analytic circles. A loopless sphere uses a sole vertex loop for the complete natural domain.

Complete cylindrical and conical bands with two vertex-free ring loops retain
their existing seam encoding. A cone face bounded by one such ring and a vertex
loop at its own apex is a band whose seam starts at the apex. Regular partial cylinders and pole-free spherical
faces use exact shared-edge cuts and bounded, parameter-coupled pcurves. Source
loop-corner incidence is preserved at touching vertices; disconnected chart
components receive distinct face/surface identities. No kernel topology is
modified. An interior spherical pole moves onto an export-only cap behind a
latitude ring. A sphere whose pole lies on a trim is written with the first of a
fixed list of exact frames whose poles are certified outside each of its faces,
or inside one where a cap applies. Elliptic cylinders, cone faces, arbitrary
torus trims, poles without a membership certificate, spheres that no listed
frame admits, touching spherical trims, and
unresolved rounded edges anywhere in the export retain their previous encoding. Uncharted planar caps must keep native analytic boundaries;
opaque boundaries reject the whole export's partial cutover. Complete bands
remain on their earlier path. Distinct endpoints must remain separated by the larger of the requested
distance tolerance and `1e-7`, plus their certified rounding errors.

Longitudinal seam directions come from the certified carrier frame, not from
normalizing an algebraic endpoint-height difference. Full-carrier incidence
and coaxial facts are reused when present; eligibility otherwise retains its
exact proofs. The CLI standard-hole allowance regression stays unchanged.

`step.not-solid` and `step.unsupported-geometry` are not constructible through today's public enums. Their future variants are deliberately not faked. Invalid handles and failed topology checks are programming errors, not refusal fixtures.

Case 18 accepts `step.budget-exhausted` and
registered `numbers.*`, `shapes.*` and `intersect.*` codes, including
`numbers.budget-exhausted` and `numbers.precision-limit` promoted by `trace`.
It rejects all other `step.*` codes, unknown codes and any output mutation on
refusal. A valid but over-tolerance spline fit must still answer with its mark.
`refusals.rs` separately checks unchanged upstream refusal details. The architect
owns the corresponding piece-description changes.

### Manufacturing information

`tests/pmi.rs` writes the P1 bracket's fourteen items, expanded to 26 file
items, with `write_step_with_pmi`. It reads them back with
`catallax_import::read_step_pmi` on the same faces and checks that the geometry
matches the plain writer's. It checks that the eight part counts use STEP real
literals and that datums and distances, but not sizes, carry equivalent Unicode
strings. It checks that the bore finish's callout hangs on an aspect of
its own whose only use names the bore. The test asserts that the leader starts on
the bore cylinder and that every line lies in one plane parallel to the front
annotation plane. The stated polyline length and centre must match the written
lines. Each of the three process conditions writes its own Unicode string and
symbol, with a leader that ends on a vertex of the base. Set
`CATALLAX_PMI_OUT` to keep the bracket file for another reader. OpenCASCADE 8.0
reads that file's datums, dimensions, tolerances and notes on the same faces as
before, plus the finish as a presentation on the bore. That check runs in
SolidDraft's CI, not here.

NIST STEP File Analyzer 5.54 reported no error on the earlier P1 export before
it carried callouts or validation properties. OpenCASCADE 7.9 and 8.0 read
its datums, dimensions, geometric tolerances and part notes.

A second fixture on the same bracket model writes datum A on the underside
with a point, a line, a circular and a rectangular target, a composite
position on the bolt holes, and two projected zones: one up out of the boss
top on the bore, one down out of the underside on the bolt holes. The read-back
names each target's face, number, point and sizes. Each segment of the
composite keeps its order, its own material condition and its own datum
boundaries. Each zone keeps its entry faces, height and outward sense. The
file must count four tolerances, one composite and four targets, and a second
write of what was read must read back the same. A separate test refuses each
malformed frame, zone and target before writing, including targets that cross
a hole or the face edge. Another changes the written file and checks that a bad
target drops its datum and the controls that need that datum, while the
independent items stay.

The text test adds a knurl designation and a note to the boss, and a two-line
note to the flange top. The knurl and the boss note must read back as two items
of their own kinds on the same faces. The file must count three text notes,
all on geometry, apart from the twelve semantic items, and draw no callout for
them. The P1 file, which has no text, must write no text counts. Bad text is
refused before writing, and a text variable the reader does not know is
reported while the other items stay.

The saved-view test writes the P1 items unchanged with two views, one parallel
and one in perspective. It checks camera and map links, style assignments on
mapped shapes and unique draughting model names. It reads back each view's
camera, window and visible items. The two standalone views are pinned byte for
byte as `tests/fixtures/c4c-bore-view.step` and `c4c-top-view.step`. With
`CATALLAX_PMI_OUT` set, the test writes both and the combined
`c4c-saved-views.step`. After a deliberate writer change, copy the two
standalone files over the fixtures.

`tools/step-regressions/test_saved_view_consumer.py` reopens both fixtures in
OpenCASCADE 8.0.1 and runs with the other STEP regressions in CI. A file that
only opens does not pass. Each view must come back with its name, projection,
direction, up vector and window. Each callout the view shows must come back
with its name, every stroke at the written coordinates, the annotation
plane's origin and axes, and its attachment to the expected face.

Known OpenCASCADE limitations, recorded here and not asserted:

- The eye point reads as the origin. OpenCASCADE takes it from the view
  volume's projection point, which the recommended practices (section
  9.4.2.6) put at the origin of the view frame, and ignores the frame's own
  origin.
- A view lists the finish twice, once through its geometry link and once
  through its semantic link. Both entries carry the same name, plane and bore
  face.
- One XDE item holds one drawing and one plane. In the combined
  `c4c-saved-views.step` the bore position is shown in both views. Its
  tolerance keeps the `Bore` view's drawing, and the `Top` view receives the
  second drawing as a presentation of its own, on the `Top` plane and the bore
  face, with no tie to the tolerance. The file still holds one semantic
  position tolerance. The combined file is therefore outside this check. The
  NIST STEP File Analyzer on a hosted runner is its independent reader, under
  S-4I.

Known deviations from AP242 Edition 1. These files make no claim of general
Edition 1 conformance. In `draughting_model_items_constraint`, WR1 wants each
annotation occurrence among a draughting model's items to be a
`DRAUGHTING_ANNOTATION_OCCURRENCE`, and WR2 wants each callout there to be
`DRAUGHTING_ELEMENTS`. Catallax writes plain
`ANNOTATION_PLANE` and `DRAUGHTING_CALLOUT` items, as the recommended practices
draw them. NIST's own Edition 1 files do the same:
`nist_ctc_04_asme1_ap242-e1.stp` has 27 plain annotation planes and 27 plain
callouts among its draughting model items, `nist_ctc_05_asme1_ap242-e1.stp` has
7 and 23, and neither holds a `DRAUGHTING_ANNOTATION_OCCURRENCE` or
`DRAUGHTING_ELEMENTS` record. The deviation is needed because OpenCASCADE 8.0.1
keeps a callout's view, plane and face links only in the plain form. Given the
rule's subtypes it still reads the views and cameras, but each callout arrives
as a detached drawing with no view, plane or face.

A plain `ANNOTATION_CURVE_OCCURRENCE` also breaks `annotation_occurrence.WR1`,
which requires `GEOMETRIC_REPRESENTATION_ITEM` in the occurrence's type set.
NIST's Edition 1 `nist_ctc_05_asme1_ap242-e1.stp` has 22 plain
`ANNOTATION_CURVE_OCCURRENCE` records and `nist_ctc_04_asme1_ap242-e1.stp` has
27 plain `TESSELLATED_ANNOTATION_OCCURRENCE` records. Neither file has an
occurrence in complex form. See the [NIST STEP test files](https://www.nist.gov/document/nist-pmi-step-files).

Part and assembly exports have separate context deviations. Main already puts
each pcurve's `DEFINITIONAL_REPRESENTATION` in a plain two-dimensional
`GEOMETRIC_REPRESENTATION_CONTEXT`. `definitional_representation.WR1` requires a
`PARAMETRIC_REPRESENTATION_CONTEXT`. Exports also fail
`valid_product_and_manufacturing_information_view_contexts.WR10` and `WR11`.
Whether main's P1 export fails WR10 and WR11 is unknown. The exported assembly
fails these three rules before any edit, so the source-patch test pins an
assembly fixture corrected by hand for all three rules.

A part without views still writes a finish callout. The test compares its
P1 export byte for byte with `tests/fixtures/p1-bracket-pmi.step`. The fixture
includes two compatibility fixes. The `PMI presentation to geometry link`
association ties the callout to its faces. A separate `PMI representation to
presentation link` ties it to the semantic finish. The annotation plane uses
`FILL_AREA_STYLE` as required by `annotation_plane.WR3`. The reader also pairs
older callouts whose geometry association is named for the finish.

`python3 tools/step-regressions/check_ap242_saved_views.py` evaluates the
AP242 Edition 1 rules with JSDAI and excludes the named deviations above. Set
`JSDAI_AP242_E1_CLASSPATH` to the JSDAI Validate runtime and the compiled AP242
Edition 1 long-form schema from the
[MBx-IF EXPRESS schema list](https://www.mbx-if.org/home/mbx/resources/express-schemas/).
The check generates the saved-view exports and both sides of the source patch.
It checks entity constraints, global rules and uniqueness rules. The draughting
model and occurrence exclusions apply to the view exports and the graphical-only
fixture. The context exclusions apply only to the view exports. Both source-patch
files must pass every rule. The unlinked-camera control must fail `camera_model.WR1`.
This check runs locally with JSDAI. On the graphical-only fixture and the four
view exports, JSDAI raised `SY_ERR` while evaluating the unexcluded
`view_volume.WR1`. That rule's result is unresolved. The Rust saved-view test
separately checks the camera, map, style and name rules on the exported views.

An independent walk of the emitted records checks the datum feature and
tolerance associations, each plane and the extent of the labels and finish
symbols along both screen dimensions. A handwritten fixture with no equivalent
Unicode property checks graphical-only strokes, plane, attachment and view
membership. Mutations check callouts linked to multiple semantic items and
diagnostics for malformed cameras.

SolidDraft's saved-view workflow and hosted NIST verification of the new PMI
and source-patch fixtures remain integration acceptance under S-2I and S-4I.

## Exact oracles

`verify_exact.py` uses Python's standard-library `fractions.Fraction` only. It independently checks the 170-entity count, the squared rounding-distance bound `1/30000000000`, the large-coordinate error `10^13/3`, a rational alternating-series enclosure of `atan(3/4)`, the two adjacent decimals around `sqrt(2)`, the named quaternion matrix and the intersection equations.

The Rust spline evaluator uses de Boor's recurrence in exact rationals. Each nonzero span is sampled at `lo + (hi-lo) j/999`, for `j=0..999`. Cylinder and sphere sample distances are checked by squaring the two inequalities around the radius. This checks the actual distance against `max_deviation`, not a residual or piece 2's potentially two-times-larger conversion bound. No floating-point number decides whether a test passes.

The reader's independent fixture is the documented empty STEP file, not output captured from an implementation. Active mutation checks reject dangling references, numbering gaps, unreachable entities, wrong walk order, outside-string spaces and CRLF.

The unit regressions `stalled_algebraic_zero_decimal_uses_an_exact_proof`
and `stalled_tiny_positive_decimal_is_not_snapped_to_zero` exercise a squared
cubic algebraic identity whose enclosures retain positive midpoints. The first
requires exactly zero decimal value and error after a piece 1 proof; adding
`1e-200` must not be snapped to zero when 128-bit refinement stalls.

### Void decision

The void-face rule reverses the model's face sense. Piece 3 case 17's inner faces have `Sense::Reversed`, so their exported `ADVANCED_FACE.same_sense` is `.T.`, their `FACE_BOUND.orientation` is `.F.`, and the wrapping `ORIENTED_CLOSED_SHELL.orientation` is `.F.`. The original piece 7 case 10 expectation was a typo; the general rule and mathematical assertions stand.
Complete periodic bands instead keep their `FACE_BOUND.orientation` equal to
`ADVANCED_FACE.same_sense`, including on void shells, because their parameter
rectangle always retains the counter-clockwise chart walk.

## Non-gating measurements

Compile the blind benchmark without running its boolean-dependent section:

```sh
cargo bench -p catallax-step --features implementation --bench export --no-run
```

Run the primitive and face-count measurements. It currently stops when it reaches the unimplemented piece 5:

```sh
cargo bench -p catallax-step --features implementation --bench export
```

`cargo bench` uses the optimized bench profile, so it does not accept `--release`. The `implementation` feature gates only this executable benchmark. Enabled tests no longer require `--include-ignored`.

The CSV output records case, curve tolerance, face count, file bytes, export nanoseconds, spline count, total control points, reported deviation, mark count and outcome. Parsing and counting run after the timed export. Fixtures include all primitive forms, increasing block face counts, all three boolean operations on piece 5 cases 1 to 40, and finite solids with the side intersections of piece 4 cases 17 to 26 at tolerances `10^-6` through `10^-12`. Cases without quartic branches report zero splines rather than inventing a branch. Boolean refusals are printed separately. There is no time, file-size or control-point-count threshold.

The implementation's direct piece 4 trace/fitter benchmark does not require
piece 5 and can measure cases 17 to 26 separately:

```sh
cargo bench -p catallax-step --bench speed
```

These direct measurements are supplemental. They do not turn an unconstructible
blind intersection body into a pass. The comparison records all observed
figures and the reference writer's missing certified fitting capability.

### Rounded SolidDraft handoff

The `rounded_step` development example builds the public P3 recipe with junction
radius 2.5 and four radius-1 top rounds. It calls `write_step` with product
`Part1`, a `1e-7` mm tolerance and otherwise default options. Build and export
share a 20,000,000-work allowance. The timer covers only the writer, not recipe
evaluation or artifact I/O.

```sh
cargo run --locked --release -p catallax-cli --example rounded_step -- /tmp/rounded-step-proof
```

The output directory retains STEP bytes, the complete answer including its
certificate and marks, and request work. The hosted `rounded STEP speed` workflow
compares these artifacts byte-for-byte between base and candidate. It pins both
executables to one CPU, warms each once, then alternates their order over three
measured pairs. Its artifact records every sample, load averages, exact commits
and median writer times. Timing never decides geometric success.

Stack sampling located repeated rational work in `fit::taylor_controls`. Its
degree-seven conversion now reuses exact degree-only weights and scales each
coefficient enclosure once per span. Interval accumulation, rounding and error checks are
unchanged. This fixture uses exact public primitives, not a captured SolidDraft
document, and does not establish a bracket-edit speedup.

Review follow-ups each have a test that fails on the code before the fix:
- `a_projected_zone_is_checked_over_its_own_height`: a 2 mm and a 10 mm zone
  into a 10 mm gap are free, a 12 mm one is refused on the model, on export and
  on import, and a 1 mm zone above a raised boss is refused because it starts
  inside the part.
- `datum_carriers_follow_the_ap242_rules`: each wrong flag or name on a datum,
  datum feature, placed target or datum reference compartment refuses that
  datum or frame alone.
- `authored_view_names_are_reserved_before_suffixes` and
  `a_refused_view_keeps_shared_callouts_in_other_views`: view names and shared
  callouts.
- In `catallax-import`: `a_face_usage_names_only_its_own_parts_faces`, the
  byte splice of a tolerance edit with both line ends, and broken targets or a
  root note in `a_leaf_datum_target_round_trips_through_assembly_discovery`.
- `a_later_unreadable_trim_does_not_veto_a_free_projection`: a slanted bore
  leaves an elliptic trim on the top of the C-shaped block's upper plate. The
  2 mm zone below stays free on the model, on export and on import, because
  its axis enters the plate first, and a 12 mm zone is still refused.
- In `graphical_only_fixture_preserves_strokes_plane_face_and_view`: a
  draughting model in complex form and an annotation plane on a planar box are
  reported and show nothing.
- In `catallax-import`: `tolerance_patch_follows_related_representations`
  refuses an edit when a representation tied to an attached property's
  representation, or the relationship itself, still states the old value.
  `tolerance_patch_converts_text_in_declared_and_microinch_units` refuses an
  edit when dependent text states the old value in a conversion-based unit the
  file declares, or in microinches.
  `legacy_finish_matching_stays_linear` bounds the finish probes for 42 legacy
  callouts at 84; the scan it replaces made 1,764.
