# Piece 7: STEP export (`catallax-step`)

Status: complete for blind test writing and blind building.

This is the input the test writer and the creator get, together with `docs/DESIGN.md`, `docs/ARCHITECTURE.md`, `docs/JUDGE-INTERFACE.md` (the STEP file) and the descriptions of pieces 1 to 4 in `docs/pieces/`. This piece reads piece 3's `Model`, piece 2's definitions and piece 4's closed forms and traces, and uses piece 1's numbers, outcomes and marks exactly as those descriptions define them. Nothing else is needed.

## Approved algebraic-definition migration

The 2026-10-22 architecture decision preserves the exchange text, topology conventions, entity ordering and report fields below. It widens the exact data supplied to the exporter. Algebraic positions, directions, radii and conic dimensions pass through the existing certified decimal enclosure path. Frame normalisation and every coefficient's rounding contribute to the deviation over the finite face/edge extent. No decimal reconstruction becomes the kernel's definition.

Extend the geometry mapping as follows:

| Exact support | Export representation |
| --- | --- |
| Elliptic cylinder | `SURFACE_OF_LINEAR_EXTRUSION` of the transverse `ELLIPSE` in piece 2's frame, with extrusion vector along its unit axis; retain the actual face trims |
| Extruded polynomial span | `B_SPLINE_SURFACE_WITH_KNOTS` of the span's degree by one, over `[0,1]` by the written sweep length; edges across the sweep are the parts of their own polynomials, edges along it stay `LINE`, and each carries its place on the wall |
| Parabola | `PARABOLA` at the vertex, reference along the opening axis, with focal distance `focal` |
| One hyperbola branch | `HYPERBOLA` with semi-axis `sqrt(transverse_sq)` and semi-imaginary-axis `sqrt(conjugate_sq)`; orient the placement to select the stored branch and preserve the edge's natural direction |

These STEP entity definitions are documented by STEP Tools for [linear extrusion](https://steptools.com/docs/stp_aim/html/t_surface_of_linear_extrusion.html), [parabola](https://steptools.com/docs/stp_aim/html/t_parabola.html) and [hyperbola](https://www.steptools.com/docs/stp_aim/html/t_hyperbola.html). Verify the chosen placements and bounded trims by reading back independent fixtures. If an entity is unsuitable for the selected AP242 representation, use a certified rational spline representation of that finite patch/arc; an unproved sampled fit is not an alternative. An exact analytic representation still has decimal-rounding error.

Open curves must have finite edge endpoints. Existing ring handling applies only after piece 4 proves closure. Keep the existing entity sequence and bytes for the successful rational corpus during conic preparation. The new geometry must not change manifest kind tags or `JUDGE-INTERFACE.md`. The existing tolerance/report policy below remains the baseline; this migration does not settle the separate PRD-wide 1 nm enforcement gap.

## Certified spline-prism export

`write_spline_prism_step(model, body, &CertifiedSplineStepOptions, dec, out)`
is the separate exporter for the checked first spline-prism family. It uses
`SplinePrism::check` before constructing the file. It writes planar caps and
two open degree-(3,1) `B_SPLINE_SURFACE_WITH_KNOTS` side charts on `[0,2]x[0,1]`
and `[2,4]x[0,1]`, cut at the carrier's retained u=2 knot. The cut slices the
Bezier rows: nothing is refitted, and the charts reassemble the same spline.
Each ring is two open degree-3 arcs shared by a cap and a chart. Two degree-1
axial edges at u=0/4 and u=2 are shared by both charts, with exact line pcurves
on each. Surface rows and edge curves share the same rounded controls.

The file has 4 faces, 6 edges and 4 vertices; a closed U chart with two rings
and no seam gave an invalid raw solid, and the model stays 3 faces, 2 vertex-free
rings and 0 vertices. Cap names are `face_<handle>`. The two side faces are
`face_<handle>_patch_0` and `_patch_1`. `StepReport.face_map` lists every written
face with its model face and any exact spline chart, so a consumer never derives
a file name from a model face. Other writers leave it empty. Export-only vertices
and edges are reported separately from the model's topology.

The finite decimal construction uses an exact rational integer-direction frame,
common rounded Hermite endpoints and tangents, and an exact sweep vector.
Shared knot lengths retain exact incidence and C1 joins, including periodic
closure. The exporter rechecks regular convex embedding and cap compatibility
after rounding. Its whole-domain two-way file-to-model bound includes every
control displacement and covers the complete product solid; it is not a
sample maximum. Other frames/knot formats remain explicit coverage gaps.

`file_tolerance` is a nonnegative required bound in mm.
`decimal_places` controls the common origin grid, not a promise that every
coefficient has that many decimals: exact directions and knot lengths can
require more. A coarse grid or an unproved bound refuses before writing bytes,
including `step.tolerance-not-reached`; the exporter never enlarges the request.
`StepReport.max_deviation` concerns the represented model only. The certified
application exchange separately composes it with the body's proved
model-to-definition bound and binds both to physical regions.

The existing `write_step` contract, analytic entity ordering and retained
legacy bytes below are unchanged. It must not relabel a spline as an ellipse
or silently use this new export contract. Independent native STEP import checks
topology separately from the exact finite-decimal proof. An external kernel's
nonadaptive volume estimate is not a certified property enclosure.


## Exact direction components

A written direction is `v / sqrt(n)` with `n = v.v`. When a component's enclosure
holds its nonzero decimal `q`, the two share a sign, so `v_i^2 = q^2 n` decides
equality with no radical or division. A proof of it gives that component zero
error, as the comparison with `v_i / sqrt(n)` would, at far less work on a nested
tower. An inconclusive result falls back to that comparison, and a zero decimal
keeps it. No decimal is ever taken as exact from its enclosure alone. The file
and its bounds stay the same, and the 3- and 5-degree planar drafts in
`crates/catallax-cli/tests/fixtures/planar-draft` now export inside one 20M
request. This covers those drafts, not every rational angle or general draft.

## Seam contract

`StepOptions::seams` selects the rule a file must meet. `Seams::Legacy`, the
default, is ND5 with the seam exceptions recorded in this piece. `Seams::Required`
writes the same bytes and then checks the finished file before any byte leaves
(ND12 of the judge interface): every face whose surface is not a `PLANE` places
each of its edges on itself through a `PCURVE` of a `SURFACE_CURVE` or
`SEAM_CURVE`, an edge the face uses twice is a `SEAM_CURVE` with a pcurve on the
face for each use, and a `VERTEX_LOOP` bounds only a sphere. A file that breaks
the rule is refused with `step.seam-unsupported` and nothing is written.
`check_seams(&[u8])` applies the same check to a file from any writer; the
stand-in writer applies it when its options ask for it. The check reads the
written entities, so it covers every encoder, and it changes no deviation bound.
It reads records independently of line endings and layout; a file it cannot read,
or one with no `ADVANCED_FACE`, refuses rather than passing.
The [original fixture results](../archive/interface-changes/2026-11-11-step-seam-contract.md)
record which legacy encodings failed this check.

### Where a seam is laid

The chart encoder cuts a face of a cylinder, cone, sphere or torus along one
meridian. It tries the direction in which the surface's own angle begins, then
the opposite one, the two across, and then directions that lean away from
these. A direction is taken where every boundary crosses the cut plainly, with
no tangency, and where every two crossings that follow each other along the cut
are farther apart than twice what a reader resolves: its floor of 1e-7 mm, or
the file's curve tolerance where that is wider. Two crossings closer than that
are two boundaries that pass each other within a hair, as a hole does that a
rod leaves just under a rim. A cut through such a place has a piece, or a gap,
that a reader takes for a point, and the chart with it is not written. Before
this rule the face was then written with no seam. A reader that lays its own
seam lays it where the surface's angle begins, which is the same place:
OpenCASCADE 8 read a cylinder with such a hole as two shells with a negative
volume. With the seam written a quarter turn on, it reads one valid solid.

After eight directions whose crossings crowd, the first of them is kept, as it
always was: a face smaller than a reader resolves has no clear cut, and what
becomes of it is for the rule of short edges to say.

### Affine chart boundaries

When the written axis and curve frame make the inverse chart affine, the
periodic-chart encoder writes a clamped degree-one pcurve on the original edge
parameter interval. This covers cylinder and cone generators and coaxial circles
on cylinders, cones, spheres and tori. Both endpoints still use the shared
rounded chart vertices. The largest endpoint error bounds the whole segment;
the same surface metric turns that UV error into a spatial bound.

Unproved incidence and touching wires that may need local repair retain the
fitting path. So do full-turn spherical parallels and full-turn torus parallels
without the existing coaxial derivative proof. These keep the interval fit's
refusals at singular charts. Neither the exact model nor the 3D curve changes.

### Numerical curved-body export

The numerical curved writer emits an admitted axial elliptic wall as a
`SURFACE_OF_LINEAR_EXTRUSION` of an `ELLIPSE`. Each rim's pcurve is a line
wrapped in a `TRIMMED_CURVE` with finite selectors. The writer checks that
the emitted selectors cover the complete turn, including for small ellipses
where a short turn could still pass a distance check. 
Before winding or rounding, the writer resolves each bound spline pcurve to
its face, loop, edge and edge use. It rejects duplicate bindings to the same
use and reapplies admission's finite interval, curve pairing and endpoint
checks. The endpoint check evaluates the pcurve on its carrier in the use's
direction and compares it with the 3D edge. Distinct seam uses may share one edge.

For a full circular rim on a rational atlas, the writer first proves a full
turn and a closed seam on the exact carrier and finite pcurve. It repeats the
proof on the rounded carrier with the finite selectors it emits. A knot
extended outward to cover the rim's interval must pass that written proof.
Full-turn spline pcurves on `RationalPatch` and unproved atlas winding refuse
in standalone export. See [selected export](08-step-import-repair.md#opening-a-file)
for when a native prototype can still be written.

A face on a turned spline span (`SplineSupport::SplineRevolution`) is written
as its rational carrier, with every trim a parameter line: the seam at v = 0
used at v = 0 and v = 1, and a ring at each end of the meridian. Where the
meridian ends on the axis there is no ring. The face's loop closes along the
carrier row that is one point, the pole, and the file has no edge there, as
STEP has no degenerate edge; OpenCASCADE writes a cone's apex the same way.
Admission accepts that closure only along a clamped end row whose controls
coincide exactly, and the writer checks that rounding leaves such a row one
point. OpenCASCADE's raw translator makes no degenerate edge at a pole, so a
pole face reads back with an open parameter loop: BRepCheck refuses it where
the gap falls at the loop's wrap, as for OpenCASCADE's own cone, and for these
spline faces the raw solid's volume is wrong. Its normal translator adds the
degenerate edges. The evidence for the
P9 vase uses the normal read and records the raw one
([evidence](../evidence/p9-revolved-vase-shell.md)).

## Torus band beside a cone

A body whose complete rings include a torus band and a cone band has no chart
route, so the band plan writes it. The torus band runs between its innermost
parallel and a parallel at a quarter turn of the tube, as a concave ring fillet
leaves it. Its seam is the tube circle, whose angle is the torus v parameter, and
its rings keep exact quarter-turn pcurves. Any other parallel keeps the unseamed
encoder. Only a scene with both bands reaches this path, so every other torus
keeps its charted bytes.

## Rolling-envelope junction export

`write_rolling_junction_step(model, body, &CertifiedSplineStepOptions, dec, out)`
writes a certified body with rolling-envelope faces through the ordinary exporter
and refuses with `step.tolerance-not-reached` before any byte leaves if
`max_deviation` exceeds `file_tolerance`. Only a body with such a face reaches
this plan, so every other file keeps its bytes.

Each envelope is one complex rational degree-(8,2) B-spline surface. Its four
boundary edges are complex rational B-spline curves over that surface's own
rounded control rows, so a shared row cannot drift from the surface. A reader
without pcurves cannot place a curve on a curved face, so each row also has a straight
line on the envelope and a cubic pcurve on its analytic neighbour.
The neighbour's parameter is an arctangent of the row's parameter, which no
polynomial matches. `RollingEnvelope::parameter_table` fits it with cubic Hermite
pieces from interval jets at 10^-11 rad, and the bound times the chart's radius
joins `max_deviation`.

Cylinder and cone faces beside a junction end in chains of arcs and rows, so
their seams start at a chain vertex and need no boundary split. Tori take the
cylinder's cut, which keeps an arc's circle parameter equal on both faces.

## Manufacturing information

`write_step_with_pmi(model, body, &StepOptions, &pmi, dec, out)` writes one body
as [`write_step`](#writing) does and adds its manufacturing information as AP242
PMI. A `pmi::Pmi<FaceId>` carries face-attached items, part notes and saved views.
`write_step_assembly` takes the same input for each single-body part through
`assembly::Part::pmi`. [STEP assemblies](09-step-assemblies.md) covers the
application's entries, which place part files instead of kernel models.
An empty `Pmi` writes the bytes `write_step` writes. The entity forms follow the
CAx-IF recommended practices for the representation of PMI in AP242, version 4.1.

The writer measures every dimension. `pmi::nominals(model, &pmi, dec)` reads a
diameter or radius off a cylinder and a distance between planes and cylinder
axes, and decides exactly that the faces of a round feature share one axis and
radius and that the two ends of a distance are parallel. The file states that
value, so a size in the file is the size of the solid. `Size::nominal` and
`Location::nominal` are not read on the way out. A reader fills them with what
a file states.

Every `ADVANCED_FACE` of a PMI file carries the name `face-<index>-<n>`, and
`StepReport::face_map` lists each with its model face.

| Item | Entities |
| --- | --- |
| a feature's faces | one `SHAPE_ASPECT` per feature, tied to its faces by a `GEOMETRIC_ITEM_SPECIFIC_USAGE`, or by an `ITEM_IDENTIFIED_REPRESENTATION_USAGE` when the file writes the feature as several faces; every item on the feature shares it |
| a pattern | a `COMPOSITE_GROUP_SHAPE_ASPECT` described as `pattern of features`, related to each member's aspect |
| a datum | the feature's aspect is a `DATUM_FEATURE`, related to a `DATUM` with the letter |
| a size | `DIMENSIONAL_SIZE` named `diameter` or `radius` |
| a distance | `DIMENSIONAL_LOCATION` named `linear distance`, with `inner`, `outer` and `centre` for the sides of round ends; the middle of two faces is a `CENTRE_OF_SYMMETRY` derived from their aspects |
| a nominal value | a length measure named `nominal value` in a `SHAPE_DIMENSION_REPRESENTATION` |
| limits | `PLUS_MINUS_TOLERANCE` over a `TOLERANCE_VALUE`, or over `LIMITS_AND_FITS` for an ISO 286 class |
| a basic dimension | no limits; a `DESCRIPTIVE_REPRESENTATION_ITEM` named `dimensional note` and described `theoretical` beside the value (`Limits::Basic`) |
| a through hole | a user defined attribute `hole depth` with the value `through` on the feature its diameter is on (`Size::through`). AP242 edition 1 has no hole entity, and the recommended practices give a compound feature as separate dimensions with no relation between them (section 5.1.9), so the depth is an attribute |
| a thread | a user defined attribute `thread` with the designation, such as `M6x1 - 6H`, on the feature its diameter is on (`Size::thread`). AP242 edition 1 has no thread entity. Only a diameter is threaded, and the designation is plain text of at most 40 characters |
| a geometric tolerance | the characteristic's entity. A characteristic that always has datums, such as perpendicularity, is a subtype of `GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE` and stays a plain instance; position or a profile with datums, and any tolerance with a material condition, is a complex instance with `GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE` and `GEOMETRIC_TOLERANCE_WITH_MODIFIERS`; one `DATUM_SYSTEM` per datum sequence; a diameter zone is a `TOLERANCE_ZONE` of form `cylindrical or circular` |
| a position control | `PositionControl` carries a composite frame or a single frame with a projected zone or datum material boundary. Use `ItemKind::Tolerance` for a plain single position. Each segment is a `POSITION_TOLERANCE` with its own material modifier and ordered datum references when supplied. A composite has two segments on one aspect, related upper to lower by a `GEOMETRIC_TOLERANCE_RELATIONSHIP` named `composite` (section 6.9.9). A datum boundary is a `SIMPLE_DATUM_REFERENCE_MODIFIER` in the datum reference compartment (6.9.7). A `PROJECTED_ZONE_DEFINITION` on the cylindrical zone records the height and links to the planar entry faces (6.9.2.2). |
| a datum target | a `PLACED_DATUM_TARGET_FEATURE` described `point`, `line`, `circle` or `rectangle` with its number, related to its `DATUM` as a `datum target` and to an aspect on its one planar face by a `FEATURE_FOR_DATUM_TARGET_RELATIONSHIP`. Its placement is an `orientation` frame whose z is the face's outward normal and whose x is the line or rectangle direction, with `target length`, `target width` or `target diameter` beside it (6.6.1, 6.6.3). The datum keeps its `DATUM_FEATURE` on the faces it declares |
| a surface texture | `SURFACE_TEXTURE_REPRESENTATION` with the parameter as a measure in micrometres, under a `surface_condition` property of the feature whose description is the process condition |
| a face note or knurl | A `PROPERTY_DEFINITION` named `semantic text` on a separate aspect of the attached faces (section 7.4.2). One `DESCRIPTIVE_REPRESENTATION_ITEM` holds the entire text. Its name is empty for `FaceNote` and `knurl designation` for `Knurl`. This preserves editable text and face attachments. Recovering the knurl kind requires a reader that recognises that name. The writer counts these items separately from semantic PMI under the text-note validation properties (section 7.4.3) and emits no drawn callout for either kind. |
| a surface texture's drawing | A `DRAUGHTING_CALLOUT` named after the item. Polylines in a `GEOMETRIC_CURVE_SET` named `surface roughness` draw the leader, the ISO 1302 process symbol and the requirement, such as `Ra 1.6`, in stroked 3 mm text. A finish omitted from all saved views gets a front-facing drawing. In a saved view the drawing faces the camera. One `DRAUGHTING_MODEL_ITEM_ASSOCIATION` identifies the finish's semantic property. A second links the drawing to the texture's own face aspect. |
| a shown item's drawing | A `DRAUGHTING_CALLOUT` in a plane facing the saved-view camera. A leader runs from a face on the item's first feature to a framed label in stroked text in a named `GEOMETRIC_CURVE_SET` (section 8.4). Saved views can show datums, unthreaded bore fits, plain position tolerances (`ItemKind::Tolerance` with `Characteristic::Position`) and surface textures. The first label for a datum, fit or position links the callout to its semantic definition with a `DRAUGHTING_MODEL_ITEM_ASSOCIATION`. Later views link the callout to its own face aspect or group of face aspects and its `ANNOTATION_CURVE_OCCURRENCE` to the same semantic definition. Open CASCADE uses the face link to transfer the later drawing on its own plane. |
| a saved view | `Pmi::views`: a `DRAUGHTING_MODEL` named for the view, holding the callouts it shows, an identity mapping of the part shape and a `CAMERA_MODEL_D3` with the same view name. The mapped shape uses an AP242 Edition 1 curve style with an empty color and no font or width override, preserving the part’s appearance. Draughting model and saved-view camera names are unique across the file, including assembly leaves. The camera's frame has its origin at the eye, z along the view and x across it; its `VIEW_VOLUME` is `.PARALLEL.` or `.CENTRAL.` with the view distance and a `PLANAR_BOX` at that depth. A `MECHANICAL_DESIGN_AND_DRAUGHTING_RELATIONSHIP` ties the view to the model of all callouts (section 9.4) |
| validation properties | `pmi validation property` properties (recommended practices, section 10). On the product definition shape: the number of semantic PMI elements, of dimensional locations, dimensional sizes, geometric tolerances, composite tolerances, datums, datum targets and annotations. On each `DATUM` and `DIMENSIONAL_LOCATION`: its equivalent Unicode string, such as `DTM\wA` or `DIM\w15±0.1`. On each callout, through a `CHARACTERIZED_ITEM_WITHIN_REPRESENTATION`: its equivalent Unicode string, such as `SRFMRRN\w\w\w\wRa 1.6`, its polyline curve length and its polyline centre point. AP242 edition 1, the edition the file declares, allows no property on a `DIMENSIONAL_SIZE` or a geometric tolerance, so those have none |
| an item's name | `ID_ATTRIBUTE`, or the name of a geometric tolerance |
| part notes | user defined attributes of the product definition named `general tolerance`, `material` and `note 1`, `note 2`, ... |

When a part has PMI items or an explicit standard, an `APPLIED_DOCUMENT_REFERENCE`
declares its dimensioning standard. The default is ISO 1101:2017. Set
`PartNotes::standard` to `Some(DimensioningStandard::AsmeY14_5_2018)` to export a
composite position frame. Export refuses concentricity, coaxiality and symmetry
controls under that selection.

Typed position segments with MMC or LMC require cylindrical features of size.
Faces within each feature must have the same effective material side. Datum
references with MMB or LMB require a datum feature of size. The same material
side rule applies to cylindrical datum features. A datum defined by targets
cannot carry a material boundary.

A projected zone requires a positive height and one planar entry face per
controlled cylinder, in feature order. The controlled axis must be perpendicular
to its entry plane. Each entry meets the cylinder and its outward normal gives
the projection direction. The checker must prove that the axis starts in free
space and stays clear of material throughout the stated height. The end of the
zone may touch an entering face. A later crossing can help prove a free start,
since an entering crossing means the axis was outside the solid before it. The
checker refuses if it cannot prove clearance or a free start, for example when a
boss extends above the entry plane at the start.

OpenCASCADE 8.0 reads the surface texture as a drawing on the bore. The
callout uses its own face aspect because OpenCASCADE would merge it into the
bore's diameter on the shared aspect. The recommended practices reserve a
dimension's note for `theoretical` or `auxiliary`. See the [STEP exchange checks and
AP242 Edition 1 deviations](../../crates/catallax-step/TESTS.md#manufacturing-information).

Each saved view places labels inside its window in camera coordinates. The
projection point is at the camera frame origin.

| Code | When |
| --- | --- |
| `step.pmi-invalid` | the information contradicts itself: a repeated name or datum letter, an empty feature, an undefined datum, a form tolerance with datums, limits the wrong way round, a value that is not a positive decimal, a datum target off its face or reaching past its edges, a composite whose lower segment is larger than its upper or whose datums are not a leading part of the upper's, a projected zone whose entry faces do not start the feature or whose direction does not point out of the part, a view with a repeated or empty name, a camera whose up is not square to its direction, a view showing an item twice or an item with no drawing |
| `step.pmi-not-measurable` | a dimension does not fit its faces: a diameter on a plane, a distance between faces that are not parallel, a pattern whose features differ in size |
| `step.pmi-face-not-written` | an item's face is not in the file, such as a face an export repair removed |
| `step.pmi-unsupported-body` | the body has expanded charts or a drafted cylinder, whose writers do not name faces yet |

## What this piece is for

Piece 7 writes bodies as STEP AP242 files (ISO 10303-21 text) that other kernels read as valid solids. It is the outbound half of conversion at the border (DESIGN.md): exact geometry becomes ordinary STEP entities, and the export proves and reports the largest distance between what it wrote and the exact model.

Part and assembly writers share the symbolic AP242 product and geometry graph. Placement, colour and PMI link to product or representation handles before the writer gives them Part 21 numbers. The layout keeps the existing entity numbers, line order and part deviation reports.

## Number types

| What | Type | Meaning |
| --- | --- | --- |
| Geometry read | the model's definitions; `Point3`, `RVector3`, `Real` from piece 4's `curve_form` | Exact |
| Numbers written | decimal text | Rounded to `significant_digits` significant digits |
| `max_deviation`, `curve_tolerance` | `Rational` | Millimetres, exact |
| Work inside the export | `Ball` | Proven enclosures |

## The file

### Text

The file is ASCII text with `\n` line ends and no other white space outside strings. It is exactly:

```
ISO-10303-21;
HEADER;
FILE_DESCRIPTION(('catallax export'),'2;1');
FILE_NAME('<name>.step','1970-01-01T00:00:00',(''),(''),'catallax','catallax','');
FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF { 1 0 10303 442 1 1 4 }'));
ENDSEC;
DATA;
<one entity per line>
ENDSEC;
END-ISO-10303-21;
```

`<name>` is `StepOptions::product_name` written as a STEP string (below). Each entity line is `#n=ENTITY(...);`, with `n` from 1 up and no gap, in increasing order, and no space anywhere outside strings.

**Strings.** The writer encloses strings in apostrophes and doubles any
apostrophe or backslash inside. It encodes ASCII control characters and DEL
with `\X\` and two hexadecimal digits. It writes non-ASCII characters in the
Basic Multilingual Plane with `\X2\` and four digits, and supplementary
characters with `\X4\` and eight digits. A `\X0\` ends each `\X2\` or `\X4\`
escape. All hexadecimal digits are uppercase.

**Numbers.** A real number is written with `significant_digits` significant digits (a value below 1 is treated as 1), as a decimal within one unit in its last written place of the exact value. Its text is piece 1's `to_decimal_bounds` notation with two changes that STEP needs: a number without a decimal point or exponent gets a trailing `.` (`12000.`), and a number in scientific notation has `E` for `e` and a `.` after its first digit when it has no other (`1.E+30`, `2.5E-7`). Zero is `0.`. Which of the two nearest decimals is written is the creator's choice; it is deterministic. When the budget allows no enclosure narrow enough to prove a decimal within that unit, the export refuses with `step.budget-exhausted` (Budgets and the deadline). Integers that STEP needs as integers (a B-spline degree, knot multiplicities, the year 2014) are written as plain digits.

An enclosure that contains zero does not establish an exact zero. If decimal refinement stalls, piece 1 may prove the number coincident with zero; only that proof permits `0.` with zero rounding error. A nonzero or unresolved value keeps the existing certification refusal. Successful decimal certificates retain their existing bounds.

### The fixed entities

Entities `#1` to `#20` are always these, with `<name>` the product name, `<u>` the uncertainty (below) and `<items>` the list `#17` followed by the solids:

```
#1=APPLICATION_CONTEXT('managed model based 3d engineering');
#2=APPLICATION_PROTOCOL_DEFINITION('international standard','ap242_managed_model_based_3d_engineering',2014,#1);
#3=PRODUCT_CONTEXT('',#1,'mechanical');
#4=PRODUCT('<name>','<name>','',(#3));
#5=PRODUCT_DEFINITION_FORMATION('','',#4);
#6=PRODUCT_DEFINITION_CONTEXT('part definition',#1,'design');
#7=PRODUCT_DEFINITION('design','',#5,#6);
#8=PRODUCT_DEFINITION_SHAPE('','',#7);
#9=SHAPE_DEFINITION_REPRESENTATION(#8,#16);
#10=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#11=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
#12=(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT());
#13=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(<u>),#10,'distance_accuracy_value','maximum deviation from the exact model');
#14=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#13))GLOBAL_UNIT_ASSIGNED_CONTEXT((#10,#11,#12))REPRESENTATION_CONTEXT('',''));
#15=PRODUCT_RELATED_PRODUCT_CATEGORY('part',$,(#4));
#16=ADVANCED_BREP_SHAPE_REPRESENTATION('<name>',(<items>),#14);
#17=AXIS2_PLACEMENT_3D('',#18,#19,#20);
#18=CARTESIAN_POINT('',(0.,0.,0.));
#19=DIRECTION('',(0.,0.,1.));
#20=DIRECTION('',(1.,0.,0.));
```

`<u>` is the larger of `curve_tolerance` and `max_deviation`, written rounded up to `significant_digits` digits.
An empty body list, or bodies that are all `Empty`, give a file whose `<items>` is `#17` alone.

### Solids

For each body in `bodies` order and each of its lumps in order, one item of `<items>`:

- a lump with one shell: `MANIFOLD_SOLID_BREP('',#shell)`;
- a lump with voids: `BREP_WITH_VOIDS('',#outer,(#void1,...))`, each void an `ORIENTED_CLOSED_SHELL('',*,#shell,.F.)`.

A shell is `CLOSED_SHELL('',(#face1,...))` with its faces in shell order. A void shell is written with its faces reversed (each `ADVANCED_FACE`'s `same_sense` negated and each `FACE_BOUND`'s orientation `.F.`), so that the oriented shell's `.F.` gives back the model's faces, which point into the void.
Lumps share no faces, edges or vertices (piece 3, `JUDGE-INTERFACE.md`, ND4), so each solid's topology entities are its own. Geometry entities (curves and surfaces) are written once per definition and may be shared between solids. Points are not: each `VERTEX_POINT` has its own `CARTESIAN_POINT`, even when two vertices of touching lumps use one `PointId`.

### Topology

| Model entity | STEP entity |
| --- | --- |
| face | `ADVANCED_FACE('',(#bound1,...),#surface,<same_sense>)`, `same_sense` `.T.` when the face's sense is `Same` |
| coedge loop | `FACE_BOUND('',#loop,.T.)` with `EDGE_LOOP('',(#oe1,...))` |
| vertex loop | `FACE_BOUND('',#loop,.T.)` with `VERTEX_LOOP('',#vertex)` |
| coedge | `ORIENTED_EDGE('',*,*,#edge,<orientation>)`, `.T.` when the coedge's sense is `Same` |
| edge | `EDGE_CURVE('',#start,#end,#curve,<same_sense>)`, `.T.` when the edge's sense is `Same` |
| vertex | `VERTEX_POINT('',#point)` with `CARTESIAN_POINT('',(x,y,z))` |

No `FACE_OUTER_BOUND` is written, because the model has no outer loop. Loops, coedges and faces keep the model's orientation, which is STEP's: the face lies to the left of each bound, seen from the side its normal points to.
No `PCURVE`, `SURFACE_CURVE` or `SEAM_CURVE` is written by this legacy encoding (ND5); the seam and chart encoders below add them where they apply.

**Entities STEP needs that the model lacks.** They are counted in `added_vertices` and `added_edges`, and the manifest reports them apart from the answer's topology.

- A ring edge gets one vertex, at its curve's parameter origin (piece 2's `parameter_origin`: a circle's or ellipse's `t = 0` point, an intersection curve's witness); its `EDGE_CURVE` starts and ends there.
- A loopless sphere face gets two vertices at its poles, `center - radius e3` and `center + radius e3`, and one seam edge from the first to the second along the half meridian through `center + radius e1`, on a `CIRCLE` with centre `center`, axis `-e2`, reference direction `e1` and the sphere's radius. Its bound is `EDGE_LOOP('',(#oe+,#oe-))`: the seam edge `.T.`, then `.F.`.
- A loopless torus face gets one vertex at `center + (major + minor) e1`, and two edges, each a closed curve starting and ending there: the tube circle with centre `center + major e1`, axis `-e2`, reference direction `e1` and radius `minor`; and the outer equator with centre `center`, axis `e3`, reference direction `e1` and radius `major + minor`. Its bound is `EDGE_LOOP` of the tube `.T.`, the equator `.T.`, the tube `.F.`, the equator `.F.`.

Here `e1`, `e2` and `e3` are the surface's frame (piece 2). These choices put the added entities on the seams of `JUDGE-INTERFACE.md`.

#### Decimal-collapsed planar wire gaps

An exact planar face can have two disjoint wires whose straight edges become
overlapping segments after decimal rounding. Keeping those separate wires would
write invalid topology. The exporter may reconnect them when one written segment
is strictly contained in the other, their travels oppose, and the two neighbouring
faces have parallel exact planar supports and coincident written supports.
The actual rounded line carriers, not just their endpoints, must coincide.

The gap is a constant translation between parallel exact lines. Its exact rational
L1 width bounds the Euclidean displacement over the entire removed ribbon and the
neighbouring face's change of support. That bound must not exceed either the
requested `curve_tolerance` or the unchanged 1 nm modelling tolerance. The two
wires become one and the parallel neighbouring faces become one. Split edges and
merged-face rounding errors include the displacement bound. No geometry checker,
sampling, increased tolerance or model-side merge participates in export.
A recipe boolean already merges a gap under 1 nm between its operands' planes
in the model (piece 5, sub-tolerance planes), so for recipe parts this repair
handles the gaps that reach export: those inside one operand and those that
merge's conditions leave. Direct `boolean` calls keep their exact gaps.

`StepReport.regularizations` records each reconnection's face, edge pair,
neighbouring face pair and proven `max_deviation`. The report's topology counts
describe the file, which can now have fewer faces than the unchanged exact model.
The seam/ring `added_edges` and `added_vertices` counters retain their meanings.
Files with separated written wires follow the original writer and keep their
bytes.

#### Planar steps too narrow to read

OpenCASCADE cannot translate an edge of at most 1e-7 mm: its raw translator
rejects the shape, and its standard reader removes the edge and loses area on the
walls beside it. That floor is fixed and does not follow the file's declared
uncertainty. An exact planar face can be such a ribbon: a four-edge wire with two
straight end edges at or below the floor, written, between two longer straight
edges at least ten times their length. The exporter removes that ribbon when its
two long edges border planar walls facing the same way, so the ribbon is a step
between them, and one wall can move onto the other's plane.

A wall can move when it has one wire of straight edges, every neighbour across
those edges is planar and still contains the moved edge, and each of its vertices
has one edge outside the wall or already lies on the kept plane. A ribbon vertex
then lands on the far end of its end edge. Any other vertex with one outside edge
slides along it to the kept plane, and a vertex with more stays where it is. A
vertex that lands on a vertex the neighbour already has needs no other check
against that neighbour, whose earlier repair may already carry a deviation. Of the
walls that can move, the one with the smaller area moves, which changes the file's
volume least. All of this is exact and spends no decision work until a short-ended
ribbon exists. A shell holding a vertex loop keeps its topology.

The moved wall maps piecewise linearly, so no point of it, the ribbon or a
neighbour's trim moves further than a vertex does. The largest L1 vertex movement
is the repair's displacement bound, which must not exceed the requested
`curve_tolerance` or the 1 nm modelling tolerance. Changed faces and edges carry
that bound in their error, so `max_deviation` includes it. A larger bound, or any
failed check, keeps the original topology and bytes.

Each repair removes the ribbon and the moved wall, two faces, and the ribbon's
four edges. `StepRegularization::removed_faces` and `removed_edges` record the
count for both repair classes, so a consumer can reconcile the file with the exact
body: exact faces equal `StepReport.faces` plus every record's `removed_faces`, and
exact edges plus `added_edges` equal `StepReport.edges` plus every record's
`removed_edges`. The exact model, its names, its measured properties and its marks
do not change. The written solid differs from the exact one by at most the reported
deviation; a 1e-7 mm step on a 900 mm2 wall changes the file's volume by 9e-5 mm3.

A step wider than the floor keeps its bytes, however close. A whole body scaled
down until every edge is short does not qualify for this repair. The short-edge
check below refuses any remaining straight edge at or below the reader floor.

#### Planar wedges too narrow to read

A planar face's wire can also turn back on itself across one straight edge at or
below the floor, written, between two straight edges at least ten times its
length. When those two edges border planar walls facing the same way, the face
holds a wedge closing to that short edge, and the exporter closes it. One wall
moves onto the other's plane by the rules above: its vertex on the short edge
lands on the edge's other end, so the two long edges fold onto one line. The short
edge and both long edges leave the file, the moved wall becomes part of the kept
one, and one straight edge joins the long edges' far ends unless they are one
vertex. A three-sided wedge face is then empty and leaves too. The new edge's
error is the larger of the two long edges' errors plus the displacement bound.

Each repair removes the moved wall and, for a three-sided wedge, the wedge face:
one or two faces. It removes the three edges and adds the joining edge when there
is one: two or three edges. The new edge can itself be too short to read, as when
a plate's front leans 2e-17 mm proud of a flange and the flange starts 2e-28 mm in
from the plate's side; the next repair then closes the wedge it bounds. A wedge
wider than the floor keeps its bytes as a step does.

Other narrow shapes, such as a ribbon with more than four edges, a narrowing with
no short edge, or a curved neighbour, do not qualify for these repairs. Remaining
short straight edges follow the collapse-or-refuse rule below.

#### Straight edges below the reader floor

A written straight edge at or below 1e-7 mm cannot remain in the file. After the
planar repairs, the exporter removes a redundant subdivision when its vertex has
exactly two incident edges, both straight and on the same curve. Their endpoints
must lie in order on one line, and removing the short edge must leave two ordinary
closed face wires. The exporter collapses the subdivision vertex onto the short
edge's other endpoint and extends the continuation over both segments. This
preserves the boundary exactly, including curved faces that use that boundary.
The copied body's topology must still pass `Model::check`.

The repair record reports zero deviation, zero removed faces and one removed
edge. Its `edges` name the short segment and continuation; `merged_faces` name
the two affected faces, which remain separate. The exact model stays unchanged.
The same endpoint check covers straight seams generated by cylindrical and
conical bands, even when the exact model has only circular boundary edges.
If any remaining straight edge or generated straight seam has written endpoint
separation at or below 1e-7 mm, export refuses with `step.sub-tolerance-edge` and writes nothing. This
includes a thin solid whose collapse would remove its volume, and a file
tolerance too tight for the existing planar repairs. The reader floor is confined
to STEP export and does not change construction or the kernel's tolerance policy.


### Geometry

Directions are written as unit vectors: the exact direction divided by its exact length, rounded.

| Model geometry | STEP entity |
| --- | --- |
| plane | `PLANE('',#a)`, `#a` placed at `origin` with axis `normal` and reference direction `ref_dir` |
| cylinder | `CYLINDRICAL_SURFACE('',#a,radius)`, placed at `origin`, axis `axis`, reference `ref_dir` |
| cone | `CONICAL_SURFACE('',#a,0.,semi_angle)`, placed at `apex`, axis `axis`, reference `ref_dir`, with `semi_angle = atan(slope)` in radians |
| sphere | `SPHERICAL_SURFACE('',#a,radius)`, placed at `center`, axis `axis`, reference `ref_dir` |
| torus | `TOROIDAL_SURFACE('',#a,major,minor)`, placed at `center`, axis `axis`, reference `ref_dir` |
| outer sheet of a torus whose tube is wider than its core circle | `DEGENERATE_TOROIDAL_SURFACE('',#a,major,minor,.T.)`, placed as a torus; with equal written radii it is a `TOROIDAL_SURFACE` |
| a curve whose `curve_form` is a line | `LINE('',#p,#v)` with `#p` at `origin` and `VECTOR('',#d,1.)`, `#d` along `dir` |
| a circle form | `CIRCLE('',#a,sqrt(radius_sq))`, placed at `center`, axis `normal`, reference `ref_dir` |
| an ellipse form | `ELLIPSE('',#a,sqrt(major_sq),sqrt(minor_sq))`, placed at `center`, axis `normal`, reference `major_dir` |
| a branch form | one `B_SPLINE_CURVE_WITH_KNOTS` per edge, below |

In the retained analytic `write_step` path, a placement is `AXIS2_PLACEMENT_3D('',#location,#axis,#ref)` with a `CARTESIAN_POINT` and two `DIRECTION` entities of its own. Each `LINE`, `VECTOR`, placement and fitted branch B-spline has its own points and directions; nothing below a curve or surface entity is shared. The separate certified spline-prism exporter above deliberately shares its surface-boundary controls.
One curve entity is written per `CurveId` with a closed form, and shared by all edges on it. One surface entity is written per `SurfaceId`.
Thus analytic supports keep their analytic form (ND7), their seams stay where the model has them, and analytic curves stay analytic even when they are intersection curves with irrational data. The separate spline path exports the actual spline rather than an analytic proxy.

**Branches.** An edge on a curve with no closed form is written as one non-rational `B_SPLINE_CURVE_WITH_KNOTS('',degree,(#cp1,...),.UNSPECIFIED.,<closed>,.F.,(multiplicities),(knots),.UNSPECIFIED.)`, fitted to piece 4's `trace` of the edge's arc in the edge's direction. It is clamped (its end knots have multiplicity `degree + 1`), its first and last control points are the written points of the edge's start and end vertices (the same decimals), `<closed>` is `.T.` exactly when they are the same vertex, and the `EDGE_CURVE`'s `same_sense` is `.T.`. Degree, knots and control points are the creator's choice, within the deviation rule. Each B-spline counts in `approximated_curves`.

### Parts of a conic far larger than the edge

A reader finds an edge on a conic from the conic's centre and axes, and both
the file and the reader keep about sixteen digits of them. A plane that leans
1e-15 off the axis of a cylinder cuts an ellipse with a half axis of 1e16 mm:
exact, and as written no guide to where a 40 mm edge of it runs. A plane beside
the axis of a cone, or along one of its lines, gives such parabolas, hyperbolas
and ellipses too.

So an edge between two vertices on a conic is written by the first of these that holds:

1. A `LINE` through the two written vertices, where the edge leaves its chord by
   no more than the written conic is off, reading in binary64 included, and by no
   more than `curve_tolerance`. The file could not tell the two apart.
2. The conic, where a reader follows it to `curve_tolerance`.
3. The rational B-spline curve of degree 2 with three controls: the written
   vertices and the corner of their tangents (piece 2's `ConicArc`). It is the
   same curve with numbers of the size of the edge.
4. The conic with the mark `step.tolerance-not-reached`, or a refusal with
   `step.unreadable-curve` where it is off by the length of the edge or more.

A hyperbola that turns round its vertex closer than `curve_tolerance` to its two
asymptotes, as the cut of a cone right beside its apex, is written as two lines
through an added vertex. It counts in `added_vertices` and `added_edges`.

### Order and numbering

Entities from `#21` on are numbered in the order a depth-first walk first reaches them: start at `#16`'s items after `#17`; at each entity, visit its references in the order they appear in its own text, and number an entity when it is first reached. An entity reached again keeps its number. So the text of every entity is fixed by the model, and the same body and options give the same bytes on every machine (DESIGN.md, R10).

## The deviation

`StepReport::max_deviation` is a proven rational upper bound, in millimetres, on all of:

1. the distance between each written vertex point and the exact vertex;
2. for each edge written, the edges this piece adds included, the distance from every point of the exact arc to the written curve, and from every point of the written curve between the written vertex points (the part the edge uses) to the exact arc;
3. for each face, the distance from every point of the exact face to the written surface.

It covers decimal rounding and spline fitting. It is 0 exactly when every written number equals its exact value and no curve is approximated (for example a block with integer sizes at an axis-aligned pose).

`max_deviation` is at most `curve_tolerance`, unless the answer carries a mark `step.tolerance-not-reached` of kind `BoundKind::Distance` whose bound is `max_deviation` (ND5). This piece adds that mark, once, when:

- rounding at `significant_digits` alone makes the deviation larger than `curve_tolerance`, or
- the budget did not allow a spline fit within `curve_tolerance`; it then writes the best fit it proved.

How the bounds are proven is the creator's choice. A method that fits: bound the effect of rounding a point, a direction or a radius on each entity over the extent of the face or edge that uses it (a plane's tilt error times the face's radius about its placement point, a sphere's centre and radius errors added), and bound a spline's distance from its arc on each knot span from Taylor enclosures of the trace and exact evaluation of the polynomial span.

## Budgets and the deadline

This piece counts its `Ball` work as piece 6 does: one operation at working precision `p` costs `ceil(p / 64)^2` units, and it never uses more than the `Decider` policy's `max_precision_bits` or `max_work` on one curve or surface. Exact values it rounds (vertex positions, irrational centres and radii) are enclosed through `Decider::enclose` and `GeomStore::enclose_point`, which refuse after the deadline. So after the deadline an export refuses with `numbers.deadline` at its first such call and writes nothing, and one that needs none may finish (ARCHITECTURE.md, "The time budget").

An export reuses its enclosures: a value enclosed once is charged once in that
operation, whichever face, edge or vertex asks again. This holds for every body
and does not depend on what the same operation did before the export.

The certified spline-prism and drafted-cylinder writers also check the deadline
after rendering and before publishing. This last check does not charge the
operation's work allowance.

The export refuses with `step.budget-exhausted` and writes nothing when the budget allows no proven bound on something the file needs. Two examples are `atan(slope)` for a cone under `max_work = 0`, and a spline fit to a branch whose first bound needs more work than is left. It also refuses when an enclosure is too wide to write a number within one unit in its last written place. A spline fit whose proven bound misses `curve_tolerance` is not refused: it is written with the mark `step.tolerance-not-reached` (The deviation). The export never builds a `numbers.*` refusal of its own; those come only from piece 1's calls.

## Writing

Several `bodies` are several solids of one product. Solids of different models, and ones within a tolerance, become one product by `catallax_import::join_step_solids`, from the file that each of them has.

`write_step(model, bodies, options, dec, out)` builds the whole file first and writes it to `out` only when everything succeeded, so a refusal writes nothing. An error from `out` is refused with `step.io-error`, whose detail is the error's text; the bytes already written are then undefined.
The returned `StepReport` counts what the file holds: `solids` (items of `#16` other than `#17`), `faces`, `edges` (`EDGE_CURVE` entities) and `vertices` (`VERTEX_POINT` entities), each including what was added, and `added_vertices`, `added_edges`, `approximated_curves`, `max_deviation` and the per-gap `regularizations` records.
`write_step_styled(model, bodies, options, styles, dec, out)` writes the same file with face colours and layers; its doc comment states the entities it writes.

## How this piece uses the earlier pieces

- **Outcomes.** `write_step` returns `Answered<StepReport>`, whose marks hold only `step.tolerance-not-reached`. A refusal of pieces 1, 2 or 4 is returned unchanged.
- **Budgets.** As stated above; this piece never creates a `Decider` or a policy.
- **Facts.** This piece reads no facts and records none.
- **Geometry.** Piece 2's definitions and `parameter_origin`; piece 4's `curve_form` for every edge curve, and `trace` for every branch edge.

## Refusal codes

| Code | When |
| --- | --- |
| `step.not-solid` | a body's kind is neither `Solid` nor `Empty` (piece 3 has no such kind yet, so no test reaches it) |
| `step.unsupported-geometry` | a surface or curve form this piece cannot write; the detail names the face and the step that made it. An edge of an extruded spline wall that is neither along the sweep nor the wall's own span moved along it is one |
| `step.io-error` | writing to `out` failed |
| `step.sub-tolerance-edge` | a straight edge at or below the 1e-7 mm reader floor remains after certified export repairs, or a subdivision collapse fails the topology check |
| `step.unreadable-curve` | the rounded numbers of a conic leave the place of an edge on it uncertain by the edge's own length or more, and no line or rational curve through its ends keeps the tolerance |
| `step.budget-exhausted` | the budget allowed no proven bound on a value or spline fit the file needs, or no enclosure narrow enough to write a number within one unit in its last written place |
| `step.seam-unsupported` | `StepOptions::seams` is `Seams::Required` and the finished file breaks the seam contract; the detail counts the failing faces by surface type and names the first |
| `step.style-invalid` | `write_step_styled` was given a colour channel outside zero to one |
| `step.style-unsupported-body` | `write_step_styled` was given styles for a body with expanded charts, a drafted cylinder or faces the export regularizes |

Refusals of pieces 1, 2 and 4 pass through unchanged.

## Programming errors

These may panic. None can come from a question file:

- a `BodyId` from another model, or out of range;
- a body that fails `Model::check`.

## Exact public interface

The crate re-exports these types at its root. Everything listed is `pub`. The compiled crate in `crates/catallax-step` is authoritative if a signature listing becomes stale; update this contract with any API change.

```rust
#[derive(Clone, PartialEq, Eq, Hash, Debug)]
pub struct StepOptions { pub product_name: String, pub curve_tolerance: Rational, pub significant_digits: u32 }
// StepOptions: Default ("catallax", 1/10^7 mm, 17 digits)
#[derive(Clone, PartialEq, Eq, Hash, Debug, Default)]
pub struct StepReport {
    pub max_deviation: Rational,
    pub approximated_curves: usize,
    pub added_vertices: usize,
    pub added_edges: usize,
    pub solids: usize,
    pub faces: usize,
    pub edges: usize,
    pub vertices: usize,
}
pub fn write_step<W: std::io::Write>(model: &Model, bodies: &[BodyId], options: &StepOptions, dec: &mut Decider, out: &mut W) -> Answered<StepReport>;
```

## What defines correct behaviour

The test writer builds tests from the cases below, parsing the file with a small test-only reader of the syntax above (or a third-party STEP parser used only as a dev-dependency). Every expected answer follows from this description and maths.

### The text

1. `block([2, 3, 5], identity)` with default options: the file starts with the header above with `catallax` as the name and `<u> = 1.E-7`, holds entities `#1` to `#20` exactly as listed, and has these entity counts in all (the fixed entities included): `MANIFOLD_SOLID_BREP` 1, `CLOSED_SHELL` 1, `ADVANCED_FACE` 6, `FACE_BOUND` 6, `EDGE_LOOP` 6, `ORIENTED_EDGE` 24, `EDGE_CURVE` 12, `VERTEX_POINT` 8, `CARTESIAN_POINT` 27, `LINE` 12, `VECTOR` 12, `DIRECTION` 26, `AXIS2_PLACEMENT_3D` 7, `PLANE` 6; 170 entities. The report: `solids 1`, `faces 6`, `edges 12`, `vertices 8`, nothing added or approximated, `max_deviation 0`, no mark. The eight vertex points are the corners, written `(0.,0.,0.)`, `(2.,0.,0.)` and so on.
2. Numbering: every reference `#n` in the file names an entity that exists, every entity from `#21` on is reached by the walk, and renumbering by the walk rule reproduces the file.
3. `cylinder(2, 5, identity)`: `ADVANCED_FACE` 3, `FACE_BOUND` 4, `EDGE_LOOP` 4, `ORIENTED_EDGE` 4, `EDGE_CURVE` 2, `VERTEX_POINT` 2 at `(2.,0.,0.)` and `(2.,0.,5.)` (the seam), `CIRCLE` 2 of radius `2.`, `PLANE` 2, `CYLINDRICAL_SURFACE` 1; `added_vertices 2`, `added_edges 0`, `max_deviation 0`.
4. `sphere(5, identity)`: `ADVANCED_FACE` 1, `EDGE_LOOP` 1 with two `ORIENTED_EDGE`s of one `EDGE_CURVE` (`.T.` then `.F.`), `VERTEX_POINT` 2 at `(0.,0.,-5.)` and `(0.,0.,5.)`, one `CIRCLE` through `(5.,0.,0.)`, `SPHERICAL_SURFACE` 1 of radius `5.`; `added_vertices 2`, `added_edges 1`.
5. `torus(3, 1, identity)`: one `VERTEX_POINT` at `(4.,0.,0.)`, two `EDGE_CURVE`s on `CIRCLE`s of radius `1.` (centre `(3.,0.,0.)`) and `4.` (centre `0`), one `EDGE_LOOP` of four `ORIENTED_EDGE`s, `TOROIDAL_SURFACE` 1 with `3.` and `1.`; `added_vertices 1`, `added_edges 2`.
6. `cone(3, 0, 4, identity)`: no `VERTEX_LOOP`; the cone face's one `EDGE_LOOP` is the base ring, then a seam edge from the apex vertex `(0.,0.,4.)` to the ring vertex `(3.,0.,0.)` `.F.`, then the same seam `.T.`. A `CONICAL_SURFACE` placed at `(0.,0.,4.)` with axis `(0.,0.,-1.)`, radius `0.` and `semi_angle` within one unit in the last place of `atan(3/4) = 0.6435011087932843868...`; `added_vertices 1` (the base ring), `added_edges 1` (the seam). Its `max_deviation` is positive and at most `curve_tolerance`, since the angle is rounded.
7. Strings: the product name `a'b\c` is written `'a''b\\c'`; `é` is written `'\X2\00E9\X0\'`.
8. `empty(model)` alone, and an empty `bodies` list: the twenty fixed entities only, with `<items>` `#17`.

### Several solids and voids

9. A body of two lumps (piece 3's case 15, two blocks): two `MANIFOLD_SOLID_BREP`s, 12 faces, 24 edges, 16 vertices.
10. Piece 3's case 17, a block with a void: one `BREP_WITH_VOIDS` with one `ORIENTED_CLOSED_SHELL` (`.F.`) whose `CLOSED_SHELL`'s six faces have `same_sense .T.` and `FACE_BOUND`s with `.F.`.
11. Two bodies passed together: their lumps in order, one file.

### Positions and the deviation

12. `block([1/3, 1/3, 1/3], identity)` with 5 digits: the corner `(1/3, 1/3, 1/3)` is written `(0.33333,0.33333,0.33333)` or with `0.33334`; `max_deviation` is at least `sqrt(3) / 300000` (about `5.774e-6`, the distance between that corner and `(0.33333, 0.33333, 0.33333)` when that is what was written, larger otherwise), and the answer carries `step.tolerance-not-reached` with that bound. With 17 digits: `max_deviation` at most `10^-7` and no mark.
13. Posed: `block([2, 3, 5], pose)` with rotation `(2, 1, 0, 0)` (matrix with entries `0, ±3/5, ±4/5, 1`) and translation `(10^6, -7, 1/3)`: every written point is within one unit in its last place of the exact posed corner, every direction within the same of the exact unit vector, and `max_deviation` is at least the largest true distance between a written and an exact vertex.
14. Scale: `block([2, 3, 5] * 10^30, identity)` with 17 digits: the sizes are exact decimals, so `max_deviation` is 0. `block([10^30 / 3, 1, 1], identity)`: rounding at 17 digits moves the corner by about `3.3 * 10^12`, so `max_deviation` is at least that and the mark is present.
15. The written geometry holds the exact geometry within `max_deviation`: for every case here, the test parses each `CARTESIAN_POINT`, `DIRECTION` and radius, and checks that each exact vertex is within `max_deviation` of its written point (exact rationals), and that each exact vertex is within `max_deviation` of the written surface of every face that uses it (the distance to a written plane, cylinder or sphere in exact arithmetic, or in a proven enclosure).

### Intersection curves

These need piece 4 to make the curves.

16. A body with edges on intersection curves with a line form or a circle form (piece 5's case 13 or the irrational case of 30, or a hand-built body on piece 4's case 6 lines): those edges are written as `LINE` and `CIRCLE`, never as B-splines, and `approximated_curves` is 0.
17. A body with branch edges (piece 5's case 23 `A ∩ B`, or a hand-built body on piece 4's case 25 loop): each branch edge is one `B_SPLINE_CURVE_WITH_KNOTS`, clamped, with its first and last control points equal (as text) to its vertices' points; `approximated_curves` counts them. The test evaluates each B-spline exactly from its written decimals at 1,000 parameters per span and checks that every point is within `max_deviation` of both of the branch's surfaces, by the exact distance to each surface enclosed with `Ball` arithmetic (piece 2's distance conversions are upper bounds that can be up to about twice the distance, so they may be used only against `2 max_deviation`), and that `max_deviation` is at most `10^-7`. With `curve_tolerance` `10^-12`: the same check at `10^-12`, or the mark with the bound reached.
18. Under `BudgetPolicy { max_precision_bits: 64, max_work: 10_000 }` (this budget admits piece 1's `f64` filter), case 17 either meets the tolerance, carries the mark with its proven bound, or is refused by piece 1, 2 or 4 with that piece's code unchanged or with `step.budget-exhausted`, writing nothing to `out`. Piece 4's `trace` may refuse at this budget, for example with `numbers.budget-exhausted`, since it refuses whenever a decision locating the arc's ends ends `NotExact` or piece 1 refuses. When the export answers, the bound always holds. Under `BudgetPolicy { max_precision_bits: 64, max_work: 0 }` every export of cases 1 to 17 gives the same three outcomes: an answer within the tolerance, an answer with the mark whose bound holds, or one of those refusals.

### Determinism

19. Exporting the same body twice gives the same bytes. Exporting it on eight threads, from eight clones of the model, gives the same bytes.
20. A `Decider` whose deadline has passed: each export either refuses with `numbers.deadline`, writing nothing to `out`, or writes the same bytes as with no deadline, never others (ARCHITECTURE.md, "The time budget").

### Reading back

Tests in this repository check the STEP structure above. Interoperability with other CAD readers needs separate measurement. A rejected form is an exchange-contract question, not permission for a silent local fallback.

### Volume and running time of the tests

Cases 13, 14 and 15 are the generated families: run them on at least 1,000 random rational poses and sizes per test run, from fixed seeds. Keep the default test run under about 5 minutes in release mode on one core.

## Values checked for this description

The architect counted the entities of cases 1, 3, 4, 5 and 6 from the mapping above, and checked `atan(3/4) = 0.643501108793284386802809228717...`, `sqrt(3) / 300000 = 5.7735026918962576...e-6` and `10^30 / 3` rounded at 17 digits with `sympy`.

## Speed: measured, never gated

No test fails for speed. A benchmark target measures and prints:

1. time and file size against face count, for the primitives and for the results of the initial Boolean cases;
2. B-spline control-point counts and fitting time against `curve_tolerance` (`10^-6` to `10^-12`) for the branches of piece 4's cases 17 to 26.

The numbers are written to the benchmark output so later runs can be compared.

## Out of scope for this piece

- STEP import (conversion on the way in comes later).
- Assemblies, colours, product metadata beyond one part.
- Free-form surfaces, which the model does not have yet.
- Any tolerance inside the kernel. The deviation here is a reported bound at the border.
