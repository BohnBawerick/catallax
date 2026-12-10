# P8 evidence: swept and offset surfaces in the phase 6 STEP census

This note records why the census files whose first blocker is an unsupported swept or offset surface do not open as checked solids, and what would let them. It measures against the [phase 6 census baseline](../research/step-census-phase-6/README.md) (P1).

## Result against P1

0 of the 35 files gain a checked solid export. The changes tried are listed below; none moved a file. This note ships no import change.

## The 35 files

P1 lists 23 files with first blocker `unsupported:OFFSET_SURFACE` and 12 with `unsupported:SURFACE_OF_LINEAR_EXTRUSION`. Reading their sources:

- Every `OFFSET_SURFACE` offsets a spline surface: a `B_SPLINE_SURFACE`, or an extrusion or revolution of a B-spline curve. None offsets a plane, cylinder, sphere, cone or torus.
- The refused extrusions sweep an `ELLIPSE` along its own axis, or a `CIRCLE` at an angle to its axis. Most ellipse frames are written as rounded decimal unit vectors, so they have no exact rational normalisation. No file extrudes a line or a circle along its own axis.
- 9 files hold open shells or shell-based surface models and cannot count as checked solids under the census rule: 00000341, 00003341, 00003636, 00004060, 00004651, 00005296, 00005510, 00005594, 00008543.
- Every solid that carries an ellipse or circle extrusion also has B-spline surfaces and B-spline edges.

## Where the files actually stop

The census first blocker is the exact reader's first refusal. The reader refuses the whole file at its first unsupported entity, and the file then goes to the tolerant native admission. Rerunning the census observer with no work cap on the 35 files at main `67e579b06` gave these native blockers:

- `curve_fit`, "periodic parameters are outside the source chart cover": an edge parameter interpolated in binary64 from the high end of its range lands about 1e-16 of the domain width outside the curve's knot domain. This is general, not specific to swept or offset surfaces.
- `curve_fit`, knot data the exporter wrote with a zero-width end span: equal or slightly decreasing knot values such as `(1.47E-17, 0.0)` with multiplicities `(4, 3)`, and two curves whose knots are all `0.0`.

With both of those removed in a scratch build, 6 files opened with every body solid (00000773, 00001881, 00002700, 00003119, 00003148, 00007248). Each export from 00001881, 00002700, 00003119, 00003148 and 00007248 failed the census's OpenCASCADE raw builder check; 00000773 reached the deadline during export. The other offset files then ran past the 600 s census deadline: native offset-of-spline charts evaluate a symbolic unit-normal expression with interval derivatives for every projection, and one 29-face file was still running after 40 minutes. Seeding each projection from the offset's basis did not bring them under the deadline.

## Which tiers pass

A sample of 30 P1 passes and 30 P1 files that open fully but fail the builder check, all under 8 s, rerun at main `67e579b06`:

| Sample | Bodies by proof |
| --- | --- |
| 30 passes | certified in 7 files, numerical in 23; no native sampled body |
| 30 failures | native sampled bodies in 29 |

A file gains only when its bodies reach the certified or numerical tier.

- The certified build needs every edge to lie exactly on its surface. Rounded decimal vertices on curved carriers rarely do, and a fitted offset never does.
- The numerical analytic family admits planes, cylinders, fitted cones and ring tori bounded by lines and circles, and the numerical STEP writer exports only those.

So the spline faces and B-spline edges in all 26 reachable files have no tier that exports a checked solid today.

## What would unlock them

1. A numerical spline face family: spline faces and B-spline edges with fitted UV trims through numerical admission, and their numerical STEP export with pcurves.
2. Then spline offsets read as the certified bicubic offset net of PR 798, with the net's error bound recorded as the face's deviation, and ellipse extrusions as elliptic cylinders with ellipse edges in the same family.

Item 1 is added to the roadmap under 6.1 as P22.

## Rerunning

The measurements used the census observer `crates/catallax-import/examples/opened_import.rs` and `tools/research/opened_import_census.py` exactly as the [P1 protocol](../research/step-census-phase-6/README.md#rerun-procedure) describes: no work cap, a 600 s deadline per file, OpenCASCADE 8.0.1.1 for the raw check.
