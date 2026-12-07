# Target parts

The [M5 scoreboard](../docs/archive/milestones/M5-scoreboard.md) adds ten answering
real parts from the pinned R8 corpus beside these synthetic targets. It also
republishes all eight P0 cases with translated, scaled and seam-shifted copies.
Its shared-machine clocks are observations for M26, not a timing qualification.
Original recipes and the historical census are unchanged. Private corpus
wrappers are prepared at runtime with `tools/research/m5_scoreboard.py`;
source geometry is not checked in.

These are versioned `catallax-recipe` inputs for the roadmap's target parts. P5 uses version 4 for the [reviewed roll-over migration](../docs/archive/interface-changes/2026-10-27-p5-roll-over-recipe-migration.md). Dimensions use exact decimal or rational strings in millimetres. P0 has eight separate recipes so an early refusal cannot hide another hard-case family.

| Input | Fixed dimensions and construction |
| --- | --- |
| `P0/crossing-pipes.json` | Two perpendicular pipes centred at the origin. Outer radius 5, bore radius 3, length 20. Through-bore tools extend 1 past each end. Hollow each pipe, then unite. |
| `P0/line-tangent.json` | Radius-5, height-10 z cylinders whose axes are 10 apart. Union at line contact. |
| `P0/equal-cylinder-sphere.json` | Radius-5 cylinder from z=-10 to 10 and radius-5 sphere at the origin. Union exercises equal radii and tangent contact. |
| `P0/block-sphere.json` | Block from the origin to 10,10,10; radius-6 sphere at 10,5,5. Union. |
| `P0/seam.json` | Radius-5, height-10 cylinders separated by 4 in x. The second uses quaternion 3,0,0,4, an exact rational rotation around z that changes its seam. |
| `P0/near-miss.json` | Same cylinders, separation 10.0000001 in x, a 0.0000001 gap. Same rotated seam. No tolerance-based contact is assumed. |
| `P0/general-cone.json` | Two frusta, radii 5 to 2 over height 10. Second translation 2,1,1 and quaternion 2,1,1,0. Union. |
| `P0/general-torus.json` | Two tori, major radius 8 and tube radius 2. Second translation 1,2,1 and quaternion 2,1,1,0. Union. |
| `P1-bracket.json` | Plate 60×40×5 extruded from a rectangle; flush flange 60×5×25 above z=5. Boss radius 8, height 10, at 30,25,5; through bore radius 4. Four radius-2 bolts at x=10/50, y=12/32. Flange slot spans x=20..40, z=15..21, with radius-3 ends. Eight overlapping drill cuts plus a straight middle cut preserve the rounded slot and exercise the subtraction chain. |
| `P1-drafted-bracket.json` | Complete P1 construction with the flange's `right` wall drafted inward 45 degrees about z=5 before the plate/flange union. The right wall runs from x=60 at z=5 to x=35 at z=30. The boss, bore, bolt holes and rounded slot are unchanged. |
| `P2-collar.json` | Rectangle spanning radii 6..12 and axial positions 0..12, revolved 360 degrees about y. Both outer circular edges have 1×1 chamfers. |
| `P3-filleted-boss.json` | Block 40×30×10, boss radius 8 and height 12 at 20,15,10. Concave junction fillet radius 2, then the four convex top block edges radius 1. |
| `P4-shelled-tray.json` | Centred 40×30×12 block, inward wall thickness 2 and top face open. Intersect with a centred radius-23 cylinder extending from z=-1 to 13 to round its four corners. |
| `P5-flanged-housing.json` | Stepped profile revolved about y. Inner radius 8, body outer radius 12 and height 30; flange radius 22 and thickness 5. A diameter-4 through cutter with diameter-8, 90-degree countersink is circular-patterned four times at 90 degrees on radius 17. Subtract the patterned cutters, then fillet the flange/body junction with radius 2. |
| `P6-lattice-bracket.json` | L bracket within 12×8×8, 3 mm legs and a 1 mm enclosing shell. Cubic infill has 2 mm cells and radius 0.3; its region roots 0.25 into the cavity walls. A radius-0.5 through hole crosses the base. The shell is an explicit subtraction of the documented cavity, so this part does not depend on the separate shell feature. |
| `P7-gyroid-bracket.json` | Same bracket, shell, infill region and through bore as P6. Infill is a level-zero network gyroid with a 2 mm period and an identity frame. |

Stock quaternions are homogeneous and normalized by the existing exact placement code. Recipes keep operation IDs and origin references fixed. Do not rename them to accommodate a kernel failure. Change dimensions only as a reviewed corpus revision, with a new report and an explanation of why the old input was wrong.

Full P5 status: the eight-step recipe builds its 22-face solid, with four torus and four rolling-envelope blend faces, and the ordinary driver answers it with a certified manifest/4 record, raw-valid STEP and a volume enclosure of the original definition. Four fitted faces are named exceptions, each within 1/10000 mm, so `exact` is `false`. See the [verification interface](../docs/VERIFY-INTERFACE.md#fitted-rolling-envelope-bodies) for inertia coverage. Radius 7/2 keeps its refusal. Below radius 1 the plane rail clears every mouth: one analytic torus joins the fourteen drilled faces, and the ordinary driver answers with an exact manifest/3 record and raw-valid STEP. At radius 1 the rail touches all four mouths at shared vertices. The same torus and supports answer the same way, with the flange top cut into a main patch and four contact caps.

`holes/P1-bolt-holes.json` and `holes/P5-countersinks.json` isolate the named-hole feature gates with the same fixed P1/P5 dimensions. They are not completed target parts: P1's slot chain remains in the full bracket, and P5's pattern and junction fillet remain in the full housing. The hole cases use one placement group rather than replacing the pattern operation's acceptance test.

Run the same report on `parts/holes` to measure these feature gates in both kernels. Application timings still require an actual `catallax-app` build; the scoreboard does not infer them from kernel construction. Paired timing evidence records load averages before and after every AB/BA pair.

For P6 print output, embed the complete recipe in a `catallax-print/1` wrapper with an explicit `tolerance`, then pass that wrapper to the verification driver's `run`. For example:

```sh
jq -n --slurpfile r parts/P6-lattice-bracket.json \
  '{format:"catallax-print/1",recipe:$r[0],tolerance:"0.5"}' > /tmp/P6-print.json
python3 -B .claude/skills/verify-catallax/scripts/control-catallax.py run /tmp/P6-print.json \
  --binary target/release/catallax-verify --out /tmp/P6-print-proof --json
```

The tolerance is an explicit print setting in millimetres, not a change to modelling tolerance or the scoreboard's allowance. An answered request writes `print.stl` and the matching `display.obj`. A printable mesh alone does not complete P6's mass-equivalent STEP stand-in gate.

Run the independent STL check on a saved answer with an environment containing `libigl==2.6.2`. It checks the file hash, header, error budget, mesh manifoldness, CGAL self-intersections and shell orientation. Its shell report gives the Euler characteristic and nesting depth of the exported mesh. Source-to-mesh correspondence still requires the field certificate.

```sh
python -B .claude/skills/verify-catallax/scripts/check-stl.py \
  /path/to/answer/print.stl /path/to/answer/manifest.json
```

The [4.3 printing controls](../docs/archive/milestones/4.3-printing.md) record the P6 baseline, P7 and sheet results.

For a scoreboard that also retains qualified print artifacts, add `--print-tolerance 0.5` to `parts`. Every row then includes a separate `print` response naming its route. Ordinary recipes use B-rep and native-field definitions use field. Use an explicit `route: "field"` wrapper to exercise the independent field print gate; a successful B-rep print does not close it. Unsupported print definitions keep their typed refusal with no route fallback.

## Run the report

Build `catallax-verify`, then run from the repository root:

```sh
python3 -B .claude/skills/verify-catallax/scripts/control-catallax.py parts parts \
  --binary target/release/catallax-verify --out /tmp/catallax-parts \
  --max-work 1000000 --occt-python /tmp/occt/bin/python --json
```

The optional OpenCASCADE checker runs in a scratch Python environment with `cadquery-ocp`, not in the kernel. Without a binding, each relevant check reports `step.binding-unavailable`. The [exchange contract](../docs/VERIFY-INTERFACE.md#target-part-scoreboard) defines the report and its coverage limits. The workflow runs on `main` and retains the bundle as `target-parts`.

Every recipe runs through B-rep construction, independent field compilation and sampled comparison, even when one refuses. Elementary fillet and chamfer construction and the convex planar shell used by P4 are supported; general contacts and the remaining shell families retain typed unfinished-coverage refusals. P3's display and comparison remain separate mesh-dependent gates. The report does not skip operations or count coverage gaps as impossible geometry. The fixed checkpoint allowance is deliberately below the exchange's default; a work refusal is coverage at that allowance, not a wall-clock timeout or an invalid part.

A passing STEP check means OpenCASCADE opened the file, found valid topology and matched the face count. Imported volume is recorded, but kernel volume comparison is explicitly unmeasured. Application interaction and whole-result tolerance proofs remain separate roadmap gates. None of these recipes counts as a completed target part solely because this report ran.

`edit-checks.json` keeps reproducible parameter edits beside the unchanged target recipes. P0/seam raises cylinder `a` from height 10 to 12, P1 changes the boss radius from 8 to 9, P2 the chamfer setback from 1 to 0.75, P3 the junction radius from 2 to 2.5, and P4 the shell thickness from 2 to 1.5. Each `edit_check` rebuilds both complete recipes and lists every original face origin and physical-edge construction name as survived, renamed or lost. Splits and merged origin sets resolve by containment. The seam edit separates previously merged caps and checks that each cylinder rim keeps its own construction pair. The B-rep gate and independent field registry outcomes are separate; field gaps remain visible without blocking B-rep survival. Registry lookup is not a field-boundary or edge-incidence certificate. Missing B-rep features report `waiting` with their actual refusals. No prefix or replacement geometry counts as the complete target's passing check.

The report checkpoints all configured checks in its top-level `edit_checks` map before starting display or sampled comparison. An unrelated slow display cannot hide the naming results. Each finished geometry row also contains its `edit_check`. Report `status` distinguishes running, completed and interrupted coverage; an interrupted report is not a passing full scoreboard.

Run only the name gate, without expensive display or STEP work:

```sh
python3 -B .claude/skills/verify-catallax/scripts/control-catallax.py parts parts \
  --edits-only --part P1-bracket.json --part P2-collar.json --part P4-shelled-tray.json \
  --binary target/release/catallax-verify --out /tmp/catallax-names --max-work 100000000 --json
```

This is also the separate name-stability CI matrix. Every non-passing B-rep check, including a build wait, fails this focused command. Inspect `brep.summary`, the per-name `brep.faces` and `brep.edges` rows, `field.status` and `waiting`. The 100M name allowance does not change the 1M geometry scoreboard, website comparisons or application latency gates.

The [26 October P1 proof-cost investigation](../docs/archive/milestones/2026-10-26-p1-proof-costs.md) records per-Boolean-stage work and decision shares, including refused stages, and measured construction-route changes. It is not a completed P1 preview/proof or target-part acceptance result.
