# STEP import repairs (P4)

Three exact source repairs now run after the strict build refuses a body. The [import contract](../../pieces/08-step-import-repair.md#exact-source-repairs-after-a-strict-refusal) describes them. Every fixture below comes from [`step_repair_fixtures.py`](../../../tools/research/step_repair_fixtures.py). The tests open the three fixtures in `crates/catallax-import/tests/fixtures/repairs`. Run the script into an empty folder to get the rest.

Each fixture was opened with the census observer (`opened_import`, 20M work allowance) at main and at this change. Its export then went through the census tool's raw OpenCASCADE 8.0.1 check (`opened_import_census.py raw`).

## Fixtures that change

| Fixture | Defect | Main | This change |
| --- | --- | --- | --- |
| `pocket-touching-top-rim` | A pocket's rim touches the top face's outer edge at one vertex, written as two bounds | Strict build refuses (`topology.euler`). Sampled tolerant solid, 879,326 work | Certified repaired solid, one loop through the vertex twice, 26,062 work. Raw check valid |
| `twisted-roof-short-of-its-trims` | A bilinear roof patch written 1/64 short of its edges at both ends of u | Strict build refuses (a physical edge does not cover a patch row). Sampled tolerant solid, raw check invalid, 6,256,620 work | Certified repaired solid, the patch continued by 1/62 and then 1/63 of its end span, 55,319 work. Raw check valid |
| `box-face-on-unread-surface` | One box face on a `SURFACE_REPLICA` | Retained source surfaces, no B-rep, nothing exported. Native admission spends the 20M allowance | Checked surface body of the other five faces, naming `#152` as left out. Raw check valid as a surface. Native admission still spends the allowance |

## Fixtures that do not change

Orientation by shared-edge parity already works on main. These fixtures open the same way at main and at this change, and their exports pass the raw check:

| Fixture | Main and this change |
| --- | --- |
| `box-one-face-inside-out`, `cylinder-top-inside-out`, `cylinder-side-inside-out`, `cylinder-bottom-inside-out` | Repaired numerical solid. Healing reverses the face whose edge uses agree with a neighbour's |
| `twisted-roof-bottom-inside-out` | Repaired certified solid |
| `box-all-inside-out`, `cylinder-all-inside-out`, `twisted-roof-all-inside-out` | Valid certified solid. The strict build accepts a consistently reversed shell |

Moving a closed patch's seam is not done. `tube-seam-inside-a-face` is a rounded-square tube on a spline patch that closes in u, with its seam inside one lateral face. It opens as a sampled tolerant solid at main and at this change, and its export fails the raw check. The control `control-tube`, with its seam on an edge between two faces, fails the same way. The strict build refuses every closed patch (`shapes.rational-patch-unproven`, no whole-domain projected Jacobian bound). The sampled export places the trims of a face that reaches the seam on the wrong period. A fix needs per-face seam handling in the native export.

`control-roof` and `roof-patch-short-of-its-trims` put the patch on a parabolic roof with spline edges. Both stay sampled tolerant solids: the full-size roof already refuses the strict build, which cannot prove its spline-plane contacts at knots. The short roof's export fails the raw check at main and at this change.

## Census controls

CENSUS_PLACEHOLDER
