# STEP import repairs (P4)

Three exact source repairs now run after the strict build refuses a body. The [import contract](../../pieces/08-step-import-repair.md#exact-source-repairs-after-a-strict-refusal) describes them. Every fixture below comes from [`step_repair_fixtures.py`](../../../tools/research/step_repair_fixtures.py). The tests open the three fixtures in `crates/catallax-import/tests/fixtures/repairs`. Run the script into an empty folder to get the rest.

The initial fixture comparison used the census observer (`opened_import`, 20M work allowance) at main and at this change. Its export then went through the census tool's raw OpenCASCADE 8.0.1 check (`opened_import_census.py raw`).

## Fixtures that change

| Fixture | Defect | Main | This change |
| --- | --- | --- | --- |
| `pocket-touching-top-rim` | A pocket's rim touches the top face's outer edge at one vertex, written as two bounds | Strict build refuses (`topology.euler`). Sampled tolerant solid, 879,326 work | Certified repaired solid, one loop through the vertex twice, 26,062 work. Raw check valid |
| `twisted-roof-short-of-its-trims` | A bilinear roof patch written 1/64 short of its edges at both ends of u | Strict build refuses (a physical edge does not cover a patch row). Sampled tolerant solid, raw check invalid, 6,256,620 work | Certified repaired solid with the patch continued at both ends. Initial observation: 55,319 work, raw check valid. Each end moves by 1/62 of the original span |
| `box-face-on-unread-surface` | One box face on a `SURFACE_REPLICA` | Retained source surfaces, no B-rep, nothing exported. Native admission spends the 20M allowance | Checked surface body of the other five faces, naming `#152` as left out. Raw check valid as a surface. In the initial run, native admission spent the allowance |

The repair now runs after native admission. The checked-only opener rebuilds the original replica fixture as a five-face surface body. The default opener can run leave-out when native admission leaves work available, as tested with a zero-scale variant of the same replica.

## Fixtures that do not change

Orientation by shared-edge parity already works on main, so there is no refusal-to-checked orientation fixture. These fixtures open the same way at main and at this change, and their exports pass the raw check:

| Fixture | Main and this change |
| --- | --- |
| `box-one-face-inside-out`, `cylinder-top-inside-out`, `cylinder-side-inside-out`, `cylinder-bottom-inside-out` | Repaired numerical solid. Healing reverses the face whose edge uses agree with a neighbour's |
| `twisted-roof-bottom-inside-out` | Repaired certified solid |
| `box-all-inside-out`, `cylinder-all-inside-out`, `twisted-roof-all-inside-out` | Valid certified solid. The strict build accepts a consistently reversed shell |

Moving a closed patch's seam remains open. `tube-seam-inside-a-face` is a rounded-square tube on a spline patch that closes in u, with its seam inside one lateral face. It opens as a sampled tolerant solid at main and at this change, and its export fails the raw check. The control `control-tube`, with its seam on an edge between two faces, fails the same way. The strict build refuses every closed patch (`shapes.rational-patch-unproven`, no whole-domain projected Jacobian bound). The sampled export places the trims of a face that reaches the seam on the wrong period. A fix needs per-face seam handling in the native export.

`control-roof` and `roof-patch-short-of-its-trims` put the patch on a parabolic roof with spline edges. Both stay sampled tolerant solids: the full-size roof already refuses the strict build, which cannot prove its spline-plane contacts at knots. The short roof's export fails the raw check at main and at this change.

## Census controls

All 822 files that passed in the [P1 baseline](../step-census-phase-6/README.md) passed at main (`67e579b`) and at this change under the P1 protocol. The observer used `u64::MAX` for its work allowance and 600 seconds per file.

- No file lost or gained a pass, and no body changed tier or proof.
- No file took a source repair.
- Work rose by at most 0.08% (`00000826`, 53,463,738 to 53,504,390). No file rose over 10%.

The D5 manifold-part split remains a separate open item. The roadmap lists 27 files for D5. The 20M comparison covered the 31 files the [opened census](../../archive/research/step-census-opened/README.md) marked `shell.open-or-nonmanifold`. Both revisions yielded 1,612 retained-surface bodies, 8 certified solids, 1 numerical solid and 4 sampled solids. Twenty files spent the 20M allowance. The shell refusals name no face for the leave-out repair to remove.
