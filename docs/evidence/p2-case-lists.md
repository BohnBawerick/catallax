# P2: agreed case lists for 6.3, 6.2 and 6.9

Phase 6 addition P2, second part. **The owner agreed these lists as proposed
on 10 December 2026.** The tier names below are those of the proposal. A note
beside an extent test that suggests dropping or splitting it stays a note: the
agreed 6.9 list keeps all 100 tests.

Source: SolidCraft at [fa9619412035](https://github.com/tangency-labs/solidcraft/tree/fa961941203541412a870b17e5c72b2e594794ad). The fillet, chamfer and shell
cases are solidcore's operation-level corpus (Apache-2.0), in
`solidcore/crates/solidcore/tests/kernel_cases/fillets` and `/shell`. The extent cases are the 100 tests in
`crates/engine/src/extent_tests.rs` (MIT OR Apache-2.0). The full data is in
[p2-case-lists.json](p2-case-lists.json).

To write the lists again from the pinned commit:

```sh
python3 -B tools/kernel-cases/lists.py
```

[tools/kernel-cases/README.md](../../tools/kernel-cases/README.md) explains the
rules and the hand judgements behind them.

## What this adds to the SSI baseline

The [SSI corpus baseline](p2-ssi-corpus.md) already scores the 119 surface
pairs that serve 6.2 and 6.4. This page adds the 6.3 fillet, chamfer and shell
lists, the fillets on spline faces for 6.2, and the 6.9 extent list.

P6 already uses its own corner cases on main, in
`crates/catallax-features/tests/fixtures/chamfer-corners.json`. These lists
leave them as they are and add no corner case to them.

## How a case is sorted

The following tiers apply to the kernel cases.

- **Proposed.** The case has a closed-form volume for the same input and
  operation in Catallax's recipe. The generator evaluates the closed form
  from the dimensions rather than using the donor's recorded decimal.
- **After derivation.** The case is a candidate and needs a Catallax value
  or a named refusal. The reason codes explain the outstanding work.
- **Not proposed.** The case belongs to another step or to SolidDraft.

## Counts

| List | Proposed | After derivation |
| --- | --- | --- |
| 6.3 fillet and chamfer | 53 | 275 |
| 6.2 fillets on spline faces | 0 | 11 |
| 6.3 shell, offset and thicken | 10 | 39 |

Not proposed for these lists:

| Source | Cases | Not proposed |
| --- | --- | --- |
| Fillet and chamfer cases | 370 | 31 |
| Shell, offset and thicken cases | 72 | 23 |

## Reason codes

| Code | Meaning |
| --- | --- |
| `corner` | Distinct selected edges meet without a proven smooth continuation. The junction needs checking under RECIPE 4.5.1 or 4.6. |
| `chamfer-curved` | A curved contact lacks a proven match between the donor setback and the distance from the edge in RECIPE 4.6. |
| `chamfer-end-trim` | A circular chamfer meets a tangent or oblique boundary. Its end trimming needs a Catallax derivation. |
| `chamfer-overflow` | A requested setback runs past the face trim. The result depends on whether the contact can continue under RECIPE 4.6. |
| `chamfer-angle` | A distance-angle chamfer. The recipe takes two distances, so the angle has to become a second distance first. |
| `refused` | SolidCraft expects or permits a refusal. |
| `smooth-edge` | The plane and cylinder meet tangentially along the entire edge. RECIPE 4.5 defines no blend there. |
| `no-closed-form` | The case supplies no closed-form volume to carry over. |
| `numerical-volume` | The donor volume comes from numerical evaluation and needs a Catallax value and error bound. |
| `equivalence-unverified` | Equivalence of the input geometry and operation to Catallax's recipe still needs to be established. |
| `missing-trace` | The case describes a kernel operation, but its blend call was not traced. |
| `missing-contacts` | The saved operands do not establish all the selected edges' contact faces. |
| `event-radius` | For a single straight convex plane/plane run with square end walls, the B-rep can stop at a proven convex boundary event and report the consumed face (RECIPE 4.5.1). |
| `circular-rim-overflow` | The round on a circular rim runs past the wall. The straight-run event construction does not give its volume. |
| `wall-overflow` | The donor clips the wall round after its rail passes the inner face. Catallax still needs a derivation of the overflow and the end trim where the wall meets the base. |
| `oblique-end-overflow` | The round runs past the basin rim and has oblique end walls. Its end regions need their own derivation. |
| `meeting-rails` | The two traced R7.5 rounds meet midway across the 15 mm face. Their joint result needs a derivation for both runs. |
| `tangent-end` | The run ends where it meets a face or a round tangentially. Catallax takes one-sided limits there (RECIPE 4.5.1), so the end needs its own derivation. |
| `cliff` | The run reaches an earlier round narrower than its ball, where Catallax's cliff rule applies (RECIPE 4.5.1). |
| `continuation` | A chamfer contact leaves its face. RECIPE 4.6 traces the contact onto a neighbouring face of the body at that step. |
| `overlap` | Regions from the same blend call overlap. Catallax's order-free set rule (RECIPE 4.5.1) decides which material stays. |
| `concave-kept` | A kept face has a concave edge or vertex. Catallax's distance shell puts an inner round of radius t there (RECIPE 4.7). SolidCraft's mitred shell is thicker there. |
| `open-rim` | A kept face meets an open face at more than 90 degrees inside the material, so the nearest kept point leaves the face. Catallax's cavity then has a pipe of radius t about that boundary edge (RECIPE 4.7). |
| `spline-wall` | A spline wall. The value waits on P9's certified offsets. |
| `rim-unverified` | The donor volume uses a nominal circular rim. The Catallax trim and its normal-sweep volume still need to be established under RECIPE 4.9. |
| `sharp-sheet` | The thickened sheet has sharp seams. Catallax fills them with projection sectors (RECIPE 4.9). |

## Where cases that are not proposed go

| Code | Meaning |
| --- | --- |
| `6.13-curvature` | Curvature-continuous blends (RECIPE 4.5.3), step 6.13. |
| `6.13-variable` | Variable-radius fillets (RECIPE 4.5.2), step 6.13. |
| `6.7` | Offset, replace, move or delete a face: a direct edit, step 6.7. |
| `no-shell` | No shell, offset or thicken call: a later Boolean on an earlier shelled body. |
| `SolidDraft` | Application behaviour (picks, saving, undo, construction geometry, design versions). It belongs to SolidDraft's half of P2. |

## 6.3 fillet and chamfer

### Proposed (53)

| Case | Operation | Catallax volume (mm³) | Bodies |
| --- | --- | --- | --- |
| `1080-chamfer-beside-openings-fits` | chamfer | 3840.0 | 1 |
| `1191-fillet-both-rims-of-a-tube-top` | round | 21609.43111658108 | 1 |
| `12342-round-wall-and-ledge-edges-r2-5` | round | 9450.25440310417 | 1 |
| `16019-chamfer-1-on-the-top-rim-of-a-cylinder-r125` | chamfer | 588656.9706639387 | 1 |
| `16019-fillet-1-on-the-top-rim-of-a-cylinder-r50` | round | 94180.6616379175 | 1 |
| `190-fillet-rim-as-tall-as-wall` | round | 994.1518798118414 | 1 |
| `1986-chamfer-arc-edge-of-joined-sectors` | chamfer | 1764.527873766267 | 1 |
| `24294-round-corners-of-closed-over-pocket` | round | 31714.33629385641 | 1 |
| `2752-fillet-rim-of-flat-cut-on-sphere` | round | 26.92595077567323 | 1 |
| `2797-chamfer-two-distances-circular-rim` | chamfer | 52.35987755982989 | 1 |
| `2811-fillet-rib-roots` | round | 29831.861990118454 | 1 |
| `2852-fillet-outer-round-concentric-with-inner` | round | 455730.92632488743 | 1 |
| `2893-chamfer-two-distances-across-the-whole-top-is-a-cone` | chamfer | 5654.8667764616275 | 1 |
| `3276-chamfer-edge-of-1mm-protrusion-on-joined-l` | chamfer | 12197.5 | 1 |
| `3868-chamfer-concave-edge-adds-material` | chamfer | 3390.0 | 1 |
| `5236-fillet-cylinder-end-with-its-own-radius` | round | 8377.580409572782 | 1 |
| `5300-fillet-tube-rim-as-wide-as-its-wall` | round | 1180.6225628532106 | 1 |
| `814-chamfer-hex-hole-corners` | chamfer | 7624.2411702687195 | 1 |
| `cov-fillet-section-chamfer-box-edge-3` | chamfer | 23820.0 | 1 |
| `cov-fillet-section-round-box-edge-r3` | round | 23922.743338823082 | 1 |
| `cov-junction-wedge-030-chamfer` | chamfer | 2969.9999999999995 | 1 |
| `cov-junction-wedge-030-round` | round | 2709.2335357712236 | 1 |
| `cov-junction-wedge-045-chamfer` | chamfer | 4200.214280248092 | 1 |
| `cov-junction-wedge-045-round` | round | 4094.3067290460535 | 1 |
| `cov-junction-wedge-060-chamfer` | chamfer | 5144.190898479565 | 1 |
| `cov-junction-wedge-060-round` | round | 5113.970031941958 | 1 |
| `cov-junction-wedge-075-chamfer` | chamfer | 5737.599408157065 | 1 |
| `cov-junction-wedge-075-round` | round | 5749.123655869108 | 1 |
| `cov-junction-wedge-090-chamfer` | chamfer | 5940.0 | 1 |
| `cov-junction-wedge-090-round` | round | 5974.247779607694 | 1 |
| `cov-junction-wedge-105-chamfer` | chamfer | 5737.599408157065 | 1 |
| `cov-junction-wedge-105-round` | round | 5782.015535516679 | 1 |
| `cov-junction-wedge-120-chamfer` | chamfer | 5144.1908984795655 | 1 |
| `cov-junction-wedge-120-round` | round | 5189.702243475674 | 1 |
| `cov-junction-wedge-135-chamfer` | chamfer | 4200.214280248093 | 1 |
| `cov-junction-wedge-135-round` | round | 4240.058949438361 | 1 |
| `cov-junction-wedge-150-chamfer` | chamfer | 2969.9999999999995 | 1 |
| `cov-junction-wedge-150-round` | round | 2999.262023444163 | 1 |
| `every-boss-root-round-r10-as-tall-as-boss` | round | 27390.511339043704 | 1 |
| `every-boss-root-round-r2` | round | 26056.177042153293 | 1 |
| `every-boss-top-rim-r2` | round | 25969.88052332866 | 1 |
| `every-chamfer-box-edge-2` | chamfer | 23920.0 | 1 |
| `every-chamfer-box-edge-two-distances-3-1-flipped` | chamfer | 23940.0 | 1 |
| `every-chamfer-box-edge-two-distances-3-1` | chamfer | 23940.0 | 1 |
| `every-hole-both-rims-chamfer-1` | chamfer | 15181.09151496426 | 1 |
| `every-hole-both-rims-r1` | round | 15200.515634425325 | 1 |
| `every-hole-top-rim-chamfer-10-full-depth` | chamfer | 12596.607958611057 | 1 |
| `every-hole-top-rim-chamfer-9-9-fits` | chamfer | 12658.969619982365 | 1 |
| `every-hole-top-rim-r1` | round | 15207.558735513938 | 1 |
| `every-hole-top-rim-r10-as-deep-as-plate` | round | 14239.224727846788 | 1 |
| `every-l-bracket-both-bends-r3-r8-concentric` | round | 7263.937979737193 | 1 |
| `every-l-bracket-inside-bend-r3` | round | 7538.628330588459 | 1 |
| `every-l-bracket-outside-bend-r5` | round | 7392.6990816987245 | 1 |

### After derivation (275)

| Case | Operation | Reasons |
| --- | --- | --- |
| `1008-fillet-tray-floor-and-three-of-four-corners` | round | `corner` |
| `1080-chamfer-equal-slope-basin-1-mm-rim-loop-0-5` | chamfer | `corner` |
| `1080-chamfer-equal-slope-basin-1-mm-rim-loop-2` | chamfer | `corner` |
| `1080-chamfer-runs-into-openings-cut-by-them` | chamfer | `continuation` |
| `1080-chamfer-sloped-basin-1-mm-rim-2-past-the-rim` | chamfer | `continuation` |
| `1080-chamfer-sloped-basin-1-mm-rim-as-wide-as-the-rim` | chamfer | `equivalence-unverified` |
| `1080-chamfer-sloped-basin-1-mm-rim-half-its-width` | chamfer | `equivalence-unverified` |
| `1080-fillet-equal-slope-basin-1-mm-rim-loop-0-5` | round | `corner` |
| `1080-fillet-equal-slope-basin-1-mm-rim-loop-4` | round | `corner` |
| `1080-fillet-notched-block-top-outline-r7` | round | `corner` |
| `1080-fillet-notched-block-top-outline-r8` | round | `corner` |
| `1080-fillet-sloped-basin-1-mm-rim-r0-5-4-edges` | round | `corner` |
| `1080-fillet-sloped-basin-1-mm-rim-r0-5` | round | `equivalence-unverified` |
| `1080-fillet-sloped-basin-1-mm-rim-r4-2-edges` | round | `corner` |
| `1080-fillet-sloped-basin-1-mm-rim-r4-4-edges` | round | `corner` |
| `1080-fillet-sloped-basin-1-mm-rim-r4` | round | `oblique-end-overflow` |
| `10876-fillet-ledge-convex-and-concave-edges-at-bore-r0-5` | round | `corner` |
| `1113-chamfer-arc-top-edge-full-wall-height` | chamfer | `chamfer-end-trim`, `numerical-volume` |
| `11991-chamfer-cylinder-edge-ending-on-a-round-tangent-line` | chamfer | `chamfer-curved` |
| `11991-round-cylinder-edge-ending-on-a-round-tangent-line` | round | `tangent-end` |
| `12060-chamfer-circular-shoulder-between-tangent-walls` | chamfer | `chamfer-end-trim` |
| `12060-chamfer-closed-shoulder-at-tangent-seam` | chamfer | `chamfer-end-trim` |
| `12060-round-circular-shoulder-between-tangent-walls` | round | `equivalence-unverified` |
| `12060-round-closed-shoulder-at-tangent-seam` | round | `equivalence-unverified` |
| `1207-fillet-bar-top-edge-after-boss-arc-round-partial-chain` | round | `refused` |
| `1207-fillet-bar-top-edge-after-boss-arc-round-r0-5` | round | `corner` |
| `1207-fillet-bar-top-edge-after-boss-arc-round` | round | `corner` |
| `1207-fillet-bar-top-edge-and-boss-arc-together` | round | `corner` |
| `1207-fillet-box-end-edge-into-unblended-round-partial-chain` | round | `tangent-end` |
| `1207-fillet-box-end-edge-into-unblended-round` | round | `equivalence-unverified` |
| `1207-fillet-concave-arc-at-boss` | round | `equivalence-unverified` |
| `1207-fillet-straight-edge-ending-on-boss` | round | `numerical-volume` |
| `12342-round-wall-and-ledge-edges-r5-refused` | round | `wall-overflow` |
| `12342-round-wall-edge-r5-past-the-wall-refused` | round | `wall-overflow` |
| `1262-fillet-boss-bottom-arc` | round | `equivalence-unverified` |
| `1390-chamfer-hole-rim-touching-bottom` | chamfer | `corner`, `refused`, `chamfer-overflow` |
| `14283-chamfer-tangent-bore-edges` | chamfer | `corner`, `chamfer-curved` |
| `14755-round-between-cone-and-plane-chamfers` | round | `numerical-volume` |
| `1488-fillet-slab-end-after-nudged-loft-join` | round | `no-closed-form` |
| `15437-fillet-round-ends-at-crease-beside-drafted-side` | round | `equivalence-unverified` |
| `15505-chamfer-end-cap-between-two-faces-of-one-cylinder` | chamfer | `chamfer-curved` |
| `15505-chamfer-end-cap-on-one-cylinder-face` | chamfer | `chamfer-curved` |
| `1557-fillet-vertical-corners-after-bottom-rounds` | round | `corner` |
| `15768-fillet-ledge-concave-edge-beside-bore-mirror-r0-5` | round | `equivalence-unverified` |
| `15768-fillet-ledge-concave-edge-beside-bore-r0-5` | round | `equivalence-unverified` |
| `15858-chamfer-spline-loft-larger-end-rim` | chamfer | `chamfer-curved` |
| `15858-round-circle-loft-larger-end-rim` | round | `no-closed-form` |
| `15934-round-cylinder-wall-edge-across-the-cylinders-split` | round | `equivalence-unverified` |
| `16654-fillet-drum-rim-beside-a-boss-flush-with-its-top-r0-5` | round | `equivalence-unverified` |
| `16654-fillet-drum-rim-under-a-box-standing-across-it-r4` | round | `equivalence-unverified` |
| `16654-fillet-drum-rim-under-a-tube-standing-across-it-r4` | round | `equivalence-unverified` |
| `16654-fillet-equal-tube-tee-pinched-at-the-sides-r2` | round | `corner` |
| `16654-fillet-tube-joint-across-a-chamfer-crease-r1` | round and chamfer | `no-closed-form` |
| `16654-fillet-tube-joint-through-its-cylinders-own-splits-r4` | round | `no-closed-form` |
| `1667-fillet-rim-line-beside-quarter-turns` | round | `equivalence-unverified` |
| `1668-fillet-both-sides-of-thin-wall-r7` | round | `overlap` |
| `1668-fillet-both-sides-of-thin-wall` | round | `equivalence-unverified` |
| `1668-fillet-outer-top-edge-of-thin-wall-r7-past-inside-corner` | round | `missing-trace`, `refused` |
| `17346-convex-box-top-round-r5-over-r2-corners` | round | `missing-contacts` |
| `17346-drafted-wall-near-miss-r5-over-r2-refused` | round | `missing-contacts`, `refused` |
| `17346-pocket-floor-round-r4-over-r2-corners` | round | `missing-contacts` |
| `17346-pocket-floor-round-r5-over-r2-corners` | round | `missing-contacts` |
| `17600-fillet-rim-and-slot-edge-mitred-at-a-four-edge-corner-r0-3` | round and chamfer | `corner` |
| `17600-fillet-rim-and-slot-edge-mitred-at-a-four-edge-corner` | round and chamfer | `corner` |
| `18823-chain-and-wall-window-s1p65-top5p1-d0p4-bands-apart` | chamfer | `chamfer-curved` |
| `18823-chain-and-wall-window-s1p65-top5p15-d0p4-bands-apart` | chamfer | `chamfer-curved` |
| `18823-chain-and-wall-window-s1p65-top5p2-d0p3881-bands-apart` | chamfer | `chamfer-curved` |
| `18823-chain-and-wall-window-s1p75-top5p05-d0p4-bands-apart` | chamfer | `chamfer-curved` |
| `18823-chain-and-wall-window-s1p75-top5p1-d0p4-bands-overlap-refused` | chamfer | `chamfer-curved`, `refused` |
| `18823-chain-and-wall-window-s1p75-top5p15-d0p376-bands-apart` | chamfer | `chamfer-curved` |
| `18823-chain-and-wall-window-s1p75-top5p2-d0p3557-bands-apart` | chamfer | `chamfer-curved` |
| `18823-chain-and-wall-window-s1p8-top5-d0p4-bands-apart` | chamfer | `chamfer-curved` |
| `18823-chain-and-wall-window-s1p8-top5p05-d0p4-bands-overlap-refused` | chamfer | `chamfer-curved`, `refused` |
| `18823-chain-and-wall-window-s1p85-top4p95-d0p4-bands-apart` | chamfer | `chamfer-curved` |
| `18823-chain-and-wall-window-s1p85-top5p1-d0p3616-bands-apart` | chamfer | `chamfer-curved` |
| `18823-chain-and-wall-window-s1p9-top4p95-d0p4-bands-apart` | chamfer | `chamfer-curved` |
| `18823-chain-and-wall-window-s1p9-top4p98-d0p4-bands-overlap-refused` | chamfer | `chamfer-curved`, `refused` |
| `18823-chain-and-wall-window-s1p95-top4p95-d0p4-bands-overlap-refused` | chamfer | `chamfer-curved`, `refused` |
| `18823-chamfer-slot-wall-edge-running-on-into-a-round` | chamfer | `chamfer-curved` |
| `190-fillet-disc-rim-past-its-2mm-wall` | round | `circular-rim-overflow` |
| `193-paste-copies-the-fillets` | round | `equivalence-unverified` |
| `19679-fillet-sphere-rim-notched-at-its-seam-r0-22` | round | `missing-contacts` |
| `19691-chamfer-notch-beside-a-spline-s-seam-0-4-by-0-2` | chamfer | `missing-contacts`, `chamfer-curved` |
| `199-fillet-uses-up-end-face` | round | `equivalence-unverified` |
| `20421-round-ending-on-a-side-a-hair-inside-its-cylinders-tangent-plane` | round | `equivalence-unverified` |
| `20450-two-chamfers-that-exactly-use-up-the-face-between-them` | chamfer | `equivalence-unverified` |
| `20531-round-cone-end-meets-start-plane-of-10-degree-ring` | round | `numerical-volume` |
| `20531-round-cone-end-meets-start-plane-of-30-degree-ring` | round | `numerical-volume` |
| `219-pattern-of-filleted-pockets` | round | `equivalence-unverified` |
| `21936-chamfer-slot-edge-just-short-of-slot-corner-0-2076` | chamfer | `refused` |
| `21936-chamfer-slot-edge-runs-on-into-slot-end-wall-0-4` | chamfer | `refused` |
| `21937-chamfer-slot-edge-tangent-chain-into-groove-round-1-2` | chamfer | `chamfer-curved`, `refused` |
| `22151-fillet-wing-cusps-tangent-chain-r2` | round | `no-closed-form` |
| `22186-free-caps-on-a-through-opening` | round | `tangent-end` |
| `22186-inside-edge-at-rounded-pocket-opening` | round | `tangent-end` |
| `22186-inside-round-in-a-hexagonal-socket` | round | `equivalence-unverified` |
| `22186-seven-inside-edges-at-a-pocket-opening` | round | `corner` |
| `22797-chamfer-notched-top-loop-4-by-2` | chamfer | `missing-contacts` |
| `22797-chamfer-notched-top-loop-equal-4` | chamfer | `missing-contacts` |
| `22821-chamfer-concave-edge-ends-on-split-cove` | chamfer | `equivalence-unverified` |
| `22821-round-concave-edge-ends-on-split-cove` | round | `equivalence-unverified` |
| `2341-pattern-of-chamfered-bosses` | chamfer | `equivalence-unverified` |
| `23648-cone-rim-notched-beside-its-seam-r0-1` | round | `missing-contacts` |
| `237-fillet-concave-edge-between-two-cylinders` | round | `equivalence-unverified` |
| `23831-chamfer-chain-folds-onto-a-step-over-a-cove` | chamfer | `corner`, `chamfer-curved` |
| `23831-round-boss-meets-1-deg-drafted-pocket-wall` | round | `equivalence-unverified` |
| `23831-round-boss-meets-vertical-pocket-wall` | round | `equivalence-unverified` |
| `23831-round-fold-and-cove-chain-meet-where-the-cove-is-split` | round and chamfer | `corner` |
| `23835-boss-round-touches-floor-round-at-its-rail-middle` | round | `corner` |
| `23835-cylinder-boss-round-touches-floor-round` | round | `corner` |
| `23835-two-boss-rounds-touch-at-a-seam` | round | `equivalence-unverified` |
| `24060-chamfer-slot-rim-running-into-post-foot` | chamfer | `equivalence-unverified` |
| `24691-chamfer-distance-angle-slot-rim-running-into-post-foot` | chamfer | `chamfer-angle` |
| `24691-chamfer-two-distances-slot-rim-running-into-post-foot` | chamfer | `equivalence-unverified` |
| `2498-fillet-tiny-end-edges-rounded-rectangle` | round | `equivalence-unverified` |
| `25210-chamfer-ceiling-rim-of-sealed-spline-cavity` | chamfer | `chamfer-curved` |
| `2672-chamfer-one-pick-large-plate` | chamfer | `equivalence-unverified` |
| `2719-chamfer-as-wide-as-corner-round` | chamfer | `equivalence-unverified` |
| `2852-fillet-outer-round-r30-past-inner-round-refused` | round | `missing-trace`, `refused` |
| `2893-chamfer-distance-and-angle-past-the-wall-refused` | chamfer | `chamfer-angle`, `refused` |
| `2893-chamfer-two-distances-elliptical-rim` | chamfer | `chamfer-curved` |
| `2893-chamfer-two-distances-past-the-bottom` | chamfer | `chamfer-overflow` |
| `2893-chamfer-two-distances-past-the-top-refused` | chamfer | `refused`, `chamfer-overflow` |
| `2903-edited-rim-chamfer` | chamfer | `equivalence-unverified` |
| `2903-edited-rim-round` | round | `equivalence-unverified` |
| `2903-original-rim-chamfer` | chamfer | `equivalence-unverified` |
| `2903-original-rim-round` | round | `equivalence-unverified` |
| `2907-chamfer-two-end-outlines-rounded-top` | chamfer | `equivalence-unverified` |
| `318-fillet-plate-top-outline-as-tall-as-wall` | round | `corner` |
| `324-fillet-over-hole-cut-by-overlong-cylinder` | round | `numerical-volume` |
| `324-fillet-over-hole-overlap` | round | `numerical-volume` |
| `334-fillet-top-outline-after-concave-rounds` | round | `equivalence-unverified` |
| `3369-fillet-edge-ends-on-tangent-seam` | round | `tangent-end` |
| `3435-fillet-larger-than-top-ring` | round | `missing-trace`, `refused` |
| `3655-chamfer-edge-order-box` | chamfer | `corner` |
| `3753-circular-pattern-of-hole-and-its-rim-chamfer` | chamfer | `equivalence-unverified` |
| `3779-chamfer-all-spline-spans` | chamfer | `corner`, `chamfer-curved` |
| `4055-chamfer-bar-edge-over-joined-pin` | chamfer | `equivalence-unverified` |
| `4101-chamfer-tapered-plug-corners` | chamfer | `corner` |
| `4141-fillet-corner-after-wedge-cut-beside-bspline` | round | `no-closed-form` |
| `4174-fillet-cylinder-base-arc-ending-at-block-edge` | round | `equivalence-unverified` |
| `4265-chamfers-meeting-on-a-face-as-tall-as-both` | chamfer | `equivalence-unverified` |
| `4332-two-distance-chamfer-of-spline-rim` | chamfer | `corner`, `chamfer-curved` |
| `4365-fillet-top-outline-chain-ending-at-boss` | round | `no-closed-form` |
| `4369-fillet-boss-base-arc-running-out-at-outer-wall` | round | `no-closed-form` |
| `4702-chamfer-slot-wall-edge-on-outer-cylinder` | chamfer | `chamfer-curved` |
| `477-fillet-cube-corner-rounds-as-wide-as-faces-reduce-fit` | round | `corner` |
| `477-fillet-cube-corner-rounds-as-wide-as-faces-refused` | round | `missing-trace`, `refused` |
| `4782-fillet-bar-edge-wider-than-both-faces` | round | `event-radius` |
| `4782-fillet-end-top-edge-half-the-wall` | round | `equivalence-unverified` |
| `4782-fillet-full-round-two-end-verticals` | round | `equivalence-unverified` |
| `4782-fillet-two-end-verticals-past-a-full-round-reduce-fit` | round | `meeting-rails` |
| `4782-fillet-two-end-verticals-past-a-full-round` | round | `refused` |
| `485-fillet-d-prism-top-outline-arc-and-flat` | round | `corner` |
| `4859-chamfer-inside-corner-of-thin-wall-ring` | chamfer | `equivalence-unverified` |
| `4989-chamfer-top-edge-of-drafted-face` | chamfer | `equivalence-unverified` |
| `5129-fillet-concave-edge-where-cylinder-meets-block` | round | `equivalence-unverified` |
| `5157-chamfer-bottom-loop-of-box-with-rounded-corners` | chamfer | `equivalence-unverified` |
| `5158-fillet-adjacent-plate-edges-as-thick-as-plate` | round | `corner` |
| `5158-fillet-round-just-past-a-10mm-face` | round | `event-radius` |
| `5181-two-distance-chamfer-runs-past-tapered-sides` | chamfer | `continuation` |
| `556-fillet-edge-ending-on-curved-boss` | round | `equivalence-unverified` |
| `5747-round-plate-top-and-cove-round-a-standing-cylinder` | round | `corner` |
| `5835-chamfer-sloped-basin-1-mm-rim-0-5-4-edges` | chamfer | `corner` |
| `5835-chamfer-sloped-basin-1-mm-rim-2-two-edges` | chamfer | `corner` |
| `5835-chamfer-sloped-basin-4-mm-rim-2-2-edges` | chamfer | `corner` |
| `7770-hole-rim-chamfer-meets-disc-rim-chamfer` | chamfer | `continuation`, `numerical-volume` |
| `851-chamfer-arc-and-top-front-2` | chamfer | `corner`, `chamfer-end-trim`, `overlap`, `numerical-volume` |
| `851-chamfer-arc-top-edge-9-5` | chamfer | `chamfer-end-trim` |
| `851-chamfer-knife-edge-tip-2-box-less-cylinder` | chamfer | `chamfer-curved` |
| `851-chamfer-knife-edge-tip-2-sketched` | chamfer | `chamfer-curved` |
| `851-chamfer-knife-edge-tip-5` | chamfer | `chamfer-curved` |
| `851-fillet-arc-and-upright` | round | `corner` |
| `851-fillet-arc-then-top-front` | round | `corner` |
| `851-fillet-arc-top-edge-9-5` | round | `equivalence-unverified` |
| `851-fillet-arc-top-edge-full-wall-height` | round | `equivalence-unverified` |
| `851-fillet-knife-edge-tip-r2` | round | `tangent-end` |
| `851-fillet-three-edges-at-knife-edge-arc-corner` | round | `corner` |
| `851-fillet-top-front-and-arc` | round | `corner` |
| `851-fillet-top-front-and-front-left-upright` | round | `corner` |
| `851-fillet-top-front-and-upright` | round | `corner` |
| `851-fillet-top-front-then-front-left-upright` | round | `equivalence-unverified` |
| `851-fillet-top-front-then-upright` | round | `no-closed-form` |
| `854-fillet-revolved-disc-both-rims-full-round` | round | `equivalence-unverified` |
| `896-fillet-smooth-seam-refused` | round | `missing-trace`, `refused`, `smooth-edge` |
| `9-fillet-corner-setback-1-5-not-past-r2-rolling` | round | `missing-trace`, `refused` |
| `9-fillet-corner-setback-2-not-past-r2-rolling` | round | `missing-trace`, `refused` |
| `926-chamfer-top-edge-ending-on-boss-wall-above-it` | chamfer | `equivalence-unverified` |
| `926-fillet-top-edge-ending-on-boss-wall-above-it` | round | `equivalence-unverified` |
| `chamfer-slot-back-wall-across-a-rounded-groove-0-2-fits` | round and chamfer | `chamfer-curved` |
| `chamfer-slot-back-wall-across-a-rounded-groove-0-4` | round and chamfer | `chamfer-curved` |
| `cov-chamfer-concave-edge-through-up-down-joined-squares` | chamfer | `corner` |
| `cov-chamfer-outer-corner-edge-of-a-shelled-box-with-a-lip` | chamfer | `continuation` |
| `cov-fillet-arc-edge-on-an-oblique-cut-of-a-bar` | round | `no-closed-form` |
| `cov-fillet-exact-coaxial-cones-r2` | round | `equivalence-unverified` |
| `cov-fillet-exact-cone-cylinder-sharing-a-ball-r1` | round | `numerical-volume` |
| `cov-fillet-exact-cylinders-touching-at-a-point-r1` | round | `numerical-volume` |
| `cov-fillet-exact-oblique-plane-cone-rim-r1-5` | round | `equivalence-unverified` |
| `cov-fillet-exact-oblique-plane-cylinder-rim-r2` | round | `equivalence-unverified` |
| `cov-fillet-exact-sphere-coaxial-cone-r3` | round | `equivalence-unverified` |
| `cov-fillet-exact-sphere-plane-rim-r2` | round | `equivalence-unverified` |
| `cov-fillet-pocket-floor-round-corners-r3-chain-r1` | round | `equivalence-unverified` |
| `cov-fillet-section-chamfer-pipe-on-plate-2` | chamfer | `chamfer-curved` |
| `cov-fillet-section-round-pipe-on-plate-r2` | round | `equivalence-unverified` |
| `cov-fillet-tee-pipe-r8-into-pipe-r20-r3` | round | `numerical-volume` |
| `cov-fillet-turn-mitre-boss-base-r1` | round | `corner` |
| `cov-fillet-turn-mitre-pocket-floor-corners-r1` | round | `corner` |
| `cov-fillet-turn-swept-boss-base-r1` | round | `corner` |
| `cov-fillet-turn-swept-pocket-sharp-corner-refused-r1` | round | `corner`, `refused` |
| `cov-junction-boss-tilt-00-root-round` | round | `no-closed-form` |
| `cov-junction-boss-tilt-20-root-round` | round | `refused` |
| `cov-junction-boss-tilt-40-root-round` | round | `numerical-volume` |
| `cov-junction-tee-equal-round` | round | `no-closed-form` |
| `cov-junction-tee-oblique-round` | round | `no-closed-form` |
| `cov-junction-tee-oblique-unequal-round` | round | `no-closed-form` |
| `cov-junction-tee-offset-round` | round | `no-closed-form` |
| `cov-junction-tee-unequal-round` | round | `no-closed-form` |
| `cov-junction-y-junction-120-round` | round | `corner` |
| `every-block-cylinder-crease-block-top-edge-r2-no-tangent-chain` | round | `numerical-volume` |
| `every-block-cylinder-crease-concave-arc-r2` | round | `numerical-volume` |
| `every-block-cylinder-crease-cylinder-top-rim-r2` | round | `equivalence-unverified` |
| `every-block-cylinder-crease-top-edge-after-arc-round-r1` | round | `corner` |
| `every-block-cylinder-tangent-block-top-edge-r2-no-tangent-chain` | round | `refused` |
| `every-block-cylinder-tangent-concave-arc-r2-no-tangent-chain` | round | `equivalence-unverified` |
| `every-block-cylinder-tangent-concave-arc-r2-partial-chain` | round | `tangent-end` |
| `every-box-all-twelve-edges-r2` | round | `corner` |
| `every-box-corner-three-edges-chamfer-2` | chamfer | `corner` |
| `every-box-corner-three-edges-r3-tangent` | round | `corner` |
| `every-chamfer-pocket-rim-4-9-fits` | chamfer | `corner` |
| `every-chamfer-pocket-rim-5-5-past-the-floor` | chamfer | `corner` |
| `every-chamfer-pocket-rim-5-full-depth` | chamfer | `corner` |
| `every-chamfer-pocket-rim-two-distances-2-1` | chamfer | `corner` |
| `every-fillet-after-fillet-front-r3-then-vertical-r2` | round | `equivalence-unverified` |
| `every-fillet-after-fillet-front-then-vertical-r2` | round | `equivalence-unverified` |
| `every-fillet-after-fillet-vertical-then-front-r2` | round | `equivalence-unverified` |
| `every-hole-top-rim-r12-past-plate-bottom` | round | `circular-rim-overflow` |
| `every-l-bracket-front-inner-outline-after-bend-round-r1` | round | `equivalence-unverified` |
| `every-l-bracket-inside-bend-r35-uses-both-faces` | round | `equivalence-unverified` |
| `every-l-bracket-inside-bend-r36-refused` | round | `missing-trace`, `refused` |
| `every-pocket-floor-and-rim-edges-r2` | round | `corner` |
| `every-pocket-floor-edges-r2` | round | `corner` |
| `every-pocket-rim-edges-r2` | round | `corner` |
| `every-pocket-rim-edges-r5-as-deep-as-pocket` | round | `corner` |
| `report-chamfer-inside-corner-ending-on-coves` | chamfer | `equivalence-unverified` |
| `report-chamfer-slanted-side-front-upright-corner` | chamfer | `equivalence-unverified` |
| `report-chamfer-slanted-side-into-upright-corner` | chamfer | `equivalence-unverified` |
| `report-chamfer-wider-than-a-round-the-edge-ends-on` | chamfer | `equivalence-unverified` |
| `report-drafted-peg-front-and-concave-rounds-together-r2` | round | `no-closed-form` |
| `report-drafted-peg-front-round-r2` | round | `no-closed-form` |
| `report-fillet-bar-top-edge-running-tangent-into-cylinder` | round | `tangent-end` |
| `report-fillet-concave-arc-and-front-top-edge-together-r5-solver-residues` | round | `no-closed-form` |
| `report-fillet-concave-arc-and-front-top-edge-together-r7-solver-residues` | round | `no-closed-form` |
| `report-fillet-concave-arc-and-front-top-edge-together-solver-residues` | round | `no-closed-form` |
| `report-fillet-concave-arc-bar-top-into-cylinder-solver-residues` | round | `tangent-end` |
| `report-fillet-concave-arc-bar-top-into-cylinder` | round | `tangent-end` |
| `report-fillet-corner-after-round-running-into-cylinder-solver-residues` | round | `equivalence-unverified` |
| `report-fillet-corner-after-round-running-into-cylinder` | round | `equivalence-unverified` |
| `report-fillet-edge-tangent-at-one-end-into-cylinder` | round | `equivalence-unverified` |
| `report-peg-concave-chamfer-d2` | chamfer | `chamfer-end-trim` |
| `report-peg-concave-round-r3-then-front-round-r1-5` | round | `corner` |
| `report-peg-concave-round-then-front-round-r2` | round | `corner` |
| `report-peg-front-and-concave-chamfers-together-d2` | chamfer | `chamfer-end-trim` |
| `report-peg-front-and-concave-rounds-together-r2` | round | `no-closed-form` |
| `report-peg-front-and-concave-rounds-together-r5` | round | `no-closed-form` |
| `report-peg-front-chamfer-d1-then-concave-chamfer-d2` | chamfer | `chamfer-end-trim` |
| `report-peg-front-chamfer-d2` | chamfer | `equivalence-unverified` |
| `report-peg-front-round-r1-5-then-concave-round-r3` | round | `no-closed-form` |
| `report-peg-front-round-then-concave-round-r2` | round | `no-closed-form` |
| `report-peg-step-front-and-concave-rounds-together-r2` | round | `no-closed-form` |
| `report-peg-step-front-round-r2` | round | `tangent-end` |
| `report-round-branch-tube-under-flange-ledge` | round | `equivalence-unverified` |
| `report-round-inside-corner-ending-on-coves` | round | `cliff` |
| `report-round-wider-than-a-round-the-edge-ends-on` | round | `cliff` |
| `round-slot-back-wall-across-a-rounded-groove-r0-9` | round | `equivalence-unverified` |
| `s3267-round-notched-top-loop-auto-turn` | round | `corner` |

- `193-paste-copies-the-fillets` The candidate covers rounds on two explicitly placed blocks, with paste behavior reserved for the later SolidDraft task.

## 6.2 fillets on spline faces

### Proposed (0)

| Case | Operation | Catallax volume (mm³) | Bodies |
| --- | --- | --- | --- |

### After derivation (11)

| Case | Operation | Reasons |
| --- | --- | --- |
| `12034-round-loft-square-to-circle-circular-rim` | round | `corner` |
| `1213-round-end-circle-of-bent-tube` | round | `numerical-volume` |
| `15858-round-loft-circle-to-ellipse-rim-normal-jump-7e-11` | round | `no-closed-form` |
| `15858-round-loft-circle-to-ellipse-rim-normal-jump-7e-9` | round | `no-closed-form` |
| `15858-round-spline-loft-equal-sections-rim` | round | `no-closed-form` |
| `15858-round-spline-loft-larger-end-rim` | round | `no-closed-form` |
| `19684-fillet-spline-rim-notched-at-its-seam-r0-12` | round | `missing-contacts` |
| `24997-round-spline-rim-beside-a-boss-r0-69` | round | `missing-contacts`, `numerical-volume` |
| `24997-round-spline-rim-beside-a-boss-r0-8` | round | `missing-contacts`, `refused` |
| `3779-fillet-all-spline-spans` | round | `corner` |
| `4143-fillet-notch-rim-on-bspline-ramp` | round | `no-closed-form` |

## 6.3 shell, offset and thicken

### Proposed (10)

| Case | Operation | Catallax volume (mm³) | Bodies |
| --- | --- | --- | --- |
| `11774-shell-cone-apex-open-base` | shell | 3480.140832390029 | 1 |
| `1525-shell-box-with-rounds-chamfer-and-fillet` | shell | 13701.734185297479 | 1 |
| `16878-shell-rounded-box-at-1e-4-scale` | shell | 7.628383954574778e-09 | 1 |
| `1972-shell-one-half-sphere-leaves-the-other` | shell | 3116.4599123610747 | 2 |
| `2531-shell-point-pick-after-parameter-edit` | shell | 22112 | 1 |
| `3506-split-body-then-shell-both-halves` | shell | 9024 | 2 |
| `4009-closed-shell-internal-void` | shell | 8437.5 | 1 |
| `4010-shell-open-at-through-hole-wall` | shell | 8044.8009183012755 | 1 |
| `5326-thicken-l-sheet-into-its-inside-corner` | thicken | 1920 | 1 |
| `566-shell-swept-bar-with-bend` | shell | 1299.4866776461627 | 1 |

### After derivation (39)

| Case | Operation | Reasons |
| --- | --- | --- |
| `13704-shell-capsule-open-at-its-dome` | shell | `open-rim` |
| `1494-shell-box-with-cylinder-on-edge-line` | shell | `concave-kept` |
| `15513-thicken-three-span-loft-sheet-in-250` | thicken | `sharp-sheet` |
| `15513-thicken-three-span-loft-sheet-out-250` | thicken | `sharp-sheet` |
| `15513-thicken-two-span-loft-sheet-bent-seam-250` | thicken | `sharp-sheet` |
| `16806-shell-loft-rectangle-to-circle-joined-cylinder-open-both-ends` | shell | `concave-kept` |
| `18284-closed-shell-overlapping-bosses-wall-2` | shell | `concave-kept` |
| `18284-closed-shell-overlapping-bosses-wall-4p9` | shell | `concave-kept` |
| `18284-closed-shell-two-overlapping-bosses` | shell | `concave-kept` |
| `19692-shell-closed-cut-sphere-hole-by-rim` | shell | `concave-kept` |
| `21299-shell-tapered-box-with-rounded-corners-and-loop` | shell | `numerical-volume` |
| `22783-shell-closed-oblong-pad-at-half-its-width` | shell | `concave-kept` |
| `22783-shell-closed-square-pad-at-half-its-width` | shell | `concave-kept` |
| `22784-shell-closed-square-pad-turned-45-off-centre` | shell | `concave-kept` |
| `22784-shell-closed-square-pad-turned-a-quarter-turn` | shell | `concave-kept` |
| `22791-shell-pad-corner-on-its-faces-edge` | shell | `concave-kept` |
| `23077-thicken-sphere-patch-across-its-seam-r50` | thicken | `rim-unverified` |
| `23077-thicken-sphere-patch-across-its-seam` | thicken | `rim-unverified` |
| `24852-shell-round-ended-plate-open-past-its-arc` | shell | `open-rim` |
| `25115-shell-half-torus-notched-at-its-seam` | shell | `concave-kept` |
| `25721-shell-d-plate-with-box-at-its-arc-tangent-side` | shell | `concave-kept` |
| `25733-shell-pocket-rim-round-crossed-by-a-patterned-pocket` | shell | `concave-kept` |
| `25734-shell-d-plate-with-a-round-along-its-arc-bottom-edge` | shell | `open-rim` |
| `3103-shell-tapered-cylinder` | shell | `open-rim` |
| `316-shell-open-beside-a-bottom-round-r2-4-larger-than-the-wall-steps` | shell | `open-rim` |
| `316-shell-open-beside-a-bottom-round-r2-as-large-as-the-wall-steps` | shell | `open-rim` |
| `316-shell-open-beside-a-bottom-round-smaller-than-the-wall` | shell | `open-rim` |
| `3669-shell-lofted-square-frustum` | shell | `open-rim` |
| `4377-shell-cone-frustum-open-both-ends` | shell | `open-rim` |
| `4567-shell-spline-revolved-vase` | shell | `spline-wall` |
| `4711-shell-block-with-hole-clipped-by-notch` | shell | `refused`, `concave-kept` |
| `545-shell-ring-cut-frame-open-at-an-outer-wall` | shell | `concave-kept` |
| `616-shell-open-a-rib-side-face-of-a-lid` | shell | `concave-kept` |
| `cov-shell-again-open-at-an-inner-wall-of-a-shelled-box` | shell | `concave-kept` |
| `cov-shell-plate-with-a-hole-through-its-arc-side` | shell | `concave-kept` |
| `cov-shell-pocket-whose-floor-falls-to-a-drain` | shell | `concave-kept` |
| `cov-shell-trough-whose-floor-falls-to-a-drain` | shell | `concave-kept` |
| `cov-shell-up-down-joined-squares-open-at-a-side-wall` | shell | `concave-kept` |
| `report-shell-drafted-box-r36-corners-r10-loop-1mm` | shell | `numerical-volume` |

- `2531-shell-point-pick-after-parameter-edit` The proposed volume assumes the right end face is already resolved, with saved-pick behavior reserved for the later SolidDraft task.

## 6.9 extent (100 agreed tests)

- `extrude_to_a_planar_face_boundary_ends_at_its_plane` Consider dropping this test because it caps the overhanging profile on the plane beyond the trimmed face.
- `extrude_to_a_planar_face_boundary_follows_it_after_reload` Consider dropping this test because it covers SolidDraft behavior.
- `extrude_to_a_cylinder_follows_it`
- `extrude_to_a_sphere_follows_it`
- `shell_outside_and_both_on_a_cylinder` Consider moving this outward shell test to 6.3.
- `revolve_to_a_cylinder_follows_it` Consider dropping this test because 6.9 covers extrusion.
- `extrude_to_a_cylinder_beside_another_body`
- `cut_to_the_far_side_of_a_curved_wall`
- `a_cut_to_a_tube_s_outside_behind_its_bore_ends_on_the_outside`
- `a_cut_to_a_ball_s_outside_behind_its_bore_ends_on_the_outside`
- `a_cut_to_a_frustum_s_outside_behind_its_bore_ends_on_the_outside`
- `a_cut_to_a_face_its_profile_never_meets_is_refused`
- `a_to_offset_on_a_curved_face_ends_that_far_past_it` Consider dropping this test because the recipe has no To offset.
- `a_to_offset_2_past_the_inside_face_of_a_tube_cuts_through_its_wall` Consider dropping this test because the recipe has no To offset.
- `a_profile_the_offset_surface_misses_is_refused` Consider dropping this test because the recipe has no To offset.
- `a_join_to_a_curved_face_with_an_offset_stops_that_far_short` Consider dropping this test because the recipe has no To offset.
- `a_new_body_to_a_curved_face_with_an_offset_stops_that_far_short` Consider dropping this test because the recipe has no To offset.
- `a_to_offset_back_across_the_start_from_a_curved_face_ends_at_its_level` Consider dropping this test because the recipe has no To offset.
- `cut_to_a_curved_face_from_inside_the_material_takes_the_material_between`
- `join_up_to_a_curved_face_adds_the_material_between`
- `join_up_to_a_cone_that_narrows_or_widens_adds_the_material_between`
- `cut_to_a_curved_face_the_profile_partly_misses_is_refused`
- `cut_to_a_round_from_the_far_side_ends_at_the_round` Consider splitting this test because the profile that starts below the plate misses the trimmed round.
- `a_new_body_to_a_round_from_the_far_side_is_one_body` Consider dropping this test because the profile extends below the trimmed round.
- `join_to_a_round_the_profile_overhangs_ends_at_its_extended_surface` Consider dropping this test because the join relies on continuing the round below the plate.
- `extrude_to_a_round_along_a_curved_edge_ends_on_it_shelled_or_not`
- `join_up_to_a_cylinder_from_a_face_it_cuts_adds_the_sliver_between`
- `extrude_with_a_taper_of_zero_on_a_profile_with_a_hole_is_straight`
- `through_all_cut_with_a_start_offset_goes_all_the_way`
- `extrude_from_a_plane_to_a_plane_near_a_face_runs_between_the_planes` Consider dropping this test because it covers SolidDraft behavior.
- `extrude_to_a_vertex_on_a_hole_in_a_wall_ends_at_its_height` Consider dropping this test because it covers SolidDraft behavior.
- `a_to_vertex_saved_with_the_walls_name_still_ends_at_its_height` Consider dropping this test because it covers SolidDraft behavior.
- `the_faces_of_an_extrude_with_a_taper_of_zero_and_a_start_offset_take_a_sketch` Consider dropping this test because it covers SolidDraft behavior.
- `far_end_through_all_join_of_a_box` Consider dropping this test because it relies on SolidCraft's model-wide join extent.
- `far_end_through_all_join_beside_a_taller_body` Consider dropping this test because it relies on SolidCraft's model-wide join extent.
- `far_end_through_all_join_with_a_body_behind` Consider dropping this test because it relies on SolidCraft's model-wide join extent.
- `far_end_through_all_join_of_the_reported_revolve` Consider dropping this test because it relies on SolidCraft's model-wide join extent.
- `far_end_through_all_join_keeps_the_old_reach_for_an_old_design` Consider dropping this test because it checks how old SolidCraft designs recover their model-wide join extent.
- `far_end_through_all_join_outward_from_the_far_face_builds` Consider dropping this test because it relies on SolidCraft's model-wide join extent.
- `far_end_through_all_cut_of_a_box`
- `two_sided_extrude_to_a_curved_face_builds_side_two`
- `two_sided_extrude_to_a_cone_survives_undo_redo_and_reload` Consider dropping this test because it covers SolidDraft behavior.
- `two_sided_extrude_to_a_cone_the_profile_partly_misses_is_refused`
- `two_sided_new_body_extrude_to_a_curved_face_is_one_body`
- `two_sided_extrude_to_a_curved_face_with_a_second_distance_too_thin_is_refused_by_name` Consider dropping this test because RECIPE 4.1 allows a positive second distance of 0.000001 mm.
- `extrude_from_a_face_a_letters_island_splits_starts_on_the_piece_under_its_point` Consider dropping this test because it covers SolidDraft behavior.
- `extrude_from_a_split_face_whose_new_letter_covers_its_point_starts_at_the_same_level` Consider dropping this test because it covers SolidDraft behavior.
- `extrude_to_a_numbered_piece_of_a_face_made_whole_again_ends_at_its_level` Consider dropping this test because it covers SolidDraft behavior.
- `extrude_to_a_construction_plane_follows_it` Consider dropping this test because it covers SolidDraft behavior.
- `extrude_to_a_construction_point_follows_it` Consider dropping this test because it covers SolidDraft behavior.
- `extrude_from_a_construction_plane_to_another_runs_between_them` Consider dropping this test because it covers SolidDraft behavior.
- `extrude_to_a_slanted_construction_plane_cuts_the_end_along_it` Consider dropping this test because it covers SolidDraft behavior.
- `extrude_to_a_plane_along_the_extrusion_is_refused` Consider dropping this test because it covers SolidDraft behavior.
- `extrude_from_a_slanted_construction_plane_starts_on_it` Consider dropping this test because it covers SolidDraft behavior.
- `extrude_to_a_renamed_construction_plane_still_follows_it` Consider dropping this test because it covers SolidDraft behavior.
- `an_automatic_extrude_down_to_a_construction_plane_inside_a_block_cuts` Consider dropping this test because it covers SolidDraft behavior.
- `an_edit_that_sends_the_stored_to_point_keeps_the_plane` Consider dropping this test because it covers SolidDraft behavior.
- `an_edit_that_sets_another_to_point_or_clears_the_plane_ends_at_the_point` Consider dropping this test because it covers SolidDraft behavior.
- `two_sides_to_a_slanted_construction_plane_are_refused` Consider dropping this test because it covers SolidDraft behavior.
- `extend_the_to_face_ends_a_profile_wider_than_a_cylinder_on_its_surface` Consider dropping this test because the profile extends beyond the cylinder ends.
- `extend_the_to_face_survives_undo_redo_and_reload` Consider dropping this test because it covers SolidDraft behavior.
- `a_design_without_extend_the_to_face_saves_no_key` Consider dropping this test because it covers SolidDraft behavior.
- `extend_the_to_face_ends_a_profile_over_a_bore_on_the_surface` Consider dropping this test because the cap extends across the bore in the selected face.
- `extend_the_to_face_with_a_second_side_adds_side_two` Consider dropping this test because side one extends beyond the cylinder ends.
- `extend_the_to_face_ends_a_profile_past_a_cones_end_on_its_surface` Consider dropping this test because the profile extends past the trimmed cone.
- `extend_the_to_face_refuses_where_the_surface_never_meets_the_profile`
- `extend_the_to_face_refuses_a_profile_wider_than_the_cylinder_across_it`
- `extend_the_to_face_ends_a_profile_past_a_half_torus_on_the_whole_torus` Consider dropping this test because the profile extends onto the missing half of the torus.
- `extend_the_to_face_on_a_plane_face_is_what_the_plane_gave` Consider dropping this test because the profile extends beyond the flat face on every side.
- `extend_the_to_face_on_a_slanted_plane_ends_the_whole_profile_on_it` Consider dropping this test because the profile extends beyond the slanted face.
- `extend_the_to_face_must_be_a_boolean` Consider dropping this test because it covers SolidDraft behavior.
- `a_cut_to_a_cylinder_on_both_sides_of_the_profile_ends_on_the_side_picked`
- `a_pattern_of_a_cut_that_splits_its_to_face_ends_each_copy_on_it`
- `extend_to_face_on_the_edge_of_a_wall_along_the_extrusion_takes_the_face_that_ends_the_cut`
- `extend_to_face_on_a_rods_end_edge_ends_on_the_end_face`
- `extend_to_face_on_a_thin_grooves_floor_edge_ends_on_the_floor` Consider dropping this test because the profile is wider than the selected groove floor.
- `extend_to_face_on_a_ridge_edge_is_not_taken_for_either_slope` Consider splitting this test because the ridge pick ends on a plane at the pick height instead of a selected face.
- `to_on_the_edge_of_a_wall_along_the_extrusion_ends_on_the_face_that_ends_the_cut`
- `an_edge_pick_reaches_the_bodys_own_tolerance_and_no_farther` Consider dropping this test because it covers SolidDraft behavior.
- `to_on_a_wall_near_its_edge_ends_at_the_pick` Consider dropping this test because it covers SolidDraft behavior.
- `a_picked_face_moved_by_any_amount_is_followed` Consider dropping this test because it covers SolidDraft behavior.
- `a_plain_to_on_an_edge_whose_face_the_profile_never_reaches_is_refused`
- `a_design_saved_before_exact_picks_marks_its_to2_extrude_too` Consider dropping this test because it covers SolidDraft behavior.
- `a_redefine_with_the_same_parameters_keeps_an_old_designs_pick` Consider dropping this test because it covers SolidDraft behavior.
- `extend_to_face_on_an_edge_keeps_the_snapped_face_in_an_old_design` Consider dropping this test because it covers SolidDraft behavior.
- `a_full_width_sector_cut_to_the_exit_cone_removes_the_wall`
- `a_full_width_sector_cut_patterned_from_a_pick_inside_it_removes_four_walls`
- `an_inset_sector_cut_to_the_exit_cone_removes_the_wall`
- `an_inset_sector_cut_patterned_removes_four_walls`
- `a_full_width_wedge_cut_to_the_exit_cone_removes_the_wall`
- `a_full_width_wedge_cut_patterned_removes_four_walls`
- `a_wedge_short_of_the_inner_rim_cut_removes_the_wall`
- `a_wedge_short_of_the_inner_rim_cut_patterned_removes_four_walls`
- `a_wedge_short_of_the_outer_rim_cut_removes_the_wall`
- `a_wedge_short_of_the_outer_rim_cut_patterned_removes_four_walls`
- `a_full_width_sector_cut_patterned_from_a_pick_at_300_degrees_removes_four_walls`
- `a_full_width_sector_cut_patterned_from_a_pick_at_315_degrees_removes_four_walls`
- `a_full_width_sector_cut_patterned_from_a_pick_at_0_degrees_removes_four_walls`
- `a_pattern_builds_for_a_to_pick_anywhere_on_the_split_face`
- `a_pattern_count_can_be_edited_after_the_design_is_reopened` Consider dropping this test because it covers SolidDraft behavior.

## Fillet and chamfer cases not proposed (31)

| Case | Operation | Goes to | Trace |
| --- | --- | --- | --- |
| `2708-fillet-curvature-continuous-angled-ends` | round | `6.13-curvature` |  |
| `783-fillet-pick-far-from-any-edge-refused` | round | `SolidDraft` | missing |
| `862-fillet-curvature-continuous-box-edge` | round | `6.13-curvature` |  |
| `9-fillet-corner-curvature-with-reduce-fit` | round | `6.13-curvature` | missing |
| `9-fillet-corner-curvature-with-taper-fit` | round | `6.13-curvature` | missing |
| `9-fillet-corner-r5-curvature-default-setback` | round | `6.13-curvature` | missing |
| `9-fillet-corner-setback-1-5-not-past-r2-curvature` | round | `6.13-curvature` | missing |
| `9-fillet-corner-setback-2-not-past-r2-curvature` | round | `6.13-curvature` | missing |
| `cov-fillet-g2-corner-beside-a-cylinder` | round | `6.13-curvature` |  |
| `cov-fillet-g2-five-edge-apex-corner` | round | `6.13-curvature` | missing |
| `cov-fillet-g2-four-edge-apex-corner` | round | `6.13-curvature` | missing |
| `cov-fillet-g2-mixed-corner` | round | `6.13-curvature` |  |
| `cov-fillet-g2-oblique-three-edge-corner` | round | `6.13-curvature` |  |
| `cov-fillet-g2-pocket-corner` | round | `6.13-curvature` | missing |
| `cov-fillet-section-curvature-boss-root-r2` | round | `6.13-curvature` |  |
| `cov-fillet-section-curvature-box-edge-r3` | round | `6.13-curvature` |  |
| `cov-fillet-section-curvature-pipe-on-plate-r2` | round | `6.13-curvature` |  |
| `cov-fillet-variable-box-edge-1-to-5-on-its-cone` | round | `6.13-variable` |  |
| `every-block-cylinder-crease-block-top-edge-r2-curvature` | round | `6.13-curvature` |  |
| `every-box-corner-three-edges-r3-curvature-setback-3-5` | round | `6.13-curvature` | missing |
| `every-box-corner-three-edges-r3-curvature-setback-3-refused` | round | `6.13-curvature` | missing |
| `every-fillet-after-fillet-curvature-front-then-side-r3-partial-chain` | round | `6.13-curvature` |  |
| `every-fillet-after-fillet-curvature-front-then-side-r3` | round | `6.13-curvature` |  |
| `every-hole-top-rim-r1-curvature` | round | `6.13-curvature` |  |
| `every-l-bracket-inside-bend-r3-curvature` | round | `6.13-curvature` |  |
| `report-fillet-curvature-three-edges-at-bar-corner-solver-residues-outside-setback` | round | `6.13-curvature` | missing |
| `report-fillet-curvature-three-edges-at-bar-corner-solver-residues` | round | `6.13-curvature` | missing |
| `report-fillet-curvature-three-edges-at-bar-corner` | round | `6.13-curvature` | missing |
| `report-fillet-g2-corner-of-bar-running-into-cylinder-outside-setback` | round | `6.13-curvature` | missing |
| `report-fillet-g2-corner-of-bar-running-into-cylinder` | round | `6.13-curvature` | missing |
| `report-peg-front-curvature-round-r2` | round | `6.13-curvature` |  |

## Shell, offset and thicken cases not proposed (23)

| Case | Operation | Goes to | Trace |
| --- | --- | --- | --- |
| `12-offset-one-split-face-piece` | offset face | `6.7` |  |
| `14412-offset-face-adjacent-walls-out` | offset face | `6.7` |  |
| `14412-offset-face-cone-cap-grows` | offset face | `6.7` |  |
| `18301-offset-face-cone-top-past-a-hole-at-its-rim` | offset face | `6.7` |  |
| `24992-offset-face-past-two-pins-overlapping-by-a-hair` | offset face | `6.7` |  |
| `26099-offset-face-wall-in-just-past-a-notch` | offset face | `6.7` |  |
| `26099-offset-face-wall-in-past-a-notch` | offset face | `6.7` |  |
| `26124-offset-face-boss-back-past-a-coplanar-corner` | offset face | `6.7` |  |
| `26124-offset-face-plate-back-past-a-coplanar-corner` | offset face | `6.7` |  |
| `26328-offset-face-boss-front-off-a-notch-corner` | offset face | `6.7` |  |
| `26328-offset-face-boss-side-off-a-notch-corner` | offset face | `6.7` |  |
| `2939-offset-face-sphere` | offset face | `6.7` |  |
| `3283-offset-face-cylinder-wall` | offset face | `6.7` |  |
| `3468-offset-face-boss-wall-next-to-fillet` | offset face | `6.7` |  |
| `391-deboss-text-on-flange-of-filleted-shelled-body` | other | `no-shell` |  |
| `4492-offset-top-face-of-block-with-rounded-top-edges` | offset face | `6.7` |  |
| `5182-delete-chamfered-hole-of-block` | other | `6.7` |  |
| `5368-delete-rounds-of-block-top-edges` | other | `6.7` |  |
| `745-offset-face-on-body-with-distant-freeform-boss` | offset face | `6.7` |  |
| `745-offset-face-then-cut-boss-away` | other | `6.7` |  |
| `cov-replace-face-step-onto-the-higher-face` | offset face | `6.7` |  |
| `cov-replace-face-top-onto-a-plane` | offset face | `6.7` |  |
| `transform-face-tilt` | move face | `6.7` |  |
