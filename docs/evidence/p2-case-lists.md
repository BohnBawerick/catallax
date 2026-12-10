# P2: proposed case lists for 6.3, 6.2 and 6.9

Phase 6 addition P2, second part. **These lists are proposals. The owner has
not agreed any of them**, and no lane may treat a case here as agreed until the
owner does.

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
pairs that serve 6.2 and 6.4. The research report names no other 6.2 or 6.4
list. This page adds the 6.3 fillet and chamfer list, the 6.3 shell list, the
fillets on spline faces (the fillet half of 6.2) and the 6.9 extent list.

P6 already uses its own corner cases on main, in
`crates/catallax-features/tests/fixtures/chamfer-corners.json`. These lists
leave them as they are and add no corner case to them.

## How a case is sorted

- **Proposed.** Catallax's recipe definition gives the value stated here. For a
  fillet, chamfer, shell or thicken case, that is the case's own closed-form
  volume and body count, carried over only where Catallax's definition and the
  one the closed form used agree. The source derives each value by hand, never
  from a kernel. Face, edge and vertex counts are not carried, because each
  kernel merges faces its own way. For an extent test, the value is the
  outcome: a solid as the test computes it, or a refusal.
- **After derivation.** The case belongs on the list, but a Catallax rule
  differs from the one the closed form used, or the case has no closed form.
  The reason codes name the rule. The case can join the agreed list once its
  Catallax value is derived.
- **Not proposed.** The case belongs to another step or to SolidDraft.

A proposed extent test with a reason code expects a different outcome from
SolidCraft's. The SolidCraft column gives the case's status in SolidCraft's
own rig at the pin, and whether its known-failing list names the case.

## Counts

| List | Proposed | After derivation |
| --- | --- | --- |
| 6.3 fillet and chamfer | 87 | 225 |
| 6.2 fillets on spline faces | 2 | 17 |
| 6.3 shell, offset and thicken | 14 | 35 |
| 6.9 extent | 54 | 1 |

Not proposed for these lists:

| Source | Cases | Not proposed |
| --- | --- | --- |
| Fillet and chamfer cases | 370 | 39 |
| Shell, offset and thicken cases | 72 | 23 |
| Extent tests | 100 | 45 |

## Reason codes

| Code | Meaning |
| --- | --- |
| `corner` | Selected edges meet at a vertex. Catallax's corner rules (RECIPE 4.5.1 and 4.6: a cliff closure by default, concave blends first at a mixed vertex, chamfer hull facets) can give a different solid from SolidCraft's Mitre, Swept, Roll-over or Setback corner. A tangent join gives the same solid in both, but still needs checking. |
| `radii` | One call uses more than one size. A Catallax fillet or chamfer step takes one size (RECIPE 4.5.1), so the case becomes ordered steps, and the corners where different sizes meet can change. |
| `chamfer-curved` | A chamfer meets a curved face. Catallax measures the setback in space from the edge (RECIPE 4.6). SolidCraft places it where a ball of that size touches, or at a fixed reference angle. |
| `chamfer-angle` | A distance-angle chamfer. The recipe takes two distances, so the angle has to become a second distance first. |
| `refused` | SolidCraft expects a refusal. Catallax's definition still defines a solid here (roll-over, the event radius or the regularised set), so the case needs Catallax's value or a named coverage refusal. |
| `no-closed-form` | The case records counts or an outcome only, with no closed-form volume to carry over. |
| `event-radius` | A contact reaches a convex boundary edge before the requested size. Catallax then builds the region at that event radius and reports the consumed face (RECIPE 4.5.1). SolidCraft builds as if the face went on. |
| `tangent-end` | The run ends where it meets a face or a round tangentially. Catallax takes one-sided limits there (RECIPE 4.5.1), so the end needs its own derivation. |
| `cliff` | The run reaches an earlier round narrower than its ball, where Catallax's cliff rule applies (RECIPE 4.5.1). |
| `continuation` | A chamfer contact leaves its face. Catallax continues it on the tube about the edge onto the neighbouring face (RECIPE 4.6). |
| `overlap` | Two selected runs overlap. Catallax's order-free set rule (RECIPE 4.5.1) decides which material stays. |
| `concave-kept` | A kept face has a concave edge or vertex. Catallax's distance shell puts an inner round of radius t there (RECIPE 4.7). SolidCraft's mitred shell is thicker there. |
| `open-rim` | A kept face meets an open face at more than 90 degrees inside the material, so the nearest kept point leaves the face. Catallax's cavity then has a pipe of radius t about that boundary edge (RECIPE 4.7). |
| `spline-wall` | A spline wall. The value waits on P9's certified offsets. |
| `sharp-sheet` | The thickened sheet has sharp seams. Catallax fills them with projection sectors (RECIPE 4.9). |
| `trimmed-limit` | Part of the profile misses the trimmed To face. RECIPE 4.1.2 uses the trimmed face, so Catallax refuses (features.limit-missed) where SolidCraft ends on the face's plane or on its surface carried on. |
| `limit-offset` | The case uses a To offset, which the recipe has no parameter for. |
| `thin-side` | SolidCraft refuses a second side of 1e-6 mm. In exact arithmetic that is a valid thin slab, so Catallax builds it. |

## Where cases that are not proposed go

| Code | Meaning |
| --- | --- |
| `6.13-curvature` | Curvature-continuous blends (RECIPE 4.5.3), step 6.13. |
| `6.13-variable` | Variable-radius fillets (RECIPE 4.5.2), step 6.13. |
| `no-trace` | The record holds no traced kernel operation: an application-level entry. |
| `6.7` | Offset, replace, move or delete a face: a direct edit, step 6.7. |
| `no-shell` | No shell, offset or thicken call: a later Boolean on an earlier shelled body. |
| `6.3` | Not an extent case: an outward shell, which belongs with the 6.3 shell cases. |
| `revolve-to` | Revolve up to a face. The recipe's revolve has no limit face, and 6.9 covers extrusion only. |
| `limit-offset` | Needs a recipe change first: the recipe has no To offset. |
| `SolidDraft` | Application behaviour (picks, saving, undo, construction geometry, design versions). It belongs to SolidDraft's half of P2. |

## 6.3 fillet and chamfer

### Proposed (87)

| Case | Operation | Catallax volume (mm³) | Bodies | SolidCraft |
| --- | --- | --- | --- | --- |
| `1080-chamfer-beside-openings-fits` | chamfer | 3840.0 | 1 | pass |
| `1080-chamfer-sloped-basin-1-mm-rim-as-wide-as-the-rim` | chamfer | 144511.67095435527 | 1 | pass |
| `1080-chamfer-sloped-basin-1-mm-rim-half-its-width` | chamfer | 144527.9067880851 | 1 | pass |
| `1080-fillet-sloped-basin-1-mm-rim-r0-5` | round | 144532.976604295 | 1 | pass |
| `1191-fillet-both-rims-of-a-tube-top` | round | 21609.4311 | 1 | pass |
| `12060-round-closed-shoulder-at-tangent-seam` | round | 1792.4314959395 | 1 | not run |
| `1207-fillet-straight-edge-ending-on-boss` | round | 49682.10580370255 | 1 | pass |
| `12342-round-wall-and-ledge-edges-r2-5` | round | 9450.25440310417 | 1 | not run |
| `14755-round-between-cone-and-plane-chamfers` | round | 53547.85074129 | 1 | not run |
| `15437-fillet-round-ends-at-crease-beside-drafted-side` | round | 459.948909 | 1 | not run |
| `15768-fillet-ledge-concave-edge-beside-bore-mirror-r0-5` | round | 43914.27983412738 | 1 | not run |
| `15768-fillet-ledge-concave-edge-beside-bore-r0-5` | round | 43914.27983412738 | 1 | not run |
| `15934-round-cylinder-wall-edge-across-the-cylinders-split` | round | 2174.9487691052423 | 1 | pass |
| `16019-fillet-1-on-the-top-rim-of-a-cylinder-r50` | round | 94180.6616379175 | 1 | not run |
| `1668-fillet-both-sides-of-thin-wall` | round | 39530.53981633975 | 1 | pass |
| `190-fillet-rim-as-tall-as-wall` | round | 994.1518798118414 | 1 | pass |
| `193-paste-copies-the-fillets` | round | 15862.654824574367 | 2 | pass |
| `199-fillet-uses-up-end-face` | round | 762.7433388230814 | 1 | pass |
| `20531-round-cone-end-meets-start-plane-of-10-degree-ring` | round | 2986.973989285213 | 1 | pass |
| `20531-round-cone-end-meets-start-plane-of-30-degree-ring` | round | 8970.428086255639 | 1 | pass |
| `219-pattern-of-filleted-pockets` | round | 477487.3997015158 | 1 | pass |
| `22186-inside-round-in-a-hexagonal-socket` | round | 53742.96785439073 | 1 | not run |
| `22821-chamfer-concave-edge-ends-on-split-cove` | chamfer | 32647.6867 | 1 | not run |
| `22821-round-concave-edge-ends-on-split-cove` | round | 32616.1957 | 1 | not run |
| `237-fillet-concave-edge-between-two-cylinders` | round | 10889.773289961511 | 1 | pass |
| `23831-round-boss-meets-1-deg-drafted-pocket-wall` | round | 16447.2066071 | 1 | pass |
| `23831-round-boss-meets-vertical-pocket-wall` | round | 16437.9489289 | 1 | pass |
| `24294-round-corners-of-closed-over-pocket` | round | 31714.3363 | 1 | pass |
| `2811-fillet-rib-roots` | round | 29831.861990118454 | 1 | pass |
| `2852-fillet-outer-round-concentric-with-inner` | round | 455730.92632488743 | 1 | pass |
| `324-fillet-over-hole-cut-by-overlong-cylinder` | round | 7580.287315360674 | 1 | pass |
| `324-fillet-over-hole-overlap` | round | 7580.287315360674 | 1 | pass |
| `3276-chamfer-edge-of-1mm-protrusion-on-joined-l` | chamfer | 12197.5 | 1 | pass |
| `3868-chamfer-concave-edge-adds-material` | chamfer | 3390.0 | 1 | pass |
| `4782-fillet-end-top-edge-half-the-wall` | round | 7946.349540849362 | 1 | pass |
| `4782-fillet-full-round-two-end-verticals` | round | 31141.592653589792 | 1 | pass |
| `5129-fillet-concave-edge-where-cylinder-meets-block` | round | 6012.41426 | 1 | pass |
| `5236-fillet-cylinder-end-with-its-own-radius` | round | 8377.5804 | 1 | pass |
| `5300-fillet-tube-rim-as-wide-as-its-wall` | round | 1180.6226 | 1 | pass |
| `556-fillet-edge-ending-on-curved-boss` | round | 45571.25101226832 | 1 | pass |
| `851-fillet-arc-top-edge-9-5` | round | 9065.80961148609 | 1 | pass |
| `851-fillet-arc-top-edge-full-wall-height` | round | 9011.120424704986 | 1 | pass |
| `854-fillet-revolved-disc-both-rims-full-round` | round | 3290.881951401919 | 1 | pass |
| `926-fillet-top-edge-ending-on-boss-wall-above-it` | round | 45570.581190524965 | 1 | pass |
| `cov-fillet-exact-coaxial-cones-r2` | round | 1681.969921328409 | 1 | pass |
| `cov-fillet-exact-sphere-coaxial-cone-r3` | round | 4607.541826113212 | 1 | pass |
| `cov-fillet-section-chamfer-box-edge-3` | chamfer | 23820.0 | 1 | pass |
| `cov-fillet-section-round-box-edge-r3` | round | 23922.743338823086 | 1 | pass |
| `cov-fillet-section-round-pipe-on-plate-r2` | round | 40300.8060669181 | 1 | pass |
| `cov-fillet-tee-pipe-r8-into-pipe-r20-r3` | round | 129829.95290566895 | 1 | pass |
| `cov-junction-boss-tilt-40-root-round` | round | 38598.7184688199 | 1 | not run |
| `cov-junction-wedge-030-chamfer` | chamfer | 2969.9999999999995 | 1 | pass |
| `cov-junction-wedge-030-round` | round | 2709.233535771224 | 1 | pass |
| `cov-junction-wedge-045-chamfer` | chamfer | 4200.214280248092 | 1 | pass |
| `cov-junction-wedge-045-round` | round | 4094.306729046054 | 1 | pass |
| `cov-junction-wedge-060-chamfer` | chamfer | 5144.1908984795655 | 1 | pass |
| `cov-junction-wedge-060-round` | round | 5113.970031941958 | 1 | pass |
| `cov-junction-wedge-075-chamfer` | chamfer | 5737.599408157066 | 1 | pass |
| `cov-junction-wedge-075-round` | round | 5749.123655869108 | 1 | pass |
| `cov-junction-wedge-090-chamfer` | chamfer | 5940.0 | 1 | pass |
| `cov-junction-wedge-090-round` | round | 5974.247779607694 | 1 | pass |
| `cov-junction-wedge-105-chamfer` | chamfer | 5737.599408157066 | 1 | pass |
| `cov-junction-wedge-105-round` | round | 5782.01553551668 | 1 | pass |
| `cov-junction-wedge-120-chamfer` | chamfer | 5144.190898479566 | 1 | pass |
| `cov-junction-wedge-120-round` | round | 5189.702243475674 | 1 | pass |
| `cov-junction-wedge-135-chamfer` | chamfer | 4200.214280248092 | 1 | pass |
| `cov-junction-wedge-135-round` | round | 4240.05894943836 | 1 | pass |
| `cov-junction-wedge-150-chamfer` | chamfer | 2969.9999999999995 | 1 | pass |
| `cov-junction-wedge-150-round` | round | 2999.262023444163 | 1 | pass |
| `every-block-cylinder-crease-block-top-edge-r2-no-tangent-chain` | round | 13963.158669185039 | 1 | pass |
| `every-block-cylinder-crease-concave-arc-r2` | round | 13998.81358766597 | 1 | pass |
| `every-block-cylinder-crease-cylinder-top-rim-r2` | round | 13938.334904711712 | 1 | pass |
| `every-boss-root-round-r10-as-tall-as-boss` | round | 27390.511339043704 | 1 | pass |
| `every-boss-root-round-r2` | round | 26056.177042153293 | 1 | pass |
| `every-boss-top-rim-r2` | round | 25969.88052332866 | 1 | pass |
| `every-chamfer-box-edge-2` | chamfer | 23920.0 | 1 | pass |
| `every-chamfer-box-edge-two-distances-3-1-flipped` | chamfer | 23940.0 | 1 | pass |
| `every-chamfer-box-edge-two-distances-3-1` | chamfer | 23940.0 | 1 | pass |
| `every-hole-both-rims-r1` | round | 15200.515634425325 | 1 | pass |
| `every-hole-top-rim-r1` | round | 15207.558735513938 | 1 | pass |
| `every-hole-top-rim-r10-as-deep-as-plate` | round | 14239.224727846788 | 1 | pass |
| `every-l-bracket-both-bends-r3-r8-concentric` | round | 7263.937979737193 | 1 | pass |
| `every-l-bracket-inside-bend-r3` | round | 7538.628330588459 | 1 | pass |
| `every-l-bracket-inside-bend-r35-uses-both-faces` | round | 12757.744996762518 | 1 | pass |
| `every-l-bracket-outside-bend-r5` | round | 7392.6990816987245 | 1 | pass |
| `report-chamfer-slanted-side-front-upright-corner` | chamfer | 32608.37027334515 | 1 | pass |
| `report-chamfer-slanted-side-into-upright-corner` | chamfer | 32608.37027334515 | 1 | pass |

### After derivation (225)

| Case | Operation | Reasons | SolidCraft |
| --- | --- | --- | --- |
| `1008-fillet-tray-floor-and-three-of-four-corners` | round | `corner` | pass |
| `1080-chamfer-equal-slope-basin-1-mm-rim-loop-0-5` | chamfer | `corner` | pass |
| `1080-chamfer-equal-slope-basin-1-mm-rim-loop-2` | chamfer | `corner` | pass |
| `1080-chamfer-runs-into-openings-cut-by-them` | chamfer | `continuation` | pass |
| `1080-chamfer-sloped-basin-1-mm-rim-2-past-the-rim` | chamfer | `continuation` | pass |
| `1080-fillet-equal-slope-basin-1-mm-rim-loop-0-5` | round | `corner` | pass |
| `1080-fillet-equal-slope-basin-1-mm-rim-loop-4` | round | `corner` | pass |
| `1080-fillet-notched-block-top-outline-r7` | round | `corner` | pass |
| `1080-fillet-notched-block-top-outline-r8` | round | `corner` | pass |
| `1080-fillet-sloped-basin-1-mm-rim-r0-5-4-edges` | round | `corner` | pass |
| `1080-fillet-sloped-basin-1-mm-rim-r4-2-edges` | round | `corner` | pass |
| `1080-fillet-sloped-basin-1-mm-rim-r4-4-edges` | round | `corner` | pass |
| `1080-fillet-sloped-basin-1-mm-rim-r4` | round | `event-radius` | pass |
| `10876-fillet-ledge-convex-and-concave-edges-at-bore-r0-5` | round | `corner` | not run |
| `1113-chamfer-arc-top-edge-full-wall-height` | chamfer | `chamfer-curved` | pass |
| `11991-chamfer-cylinder-edge-ending-on-a-round-tangent-line` | chamfer | `chamfer-curved` | not run |
| `11991-round-cylinder-edge-ending-on-a-round-tangent-line` | round | `tangent-end` | not run |
| `12060-chamfer-circular-shoulder-between-tangent-walls` | chamfer | `corner`, `chamfer-curved` | not run |
| `12060-chamfer-closed-shoulder-at-tangent-seam` | chamfer | `chamfer-curved` | not run |
| `12060-round-circular-shoulder-between-tangent-walls` | round | `corner` | not run |
| `1207-fillet-bar-top-edge-after-boss-arc-round-partial-chain` | round | `refused` | pass |
| `1207-fillet-bar-top-edge-after-boss-arc-round-r0-5` | round | `corner`, `no-closed-form` | pass |
| `1207-fillet-bar-top-edge-after-boss-arc-round` | round | `corner`, `no-closed-form` | pass |
| `1207-fillet-bar-top-edge-and-boss-arc-together` | round | `corner` | pass |
| `1207-fillet-box-end-edge-into-unblended-round-partial-chain` | round | `tangent-end` | pass |
| `1207-fillet-box-end-edge-into-unblended-round` | round | `corner` | pass |
| `1207-fillet-concave-arc-at-boss` | round | `corner` | pass |
| `12342-round-wall-and-ledge-edges-r5-refused` | round | `no-closed-form` | not run |
| `12342-round-wall-edge-r5-past-the-wall-refused` | round | `no-closed-form` | not run |
| `1262-fillet-boss-bottom-arc` | round | `corner` | pass |
| `1390-chamfer-hole-rim-touching-bottom` | chamfer | `corner`, `chamfer-curved`, `refused` | pass |
| `14283-chamfer-tangent-bore-edges` | chamfer | `corner`, `chamfer-curved` | not run |
| `15505-chamfer-end-cap-between-two-faces-of-one-cylinder` | chamfer | `chamfer-curved`, `no-closed-form` | not run |
| `15505-chamfer-end-cap-on-one-cylinder-face` | chamfer | `chamfer-curved`, `no-closed-form` | not run |
| `1557-fillet-vertical-corners-after-bottom-rounds` | round | `corner` | pass |
| `16019-chamfer-1-on-the-top-rim-of-a-cylinder-r125` | chamfer | `chamfer-curved` | not run |
| `16654-fillet-drum-rim-beside-a-boss-flush-with-its-top-r0-5` | round | `corner` | pass |
| `16654-fillet-drum-rim-under-a-box-standing-across-it-r4` | round | `corner` | pass |
| `16654-fillet-drum-rim-under-a-tube-standing-across-it-r4` | round | `corner` | pass |
| `16654-fillet-equal-tube-tee-pinched-at-the-sides-r2` | round | `corner` | pass |
| `16654-fillet-tube-joint-across-a-chamfer-crease-r1` | round and chamfer | `chamfer-curved`, `no-closed-form` | pass |
| `16654-fillet-tube-joint-through-its-cylinders-own-splits-r4` | round | `corner`, `no-closed-form` | pass |
| `1667-fillet-rim-line-beside-quarter-turns` | round | `corner` | pass |
| `1668-fillet-both-sides-of-thin-wall-r7` | round | `overlap` | pass |
| `17346-convex-box-top-round-r5-over-r2-corners` | round | `corner` | not run |
| `17346-drafted-wall-near-miss-r5-over-r2-refused` | round | `corner`, `refused` | not run |
| `17346-pocket-floor-round-r4-over-r2-corners` | round | `corner` | not run |
| `17346-pocket-floor-round-r5-over-r2-corners` | round | `corner` | not run |
| `17600-fillet-rim-and-slot-edge-mitred-at-a-four-edge-corner-r0-3` | round and chamfer | `corner`, `chamfer-curved` | pass |
| `17600-fillet-rim-and-slot-edge-mitred-at-a-four-edge-corner` | round and chamfer | `corner`, `chamfer-curved` | pass |
| `18823-chain-and-wall-window-s1p65-top5p1-d0p4-bands-apart` | chamfer | `corner`, `chamfer-curved` | pass |
| `18823-chain-and-wall-window-s1p65-top5p15-d0p4-bands-apart` | chamfer | `corner`, `chamfer-curved` | pass |
| `18823-chain-and-wall-window-s1p65-top5p2-d0p3881-bands-apart` | chamfer | `corner`, `chamfer-curved` | pass |
| `18823-chain-and-wall-window-s1p75-top5p05-d0p4-bands-apart` | chamfer | `corner`, `chamfer-curved` | pass |
| `18823-chain-and-wall-window-s1p75-top5p1-d0p4-bands-overlap-refused` | chamfer | `corner`, `chamfer-curved`, `refused` | pass |
| `18823-chain-and-wall-window-s1p75-top5p15-d0p376-bands-apart` | chamfer | `corner`, `chamfer-curved` | pass |
| `18823-chain-and-wall-window-s1p75-top5p2-d0p3557-bands-apart` | chamfer | `corner`, `chamfer-curved` | pass |
| `18823-chain-and-wall-window-s1p8-top5-d0p4-bands-apart` | chamfer | `corner`, `chamfer-curved` | pass |
| `18823-chain-and-wall-window-s1p8-top5p05-d0p4-bands-overlap-refused` | chamfer | `corner`, `chamfer-curved`, `refused` | pass |
| `18823-chain-and-wall-window-s1p85-top4p95-d0p4-bands-apart` | chamfer | `corner`, `chamfer-curved` | pass |
| `18823-chain-and-wall-window-s1p85-top5p1-d0p3616-bands-apart` | chamfer | `corner`, `chamfer-curved` | pass |
| `18823-chain-and-wall-window-s1p9-top4p95-d0p4-bands-apart` | chamfer | `corner`, `chamfer-curved` | pass |
| `18823-chain-and-wall-window-s1p9-top4p98-d0p4-bands-overlap-refused` | chamfer | `corner`, `chamfer-curved`, `refused` | pass |
| `18823-chain-and-wall-window-s1p95-top4p95-d0p4-bands-overlap-refused` | chamfer | `corner`, `chamfer-curved`, `refused` | pass |
| `18823-chamfer-slot-wall-edge-running-on-into-a-round` | chamfer | `corner`, `chamfer-curved` | pass |
| `190-fillet-disc-rim-past-its-2mm-wall` | round | `event-radius` | pass |
| `19679-fillet-sphere-rim-notched-at-its-seam-r0-22` | round | `corner` | not run |
| `1986-chamfer-arc-edge-of-joined-sectors` | chamfer | `chamfer-curved` | pass |
| `20421-round-ending-on-a-side-a-hair-inside-its-cylinders-tangent-plane` | round | `corner` | pass |
| `20450-two-chamfers-that-exactly-use-up-the-face-between-them` | chamfer | `chamfer-curved` | pass |
| `21936-chamfer-slot-edge-just-short-of-slot-corner-0-2076` | chamfer | `refused` | not run |
| `21936-chamfer-slot-edge-runs-on-into-slot-end-wall-0-4` | chamfer | `chamfer-curved`, `refused` | not run |
| `21937-chamfer-slot-edge-tangent-chain-into-groove-round-1-2` | chamfer | `corner`, `chamfer-curved`, `refused` | not run |
| `22151-fillet-wing-cusps-tangent-chain-r2` | round | `corner`, `no-closed-form` | pass |
| `22186-free-caps-on-a-through-opening` | round | `tangent-end` | not run |
| `22186-inside-edge-at-rounded-pocket-opening` | round | `tangent-end` | not run |
| `22186-seven-inside-edges-at-a-pocket-opening` | round | `corner` | not run |
| `22797-chamfer-notched-top-loop-4-by-2` | chamfer | `corner` | not run |
| `22797-chamfer-notched-top-loop-equal-4` | chamfer | `corner` | not run |
| `2341-pattern-of-chamfered-bosses` | chamfer | `corner`, `chamfer-curved` | pass |
| `23648-cone-rim-notched-beside-its-seam-r0-1` | round | `corner` | not run |
| `23831-chamfer-chain-folds-onto-a-step-over-a-cove` | chamfer | `corner` | pass |
| `23831-round-fold-and-cove-chain-meet-where-the-cove-is-split` | round and chamfer | `corner`, `chamfer-curved` | pass |
| `23835-boss-round-touches-floor-round-at-its-rail-middle` | round | `corner` | not run |
| `23835-cylinder-boss-round-touches-floor-round` | round | `corner` | not run |
| `23835-two-boss-rounds-touch-at-a-seam` | round | `corner` | not run |
| `24060-chamfer-slot-rim-running-into-post-foot` | chamfer | `corner`, `chamfer-curved` | pass |
| `24691-chamfer-distance-angle-slot-rim-running-into-post-foot` | chamfer | `corner`, `chamfer-curved`, `chamfer-angle` | not run |
| `24691-chamfer-two-distances-slot-rim-running-into-post-foot` | chamfer | `corner`, `chamfer-curved` | not run |
| `2498-fillet-tiny-end-edges-rounded-rectangle` | round | `corner` | pass |
| `2672-chamfer-one-pick-large-plate` | chamfer | `corner`, `chamfer-curved` | pass |
| `2719-chamfer-as-wide-as-corner-round` | chamfer | `corner`, `chamfer-curved` | pass |
| `2752-fillet-rim-of-flat-cut-on-sphere` | round | `corner` | pass |
| `2797-chamfer-two-distances-circular-rim` | chamfer | `chamfer-curved` | pass |
| `2893-chamfer-distance-and-angle-past-the-wall-refused` | chamfer | `chamfer-curved`, `chamfer-angle`, `refused` | fail |
| `2893-chamfer-two-distances-across-the-whole-top-is-a-cone` | chamfer | `chamfer-curved` | not run |
| `2893-chamfer-two-distances-elliptical-rim` | chamfer | `corner`, `chamfer-curved`, `no-closed-form` | not run |
| `2893-chamfer-two-distances-past-the-bottom` | chamfer | `chamfer-curved` | pass |
| `2893-chamfer-two-distances-past-the-top-refused` | chamfer | `chamfer-curved`, `refused` | pass |
| `2903-edited-rim-chamfer` | chamfer | `corner`, `chamfer-curved` | not run |
| `2903-edited-rim-round` | round | `corner` | not run |
| `2903-original-rim-chamfer` | chamfer | `corner`, `chamfer-curved` | not run |
| `2903-original-rim-round` | round | `corner` | not run |
| `2907-chamfer-two-end-outlines-rounded-top` | chamfer | `corner`, `chamfer-curved` | pass |
| `318-fillet-plate-top-outline-as-tall-as-wall` | round | `corner` | pass |
| `334-fillet-top-outline-after-concave-rounds` | round | `corner` | pass |
| `3369-fillet-edge-ends-on-tangent-seam` | round | `tangent-end` | pass |
| `3655-chamfer-edge-order-box` | chamfer | `corner` | pass |
| `3753-circular-pattern-of-hole-and-its-rim-chamfer` | chamfer | `chamfer-curved` | pass |
| `4055-chamfer-bar-edge-over-joined-pin` | chamfer | `chamfer-curved` | pass |
| `4101-chamfer-tapered-plug-corners` | chamfer | `corner` | pass |
| `4174-fillet-cylinder-base-arc-ending-at-block-edge` | round | `corner` | pass |
| `4265-chamfers-meeting-on-a-face-as-tall-as-both` | chamfer | `chamfer-curved` | pass |
| `4365-fillet-top-outline-chain-ending-at-boss` | round | `corner`, `no-closed-form` | pass |
| `4369-fillet-boss-base-arc-running-out-at-outer-wall` | round | `corner`, `no-closed-form` | pass |
| `4702-chamfer-slot-wall-edge-on-outer-cylinder` | chamfer | `chamfer-curved` | pass |
| `477-fillet-cube-corner-rounds-as-wide-as-faces-reduce-fit` | round | `corner` | pass |
| `4782-fillet-bar-edge-wider-than-both-faces` | round | `event-radius` | fail |
| `4782-fillet-two-end-verticals-past-a-full-round-reduce-fit` | round | `event-radius` | pass |
| `4782-fillet-two-end-verticals-past-a-full-round` | round | `refused` | pass |
| `485-fillet-d-prism-top-outline-arc-and-flat` | round | `corner` | pass |
| `4859-chamfer-inside-corner-of-thin-wall-ring` | chamfer | `chamfer-curved` | pass |
| `4989-chamfer-top-edge-of-drafted-face` | chamfer | `chamfer-curved` | pass |
| `5157-chamfer-bottom-loop-of-box-with-rounded-corners` | chamfer | `corner`, `chamfer-curved` | pass |
| `5158-fillet-adjacent-plate-edges-as-thick-as-plate` | round | `corner` | pass |
| `5158-fillet-round-just-past-a-10mm-face` | round | `event-radius` | pass |
| `5181-two-distance-chamfer-runs-past-tapered-sides` | chamfer | `continuation` | pass |
| `5747-round-plate-top-and-cove-round-a-standing-cylinder` | round | `corner` | pass |
| `5835-chamfer-sloped-basin-1-mm-rim-0-5-4-edges` | chamfer | `corner` | pass |
| `5835-chamfer-sloped-basin-1-mm-rim-2-two-edges` | chamfer | `corner` | pass |
| `5835-chamfer-sloped-basin-4-mm-rim-2-2-edges` | chamfer | `corner` | pass |
| `7770-hole-rim-chamfer-meets-disc-rim-chamfer` | chamfer | `chamfer-curved` | pass |
| `814-chamfer-hex-hole-corners` | chamfer | `chamfer-curved` | pass |
| `851-chamfer-arc-and-top-front-2` | chamfer | `corner`, `chamfer-curved` | pass |
| `851-chamfer-arc-top-edge-9-5` | chamfer | `chamfer-curved` | pass |
| `851-chamfer-knife-edge-tip-2-box-less-cylinder` | chamfer | `chamfer-curved` | pass |
| `851-chamfer-knife-edge-tip-2-sketched` | chamfer | `chamfer-curved` | pass |
| `851-chamfer-knife-edge-tip-5` | chamfer | `chamfer-curved` | pass |
| `851-fillet-arc-and-upright` | round | `corner`, `no-closed-form` | pass |
| `851-fillet-arc-then-top-front` | round | `corner`, `no-closed-form` | pass |
| `851-fillet-knife-edge-tip-r2` | round | `tangent-end` | pass |
| `851-fillet-three-edges-at-knife-edge-arc-corner` | round | `corner` | pass |
| `851-fillet-top-front-and-arc` | round | `corner`, `no-closed-form` | pass |
| `851-fillet-top-front-and-front-left-upright` | round | `corner`, `no-closed-form` | pass |
| `851-fillet-top-front-and-upright` | round | `corner`, `no-closed-form` | pass |
| `851-fillet-top-front-then-front-left-upright` | round | `corner` | pass |
| `851-fillet-top-front-then-upright` | round | `corner`, `no-closed-form` | pass |
| `926-chamfer-top-edge-ending-on-boss-wall-above-it` | chamfer | `chamfer-curved` | pass |
| `chamfer-slot-back-wall-across-a-rounded-groove-0-2-fits` | round and chamfer | `corner`, `chamfer-curved` | pass |
| `chamfer-slot-back-wall-across-a-rounded-groove-0-4` | round and chamfer | `corner`, `chamfer-curved` | pass |
| `cov-chamfer-concave-edge-through-up-down-joined-squares` | chamfer | `corner` | pass |
| `cov-chamfer-outer-corner-edge-of-a-shelled-box-with-a-lip` | chamfer | `continuation` | pass |
| `cov-fillet-arc-edge-on-an-oblique-cut-of-a-bar` | round | `no-closed-form` | pass |
| `cov-fillet-exact-cone-cylinder-sharing-a-ball-r1` | round | `corner` | pass |
| `cov-fillet-exact-cylinders-touching-at-a-point-r1` | round | `corner` | pass |
| `cov-fillet-exact-oblique-plane-cone-rim-r1-5` | round | `corner` | pass |
| `cov-fillet-exact-oblique-plane-cylinder-rim-r2` | round | `corner` | pass |
| `cov-fillet-exact-sphere-plane-rim-r2` | round | `corner` | pass |
| `cov-fillet-pocket-floor-round-corners-r3-chain-r1` | round | `corner` | pass |
| `cov-fillet-section-chamfer-pipe-on-plate-2` | chamfer | `chamfer-curved` | pass |
| `cov-fillet-turn-mitre-boss-base-r1` | round | `corner` | pass |
| `cov-fillet-turn-mitre-pocket-floor-corners-r1` | round | `corner` | pass |
| `cov-fillet-turn-swept-boss-base-r1` | round | `corner` | pass |
| `cov-fillet-turn-swept-pocket-sharp-corner-refused-r1` | round | `corner`, `refused` | pass |
| `cov-junction-boss-tilt-00-root-round` | round | `no-closed-form` | pass |
| `cov-junction-boss-tilt-20-root-round` | round | `corner`, `refused` | fail |
| `cov-junction-tee-equal-round` | round | `corner`, `no-closed-form` | not run |
| `cov-junction-tee-oblique-round` | round | `no-closed-form` | pass |
| `cov-junction-tee-oblique-unequal-round` | round | `no-closed-form` | pass |
| `cov-junction-tee-offset-round` | round | `corner`, `no-closed-form` | pass |
| `cov-junction-tee-unequal-round` | round | `no-closed-form` | pass |
| `cov-junction-y-junction-120-round` | round | `corner`, `no-closed-form` | unsupported, known failing |
| `every-block-cylinder-crease-top-edge-after-arc-round-r1` | round | `corner`, `no-closed-form` | pass |
| `every-block-cylinder-tangent-block-top-edge-r2-no-tangent-chain` | round | `refused` | pass |
| `every-block-cylinder-tangent-concave-arc-r2-no-tangent-chain` | round | `corner` | pass |
| `every-block-cylinder-tangent-concave-arc-r2-partial-chain` | round | `tangent-end` | not run |
| `every-box-all-twelve-edges-r2` | round | `corner` | pass |
| `every-box-corner-three-edges-chamfer-2` | chamfer | `corner` | pass |
| `every-box-corner-three-edges-r3-tangent` | round | `corner` | pass |
| `every-chamfer-pocket-rim-4-9-fits` | chamfer | `corner` | pass |
| `every-chamfer-pocket-rim-5-5-past-the-floor` | chamfer | `corner`, `chamfer-curved` | pass |
| `every-chamfer-pocket-rim-5-full-depth` | chamfer | `corner`, `chamfer-curved` | pass |
| `every-chamfer-pocket-rim-two-distances-2-1` | chamfer | `corner` | pass |
| `every-fillet-after-fillet-front-r3-then-vertical-r2` | round | `corner` | pass |
| `every-fillet-after-fillet-front-then-vertical-r2` | round | `corner` | pass |
| `every-fillet-after-fillet-vertical-then-front-r2` | round | `corner` | pass |
| `every-hole-both-rims-chamfer-1` | chamfer | `chamfer-curved` | pass |
| `every-hole-top-rim-chamfer-10-full-depth` | chamfer | `chamfer-curved` | pass |
| `every-hole-top-rim-chamfer-9-9-fits` | chamfer | `chamfer-curved` | pass |
| `every-hole-top-rim-r12-past-plate-bottom` | round | `event-radius` | pass |
| `every-l-bracket-front-inner-outline-after-bend-round-r1` | round | `corner` | pass |
| `every-pocket-floor-and-rim-edges-r2` | round | `corner` | pass |
| `every-pocket-floor-edges-r2` | round | `corner` | pass |
| `every-pocket-rim-edges-r2` | round | `corner` | pass |
| `every-pocket-rim-edges-r5-as-deep-as-pocket` | round | `corner` | pass |
| `report-chamfer-inside-corner-ending-on-coves` | chamfer | `chamfer-curved` | pass |
| `report-chamfer-wider-than-a-round-the-edge-ends-on` | chamfer | `chamfer-curved` | pass |
| `report-drafted-peg-front-and-concave-rounds-together-r2` | round | `corner`, `no-closed-form` | pass |
| `report-drafted-peg-front-round-r2` | round | `no-closed-form` | pass |
| `report-fillet-bar-top-edge-running-tangent-into-cylinder` | round | `tangent-end` | pass |
| `report-fillet-concave-arc-and-front-top-edge-together-r5-solver-residues` | round | `corner`, `no-closed-form` | pass |
| `report-fillet-concave-arc-and-front-top-edge-together-r7-solver-residues` | round | `corner`, `no-closed-form` | pass |
| `report-fillet-concave-arc-and-front-top-edge-together-solver-residues` | round | `corner`, `no-closed-form` | pass |
| `report-fillet-concave-arc-bar-top-into-cylinder-solver-residues` | round | `tangent-end` | pass |
| `report-fillet-concave-arc-bar-top-into-cylinder` | round | `tangent-end` | pass |
| `report-fillet-corner-after-round-running-into-cylinder-solver-residues` | round | `corner` | pass |
| `report-fillet-corner-after-round-running-into-cylinder` | round | `corner` | pass |
| `report-fillet-edge-tangent-at-one-end-into-cylinder` | round | `corner` | pass |
| `report-peg-concave-chamfer-d2` | chamfer | `chamfer-curved` | pass |
| `report-peg-concave-round-r3-then-front-round-r1-5` | round | `corner`, `no-closed-form` | pass |
| `report-peg-concave-round-then-front-round-r2` | round | `corner`, `no-closed-form` | pass |
| `report-peg-front-and-concave-chamfers-together-d2` | chamfer | `corner`, `chamfer-curved`, `no-closed-form` | pass, known failing |
| `report-peg-front-and-concave-rounds-together-r2` | round | `corner`, `no-closed-form` | pass |
| `report-peg-front-and-concave-rounds-together-r5` | round | `corner`, `no-closed-form` | pass |
| `report-peg-front-chamfer-d1-then-concave-chamfer-d2` | chamfer | `chamfer-curved`, `no-closed-form` | pass |
| `report-peg-front-chamfer-d2` | chamfer | `chamfer-curved` | pass |
| `report-peg-front-round-r1-5-then-concave-round-r3` | round | `corner`, `no-closed-form` | pass |
| `report-peg-front-round-then-concave-round-r2` | round | `corner`, `no-closed-form` | pass |
| `report-peg-step-front-and-concave-rounds-together-r2` | round | `corner`, `no-closed-form` | pass |
| `report-peg-step-front-round-r2` | round | `tangent-end` | pass |
| `report-round-branch-tube-under-flange-ledge` | round | `corner` | pass |
| `report-round-inside-corner-ending-on-coves` | round | `cliff` | pass |
| `report-round-wider-than-a-round-the-edge-ends-on` | round | `cliff` | pass |
| `round-slot-back-wall-across-a-rounded-groove-r0-9` | round | `corner` | pass |
| `s3267-round-notched-top-loop-auto-turn` | round | `corner` | not run |

## 6.2 fillets on spline faces

### Proposed (2)

| Case | Operation | Catallax volume (mm³) | Bodies | SolidCraft |
| --- | --- | --- | --- | --- |
| `1213-round-end-circle-of-bent-tube` | round | 131367.935026 | 1 | pass |
| `24997-round-spline-rim-beside-a-boss-r0-69` | round | 46887.9196145 | 1 | not run |

### After derivation (17)

| Case | Operation | Reasons | SolidCraft |
| --- | --- | --- | --- |
| `12034-round-loft-square-to-circle-circular-rim` | round | `corner`, `no-closed-form` | not run |
| `1488-fillet-slab-end-after-nudged-loft-join` | round | `no-closed-form` | pass |
| `15858-chamfer-spline-loft-larger-end-rim` | chamfer | `chamfer-curved`, `no-closed-form` | pass |
| `15858-round-circle-loft-larger-end-rim` | round | `no-closed-form` | pass |
| `15858-round-loft-circle-to-ellipse-rim-normal-jump-7e-11` | round | `no-closed-form` | pass |
| `15858-round-loft-circle-to-ellipse-rim-normal-jump-7e-9` | round | `no-closed-form` | pass |
| `15858-round-spline-loft-equal-sections-rim` | round | `no-closed-form` | pass |
| `15858-round-spline-loft-larger-end-rim` | round | `no-closed-form` | pass |
| `19684-fillet-spline-rim-notched-at-its-seam-r0-12` | round | `corner` | not run |
| `19691-chamfer-notch-beside-a-spline-s-seam-0-4-by-0-2` | chamfer | `corner`, `chamfer-curved` | not run |
| `24997-round-spline-rim-beside-a-boss-r0-8` | round | `refused` | not run |
| `25210-chamfer-ceiling-rim-of-sealed-spline-cavity` | chamfer | `chamfer-curved` | not run |
| `3779-chamfer-all-spline-spans` | chamfer | `corner`, `chamfer-curved`, `no-closed-form` | pass |
| `3779-fillet-all-spline-spans` | round | `corner`, `no-closed-form` | pass |
| `4141-fillet-corner-after-wedge-cut-beside-bspline` | round | `no-closed-form` | pass |
| `4143-fillet-notch-rim-on-bspline-ramp` | round | `no-closed-form` | pass |
| `4332-two-distance-chamfer-of-spline-rim` | chamfer | `corner`, `chamfer-curved`, `no-closed-form` | pass |

## 6.3 shell, offset and thicken

### Proposed (14)

| Case | Operation | Catallax volume (mm³) | Bodies | SolidCraft |
| --- | --- | --- | --- | --- |
| `11774-shell-cone-apex-open-base` | shell | 3480.1408323900278 | 1 | pass |
| `1525-shell-box-with-rounds-chamfer-and-fillet` | shell | 13701.734185296977 | 1 | pass |
| `16878-shell-rounded-box-at-1e-4-scale` | shell | 7.628383954574768e-09 | 1 | pass |
| `1972-shell-one-half-sphere-leaves-the-other` | shell | 3116.4599123610747 | 2 | pass |
| `21299-shell-tapered-box-with-rounded-corners-and-loop` | shell | 8884.295533 | 1 | pass |
| `23077-thicken-sphere-patch-across-its-seam-r50` | thicken | 0.6652228956344831 | 1 | not run |
| `23077-thicken-sphere-patch-across-its-seam` | thicken | 0.6651602123422823 | 1 | not run |
| `2531-shell-point-pick-after-parameter-edit` | shell | 22112 | 1 | pass |
| `3506-split-body-then-shell-both-halves` | shell | 9024 | 2 | pass |
| `4009-closed-shell-internal-void` | shell | 8437.5 | 1 | pass |
| `4010-shell-open-at-through-hole-wall` | shell | 8044.8009183012755 | 1 | pass |
| `5326-thicken-l-sheet-into-its-inside-corner` | thicken | 1920.0 | 1 | pass |
| `566-shell-swept-bar-with-bend` | shell | 1299.4866776461627 | 1 | pass |
| `report-shell-drafted-box-r36-corners-r10-loop-1mm` | shell | 39362.0305 | 1 | pass |

### After derivation (35)

| Case | Operation | Reasons | SolidCraft |
| --- | --- | --- | --- |
| `13704-shell-capsule-open-at-its-dome` | shell | `open-rim` | pass |
| `1494-shell-box-with-cylinder-on-edge-line` | shell | `concave-kept` | pass |
| `15513-thicken-three-span-loft-sheet-in-250` | thicken | `sharp-sheet` | not run |
| `15513-thicken-three-span-loft-sheet-out-250` | thicken | `sharp-sheet` | not run |
| `15513-thicken-two-span-loft-sheet-bent-seam-250` | thicken | `sharp-sheet` | not run |
| `16806-shell-loft-rectangle-to-circle-joined-cylinder-open-both-ends` | shell | `concave-kept` | pass |
| `18284-closed-shell-overlapping-bosses-wall-2` | shell | `concave-kept` | pass |
| `18284-closed-shell-overlapping-bosses-wall-4p9` | shell | `concave-kept` | pass |
| `18284-closed-shell-two-overlapping-bosses` | shell | `concave-kept` | fail, known failing |
| `19692-shell-closed-cut-sphere-hole-by-rim` | shell | `concave-kept` | not run |
| `22783-shell-closed-oblong-pad-at-half-its-width` | shell | `concave-kept` | pass |
| `22783-shell-closed-square-pad-at-half-its-width` | shell | `concave-kept` | pass |
| `22784-shell-closed-square-pad-turned-45-off-centre` | shell | `concave-kept` | pass |
| `22784-shell-closed-square-pad-turned-a-quarter-turn` | shell | `concave-kept` | pass |
| `22791-shell-pad-corner-on-its-faces-edge` | shell | `concave-kept` | not run |
| `24852-shell-round-ended-plate-open-past-its-arc` | shell | `open-rim` | not run |
| `25115-shell-half-torus-notched-at-its-seam` | shell | `concave-kept` | not run |
| `25721-shell-d-plate-with-box-at-its-arc-tangent-side` | shell | `concave-kept` | fail, known failing |
| `25733-shell-pocket-rim-round-crossed-by-a-patterned-pocket` | shell | `concave-kept` | fail, known failing |
| `25734-shell-d-plate-with-a-round-along-its-arc-bottom-edge` | shell | `open-rim` | fail, known failing |
| `3103-shell-tapered-cylinder` | shell | `open-rim` | pass |
| `316-shell-open-beside-a-bottom-round-r2-4-larger-than-the-wall-steps` | shell | `open-rim` | pass |
| `316-shell-open-beside-a-bottom-round-r2-as-large-as-the-wall-steps` | shell | `open-rim` | pass |
| `316-shell-open-beside-a-bottom-round-smaller-than-the-wall` | shell | `open-rim` | pass |
| `3669-shell-lofted-square-frustum` | shell | `open-rim` | pass |
| `4377-shell-cone-frustum-open-both-ends` | shell | `open-rim` | pass |
| `4567-shell-spline-revolved-vase` | shell | `spline-wall` | pass |
| `4711-shell-block-with-hole-clipped-by-notch` | shell | `concave-kept` | pass |
| `545-shell-ring-cut-frame-open-at-an-outer-wall` | shell | `concave-kept` | pass |
| `616-shell-open-a-rib-side-face-of-a-lid` | shell | `concave-kept` | pass |
| `cov-shell-again-open-at-an-inner-wall-of-a-shelled-box` | shell | `concave-kept` | pass |
| `cov-shell-plate-with-a-hole-through-its-arc-side` | shell | `concave-kept` | pass |
| `cov-shell-pocket-whose-floor-falls-to-a-drain` | shell | `concave-kept` | pass |
| `cov-shell-trough-whose-floor-falls-to-a-drain` | shell | `concave-kept` | pass |
| `cov-shell-up-down-joined-squares-open-at-a-side-wall` | shell | `concave-kept` | pass |

## 6.9 extent

### Proposed (54)

| Test | Catallax outcome | Differs from SolidCraft | Note |
| --- | --- | --- | --- |
| `extrude_to_a_planar_face_boundary_ends_at_its_plane` | refusal | `trimmed-limit` |  |
| `extrude_to_a_cylinder_follows_it` | solid | none |  |
| `extrude_to_a_sphere_follows_it` | solid | none |  |
| `extrude_to_a_cylinder_beside_another_body` | solid | none |  |
| `cut_to_the_far_side_of_a_curved_wall` | solid | none |  |
| `a_cut_to_a_tube_s_outside_behind_its_bore_ends_on_the_outside` | solid | none | the plain To; the Extend to Face variant is SolidDraft behaviour |
| `a_cut_to_a_ball_s_outside_behind_its_bore_ends_on_the_outside` | solid | none |  |
| `a_cut_to_a_frustum_s_outside_behind_its_bore_ends_on_the_outside` | solid | none |  |
| `a_cut_to_a_face_its_profile_never_meets_is_refused` | refusal | none |  |
| `cut_to_a_curved_face_from_inside_the_material_takes_the_material_between` | solid | none |  |
| `join_up_to_a_curved_face_adds_the_material_between` | solid | none |  |
| `join_up_to_a_cone_that_narrows_or_widens_adds_the_material_between` | solid | none |  |
| `cut_to_a_curved_face_the_profile_partly_misses_is_refused` | refusal | none |  |
| `a_new_body_to_a_round_from_the_far_side_is_one_body` | refusal | `trimmed-limit` |  |
| `join_to_a_round_the_profile_overhangs_ends_at_its_extended_surface` | refusal | `trimmed-limit` |  |
| `extrude_to_a_round_along_a_curved_edge_ends_on_it_shelled_or_not` | solid | none |  |
| `join_up_to_a_cylinder_from_a_face_it_cuts_adds_the_sliver_between` | solid | none |  |
| `extrude_with_a_taper_of_zero_on_a_profile_with_a_hole_is_straight` | solid | none |  |
| `far_end_through_all_cut_of_a_box` | solid | none |  |
| `two_sided_extrude_to_a_curved_face_builds_side_two` | solid | none |  |
| `two_sided_extrude_to_a_cone_the_profile_partly_misses_is_refused` | refusal | none |  |
| `two_sided_new_body_extrude_to_a_curved_face_is_one_body` | solid | none |  |
| `two_sided_extrude_to_a_curved_face_with_a_second_distance_too_thin_is_refused_by_name` | solid | `thin-side` |  |
| `extend_the_to_face_ends_a_profile_wider_than_a_cylinder_on_its_surface` | refusal | `trimmed-limit` |  |
| `extend_the_to_face_ends_a_profile_over_a_bore_on_the_surface` | refusal | `trimmed-limit` |  |
| `extend_the_to_face_with_a_second_side_adds_side_two` | refusal | `trimmed-limit` |  |
| `extend_the_to_face_ends_a_profile_past_a_cones_end_on_its_surface` | refusal | `trimmed-limit` |  |
| `extend_the_to_face_refuses_where_the_surface_never_meets_the_profile` | refusal | none |  |
| `extend_the_to_face_refuses_a_profile_wider_than_the_cylinder_across_it` | refusal | none |  |
| `extend_the_to_face_ends_a_profile_past_a_half_torus_on_the_whole_torus` | refusal | `trimmed-limit` |  |
| `extend_the_to_face_on_a_plane_face_is_what_the_plane_gave` | refusal | `trimmed-limit` |  |
| `extend_the_to_face_on_a_slanted_plane_ends_the_whole_profile_on_it` | refusal | `trimmed-limit` |  |
| `a_cut_to_a_cylinder_on_both_sides_of_the_profile_ends_on_the_side_picked` | solid | none |  |
| `a_pattern_of_a_cut_that_splits_its_to_face_ends_each_copy_on_it` | solid | none |  |
| `extend_to_face_on_the_edge_of_a_wall_along_the_extrusion_takes_the_face_that_ends_the_cut` | solid | none |  |
| `extend_to_face_on_a_rods_end_edge_ends_on_the_end_face` | solid | none |  |
| `extend_to_face_on_a_thin_grooves_floor_edge_ends_on_the_floor` | solid | none | the pick on the floor edge; the pick on the wall above is SolidDraft behaviour |
| `extend_to_face_on_a_ridge_edge_is_not_taken_for_either_slope` | solid | none | the slope; the pick on the ridge keeps its own level, which is SolidDraft behaviour |
| `to_on_the_edge_of_a_wall_along_the_extrusion_ends_on_the_face_that_ends_the_cut` | solid | none |  |
| `a_plain_to_on_an_edge_whose_face_the_profile_never_reaches_is_refused` | refusal | none |  |
| `a_full_width_sector_cut_to_the_exit_cone_removes_the_wall` | solid | none |  |
| `a_full_width_sector_cut_patterned_from_a_pick_inside_it_removes_four_walls` | solid | none |  |
| `an_inset_sector_cut_to_the_exit_cone_removes_the_wall` | solid | none |  |
| `an_inset_sector_cut_patterned_removes_four_walls` | solid | none |  |
| `a_full_width_wedge_cut_to_the_exit_cone_removes_the_wall` | solid | none |  |
| `a_full_width_wedge_cut_patterned_removes_four_walls` | solid | none |  |
| `a_wedge_short_of_the_inner_rim_cut_removes_the_wall` | solid | none |  |
| `a_wedge_short_of_the_inner_rim_cut_patterned_removes_four_walls` | solid | none |  |
| `a_wedge_short_of_the_outer_rim_cut_removes_the_wall` | solid | none |  |
| `a_wedge_short_of_the_outer_rim_cut_patterned_removes_four_walls` | solid | none |  |
| `a_full_width_sector_cut_patterned_from_a_pick_at_300_degrees_removes_four_walls` | solid | none |  |
| `a_full_width_sector_cut_patterned_from_a_pick_at_315_degrees_removes_four_walls` | solid | none |  |
| `a_full_width_sector_cut_patterned_from_a_pick_at_0_degrees_removes_four_walls` | solid | none |  |
| `a_pattern_builds_for_a_to_pick_anywhere_on_the_split_face` | solid | none |  |

### After derivation (1)

| Case | Operation | Reasons | SolidCraft |
| --- | --- | --- | --- |
| `cut_to_a_round_from_the_far_side_ends_at_the_round` | extent | `trimmed-limit`, `limit-offset` | the profile over z 1 to 4 with no offset ends on the round as in SolidCraft; the profile reaching 1 below the plate misses the trimmed round |

## Fillet and chamfer cases not proposed (39)

| Case | Operation | Goes to |
| --- | --- | --- |
| `1668-fillet-outer-top-edge-of-thin-wall-r7-past-inside-corner` | round | `no-trace` |
| `2708-fillet-curvature-continuous-angled-ends` | round | `6.13-curvature` |
| `2852-fillet-outer-round-r30-past-inner-round-refused` | round | `no-trace` |
| `3435-fillet-larger-than-top-ring` | round | `no-trace` |
| `477-fillet-cube-corner-rounds-as-wide-as-faces-refused` | round | `no-trace` |
| `783-fillet-pick-far-from-any-edge-refused` | round | `no-trace` |
| `862-fillet-curvature-continuous-box-edge` | round | `6.13-curvature` |
| `896-fillet-smooth-seam-refused` | round | `no-trace` |
| `9-fillet-corner-curvature-with-reduce-fit` | round | `no-trace` |
| `9-fillet-corner-curvature-with-taper-fit` | round | `no-trace` |
| `9-fillet-corner-r5-curvature-default-setback` | round | `no-trace` |
| `9-fillet-corner-setback-1-5-not-past-r2-curvature` | round | `no-trace` |
| `9-fillet-corner-setback-1-5-not-past-r2-rolling` | round | `no-trace` |
| `9-fillet-corner-setback-2-not-past-r2-curvature` | round | `no-trace` |
| `9-fillet-corner-setback-2-not-past-r2-rolling` | round | `no-trace` |
| `cov-fillet-g2-corner-beside-a-cylinder` | round | `6.13-curvature` |
| `cov-fillet-g2-five-edge-apex-corner` | round | `no-trace` |
| `cov-fillet-g2-four-edge-apex-corner` | round | `no-trace` |
| `cov-fillet-g2-mixed-corner` | round | `6.13-curvature` |
| `cov-fillet-g2-oblique-three-edge-corner` | round | `6.13-curvature` |
| `cov-fillet-g2-pocket-corner` | round | `no-trace` |
| `cov-fillet-section-curvature-boss-root-r2` | round | `6.13-curvature` |
| `cov-fillet-section-curvature-box-edge-r3` | round | `6.13-curvature` |
| `cov-fillet-section-curvature-pipe-on-plate-r2` | round | `6.13-curvature` |
| `cov-fillet-variable-box-edge-1-to-5-on-its-cone` | round | `6.13-variable` |
| `every-block-cylinder-crease-block-top-edge-r2-curvature` | round | `6.13-curvature` |
| `every-box-corner-three-edges-r3-curvature-setback-3-5` | round | `no-trace` |
| `every-box-corner-three-edges-r3-curvature-setback-3-refused` | round | `no-trace` |
| `every-fillet-after-fillet-curvature-front-then-side-r3-partial-chain` | round | `6.13-curvature` |
| `every-fillet-after-fillet-curvature-front-then-side-r3` | round | `6.13-curvature` |
| `every-hole-top-rim-r1-curvature` | round | `6.13-curvature` |
| `every-l-bracket-inside-bend-r3-curvature` | round | `6.13-curvature` |
| `every-l-bracket-inside-bend-r36-refused` | round | `no-trace` |
| `report-fillet-curvature-three-edges-at-bar-corner-solver-residues-outside-setback` | round | `no-trace` |
| `report-fillet-curvature-three-edges-at-bar-corner-solver-residues` | round | `no-trace` |
| `report-fillet-curvature-three-edges-at-bar-corner` | round | `no-trace` |
| `report-fillet-g2-corner-of-bar-running-into-cylinder-outside-setback` | round | `no-trace` |
| `report-fillet-g2-corner-of-bar-running-into-cylinder` | round | `no-trace` |
| `report-peg-front-curvature-round-r2` | round | `6.13-curvature` |

## Shell, offset and thicken cases not proposed (23)

| Case | Operation | Goes to |
| --- | --- | --- |
| `12-offset-one-split-face-piece` | offset face | `6.7` |
| `14412-offset-face-adjacent-walls-out` | offset face | `6.7` |
| `14412-offset-face-cone-cap-grows` | offset face | `6.7` |
| `18301-offset-face-cone-top-past-a-hole-at-its-rim` | offset face | `6.7` |
| `24992-offset-face-past-two-pins-overlapping-by-a-hair` | offset face | `6.7` |
| `26099-offset-face-wall-in-just-past-a-notch` | offset face | `6.7` |
| `26099-offset-face-wall-in-past-a-notch` | offset face | `6.7` |
| `26124-offset-face-boss-back-past-a-coplanar-corner` | offset face | `6.7` |
| `26124-offset-face-plate-back-past-a-coplanar-corner` | offset face | `6.7` |
| `26328-offset-face-boss-front-off-a-notch-corner` | offset face | `6.7` |
| `26328-offset-face-boss-side-off-a-notch-corner` | offset face | `6.7` |
| `2939-offset-face-sphere` | offset face | `6.7` |
| `3283-offset-face-cylinder-wall` | offset face | `6.7` |
| `3468-offset-face-boss-wall-next-to-fillet` | offset face | `6.7` |
| `391-deboss-text-on-flange-of-filleted-shelled-body` | other | `no-shell` |
| `4492-offset-top-face-of-block-with-rounded-top-edges` | offset face | `6.7` |
| `5182-delete-chamfered-hole-of-block` | other | `6.7` |
| `5368-delete-rounds-of-block-top-edges` | other | `6.7` |
| `745-offset-face-on-body-with-distant-freeform-boss` | offset face | `6.7` |
| `745-offset-face-then-cut-boss-away` | other | `6.7` |
| `cov-replace-face-step-onto-the-higher-face` | offset face | `6.7` |
| `cov-replace-face-top-onto-a-plane` | offset face | `6.7` |
| `transform-face-tilt` | move face | `6.7` |

## Extent tests not proposed (45)

| Case | Operation | Goes to |
| --- | --- | --- |
| `extrude_to_a_planar_face_boundary_follows_it_after_reload` | extent | `SolidDraft` |
| `shell_outside_and_both_on_a_cylinder` | extent | `6.3` |
| `revolve_to_a_cylinder_follows_it` | extent | `revolve-to` |
| `a_to_offset_on_a_curved_face_ends_that_far_past_it` | extent | `limit-offset` |
| `a_to_offset_2_past_the_inside_face_of_a_tube_cuts_through_its_wall` | extent | `limit-offset` |
| `a_profile_the_offset_surface_misses_is_refused` | extent | `limit-offset` |
| `a_join_to_a_curved_face_with_an_offset_stops_that_far_short` | extent | `limit-offset` |
| `a_new_body_to_a_curved_face_with_an_offset_stops_that_far_short` | extent | `limit-offset` |
| `a_to_offset_back_across_the_start_from_a_curved_face_ends_at_its_level` | extent | `limit-offset` |
| `through_all_cut_with_a_start_offset_goes_all_the_way` | extent | `SolidDraft` |
| `extrude_from_a_plane_to_a_plane_near_a_face_runs_between_the_planes` | extent | `SolidDraft` |
| `extrude_to_a_vertex_on_a_hole_in_a_wall_ends_at_its_height` | extent | `SolidDraft` |
| `a_to_vertex_saved_with_the_walls_name_still_ends_at_its_height` | extent | `SolidDraft` |
| `the_faces_of_an_extrude_with_a_taper_of_zero_and_a_start_offset_take_a_sketch` | extent | `SolidDraft` |
| `far_end_through_all_join_of_a_box` | extent | `SolidDraft` |
| `far_end_through_all_join_beside_a_taller_body` | extent | `SolidDraft` |
| `far_end_through_all_join_with_a_body_behind` | extent | `SolidDraft` |
| `far_end_through_all_join_of_the_reported_revolve` | extent | `SolidDraft` |
| `far_end_through_all_join_keeps_the_old_reach_for_an_old_design` | extent | `SolidDraft` |
| `far_end_through_all_join_outward_from_the_far_face_builds` | extent | `SolidDraft` |
| `two_sided_extrude_to_a_cone_survives_undo_redo_and_reload` | extent | `SolidDraft` |
| `extrude_from_a_face_a_letters_island_splits_starts_on_the_piece_under_its_point` | extent | `SolidDraft` |
| `extrude_from_a_split_face_whose_new_letter_covers_its_point_starts_at_the_same_level` | extent | `SolidDraft` |
| `extrude_to_a_numbered_piece_of_a_face_made_whole_again_ends_at_its_level` | extent | `SolidDraft` |
| `extrude_to_a_construction_plane_follows_it` | extent | `SolidDraft` |
| `extrude_to_a_construction_point_follows_it` | extent | `SolidDraft` |
| `extrude_from_a_construction_plane_to_another_runs_between_them` | extent | `SolidDraft` |
| `extrude_to_a_slanted_construction_plane_cuts_the_end_along_it` | extent | `SolidDraft` |
| `extrude_to_a_plane_along_the_extrusion_is_refused` | extent | `SolidDraft` |
| `extrude_from_a_slanted_construction_plane_starts_on_it` | extent | `SolidDraft` |
| `extrude_to_a_renamed_construction_plane_still_follows_it` | extent | `SolidDraft` |
| `an_automatic_extrude_down_to_a_construction_plane_inside_a_block_cuts` | extent | `SolidDraft` |
| `an_edit_that_sends_the_stored_to_point_keeps_the_plane` | extent | `SolidDraft` |
| `an_edit_that_sets_another_to_point_or_clears_the_plane_ends_at_the_point` | extent | `SolidDraft` |
| `two_sides_to_a_slanted_construction_plane_are_refused` | extent | `SolidDraft` |
| `extend_the_to_face_survives_undo_redo_and_reload` | extent | `SolidDraft` |
| `a_design_without_extend_the_to_face_saves_no_key` | extent | `SolidDraft` |
| `extend_the_to_face_must_be_a_boolean` | extent | `SolidDraft` |
| `an_edge_pick_reaches_the_bodys_own_tolerance_and_no_farther` | extent | `SolidDraft` |
| `to_on_a_wall_near_its_edge_ends_at_the_pick` | extent | `SolidDraft` |
| `a_picked_face_moved_by_any_amount_is_followed` | extent | `SolidDraft` |
| `a_design_saved_before_exact_picks_marks_its_to2_extrude_too` | extent | `SolidDraft` |
| `a_redefine_with_the_same_parameters_keeps_an_old_designs_pick` | extent | `SolidDraft` |
| `extend_to_face_on_an_edge_keeps_the_snapped_face_in_an_old_design` | extent | `SolidDraft` |
| `a_pattern_count_can_be_edited_after_the_design_is_reopened` | extent | `SolidDraft` |
