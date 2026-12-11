# Numerical circular hole nesting

[Regression](../../crates/catallax-topology/src/numerical/analytic/tests.rs#L108): a small circular hole is strictly inside a hole bounded by two semicircles, but its witness is outside the inscribed chord polygon. Main returned `Ok(())`. With arc winding, both hole orders refuse with `numerical.invalid-trim`. Replacing the right semicircle by its diameter leaves a disjoint D-shaped hole, which still admits in both orders.

## Census controls

Use the [Phase 6 observer and pinned STEP sources](../research/step-census-phase-6/README.md#rerun-procedure). Run the six spline, offset or sweep cases among the Phase 6 passes and 34 passes at even steps through the rest. Compare the complete observer JSON, including body tiers, proofs, work counters, and STEP export hashes. Separate release targets prevent one revision from reusing the other's local crate artifacts.

| Work allowance | Identical observer responses |
| --- | ---: |
| Default (20 million) | 40 / 40 |
| Uncapped (`u64::MAX`) | 40 / 40 |

Public model IDs:

```text
00000005 00000331 00000704 00000929 00001314 00001413 00001624 00001771
00001975 00002240 00002588 00002916 00003187 00003643 00004002 00004283
00004519 00004724 00004982 00005289 00005387 00005643 00005665 00005857
00006027 00006273 00006681 00006877 00007136 00007326 00007353 00007551
00007839 00008275 00008645 00008951 00009321 00009747 00009779 00009988
```
