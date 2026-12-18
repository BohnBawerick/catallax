# Curved housing: the round along the cut

ROADMAP 6.2 counts the phase-2 [curved housing](../../tools/checkpoint/phase2/curved-housing.json) among its three target edit chains. [The cut](edit-chain-curved-housing-cut.md) leaves one closed edge where the arch's Bezier floor meets the loft's side. The chain's last step, `rounded`, rolls a ball of radius 2 along that edge. This page records the round and the work that brings the chain inside the 100M allowance.

## What main does

Main stops after the cut with `fillet.unsupported-topology`: no construction rounds a closed pair curve between a rational atlas and a Bezier extrusion.

## The round

The loft's side is an atlas that closes round the loft's axis; the arch's floor is a Bezier extrusion. The round is a numerical rolling-ball strip, walked once round the closed edge.

- The walk starts away from the loft's seam, where a point has two parameters, then moves to the station whose loft contact lies on the seam. The strip's seam then ends at the rail's vertex there.
- Contacts on a closed atlas wrap by whole periods. The closed strip's last contact is set to the first a whole number of periods on, and the fit's rail check measures what that moves.
- A Bezier extrusion is a fillet support through its carrier's one-chart atlas.
- The numerical embedding takes closed spline rings. A ring's vertex is the first control of its clamped spline, on the band's seam. The ring on the loft is fitted on the loft from the traced pieces, broken at each piece joint, with cosine-spaced stations and quintic spans, and the loft's seam is inserted as a parameter line.
- Numerical curved STEP writes a Bezier extrusion as its carrier patch.

The rounded body has four faces (the loft's side, its bottom cap, the arch's floor and the round) and five edges.

## A loft that closes on its first weight

A loft through closed circular sections chained each quarter's Mobius weight scale, (1, k, k) with k = 1/2, so a full turn ended at weight 1/16 of its start. Catallax reads that surface as written. OpenCASCADE makes a closed direction periodic and keeps the first pole's weight, which dents the last quarter: with the old weights, the written round's rail lay up to 2.3 mm off OpenCASCADE's loft and carried a 1.63 mm edge tolerance. Each span now takes the normal form, (1, k, k) or (1, 1, 1/k), that keeps the running scale nearest one, so a whole turn ends at its first weight. The surface is the same point set; its rational weights and parametrization change. `loft/math/tests.rs` checks that a closed circle loop ends at its first weight and that every quarter's points lie on the station circles within 1e-12 mm.

## Display meshes of closed lofts

The new parametrization meshes differently. In the `catallax-app` `rational_lofts` display captures, 17 mesh digests change (listed in `tools/display-diff/exceptions.jsonl`) and the mesher's work moves, as the sum of its counters:

| Capture | Main | This change | Change |
|---|---:|---:|---:|
| elliptic loft, first body | 3,507,514 | 4,024,223 | +14.7% |
| elliptic loft, second body | 2,529,283 | 3,878,424 | +53.3% |
| elliptic loft, third body | 11,825,150 | 14,120,671 | +19.4% |
| natural three-circle loft | 8,368,316 | 9,273,905 | +10.8% |
| unequally spaced circles | 5,724,272 | 6,948,867 | +21.4% |
| two circles of different radii | 2,175,571 | 2,234,455 | +2.7% |
| proved circle loft, rendered | 9,609,405 | 9,593,347 | -0.2% |

Each figure holds for both of the capture's carriers, the rational patch and the atlas.

## Work

Four changes keep exact answers and cut charged work:

- The parameter-loop check of a numerical body tested every segment pair. A sweep in u tests only pairs whose u ranges overlap. The rails of the round have about 2,500 segments per face.
- The fillet guide's fit evaluated the same trace points again at each density and in its quintic attempt. Each point is now evaluated once.
- A point inside the loft near its side was classified by a ray along a cap's normal, which met the side's 80 charts for exact hits. When control nets do not prove that ray clear of the curved faces, a ray aimed at a plane face's origin that they do prove clear is counted first. The net test now covers every chart of an atlas and a Bezier extrusion's span.
- Finding a box's parameters on an atlas skips charts whose control boxes miss the box.

Work of the chain with middle radius 14, by stage, on the round's branch before and after these four changes:

| Stage | Before | After |
|---|---:|---:|
| loft, tool and cut | 41,975,574 | 26,678,729 |
| guide | 6,907,224 | 3,118,469 |
| off-seam start, supports and seam station | 830,858 | 820,890 |
| walk (320 stations) | 29,648,123 | 29,649,109 |
| fit, with the strip's atlas | 27,022,163 | 27,061,450 |
| embedding, admission and publication | 21,154,155 | 5,404,779 |
| total | 127,538,097 | 92,733,426 |

With middle radius 15 the chain takes 98,270,867 (132,236,521 before), and the cut 30,813,462 of it.

## Measurements

Release builds on a shared build host, run-ahead threads on, four build jobs.

| Chain | Build work | Build time | STEP work | STEP time | STEP bytes |
|---|---:|---:|---:|---:|---:|
| middle radius 14 | 92,733,426 | 14.5 s | 30,789,545 | 4.0 s | 504,314 |
| middle radius 15 (the edit) | 98,270,867 | 15.4 s | 30,947,405 | 4.0 s | 509,029 |

Both phases stay within the 100M allowance and the 120 s limit.

After merging main with #903 (the lofted duct), whose containment and atlas queries the cut also uses, the build takes 88,989,880 work in 14.0 s at radius 14 and 94,776,497 in 15.1 s at radius 15. STEP work and bytes do not change: both files have the same SHA-256 as those OpenCASCADE checked below. The stage table above is from before that merge.

## Witness

- `crates/catallax-features/tests/edit_chain_curved_housing.rs` builds the round for both radii within 100M and writes checked STEP within 100M. At 96 points of the round, a ball of radius 2 centred along the round's own normal touches the loft and the arch within 1e-6 mm, each distance found by a Gauss-Newton inverse of that surface that shares nothing with the walk.
- OpenCASCADE 8.0.1 (cadquery-ocp) reads both STEP files without healing as valid solids of four faces, every face valid. Ball centres taken off the round's STEP surface at distance 2 lie 2 mm from both supports within 1.33e-8 mm. The shared rail edge carries a tolerance of 1.54e-7 mm and lies on the loft and the round. Sections of the written loft are round at every sampled angle.
- OpenCASCADE's own build of the same recipe has another volume: its rounded body at radius 15 holds 14,488 mm3 against 14,077 for this one. ThruSections through the same circles makes a different surface, of radius 10.99 against 11.22 at z = 2.5, so the comparison is of each file as OpenCASCADE reads it, not of the two constructions.

## Existing answers

- The 822 census controls, the P1 baseline's checked exports, ran paired against the engine change's head (`9c51f94`, main with #931) at the default 20M allowance and uncapped, 600 s per file, one kernel thread. Uncapped, every opening and export record is identical; opening work falls 0.014% (632 files lower, none higher) and export work is the same. At 20M, opening work falls 2.9% (598 files lower) and three records change at the allowance's edge. 00008794 now opens within 20M as a repaired solid of 186 faces and exports, where it ran out before. 00000891 and 00003535 run out of the allowance on both revisions and report it at a different point. 00006206 also runs out on both, 14 units later.
- The rounded STEP probe that CI pairs (`crates/catallax-cli/examples/rounded_step.rs`) writes the same bytes for 193,870 work on both revisions.
- The workspace test suites pass. Work pins that move, every one lower, with the same answers:
  - `crates/catallax-topology/src/numerical/analytic/tests.rs`: twelve arc fixtures admit with what the polygon check now charges, 2% to 12% less (for example the short arc, 16,828 to 14,796).
  - `crates/catallax-cli/tests/numerical_step.rs`: the attached-file answer of `numerical_hole_fallback_reuses_the_prefix`, 23,070 to 23,058.
  - `crates/catallax-features/tests/g2_fillets.rs`: the stepped band ring, 21,588,750 to 14,373,633, and its refused rotation, 22,307,889 to 22,149,218.
- The STEP files that OpenCASCADE read above are the head's own: SHA-256 `884ed8a4...` (radius 14) and `f7169688...` (radius 15).
