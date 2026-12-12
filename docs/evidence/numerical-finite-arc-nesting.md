# Nesting between boundaries of lines and finite arcs

A half-disk in the bay of a concave half-annulus is not a hole of that face. Both boundaries have lines and finite arcs, and the entire half-disk lies between the inner arc and one of its eight sampled chords. The fixture `a_half_disk_in_the_bay_of_a_concave_arc_is_not_a_hole_of_the_face` supplies the complete vertex, edge and face tables to public `admit_recorded`, with a recorded tolerance of 0.000001 mm. Main returned a surface body at 11,830 charged units. At the same allowance the corrected call returns `numerical.invalid-trim`: the hole is not inside the outer loop.

## What decides nesting

The [polygon tests](../../crates/catallax-topology/src/numerical.rs) still run first, including their crossing and orientation checks. The [finite-arc check](../../crates/catallax-topology/src/numerical/analytic/nesting.rs) then tests the same first declared point against the other boundary. It checks both directions for two holes. A line keeps the polygon test's eight chords and crossing rule. Only a proven contradiction adds a `numerical.invalid-trim` refusal. This is a nesting test, not a continuous intersection test for two arbitrary trims. [Complete-rim clearance and winding](numerical-circular-hole-nesting.md) are unchanged.

A projected circle has equation `C + X cos(t) + Y sin(t)` in the face chart. A tilted circle therefore keeps both ellipse axes. For a witness `P`, write `v = P − C` and `det = cross(X,Y)`. Comparing `cross(v,Y)² + cross(X,v)²` with `det²` decides whether the witness lies inside the ellipse without dividing by a nearly zero determinant.

Outside the ellipse, the arc and the chord between its own ends contribute the same winding. Inside, a counterclockwise arc adds the circular segment to the right of that chord; a clockwise arc adds the segment on its left. This also holds for spans greater than half a turn. Where the ends straddle the ray's line, changing the side of the chord flips both tests, leaving the arc's contribution unchanged. The short segments joining the declared ends to the arc's own ends are included. An endpoint enclosure may be replaced by its midpoint only when its possible motion cannot change the resulting winding. The test does not reject a carrier merely for leaning.

A declared UV end can differ from its geometric end by two admitted gaps. A contradiction at the declared witness adds a refusal only if the boundary also misses the disk of those possible displacements. Lines keep their sampled chords; the finite-arc distance check uses the true ellipse, not an enclosing disk. If the ellipse reaches the witness's bounding square, a quartic tests the trimmed squared distance against the disk radius. Its Bernstein coefficients must prove strict separation. In the displaced-end fixture the declared near end is at radius 0.9999 and the actual end is at 1.0001. The declared point is in the bay, but the disjoint half-disk must still build.

That control uses `admit_recorded` at 0.0005 mm. Recorded admission trusts the file's tolerances and does not remeasure T5 pair distances. Measured admission refused this fixture under T5; the recorded result is not evidence that it passes measured admission. No T5 rule changed.

At a split arc, two joins to the same declared end cancel when they return to the same geometric endpoint. Coincident enclosure midpoints alone do not establish that identity. At declared radius 0.9998 the split unit semicircle puts the point in the bay even though the two joins pass through it. That point winding does not establish clearance of its entire displacement disk.

## Precision floor

The guarantee stops where comparisons tie at the 128-bit precision of clearance. An unresolved winding keeps main's polygon verdict, not a new refusal. `main_admission_of_a_strict_gap_that_ties_at_clearance_precision` exercises recorded admission on both sides of the inner arc of a half-annulus. The inner radius is the fourth root of 1.0002. A half-disk's nearest point lies on the unit direction `(9999,200)/10001`, just outside or just inside that radius. A 512-bit enclosure **in the test only** separates both points from the arc by at least `2^-160`, more than the recorded tolerance of `2^-180`. Both distances lie strictly inside the same 128-bit radius enclosure. Main admitted both. Refusing the tie would lose the disjoint face; retaining main also retains the unresolved overlap.

The [focused fixtures](../../crates/catallax-topology/src/numerical/analytic/tests.rs) also compare a half-disk nested in a half-annular hole with one disjoint from it, in both hole orders. Both holes are tilted so their projections are ellipses. This is a **loop-check fixture**, not a public build: its unit arc rises 0.6 mm out of the plane, beyond its 0.0005 mm tolerance.

## Fixture work

The new checks keep the projected carrier coefficients from the frames already enclosed for the first polygon sample. They do not enclose the same exact-real fields a second time. The unit tests run the unchanged admissions with exactly the allowances measured on main.

| Fixture | Charged, main | Charged, head | Total, main | Total, head | Increase |
| --- | ---: | ---: | ---: | ---: | ---: |
| Recorded half-disk in the bay, false admission removed | 11,830 | 11,710 | 324,889 | 379,914 | **16.94%** |
| Recorded half-disk with displaced UV end, still admitted | 11,830 | 11,830 | 322,704 | 416,119 | **28.95%** |
| Disjoint tilted holes, private loop check, either order | 14,784 | 14,784 | 397,990 | 468,945 | **17.83%** |
| Precision tie, witness inside the inner radius | 23,094 | 23,094 | 345,818 | 398,037 | **15.10%** |
| Precision tie, witness outside the inner radius | 22,604 | 22,604 | 344,705 | 396,920 | **15.15%** |

All five synthetic comparisons exceed the 10% total-work threshold. None needs a larger allowance. Run `cargo test -p catallax-topology --lib numerical::analytic::`. For the totals, record `work.used + work.refunded + work.uncharged` from the operation budget around each call, using the same fixtures on main.

## Phase 6 census

All 822 frozen passing controls produced identical observer responses on main (`c23055a4190453d1d5f1f3cd9c94d16469f4a536`) and this change at each allowance. That comparison includes admission, tier, proof, charged work and exported STEP hashes. The observer does not issue exact geometry queries. Total work includes refunded and uncharged work.

| Allowance | Stage | Charged, both | Total, main | Total, head |
| --- | --- | ---: | ---: | ---: |
| 20 million | Open | 2,601,051,195 | 13,662,552,231 | 13,766,746,615 |
| 20 million | Export | 445,324,426 | 4,393,984,656 | 4,393,984,656 |
| Uncapped | Open | 2,926,612,703,482 | 4,566,454,456,379 | 4,566,564,946,137 |
| Uncapped | Export | 891,755,478 | 6,936,688,310 | 6,936,688,310 |

Total open-plus-export work changed on 96 controls at 20 million and 101 uncapped. **No census control exceeded 10%.** The largest rise at either allowance was 3.47% on `00004862`, from 11,892,961 to 12,305,800 units.

Use the [census rerun procedure](numerical-circular-hole-nesting.md#rerun-procedure) with the main revision above and the checkout's `HEAD`. Build each instrumented `opened_import` observer in its own target directory. Verify each input against its pinned source hash. Compare the complete responses after removing only the observer's two extra work counters; compare those counters separately, per control and stage.
