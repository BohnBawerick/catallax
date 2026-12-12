# Nesting between boundaries of lines and finite arcs

A half-disk in the bay of a concave half-annulus is not a hole of that face. Both boundaries have lines and finite arcs, and the entire half-disk lies between the inner arc and one of its eight sampled chords. The fixture `a_half_disk_in_the_bay_of_a_concave_arc_is_not_a_hole_of_the_face` supplies the complete vertex, edge and face tables to public `admit_recorded`, with a recorded tolerance of 0.000001 mm. Main returned a surface body at 11,830 charged units. At the same allowance the corrected call returns `numerical.invalid-trim`: the hole is not inside the outer loop.

## What decides nesting

The [polygon tests](../../crates/catallax-topology/src/numerical.rs) still run first, including their crossing and orientation checks. The [finite-arc check](../../crates/catallax-topology/src/numerical/analytic/nesting.rs) applies to pairs of planar boundaries made up of line or circular-arc edges, excluding complete rims. It tests the same first declared point against the other boundary when that boundary contains an arc. For two holes, either can supply that boundary. A line keeps the polygon test's eight chords and crossing rule. Only a proven contradiction adds a `numerical.invalid-trim` refusal. The proof covers winding over the witness disk. See [complete-rim clearance and winding](numerical-circular-hole-nesting.md) for pairs involving a complete rim.

A projected circle has equation `C + X cos(t) + Y sin(t)` in the face chart. A tilted circle therefore keeps both ellipse axes. For a witness `P`, write `v = P − C` and `det = cross(X,Y)`. Comparing `cross(v,Y)² + cross(X,v)²` with `det²` decides whether the witness lies inside the ellipse without dividing by a nearly zero determinant.

Outside the ellipse, the arc and the chord between its own ends contribute the same winding. Inside, a counterclockwise arc adds the circular segment to the right of that chord; a clockwise arc adds the segment on its left. This also holds for spans greater than half a turn. Where the ends straddle the ray's line, changing the side of the chord flips both tests, leaving the arc's contribution unchanged. The short segments joining the declared ends to the arc's own ends are included. An endpoint enclosure may be replaced by its midpoint only when its possible motion cannot change the resulting winding. The test does not reject a carrier merely for leaning.

A declared UV end can differ from its geometric end by two admitted gaps. A contradiction at the declared witness adds a refusal only if the boundary also misses the disk of those possible displacements. The finite-arc distance check uses the projected ellipse. If the carrier cannot be separated from the witness's bounding square, a quartic tests the trimmed squared distance against the disk radius. Its Bernstein coefficients must prove strict separation. In the displaced-end fixture the declared near end is at radius 0.9999 and the actual end is at 1.0001. The declared point is in the bay, but the disjoint half-disk must still build.

That control uses `admit_recorded` at 0.0005 mm. Recorded admission trusts the file's tolerances and does not remeasure T5 pair distances. Measured admission refused this fixture under T5; the recorded result is not evidence that it passes measured admission. No T5 rule changed.

For each retained line, the [clearance check](../../crates/catallax-topology/src/numerical/analytic/nesting/clearance.rs) requires the witness to be farther than two witness-disk radii from the segment between the declared ends. It projects the vector from each sampled chord vertex to the witness onto the direction from the nearest point on that segment to the witness. Every projection must exceed one radius. The two margins give a common separation bound for all allowed line endpoint positions and all retained chords. This applies to the outer boundary and either hole order. If the check cannot prove separation, the polygon verdict stands. Certified physical endpoints could establish more refusals.

A U-shaped face tests displacement of the opposite line wall. Its sampled bay chord lies at x ≈ 0.000178 mm. The half-disk's physical tip `(0.00008, 0)` lies to the right of the true wall, but its declared witness `(-0.00075, 0)` lies in the bay. Main builds the face. Checking clearance from the line chords alone refused it. The corrected public build admits it at the same recorded tolerance of 0.0005 mm.

At a split arc, two joins to the same declared end cancel when they return to the same geometric endpoint. Equal enclosure midpoints alone do not establish identity. A circle's cosine axis does not depend on its normal; reversing both normal and parameter preserves its sine term. Equivalent ends share a representative in the intersection of their enclosures. At declared radius 0.9998 the split unit semicircle puts the point in the bay even though both joins pass through it. That point winding does not establish clearance of its entire displacement disk.

The complete recorded fixtures distinguish seven cases:

- Split the inner arc of radius 1.00001 at 0.000001 radians. Reverse the next arc's parameters and scale its normal by −√3 and its reference direction by √2. Its center and squared radius use the exact zero √(3 + 2√2) − (1 + √2). Move the shared declared join inward by 0.00098 mm. A tiny half-disk 0.001015 mm inward has a 0.001 mm witness disk that hits the cancelling joins but misses the true arcs. The exact predicate compares centers and squared radii, proves parallel axes by their cross product, and proves direction by the sign of their dot product. It runs only when an intervening join needs an identity certificate. If the proof runs out of work, neither equality nor inequality follows. The face keeps its polygon admission.
- Route the outer loop through a radius-10,000,000 mm edge-on arc at the witness height. Its projected carrier spans the witness; its finite span from x = 2 to x ≈ 1.5 does not. When the carrier test ties, enclose the finite span as four rational quadratics. Their weights are positive, so the direction from the witness is that of the numerator. A subspan contracts to its chord only when its three Bernstein controls and the two endpoint representatives lie in the same open coordinate half-plane. A span that cannot be separated at clearance precision leaves the winding unresolved.

- Split two **distinct** circles at parameter zero. Increase the second squared radius to `s` and translate its center to `h − √s` on the x axis. Their exact parameter origins still coincide at `(h, 0)`. Main admits the tiny half-disk in the bay; comparing those origins cancels the joins and removes that false admission.
- Put the physical half-disk endpoint at `(1.0001, 0)`, declare its witness at `(0.9992, 0)`, and declare the inner arc's split at `(0.99902, 0)`. The witness lies on the joins but its displacement disk reaches the unit arc. This valid face must build even if the algebraic join proof has zero work available. All true arcs and retained line chords get a clearance check before any obstructing join can require an identity proof.

- Split the algebraically reparameterized arc a second time, at +0.00002 radians. Move both declared ends inward by 0.00098 mm and increase the following radius by 0.000000001 mm. The witness disk hits both joins, but the second pair of endpoint boxes is disjoint. That alone prevents a strict contradiction. The public call must build as on main, and the nesting check must reach that answer with zero identity-proof work.

- At parameter zero, give the first arc unit radius and the second radius `1 + 2^-20` with center `(-2^-20, 0, 2^-23)`. Both projected endpoints are the exact singleton `(1,0)`. Their heights differ, so the joins cannot be cancelled on that evidence. Recorded admission builds as on main.
- Join two separated bays into one boundary, each with a half-disk witness. The first has a non-dyadic parameter-zero split with a small out-of-plane offset; the second has the algebraic split followed by the radius mismatch above. Both witnesses must retain main's admission on the same face.

The point test first asks whether cancelling every candidate through the point could contradict the polygon. Before funding any identity for **this witness**, it checks the true geometry, the retained line chords and the split joins without exact proof work. A new `numerical.invalid-trim` requires a proved contrary winding throughout the displacement disk. An inconclusive comparison or exhausted proof budget keeps the polygon verdict and refunds the optional search. After a funded identity search, the check returns `numbers.deadline` if the caller's deadline has expired.

**Open, inherited from main:** At a parameter-zero split, move the second center out of the plane by 0.0000001 mm at the recorded tolerance of 0.0005 mm. The 3D origins differ but project to the same point. Both main and the new test retain the bay admission; equality of just the projections is not certified here.

**Open efficiency cases:** A circle normal `(0, 2^-100, −√3)` can leave the projected boxes overlapping even though a rational component disproves parallelism. A zero reference component can also hide a rational center mismatch inside `0 * sqrt(...)`. Either form may spend unnecessary proof work; neither justifies changing the polygon verdict without proof.

Two review limits remain open. If the deadline passes during the cheap arc proof, a proven bad trim can be reported before the next deadline check. The zero-allowance fixtures establish the admission verdict, but do not independently measure whether an implementation tried an identity before falling back. Neither case demonstrates a new false admission or a refusal of a valid face.

## Precision floor

The guarantee stops where comparisons tie at the 128-bit precision of clearance. An unresolved winding keeps main's polygon verdict, not a new refusal. `main_admission_of_a_strict_gap_that_ties_at_clearance_precision` exercises recorded admission on both sides of the inner arc of a half-annulus. The inner radius is the fourth root of 1.0002. A half-disk's nearest point lies on the unit direction `(9999,200)/10001`, just outside or just inside that radius. A 512-bit enclosure **in the test only** separates both points from the arc by at least `2^-160`, more than the recorded tolerance of `2^-180`. Both distances lie strictly inside the same 128-bit radius enclosure. Main admitted both. Refusing the tie would lose the disjoint face; retaining main also retains the unresolved overlap.

The [focused fixtures](../../crates/catallax-topology/src/numerical/analytic/tests.rs) also compare a half-disk nested in a half-annular hole with one disjoint from it, in both hole orders. Both holes are tilted so their projections are ellipses. This is a **loop-check fixture**, not a public build: its unit arc rises 0.6 mm out of the plane, beyond its 0.0005 mm tolerance.

## Fixture work

The new checks keep the projected carrier coefficients from the frames already enclosed for the first polygon sample. All four projections on a rational chart axis share one norm enclosure and square root. The unit tests run the unchanged admissions with exactly the allowances measured on main.

These historical fixture measurements compare main with the finite-arc implementation before the line-displacement fix.

| Fixture | Charged, main | Charged, pre-fix | Total, main | Total, pre-fix | Increase |
| --- | ---: | ---: | ---: | ---: | ---: |
| Recorded half-disk in the bay, false admission removed | 11,830 | 11,710 | 324,889 | 378,738 | **16.57%** |
| Distant edge-on span, false admission removed | 22,854 | 22,654 | 308,683 | 388,870 | **25.98%** |
| Algebraically reparameterized circle at the join, false admission removed | 45,753 | 46,214 | 559,234 | 641,385 | **14.69%** |
| Distinct circles with coincident parameter origins, false admission removed | 17,203 | 17,341 | 531,162 | 607,464 | **14.37%** |
| Witness on joins but disk touching a true arc, still admitted | 17,987 | 17,987 | 526,089 | 645,879 | **22.77%** |
| Disjoint second split after an algebraic join, still admitted | 74,102 | 74,102 | 631,963 | 715,004 | **13.14%** |
| Projected singleton ends at different heights, still admitted | 16,522 | 16,522 | 530,691 | 607,405 | **14.46%** |
| Two separated bays on one face, still admitted | 104,669 | 104,669 | 1,172,169 | 1,388,991 | **18.50%** |
| Recorded half-disk with displaced UV end, still admitted | 11,830 | 11,830 | 322,704 | 414,397 | **28.41%** |
| Disjoint tilted holes, private loop check, either order | 14,784 | 14,784 | 397,990 | 467,181 | **17.39%** |
| Precision tie, witness inside the inner radius | 23,094 | 23,094 | 345,818 | 494,705 | **43.05%** |
| Precision tie, witness outside the inner radius | 22,604 | 22,604 | 344,705 | 493,586 | **43.19%** |

Before the line-displacement fix, all twelve synthetic comparisons exceeded the 10% total-work threshold. Every unchanged admission kept its allowance. The uncapped exact proof for the algebraic split charged 461 units more than main's false admission and established `numerical.invalid-trim`. At main's 45,753-unit cap the proof did not finish. The public call built without exhausting the operation budget. Run `cargo test -p catallax-topology --lib numerical::analytic::`. For the totals, record `work.used + work.refunded + work.uncharged` from the operation budget around each call, using the same fixtures on main.

## Phase 6 census

**822/822 identical observer responses at each allowance; no new refusals.** The comparison covers admission, tier, proof, charged work and exported STEP hashes. The observer does not issue exact geometry queries. Total work includes refunded and uncharged work.

### Measurement receipts

Each observer is built from a separate `git archive` of a full commit SHA, with that SHA compiled into the observer. Each of its 822 responses emits `measured_commit`. The collector rejects a row from any other revision. The [machine-readable comparison](numerical-finite-arc-nesting-receipts.json) records the implementation **after** the line-displacement fix and its U-shaped regression, against its exact main base. `report_sha256` lists the base first and the target second. `main` and `head` each list open charged, open total, export charged, and export total work.

| Commit emitted by the observer | Allowance | Report SHA-256 |
| --- | --- | --- |
| `0d6795408682971a92db04d16463c818831ea584` | 20 million | `1743934ae0cc60835762bafe4e8001fb7bf30921658c4a8814d80d4313451425` |
| `0d6795408682971a92db04d16463c818831ea584` | Uncapped | `64d5e1d8df99c3ede732798b11b9349ce7da059f27ee7ec101fd76a83e48cb01` |
| `4a59183aca2eb94f83b22d21a76f7cdef42e10a0` | 20 million | `349b8bc74777ff8b0b7921cc002e9c6b9baced91cf84bf8852ac1574fb1a60d5` |
| `4a59183aca2eb94f83b22d21a76f7cdef42e10a0` | Uncapped | `1cf8bfa0f34b3ec23a72c127dc3050bcacd3d5d0be45bd031b214711ca3059a5` |

These hashes identify only the commits in the table. To verify a shipping revision, use the literal target SHA and both hashes in the verification record and PR body. A rebase changes every row’s commit stamp and invalidates earlier receipts, even when the totals stay the same.

Hash 822 LF-terminated, compact JSON rows in model-ID order: `[id,measured_commit,response_sha256,[[open_charged,open_total],[export_charged,export_total]]]`. For `response_sha256`, serialize with sorted keys and ASCII escaping after removing the observer fields `measured_commit`, `work_refunded` and `work_uncharged`; retain the charged work and all other original fields. An absent export stage contributes `[0,0]`.

| Allowance | Stage | Charged, both | Total, main | Total, head |
| --- | --- | ---: | ---: | ---: |
| 20 million | Open | 2,601,051,183 | 13,662,550,599 | 13,764,067,909 |
| 20 million | Export | 445,324,426 | 4,393,984,656 | 4,393,984,656 |
| Uncapped | Open | 2,926,612,703,470 | 4,566,454,454,747 | 4,566,562,122,195 |
| Uncapped | Export | 891,755,478 | 6,936,688,310 | 6,936,688,310 |

Total open-plus-export work changed on 96 controls at 20 million and 101 uncapped. **No census control exceeded 10%.** The largest rise at either allowance was 3.39% on `00004862`, from 11,892,961 to 12,296,392 units.

Use the [census rerun procedure](numerical-circular-hole-nesting.md#rerun-procedure) with the main revision above and the checkout's `HEAD`. Build each instrumented `opened_import` observer in its own target directory. Verify each input against its pinned source hash. Compare the original responses per control and the extra work counters per stage. Check the compiled revision independently before hashing each receipt row.
