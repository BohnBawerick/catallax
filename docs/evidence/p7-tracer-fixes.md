# P7: tracer fixes from the SolidCraft fork

Phase 6 addition P7 under step 6.2. `catallax-trace` is the SMLib surface
tracer in Rust. Catallax uses it as a source of unproved candidates. This
change adapts six fixes that the SolidCraft fork of SMLib made to that tracer,
from solidcore's Rust port of the fork, and measures them.

The short result: the fixes work on the tracer and change nothing in
Catallax's answers. The tracer's own score on the public SSI corpus rises from
35 to 57 of the 65 pairs it can trace. In the P7 replay, Catallax's as-given
score stayed at 63 answered and 32 refused. The later
[exact contact proof replay](#exact-contact-proof-follow-up) measures the
change in the pair search.

The owner accepted this measured result as done for P7: the tracer's
candidates pass 57 of the 65 corpus pairs it traces, up from 35, no exact
answer changes, and Catallax's callers stay on the default switches. The
refusal drop that the plan expected moves to a later roadmap item on exact
contact proof. That item is an addition to the roadmap and replaces no line
of it.

## Licence check

Done on 10 December 2026, before any fork-derived file was read for
adaptation.

- The fork is <https://github.com/tangency-labs/smlib>, a public fork of
  `NVIDIA-Omniverse/usd-brep`, frozen at its tag `v1.1.0-alpha`. Checked at
  commit `8eac63c439b2670ecffcc2d7beaf2242849463bf`.
- Its `LICENSE` is the Apache License 2.0 with NVIDIA's copyright line. It is
  the same git blob as USD BRep's `LICENSE`,
  `6f461b24eea363327136f7594b59cdce0a8e06ad`.
- The fork's changed and added intersector sources carry
  `SPDX-License-Identifier: Apache-2.0`, including the new
  `SmTangentCurveTracer.cpp`.
- solidcore, the donor of the Rust code, is Apache-2.0 with the same licence
  text, kept in `licenses/solidcore-APACHE-2.0.txt`.

Apache-2.0 allows adaptation with attribution. [THIRD-PARTY.md](../THIRD-PARTY.md#solidcore-tracer-fixes)
has a row for each adapted file and the repository `NOTICE` carries
solidcore's notice.

## What was adapted

| Fix | SMLib's fault | What the fix does | Switch |
| --- | --- | --- | --- |
| WR-80 | A trace that produced no points is reversed, and `ReverseCurveDirection` fails the whole intersection. | Such a trace is not traced back. | none, always on |
| WR-76 | An open tangent curve is traced once from each end and comes back twice. | One start point per tangent cluster. A trace whose first span lies on a found curve stops. A near-tangent trace ends at the free end of a found curve. | `tangent_curves_once` |
| WR-74 | Touch points inside both patches are missed. | The leaf pairs that start no curve seed a Newton solve for a tangential contact. | `contact_points` |
| WR-79 | Small loops between nearly tangent surfaces are missed. | Start points below the 5 and 2 degree normal-angle tests are traced on probation and kept only as closed transversal loops larger than twice the tolerance. | `probation_loops` |
| WR-77 | A curve runs through a point where branches cross without ending there. | The curve is split where the sine of the angle between the normals has a sharp zero. | `singular_splits` |
| WR-75 | The marcher cannot follow a tangent curve, because its predictor `n1 x n2` is zero there. | A separate Levenberg-Marquardt solver finds contact points, marches along tangential curves and along crossing branches through contact nodes. | `tangent_curves` |

The switches are the fields of `TraceFixes` on the intersector. They are off
by default, so the default candidates are still those of the pinned SMLib
that the differential fixtures compare. WR-80 has no switch because it only
acts where SMLib returns an error.

Two solidcore refinements are not carried. WR-77 here is the fork's plain
split: solidcore later moves the pieces onto a solved singular point and
proves the moved parameter curves inside their domains. WR-74 tells two
contacts apart by distance, without solidcore's interval certificate.

## The patent caution

The research report warns that US patent 12,229,885 claims choosing
intersection points by thresholding distances at sample points. None of the
adapted code does that. Every candidate point is a root of a Newton or
Levenberg-Marquardt solve, accepted by its residual. The distance tests in
the fixes compare a point, span or whole curve with a curve already found.
They only drop a duplicate trace, start point or curve. WR-77 reads the angle
between the surface normals along a traced curve and splits that curve.

## Catallax on the SSI corpus

The P7 replay used [tools/ssi-corpus](../../tools/ssi-corpus/README.md)
at 100,000,000 work units per pair and pose.

| Pose | Answered | Refused | Wrong | Crashed | Runner error |
| --- | ---: | ---: | ---: | ---: | ---: |
| as given | 63 | 32 | 0 | 0 | 24 |
| moved | 62 | 33 | 0 | 0 | 24 |
| turned | 61 | 34 | 0 | 0 | 24 |
| scaled | 63 | 32 | 0 | 0 | 24 |

These are the numbers of [the P2 baseline](p2-ssi-corpus.md). Main at
`67e579b06275` and this change at `d28a7abe9e26` give the same outcome, the
same refusal code and the same work for every one of the 119 pairs in every
pose.

The plan expected the refusal count to drop. It cannot drop from tracer fixes,
because none of the 32 as-given refusals starts in the tracer. The counts
below show each group before and after the [exact contact proof
follow-up](#exact-contact-proof-follow-up).

| Refusal | As given | Moved | Turned | Scaled | Where it is raised |
| --- | ---: | ---: | ---: | ---: | --- |
| `work-limit` | 15 to 14 | 15 to 14 | 19 to 18 | 15 to 14 | The exact section and pair searches in `catallax-shapes` spend the allowance. |
| `intersect.rational-patch-section` | 11 to 11 | 11 to 11 | 9 to 9 | 11 to 11 | The exact cell search of a spline patch against an analytic surface, in `catallax-shapes`. |
| `intersect.traced-pair-required` | 2 to 2 | 2 to 2 | 2 to 2 | 2 to 2 | Pair planning in `catallax-intersect`. Cone with cone and sphere with torus have no traced plan, so the tracer is never called. |
| `intersect.spline-pair-tangent` | 2 to 2 | 2 to 2 | 2 to 2 | 2 to 2 | The exact spline pair search in `catallax-shapes`, at a nonregular contact. |
| `shapes.rational-atlas-unproven` | 2 to 2 | 3 to 3 | 2 to 2 | 2 to 2 | The exact chart cover of a spline patch in `catallax-shapes`. |
| Total | 32 to 31 | 33 to 32 | 34 to 33 | 32 to 31 | |

Catallax calls the tracer in three places: the native windows of a cylinder
with a torus, a cone with a perpendicular cylinder and a cone with a sphere,
the sections of fitted rolling-ball bands, and the checked numerical
cone and cylinder intersections. No corpus pair reaches the first with a
tracer fault, and the corpus has none of the other two.

The refusals that the fixes speak to are the contact ones: the 11
`intersect.rational-patch-section` pairs and the 2
`intersect.spline-pair-tangent` pairs include the touch points, tiny loops and
tangent curves that WR-74, WR-79 and WR-75 find as candidates. The kernel
still needs an exact proof to answer these cases. See the
[circular section follow-up](#tiny-circular-section-follow-up) for the tiny
loops settled by a separate proof after cell search.

## Exact contact proof follow-up

`c2n_quartic_contact_parabola`, the first case in the work-limit group,
exhausted the allowance in the exact pair search. Its written control nets
share the same affine projection onto x and y. Subtracting their corresponding
z controls gives three Bernstein rows in v. After at most five levels of
dyadic subdivision in v, every coefficient in each row is positive; the
smallest certified coefficient is `2263/409600000000000000000`. The rows
combine with nonnegative Bernstein weights in u, so the written sheets are
strictly disjoint. The regression test uses the literal control nets and
expects exact disjointness. The upstream scorer expects the nominal contact
curve and returns `INCOMPLETE` in every pose. The corpus report
classifies that verdict as `wrong`.

The gap proof requires a request work allowance, one stored polynomial map per
cover, a nonlinear coordinate on each side and a common invertible affine
projection. The cell search tries the proof once, when root pruning first
leaves a candidate, before subdividing its cover. The proof subdivides only
along the higher-degree gap axis. If the proof declines, the search continues
with the usual cover refinement and keeps the same allowance it had before
the attempt.

The original-span SDK regression intersects two unit-square graphs with a
height gap of `10^12 (1-v)^2 + 10^-14`. The earlier ordering exhausted the
100,000,000-unit allowance while refining the first root cover. Trying the
gap proof first returns zero intersection branches in 12,336 units.

The final replay compared release builds of `ssi_case` at baseline
`a8b442777089` and at `dc6f4391ffe1` with the root-ordering fix above, on SSI
corpus revision `b04c8a6093a8b3505d865d1dd874ec3879ccb1f9`. Each build ran all 119 pairs in
each of four poses with scorer mode `gsi`, tolerance `1e-6`, and a work
allowance of 100,000,000 units per pair and pose. The comparison used raw
runner answers and drawings, along with refusal codes, from all 476 runs
per build.

| Pose | Quartic charged work before | Quartic charged work after |
| --- | ---: | ---: |
| as given | 99,999,995 | 103,415 |
| moved | 99,999,996 | 104,664 |
| turned | 99,999,974 | 857,923 |
| scaled | 99,999,987 | 107,170 |

All 253 previously delivered exact answers retained their exactness flag,
answer kind and sampled geometry. That includes 64 as given, 63 moved, 62
turned and 64 scaled. The replay found no new refusals or changes to a
previously delivered answer. Only `c2n_quartic_contact_parabola` changed
status, from `work-limit` to exact disjoint in all four poses. It refunded no
work. No untouched case exceeded a 10% work increase when the final build's
charged and refunded work were added and compared with baseline charged work.

## Shared straight border follow-up

The 14 remaining as-given `work-limit` refusals fell into three groups:

- Eight spent their allowance in the pair cell search:
  `c5n_cylN_quilt_seam`, `y23_fig1f_high_order_contact`,
  `y23_t2_ex1_tangent_line`, `y23_t2_ex2_tangential_curve`,
  `y23_t2_ex3_loop_two_curves`, `y23_t2_ex4_tangential_curve_saddle`,
  `y23_t2_ex6_loop_and_point`, and `y23_t6_ex1_tangent_line`.
- Three Y23 pairs stopped in exact proof arithmetic without a named pair
  cell: `y23_appendix_ex2`, `y23_fig1c_boundary_triangle`, and
  `y23_fig1d_two_quads`. The refusal does not identify a finer stage.
- Three high-degree cases exhausted the operation allowance without naming
  a cell: `c9n_elevated_paraboloids`, `c9n_many_spans_plane_sphere`, and
  `c9n_rational_deg5_sphere_arc`.

The station work profiles sampled `c5n_cylN_quilt_seam`,
`y23_t2_ex2_tangential_curve`, and `c9n_rational_deg5_sphere_arc`. The quilt
stopped after 12 pair-cell splits. The Y23 case stopped after six splits and
spent 245,658 units inside nine face-root certificate calls. In the
high-degree arc, the four spline-coordinate enclosure sites alone accounted
for over 93 million units. The profiles report work inside the logged
decider calls, not every charge in the solver.

For the quilt seam, both single-span rational extrusions have the same
straight border. The proof matches opposite u borders with v endpoints in
the same order, then proves the other control rows lie strictly on opposite
sides of a plane through the border. Positive weights preserve that strict
separation off the border. Independent normals certify a crossing and orient
the finite segment. The next section says where the attempt runs and what it
may spend.

### Chart cover of a moved face

The proof reads the two written control nets, so it holds in every pose. The
moved pose still refused while the attempt sat at the first chart pair that
survives root exclusion, because the search never reached such a pair. Chart
admission bounds the derivatives of a rational patch with the interval
quotient rule, which subtracts the position times the weight derivative. Over
a parameter box that product keeps the distance from the origin, so the same
face gets smaller charts the farther away it sits. A scratch build that
printed each chart cover and the work charged up to it gave:

| Pose | Charts of the two quilt faces | Chart admission work |
| --- | ---: | ---: |
| As given | 2 and 2 | 16,158 |
| Moved | 1,520 and 1,688 | 10,728,128 |
| Turned | 12 and 6 | 72,967 |
| Scaled | 2 and 2 | 16,395 |

In the moved pose, span preparation for the 3,208 charts took another
36,032,371 units, and the scan of chart pairs spent the rest of the allowance
before any pair survived root exclusion.

The proof therefore runs before the cell search, on the faces read as their
original tensor spans. Each quilt face is one cell there, whatever chart cover
admission needed. The attempt reads no chart. A nonperiodic source with one
tensor span has a single atlas covering the whole chart grid, since admission
joins adjacent charts from the same span in both directions. The face is then
its whole tensor rectangle, and all four borders are physical.

The attempt reads each face's controls and weights once, with charged reads,
as the exact Bezier net of its one span. It builds the control boxes and the
enclosing box in Cartesian coordinates. If the enclosing boxes are disjoint,
the attempt stops there. Only overlapping boxes need the slab directions, slab
bounds and their binary64 estimates. Neither test needs border boxes, an
extent, tangent or normal nets, or the search's rotation.

The attempt asks the box and slab tests of the existing root exclusion about
that one pair. It leaves out the touch rule, which drops a pair only when a
cell passes a border to a neighbour: a whole physical span passes none. If the
pair survives, the attempt proves the border on the same exact controls and
returns the segment between two of them.

The attempt has a 250,000-unit cap, and its arithmetic is charged by the size
of its numbers: the reads, the controls, the bounds, the exclusion and the
proof. Two blanket reservations cover what runs with no charge of its own.
The steps that build the bounds are the search's. They copy some bounds, and
take binary64 copies for a quick first test, so the attempt reserves sixteen
units for each limb of the control boxes before those steps run. The returned
segment keeps its six end coordinates as reals, and making a real from a
fraction takes a binary64 enclosure, so the attempt reserves sixteen units for
each limb of those coordinates before it builds the segment.

The accounting stops there. Inside the bound-building helpers that the search
also uses, and inside the curve constructor, single operations are not charged
one by one: the two reservations stand for them. A declined attempt returns
every charge, and the cached-span cell search then runs exactly as on main.
The search's own preparation and exclusion charge what they did.

One cleanup remains open: `Cell::clearly_meets` still accepts a whole cell,
but its only caller supplies an edge. Whole-cell estimates use
`Hull::clearly_meets`. Removing the unused mode would change neither an
answer nor a charge.

Chart admission is unchanged, so the moved pose still pays for its charts.
Scratch builds that bounded a failing atlas cell a second time, from the
cell's own first control, gave the moved faces 2 charts each and the moved
quilt between 86,925 and 100,761 units. Their replays kept every corpus
answer, but the coarser charts made the exact mass properties of a rational
loft refuse with `measure.budget-exhausted`, because integration reads the
chart cells. That change is not part of this work. The roadmap carries it as
a later item.

### Final replay

This replay compared release builds of `ssi_case` at main
`c23055a41904` and candidate `1dd9b08b886c`, on the same pinned corpus revision,
scorer mode, tolerance and work allowance as the graph-gap replay. Each build
ran all 119 pairs in all four poses. The comparison read the raw runner
answers, drawings and refusal codes and the unmodified scorer's verdicts from
all 476 runs per build.

| Work-limit subgroup | As given | Moved | Turned | Scaled |
| --- | ---: | ---: | ---: | ---: |
| Pair cell search | 8 → 7 | 7 → 6 | 9 → 8 | 8 → 7 |
| Exact proof arithmetic | 3 → 3 | 2 → 2 | 3 → 3 | 3 → 3 |
| High degree | 3 → 3 | 4 → 4 | 4 → 4 | 3 → 3 |
| Stage not reported (other cases) | 0 → 0 | 1 → 1 | 2 → 2 | 0 → 0 |
| Total | 14 → 13 | 14 → 13 | 18 → 17 | 14 → 13 |

A diagnostic that names a pair cell counts as cell search. The bare diagnostic
"exact geometric proof arithmetic stopped" counts as exact proof arithmetic.
Refusals in the high-degree corpus family with no named cell count as high
degree. The remaining generic budget refusals report no stage. They are
`y23_appendix_ex2` in the moved pose and `c2n_quartic_circle` and
`c3n_four_points` in the turned pose. The as-given diagnostic for
`y23_appendix_ex2` names exact proof arithmetic.

| Refusal code | As given | Moved | Turned | Scaled |
| --- | ---: | ---: | ---: | ---: |
| `work-limit` | 14 → 13 | 14 → 13 | 18 → 17 | 14 → 13 |
| `intersect.rational-patch-section` | 11 → 11 | 11 → 11 | 9 → 9 | 11 → 11 |
| `intersect.traced-pair-required` | 2 → 2 | 2 → 2 | 2 → 2 | 2 → 2 |
| `intersect.spline-pair-tangent` | 2 → 2 | 2 → 2 | 2 → 2 | 2 → 2 |
| `shapes.rational-atlas-unproven` | 2 → 2 | 3 → 3 | 2 → 2 | 2 → 2 |
| Total | 31 → 30 | 32 → 31 | 33 → 32 | 31 → 30 |

| Outcome | As given | Moved | Turned | Scaled |
| --- | ---: | ---: | ---: | ---: |
| answered | 63 → 64 | 62 → 63 | 61 → 62 | 63 → 64 |
| refused | 31 → 30 | 32 → 31 | 33 → 32 | 31 → 30 |
| wrong | 1 → 1 | 1 → 1 | 1 → 1 | 1 → 1 |
| crashed | 0 → 0 | 0 → 0 | 0 → 0 | 0 → 0 |
| runner error | 24 → 24 | 24 → 24 | 24 → 24 | 24 → 24 |

| Raw scorer verdict | As given | Moved | Turned | Scaled |
| --- | ---: | ---: | ---: | ---: |
| `PASS` | 63 → 64 | 62 → 63 | 61 → 62 | 63 → 64 |
| `ERROR` | 54 → 53 | 55 → 54 | 56 → 55 | 54 → 53 |
| `INCOMPLETE` | 2 → 2 | 2 → 2 | 2 → 2 | 2 → 2 |

Only `c5n_cylN_quilt_seam` changed. It returns the exact segment in all four
poses, and the unmodified scorer marks it `PASS`, up from `ERROR`. The
257 previously delivered exact answers (65, 64, 63, 65 by pose) kept
their exactness flag, answer kind and sampled geometry. No case that answered
before refuses, and no other scorer verdict or refusal code changed.

Work is compared as charged plus refunded units. No untouched run rose by more
than 10%. The other 472 runs have the same charged and refunded work on both
builds. The quilt's totals include the proof and both blanket reservations.

| Pose | Quilt charged work before | After | Of that, chart admission |
| --- | ---: | ---: | ---: |
| As given | 99,999,918 | 24,214 | 16,158 |
| Moved | 99,999,998 | 10,736,798 | 10,728,128 |
| Turned | 99,999,988 | 83,856 | 72,967 |
| Scaled | 99,999,913 | 24,498 | 16,395 |

The quilt refunds no work in any pose. Outside chart admission the quilt costs
between 8,056 and 10,889 units. The moved and turned poses cost more than
the as-given pose, and chart admission accounts for
10,711,970 of the 10,712,584 more units when moved and
56,809 of the 59,642 when turned.

### Checks outside the corpus

Release builds of the same two revisions were compared on the 18 recipes
under `parts/`. Manifests and STEP bytes are equal, and each of the 782
recorded work counts is equal, 107,010,300 units in total. The rounded STEP
probe of the filleted boss gives the same bytes, the same report and 193,934
units on both.

### Atlas regression

The atlas SDK regression builds the pair at the origin and shifted by
(125.4, -80.2, 40.6). It checks the exact segment endpoints in each pose with a
3,000,000-unit allowance per intersection. Swapping the arguments reverses
the segment's direction.

A second regression lifts one face three units in z, so the pair no longer
meets. The attempt declines and the cell search returns no branch. The charged
work is 25,763 units, the same as the cached-span search alone. Checking the
boxes before preparing the slabs reduced the attempt's refunded work from
4,476 to 3,256 units. On this non-corpus fixture, charged plus refunded work
is 29,019 units, **12.6% above** the search alone.

A unit test of the attempt tells its two ways of declining apart. With the
face lifted three units, root exclusion ends the attempt. Lifted one unit, the
faces still meet along half of the old border, so the roots survive exclusion
and the border proof declines.

Another unit test shifts the pair in x by a fraction close to 1/3 whose
numerator and denominator have three limbs each. The border is still certified
and the segment keeps that exact coordinate. The test also checks the segment
reservation alone: it counts all six end coordinates, and with one unit less
than it in the allowance nothing is built.

## Tiny circular section follow-up

### Where the eleven refusals stopped

Nine hit the complete section cell search's depth or cell limit. Four of
those nine are the same cut at different heights: `c7_tiny_loop_parab_1e-4`
through `c7_tiny_loop_parab_1e-7`. The cut is regular, but the search does
not isolate the small closed loop within its limit. The other five are the
quartic contacts `c2n_quartic_circle` and `c3n_four_points`, the cusp
`c4n_cusp`, the boundary curve `c5n_curve_on_edge`, and the sphere cut
`c6n_sphere_vs_nurbssphere`. These names describe the corpus inputs, not a
proof of their nominal geometry from their written decimals.

On the original baseline `e7cfc6d584ea`, as-given work profiles for the `1e-4`
and `1e-7` loops each counted
420 filtered signs (1,680 units) in `branch::uniform`, which tests all
coefficients for the same strict sign. The cusp counted 450 there (1,800
units). For `c3n_four_points`, six real-root calls alone cost 735,099 units.
The full runner charged 7,211, 9,560, 19,110 and 785,092 units respectively.
These refusals reached a cell-search limit, not the 100,000,000-unit request
limit.

The other two refused before the cell search. In `c4n_saddle_tangent_plane`
the rational graph reduction finds a whole parameter row where both its
numerator and denominator vanish. In `c6n_plane_vs_nurbsplane` the cut
equation vanishes on the entire span.

### The circle proof

Only a plane cutting one complete, clamped, polynomial biquadratic span is
eligible. The circle proof runs only when the complete cell search reaches
its depth or cell limit, after the cheap exclusion. An exact answer, a whole
span in the plane or a failed graph reduction bypasses it.
The proof checks the span's nine Cartesian control points for the identity
$P(s,t)=V+As+Bt+H(s^2+t^2)$ on the normalized square $[-1,1]^2$.
It requires equal positive weights, equal nonzero lengths for $A$ and $B$,
and $A$, $B$ and the plane normal $n$ pairwise perpendicular.

For a point $O$ on the plane, its equation on the patch reduces to
$s^2+t^2=L$, where $L=n\cdot(O-V)/(n\cdot H)$. A zero divisor or any
level outside $0<L<1$ declines. The entire circle therefore lies strictly
inside the retained rectangle. Its center is $V+HL$ and its squared radius
is $L(A\cdot A)$. Along the circle the two normals are independent; their
cross product sets its direction, which reverses when the surfaces swap.

The circle proof has a 32,000-unit local limit, even without a request budget.
The proof reserves work before realizing each rational weight,
control or plane coordinate, including divisions in an extracted Bézier
span. It reads each control once. A center or normal that matches the plane
frame reuses the existing coordinates. The optional plane reference must
match $A$ in literal rational coordinates. Otherwise the proof uses $A$
without evaluating the reference. For each new real coordinate and the
squared radius it reserves 16 units per limb.
A decline returns the **original** refusal and refunds the proof's charges
to any caller budget. The generic search limits and scorer stay the same.
The lazy-reference regression calls the internal section routine directly.
On a cold public `intersect_surfaces` call, the existing shared cache-eligibility
check can realize a lazy plane reference before dispatch, outside the proof's
limit. That behavior remains an open follow-up. See `pair.rs:837` and
`surface.rs:462`.

The large-weight regression extracts a full span with constant weight
$(2^{6400}+1)/2^{6400}$ and cuts it with a plane whose reference direction
is $\sqrt{2}X$. The nonrational reference keeps the pair cache from realizing
the Cartesian controls first. The circle attempt stops within its local
limit, preserving the cell-search refusal and the outer request budget.
In the internal section regression, the cut at $10^{-12}$ with reference
$(1,(2^{12800}+1)/(2^{12800}-1),0)$ returns the exact circle with reference
$(1,0,0)$ within the same limit.

### Four-pose replay

The tables compare main `7e8be9d97d0a` with rebased candidate `eafc9b0a9525`.
Both revisions include the `span_polynomials` change in #843. Release
`ssi_case` ran all 119 pairs on each revision in the as-given, moved, turned
and scaled poses, using public corpus `b04c8a6093a8b3505d865d1dd874ec3879ccb1f9`
and the unmodified `gsi` scorer at `1e-6`, with 100,000,000 work units per pair.
Each cell gives the before and after values. A single count means it stayed
the same.

The first replay at `e47033170224` also applies to `22aeb5133611`, which
changed only this evidence file. The prior replay at `d882b26d866b` included
the narrower trigger, the standalone limit, budgeted reads and literal-only
reference reuse. Its 476 results, verdicts and work counts matched `0f6175b62386`
before the reference change. The rebased comparison matched the pre-rebase
comparison in every recorded count, changed case and work delta.

| `intersect.rational-patch-section` by cause | As given | Moved | Turned | Scaled |
| --- | ---: | ---: | ---: | ---: |
| Search limit: tiny circular cuts | 4 → 0 | 4 → 0 | 4 → 0 | 4 → 0 |
| Search limit: quartic contacts | 2 | 2 | 0 | 2 |
| Search limit: cusp | 1 | 1 | 1 | 1 |
| Search limit: boundary curve | 1 | 1 | 1 | 1 |
| Search limit: sphere cut | 1 | 1 | 1 | 1 |
| Graph reduction: whole row | 1 | 1 | 1 | 1 |
| Identically zero span | 1 | 1 | 1 | 1 |
| Total section refusals | 11 → 7 | 11 → 7 | 9 → 5 | 11 → 7 |

Both turned quartic contacts still refuse with `work-limit`. Counts for
the remaining refusal codes and the original scorer:

| Measure | As given | Moved | Turned | Scaled |
| --- | ---: | ---: | ---: | ---: |
| `work-limit` | 13 | 13 | 17 | 13 |
| `intersect.traced-pair-required` | 2 | 2 | 2 | 2 |
| `intersect.spline-pair-tangent` | 2 | 2 | 2 | 2 |
| `shapes.rational-atlas-unproven` | 2 | 3 | 2 | 2 |
| All refused | 30 → 26 | 31 → 27 | 32 → 28 | 30 → 26 |
| Exact kernel answers | 66 → 70 | 65 → 69 | 64 → 68 | 66 → 70 |
| Answered / scorer `PASS` | 64 → 68 | 63 → 67 | 62 → 66 | 64 → 68 |
| Wrong | 1 | 1 | 1 | 1 |
| Runner error | 24 | 24 | 24 | 24 |
| Crashed | 0 | 0 | 0 | 0 |
| Scorer `ERROR` | 53 → 49 | 54 → 50 | 55 → 51 | 53 → 49 |
| Scorer `INCOMPLETE` | 2 | 2 | 2 | 2 |

All 16 new exact intersections score `PASS`. The 261 previously delivered
exact answers kept their exactness, answer kind and drawing. No prior answer
refused. The other 460 pair/pose runs kept their raw status, diagnostic,
geometry, charged and refunded work, and scorer verdict.

| Tiny loop radius | As given | Moved | Turned | Scaled |
| --- | ---: | ---: | ---: | ---: |
| `1e-4`, `1e-6` (each) | 7,211 → 7,662 | 7,211 → 7,720 | 7,686 → 8,417 | 7,211 → 7,873 |
| `1e-5` | 9,531 → 10,013 | 9,531 → 10,078 | 10,006 → 10,782 | 9,560 → 10,272 |
| `1e-7` | 9,560 → 10,042 | 9,860 → 10,407 | 10,035 → 10,811 | 9,560 → 10,272 |

No row exceeded the 10% threshold for charged work or charged plus refunded
work. The largest increase was 9.51% on two turned loops. None of the 16
newly answered runs refunded work. No untouched run increased.

All 15 focused tests and six live scenarios passed on `eafc9b0a9525`, along
with the format check and workspace Clippy across all targets.

## The tracer's candidates on the corpus

`tools/ssi-corpus/candidates.py` grades the tracer alone, the way the corpus
grades SMLib. It traces the 65 pairs made of NURBS nets and planes. The
other 54 pairs have an analytic cylinder, cone, sphere or torus, which
Catallax answers in closed form before any trace.

Run at `dc5d52f8d0bf`, which is main `67e579b06` plus this change. Later
commits on the branch change documents only. The full per-pair data is in
[p7-ssi-candidates.json](p7-ssi-candidates.json).

| Fixes | PASS | INACCURATE | WRONG TOPOLOGY | INCOMPLETE | ERROR | CRASH |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| none (the pinned SMLib candidates) | 35 | 0 | 9 | 19 | 2 | 0 |
| WR-74 alone | 41 | 0 | 9 | 13 | 2 | 0 |
| WR-75 alone | 41 | 0 | 9 | 13 | 2 | 0 |
| WR-76 alone | 39 | 0 | 5 | 19 | 2 | 0 |
| WR-77 alone | 39 | 0 | 5 | 19 | 2 | 0 |
| WR-79 alone | 37 | 0 | 10 | 16 | 2 | 0 |
| all | 57 | 0 | 1 | 5 | 2 | 0 |

No pair that passes without the fixes fails with any of them. 22 pairs
move to PASS:

| Pair | Class | Without the fixes | With all | Passes with one fix alone |
| --- | --- | --- | --- | --- |
| c2n_cylN_on_planeN | 2 tangent curve | WRONG TOPOLOGY | PASS | WR-76 |
| c2n_quartic_circle | 2 tangent curve | INCOMPLETE | PASS | WR-75 |
| c2n_quartic_contact_parabola | 2 tangent curve | WRONG TOPOLOGY | PASS | WR-76 |
| c3n_four_points | 3 isolated point | INCOMPLETE | PASS | WR-74 |
| c3n_parab_apex | 3 isolated point | INCOMPLETE | PASS | WR-74 |
| c3n_parab_parab_apex | 3 isolated point | INCOMPLETE | PASS | WR-74 |
| c4n_saddle_tangent_plane | 4 singular | WRONG TOPOLOGY | PASS | WR-77 |
| c4n_viviani_nurbs | 4 singular | WRONG TOPOLOGY | PASS | WR-77 |
| c7_tiny_loop_parab_1e-4 | 7 near-degenerate | INCOMPLETE | PASS | WR-79 |
| c7_tiny_loop_parab_1e-5 | 7 near-degenerate | INCOMPLETE | PASS | WR-79 |
| y23_fig1a_two_loops_cross | Y23 reconstruction | WRONG TOPOLOGY | PASS | WR-77 |
| y23_fig1d_two_quads | Y23 reconstruction | INCOMPLETE | PASS | WR-75 |
| y23_fig1f_high_order_contact | Y23 reconstruction | INCOMPLETE | PASS | WR-75 |
| y23_fig1g_three_points | Y23 reconstruction | INCOMPLETE | PASS | WR-74 |
| y23_t2_ex2_tangential_curve | Y23 reconstruction | INCOMPLETE | PASS | WR-75 |
| y23_t2_ex3_loop_two_curves | Y23 reconstruction | INCOMPLETE | PASS | WR-75 |
| y23_t2_ex4_tangential_curve_saddle | Y23 reconstruction | WRONG TOPOLOGY | PASS | WR-75, WR-76 |
| y23_t2_ex5_two_loops | Y23 reconstruction | INCOMPLETE | PASS | only together |
| y23_t2_ex6_loop_and_point | Y23 reconstruction | INCOMPLETE | PASS | WR-74 |
| y23_t6_ex1_tangent_line | Y23 reconstruction | WRONG TOPOLOGY | PASS | WR-76 |
| y23_t6_ex3_two_crossing_curves | Y23 reconstruction | WRONG TOPOLOGY | PASS | WR-77 |
| y23_t6_ex4_tangential_point | Y23 reconstruction | INCOMPLETE | PASS | WR-74 |

The corpus's README reports 81 of 119 for SMLib's `GlobalSurfaceIntersect`,
which also has closed forms for the analytic pairs. The two numbers are not
on the same set of pairs.

Eight traced pairs still fail with every fix on:

| Pair | Verdict | First flag |
| --- | --- | --- |
| c7_angle_planes_1e-6 | INCOMPLETE | branch 0 covered 50% (max gap 1.00e+00) |
| c7_angle_planes_1e-7 | INCOMPLETE | branch 0 covered 50% (max gap 1.00e+00) |
| c7_angle_planes_1e-8 | INCOMPLETE | branch 0 covered 50% (max gap 1.00e+00) |
| c7_offset_planes_1e-7 | WRONG TOPOLOGY | output curve 0 off the true intersection by up to inf (100% of it) |
| c7_tiny_loop_parab_1e-6 | INCOMPLETE | branch 0 covered 0% (max gap inf) |
| c7_tiny_loop_parab_1e-7 | INCOMPLETE | branch 0 covered 0% (max gap 1.00e-07) |
| y23_t2_ex1_tangent_line | ERROR | ERROR status trace.failed |
| y23_t6_ex6_four_boundary_curves | ERROR | ERROR status trace.failed |

The four `c7` plane pairs are nearly parallel or nearly coincident planes.
No fork fix addresses them. The two remaining tiny loops have diameters of
2e-6 and 2e-7 at a tolerance of 1e-6, below the size a probation loop must
have. The two `y23` pairs still fail inside the trace.

## The six scoreboard parts

The roadmap names six parts that SMLib builds and Catallax refuses. Five were
rebuilt at `d28a7abe9e26` through `catallax-verify` at 100,000,000 work
units. None reaches the tracer.

| Part | Refusal now | Cause |
| --- | --- | --- |
| P0 general cone | `intersect.traced-pair-required`: non-coaxial cone/cone intersection requires certified branch tracing | Pair planning has no native window and complete cover for two cones. It refuses before any trace. |
| P0 general torus | `intersect.traced-pair-required`: non-coaxial torus/torus intersection requires certified branch tracing | The same, for two tori. |
| P8 spring and threaded boss | `sweep.requires-numerical-evaluation`: a nonalgebraic helix requires the numerical sweep evaluator and a stated tolerance | The helical sweep, at step `thread_path`. Checkpoint 3 recorded `intersect.parametric-surface` here. |
| P9 lofted duct | `loft.admissibility-unproven`: whole-domain admissibility exceeded its finite proof cover | The outer loft's admissibility proof, at 4,793,088 units. |
| Curved housing | `intersect.unsupported-pair`: rational atlas with Bezier extrusion spline | Pair coverage: a rational atlas against an extruded Bezier spline has no pair solver. |
| ABC 00000173 | `boolean.no-rational-point` at checkpoint 3 | Not rebuilt here, because its chain needs the private census source and the comparison tools. This document cites the refusal recorded at checkpoint 3. The code is raised in `catallax-boolean`'s point construction, which calls no tracer. |

So each of the six names a cause outside the tracer. The two P0 parts need
an exact window and cover for their pair before a tracer candidate could
matter.

## What Catallax's own callers use

Catallax's three callers keep the default, with no switch on. That holds the
rule that no exact answer changes and no case that built before refuses.

Against main `67e579b06275`, with the callers on the default:

- The 18 recipes under `parts/` give equal manifests and equal STEP bytes,
  and the same work for each recipe, 34,421,792 units in total.
- The corpus scores above are equal in outcome, code and work.
- The `catallax-trace` differential fixtures against the pinned SMLib pass
  unchanged, and so do the tests of `catallax-intersect`, `catallax-boolean`
  and `catallax-features`: 1,403 passed, 3 ignored.

A scratch build switched every fix on in all three callers, to see whether any
should be on. Nothing moved: the 18 part recipes and the five scoreboard
recipes compare equal in manifest, STEP bytes and work, the corpus scores are
equal in outcome, code and work, and the same 1,403 tests pass. So the
switches bring Catallax no answer today and stay off. They are for the
caller that can prove what the new candidates propose.

## Tests

`crates/catallax-trace/tests/tangent_traces.rs` has one case for each fix.
Each states what the pinned SMLib returns with the switch off and what the
fixed tracer returns with it on: a tangent line traced once, a fourth-order
contact that no longer fails the intersection, an interior touch point, a
loop of radius 1e-4, a saddle's crossing lines split at their crossing, and a
closed tangent circle on a quartic.

## To score again

```sh
python3 -B tools/ssi-corpus/run.py --out /tmp/ssi-scores
python3 -B tools/ssi-corpus/candidates.py --each --out /tmp/ssi-candidates
```
