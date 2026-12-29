# P15: the spring through the plate, and properties of screw walls

Phase 6 item P15, kernel half, step 6.5, third batch. The whole P8 recipe
and its edit now build and admit inside the 100M application allowance.
The SolidDraft half of P15 is a later task. The
[recipe reference](../RECIPE.md#4112-numerical-guides-twist-and-helices)
states the sweep and measurement rules.

## What builds

Measured at 0.01 mm in a release build on one thread. Each row is the whole
recipe up to that step, built from nothing.

| Step of P8 | Main | This change |
| --- | --- | --- |
| thread sweep | 6.8M work, 2 s | 6.8M work, 2 s |
| threaded = base and thread | 35.4M work, 10 s | 19.6M work, 8 s, 170 faces |
| part = threaded and spring | refuses `boolean.sampling-budget` at 155,107,721 work | 80,052,506 work, 341 faces |
| part after the edit, spring rise 17.5 | not reached | 85,545,272 work, 343 faces |

The committed first-step test uses the 100M application allowance. On
main it reproduces the application-budget failure. The sampling refusal in
the table comes from a separate run with a larger allowance.

The [roadmap](../../ROADMAP.md) records the earlier run: 82,149,576 work
for the part and 87,194,320 for the edit. The table measures the same
recipes after the section enclosure stopped contracting the same root twice.

Numerical STEP of the part takes 31.9M work as its own request. Preview of
the part works.

The last union alone, by stage:

| Stage | Before this change | After |
| --- | --- | --- |
| intersect | 78M, 20 s | 10.4M, 2 s |
| imprint | refuses on the plate's top face | 29.9M, 6 s |
| classify | not reached | 16.5M, 5 s |
| sew | not reached | 0.7M |
| numerical embedding | not reached | 2.4M, 3 s |

## What the union needed

The plate's top face cuts 16 wall patches of the spring along curves that
are no rows. Each cut is an exact curve in its patch's parameters. On main
the stages that followed asked exact questions of those curves one point at
a time, and each answer inverted an algebraic point on a patch or solved a
line against one.

- [section/branch/trace.rs](../../crates/catallax-shapes/src/rational_patch/section/branch/trace.rs):
  the box of a section arc over a parameter range. The root is enclosed at
  the middle of the range first, where a sign at a point always narrows it,
  then widened over the range by two lines the curve is proved not to reach.
  A second box, the point at the middle plus the derivative over the range,
  cuts the first down. On main one arc took up to 1181 sampling cells and
  the face ran out of its 4096.
- [rational_patch.rs](../../crates/catallax-shapes/src/rational_patch.rs),
  [section/branch.rs](../../crates/catallax-shapes/src/rational_patch/section/branch.rs):
  a section branch keeps the witnesses it locates and the points it finds
  between them. The patch keeps the parameters of those between-witness
  points and the chart probe's endpoints. Each request's writer keeps up to
  64 placements per list. A different request solves the point again; even
  a hit in the same request respects its deadline and remaining allowance.
  On main each question about a sample point cost about 0.6M work.
- [imprinting.rs](../../crates/catallax-boolean/src/imprinting.rs): the walk
  can skip radial sorting at a vertex with two outgoing halfedges when the
  reverse halfedge is present and neither operand is fitted. When the
  reverse halfedge is present, the walk can reuse the vertex's radial order.
  Ordinary germs defer curvature until two tangents agree. Fitted operands
  and cone apexes still compute it up front.
- [probe_path/bezier.rs](../../crates/catallax-boolean/src/probe_path/bezier.rs):
  whether a straight probe path on a plane face meets a section edge is
  settled by certified boxes of the edge: clear, crossed, or undecided. Only
  an undecided edge goes to the exact meeting, which on main reserved more
  than 1.8G work. The path's start excuses a stretch of its own arc only
  where its parameter is proved inside that arc's range; a start that may
  lie just past a cut end leaves the edge undecided.
- [probe_path/chart.rs](../../crates/catallax-boolean/src/probe_path/chart.rs):
  an interior point of a cut wall patch is reached from its section arc by
  a straight step in the patch's own parameters, ending at a rational
  point, with the same box proof in two dimensions. If the chart cannot
  supply an accepted witness, the exact probe tries its own path at the
  same depth before the search takes a shorter step from that arc. This
  keeps main's depth order within each arc. Priority requires a section on the
  face's chart and rational coefficients in every knot span its branch
  visits, including spans outside the clipped arc. Each barrier must be a
  patch boundary row, a recorded wall row or a section on the same chart.
  The search retains the original boundary order if the endpoint grid has
  no point strictly inside the full patch domain. On P8 the same-step retry
  costs 7,176 work units on the part and 6,088 on its edit, under 0.01%.
- The boss wall, bounded by about 150 thread rows, can leave a ray hit
  unplaced. The [containment reference](../pieces/05-boolean-engine.md#points-and-bodies)
  explains when the wall search tries another direction.
- [graph.rs](../../crates/catallax-boolean/src/graph.rs),
  [bounds.rs](../../crates/catallax-boolean/src/bounds.rs): a patch face is
  read by the hull of its controls when deciding whether a pair of faces can
  matter, carriers whose boxes are apart are not compared, and a section
  sample outside every face box of one body is not searched for in the
  other. The order of the carriers is unchanged.
- [region.rs](../../crates/catallax-boolean/src/region.rs): the sampler asks
  a section arc for its plain box first and for the tighter one only where
  the plain one reaches a query.

Sections on other surfaces go through the same code, so their work can
change. Each new proof is another route to the old answer, and where it
does not settle a question the old path still runs. What moved on cases
that built before:

- Eight work counts that
  [clash_assembly.rs](../../crates/catallax-app/tests/clash_assembly.rs)
  pins for exact clash pairs fall by 220 to 736 units, and 19 build work
  counts in
  [end-condition-baseline.txt](../../crates/catallax-features/tests/fixtures/end-condition-baseline.txt)
  fall by 512 to 6,788. The answers, face signatures and STEP bytes are
  main's.
- Both [stepped-ring G2 cases](../../crates/catallax-features/tests/g2_fillets.rs)
  save 246 units: the clear ring builds in 34,001,558, and the rotated ring
  gives the same `shapes.rational-atlas-unproven` refusal at 71,030,043.
  Restoring the old imprint walk adds 234 units; restoring carrier comparisons
  for disjoint boxes adds 12. The clear ring keeps the same vertices, edge
  walks, face origins and 548,260 STEP bytes (SHA-256
  `a1b0910d8b5266443b360fae4cac8abe00f1bc1c7b6015560e4de2501331f6ae`).
- The top cut of the box loft
  ([worker-count test](../../crates/catallax-features/tests/m10_box_loft_workers.rs))
  fits its 20M allowance: 16.5M to 17.6M work, where main refuses at 20M
  and needs 24.4M to 25.7M. The side cut takes 1.8M against 4.0M. The
  face, edge and vertex counts of all six Booleans are those main builds
  with a larger allowance. The default tests check topology, containment and
  charged work for side cuts at 1/2/4 kernel threads and top cuts at 1/4.
  At 2/4 threads the side test forces replay during the builds.
  The [slow STEP job](../../tools/step-regressions/slow_m10_top_refusals.py)
  forces replay during the top-cut builds at 2/4 threads. Both forced
  comparisons check for worker adoption across the full batch at each
  worker count, including the containment queries. Run the slow kernel
  test directly with
  `cargo test --release --locked -p catallax-features --test m10_box_loft_workers top_cuts_match_the_serial_answers_with_forced_replay -- --exact --ignored`.
  The six forced top replays took 771 s of the combined test's 811 s:
  subtraction 157.5/97.6 s, union 157.6/107.0 s, intersection 152.6/98.4 s
  (2/4 threads). Main's enabled matrix took 6.14 s and refused the top cuts.
- A changed export of an existing part. STEP export of the partial oblique
  rim
  ([partial_oblique.rs](../../crates/catallax-features/tests/partial_oblique.rs)),
  whose fillet face is bounded by two section arcs, writes other bytes
  than main: 444 kB against 576 kB, in 14.2M work after a 5.6M build
  against 19.8M. The cause is the new root enclosure of a section arc:
  with main's routine put back in its place the bytes are main's. Both
  files build in OpenCASCADE's raw STEP builder with no healing. Under
  adaptive integration their volume and area agree to 12 digits, and the
  two refitted edges lie within 5e-11 mm of main's. A 20M request now
  succeeds, so the test of a refused export asks at 15M.
- The new shortcut for faces without section edges requires a recorded
  screw-wall row on the boundary. It reuses the split boundary when the
  existing boundary walk can represent it as one piece. The restriction
  preserves the arrangement probes on other parts, where temporary faces
  affect later entity numbers.

### CLI retry work at unchanged allowances

All seven paired requests kept their final refusal: `fillet.unsupported-topology`
for the strict fillet, `intersect.trace-native-cover` for the others.
The final manifests differed only in the kernel commit. `work.exhausted`
was false in every row. Work below is **used / refunded**; the last column
is the last operation that recorded a refusal, not the top-level answer.

| Request | Allowance | Main | Junction | Last logged refusal (main → junction) |
|---|---:|---:|---:|---|
| Strict fillet, tolerance 1e-30 | 100,000,000 | 281,146 / 2,442,082 | 279,806 / 2,440,742 | `rim`: `numbers.numerical-tolerance-exceeded`, unchanged |
| Trace with lattice | 60,089 | 60,089 / 0 | 55,694 / 0 | `hole`: `intersect.trace-native-cover`, unchanged |
| Trace with lattice, seamed | 60,089 | 60,089 / 0 | 55,694 / 0 | `hole`: `intersect.trace-native-cover`, unchanged |
| Two-bevel trace | 61,000 | 60,089 / 881 | 55,694 / 5,306 | `numbers.operation-budget` moves from `collar` to `hole` (7 → 8 operations) |
| One-bevel trace | 100,000,000 | 59,597 / 825 | 55,202 / 825 | `hole`: `hole.numerical-stock`, unchanged |
| One-bevel trace, seamed | 100,000,000 | 59,597 / 825 | 55,202 / 825 | `hole`: `hole.numerical-stock`, unchanged |
| One-bevel trace | 59,597 | 59,597 / 0 | 55,202 / 825 | `section`: `numbers.operation-budget` → `hole`: `hole.numerical-stock` (5 → 8 operations) |

At the new one-bevel exact cost of 55,202, no retry is funded. The CLI test
uses that limit to preserve the zero-refund check in both request forms.

## Properties of screw walls

A screw wall's weight is a product of one factor in each parameter. On main
only a weight in the profile parameter alone had a path of one-variable
integrals, and a screw wall fell to two-variable panels in ball arithmetic.

- [measure/rational_patch.rs](../../crates/catallax-measure/src/rational_patch.rs):
  the volume and centroid forms of such a wall are sums of products of one
  integral along the profile and one along the travel. Faces with the same
  two factors are summed before any quadrature.
- The area form is no such sum. A rigid motion keeps the squared normal and
  the weight as polynomials, so the congruent spans of a sweep share one
  area integral.
- When the binary64 panels of those areas ask for a finer split, only they
  are split, and they keep their panels while another face limits the
  width. On main every such round also doubled the panels of every other
  face. Two rotation-minimising springs, which have no grouped walls, give
  the same work and the same enclosures as on main at 1e-6, 1e-9 and
  1e-12. A band that mixes binary64 and ball panels reports the ball
  panels' remainder to the binary64 grid whether it is grouped or not, so
  there the axis split first can differ from main's. No recipe produces
  such a band today.

Release build. Each property query has its own work allowance, separate
from the thread or boss build.

| Request | Main | This change |
| --- | --- | --- |
| properties of the thread, default accuracy (1e-12) | refuses `numbers.operation-budget` at 100,000,000 work in both runs | returns at 29,639,102 work |
| properties of the threaded boss, accuracy 1e-12 | exhausts 400M after 2 minutes | exhausts 100M on the centroid |
| properties of the threaded boss, accuracy 1e-9 | not measured | 22.6M work, 8 s |

For the thread row, `origin-main-properties-twice.log` records the same
query in two fresh processes on main (`7e8be9d97d0a`): both report
`used: 100000000, exhausted: true`. On the measured candidate
(`1886ea811fab`), `run5-restored-proof.log` records `used: 29639102,
exhausted: false`. Two independent validation runs of the query returned
the same charge and the expected enclosures. The roadmap's 20M figure
predates this comparison. The two refusals above are the main baseline.

The thread's volume encloses 46.08 pi^2, the closed form for a round
section of radius 0.6 turned 16 pi at radius 8. The threaded boss's volume
encloses 10000 + 1282.304 pi + 23.04 pi^2.

## Centroid of the threaded boss at the default accuracy

At the default accuracy the centroid's x and y are close to zero, so the
relative width of 1e-12 gives way to the absolute width of 1e-30. Their
moments must then be enclosed to about 7.5e-27. Main refines every face to
the same panel depth, and needs depth 5 at 128 bits for that. Measured on
main at a 1G allowance, one thread, release build:

| Round | Work | Moment width (x) |
| --- | ---: | ---: |
| volume and area | 12.9M | |
| centroid, depths 0 to 3 at 64 bits | 21.8M | 2.2e-12 |
| depth 4, 64 bits (rounding floor) | 24.0M | 2.8e-12 |
| depth 4, 128 bits | 24.0M | 7.9e-22 |
| depth 5, 128 bits | 48.0M | 1.9e-28 |

That is 130.7M in all. A per-face trace of the depth 4 round at 128 bits
shows where the width sits. The 18 boss cylinder faces take 42.7M of the
48M depth 5 round, but each already contributes a moment width near 1e-32.
The width is in the grouped screw walls and the two planar thread caps.

[engine.rs](../../crates/catallax-measure/src/engine.rs) now records each
curved face's last panel contribution. After a round that misses the
target, a face whose contribution is within a quarter of its share of every
component's target is marked narrow. The share is the target divided among
the curved faces, so narrow faces together hold at most a quarter of it.
The next round still runs as on main and refines every face. Only if that
round spends the request's allowance do its charges go back, through
`refund_on_refusal`, and the round runs again reusing the narrow faces.
From then on every round reuses them. A request that fits its allowance
keeps main's rounds, answer and work, because the bookkeeping charges
nothing.

At the 100M request allowance the threaded boss now returns its properties
in 87,966,272 units, with 17,346,291 refunded from the depth 5 round that
refined every face. The rerun of that round costs 5.3M. The centroid
enclosure widths are 1.96e-32, 1.75e-32 and 2.47e-32. The enclosures
contain the closed-form volume, `10000 + 1282.304 pi + 23.04 pi^2`, and the
centroid height `(2 plate + 14 boss + 13 thread) / volume`.
`threaded_boss_properties_at_default_accuracy_fit_50m` in
[p8_threaded_boss.rs](../../crates/catallax-app/tests/p8_threaded_boss.rs)
checks both. Since 28 December 2026 the request takes 35.2M and spends no such
round, because a [centre is held to the size of the part](one-weight.md).

## What is still open

- Display of the thread alone takes 143M work, as before. Display of the
  threaded boss takes 68M. Certified display of the whole part exhausts
  400M.
- Properties of the whole part refuse `numbers.geometric-gap-unproven`: a
  wall patch cut by the plate is no whole patch, and the measure reads only
  whole ones.
- Area requests below binary64's rounding floor can spend their allowance
  refining panels before switching arithmetic. The ball integrator uses
  one panel depth for every face. These requests can return valid
  enclosures wider than requested.
- Whether a unique ball-only area form can refine separately from a wall
  with binary64 panels remains open. With separate grids,
  `a_mixed_band_meets_a_width_below_the_binary64_floor` exhausted its
  2,000,000-work allowance at absolute width `1e-17`. The grouped
  integrator meets that width under the same allowance.

- The graph now retains whole-carrier boxes (including missing boxes),
  original plane-face bounds and rational patch control nets for the pass.
  Speculative workers share only filters of immutable input faces and the
  frozen carrier table. A worker's newly allocated curve IDs stay local.
  The exclusions use the same hardware intervals and strict comparisons.
  With a single request allowance of 100M, `the_spring_unites_through_the_plate`
  uses 80,052,506 and `the_checkpoint_edit_builds` uses 85,545,272, exactly
  the charged work of the same tests before the cache on `e554b7f26`.
  The placement and inventory assertions pass in both cases.
- On a multi-span patch, a section can lie wholly in a knot span too narrow
  to contain a point of the finest chart grid (spacing 2^-128). The whole
  patch can still pass the grid check, so the section may be tried before a
  boundary row. The chart declines and the exact probe still decides the
  step.
- A section start exactly on a shared knot can likewise be tried before a
  boundary row. Neither adjacent span owns the start uniquely, so the
  chart declines and the exact probe runs. Only the search order changes.
- Even on an ordinary-width patch, a section arc can be too short for the
  chart grid to resolve its longest step. The search may try the section
  before a boundary row. The exact probe still runs and gives the same answer.
- A funded placement-cache hit in the same request checks the deadline and
  cancellation but charges no additional work. Its recorded work is not
  the cost of a fresh inversion.

ROADMAP tracked the property and display allowances and graph-pass bounds
as P15 follow-ups. The whole part's display and
[properties](p15-trimmed-patch-properties.md#the-whole-part-fits-100m) fit the
100M allowance since 29 December 2026, so the points above about display and
trimmed walls describe this change only. The head-to-head harness
([general_sweeps.rs](../../crates/catallax-cli/examples/head_to_head/general_sweeps.rs))
asks display and properties of the built part at the default accuracy, each
as its own request. Its P8 row has not been rerun.

## Display of the thread and the threaded boss

A screw-wall patch is one rational Bézier span. The display chart bounds its
chord with one derivative bound over the whole span, so a triangle anywhere
on the wall pays for the span's worst weight ratio and distance from the
span's first control. On main the thread alone needs 518,184 triangles and
142,818,126 units; the threaded boss 265,648 triangles and 68,415,471 units.

Rolling bands already avoid this by bounding each span on 4 by 4 exact
sub-patches (`split_spans` in
[chart/spline.rs](../../crates/catallax-mesh/src/chart/spline.rs)).
[lib.rs](../../crates/catallax-mesh/src/lib.rs) now first meshes as it always
has. Only when that spends the request's allowance on a body with rational
patch faces do its charges go back, and the mesh is built again with those
spans bounded the same way. The chord stays proved on every triangle, with
local bounds. A display that fits its allowance is main's mesh, byte for
byte, with the same work.

| Request at 100M, one thread | Main | This change |
| --- | --- | --- |
| display of the thread | refuses `numbers.operation-budget` | 49,200,676 units used, 99,999,998 refunded, 255,156 triangles |
| display of the threaded boss | 68,415,471 units, 265,648 triangles | unchanged |

With the local bounds on every patch the thread needs 255,156 triangles and
the threaded boss 139,032, at 49.2M and 25.0M units.
`thread_display_fits_100m` and `threaded_boss_display_fits_100m` in
[p8_threaded_boss.rs](../../crates/catallax-app/tests/p8_threaded_boss.rs)
check both requests at 100M and the proved chord of every face.

At that change the whole part still exceeded 100M with local bounds. The
plate's top face cuts the shallow spring tube along a closed curve about
140 mm long, sampled at 5,874 points for 60.4M units.

## Display of the whole part

On base `c86ce7ccd` the mesh with local bounds takes 140,209,638 units. The
largest single cost, 38.8M, is not geometry. The Taylor series that encloses a
section trace turns each rational coefficient and weight into a ball, 992,784
times, and each conversion was charged as a decision of about 38 units.
A rational is rounded, not decided. `Decider::ball_at` gives the same ball and
charges nothing for a rational; it charges as before for an algebraic number.
[trace_series.rs](../../crates/catallax-shapes/src/rational_patch/trace_series.rs),
[trace.rs](../../crates/catallax-shapes/src/rational_patch/section/branch/trace.rs)
and [model.rs](../../crates/catallax-shapes/src/rational_patch/section/branch/trace/model.rs)
now use it. Every arithmetic step on the balls is charged as before.

The last column was measured after the merge with main `eef441f97` and the
[work on large files](large-files.md) at `847f1361d`. Main's own changes
account for the difference from the column before it.

| Whole P8 part, one thread | Base | This change on the base | Merged with main |
| --- | ---: | ---: | ---: |
| Build | 36,727,674 | 26,512,651 | 25,853,141 |
| Display with local bounds on every patch | 140,209,638 | 90,357,122 | 89,701,626 |
| Display as one request at 100M | refuses `numbers.operation-budget` | answers | answers |

As one request, the whole-span mesh first spends the allowance and refuses. Its
charges go back, 99,999,989 units on the merged code, and the local mesh fits.

The mesh with local bounds is the same in all three: 391,184 triangles,
worst proved chord 0.0099985 mm against the 0.01 mm asked for.
`whole_part_display_fits_100m` in
[p8_threaded_boss.rs](../../crates/catallax-app/tests/p8_threaded_boss.rs)
holds the request to a real 100M allowance and checks the proved chord of
every face.

The allowance counts charged operations, not time. This change removes a
charge, and it does not make the display faster.

## Tests

[p8_threaded_boss.rs](../../crates/catallax-app/tests/p8_threaded_boss.rs):

- `the_spring_unites_through_the_plate`: the whole recipe builds and admits
  inside 100M and writes numerical STEP. On main it refuses.
- `the_checkpoint_edit_builds`: the head-to-head case's edit builds inside
  100M.
- `thread_properties_at_default_accuracy_fit_100m` checks the thread at the
  default accuracy. `threaded_boss_properties_at_1e_9_fit_100m` checks the
  threaded boss with relative and absolute widths of 1e-9. Both tests check
  the fitted volume, area and centroid against the screw geometry.
