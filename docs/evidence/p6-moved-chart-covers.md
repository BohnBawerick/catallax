# Moved rational chart covers

This is the evidence for the 6.2 item "Rational chart covers that do not grow
with the distance from the origin", added from the
[chart cover evidence](p7-tracer-fixes.md#chart-cover-of-a-moved-face).

## What changed

Chart admission proves each cell of a rational patch by bounding the patch's
first derivatives over the cell. The general and rolling-envelope atlas covers,
and a single `RationalPatch`, bound them in interval arithmetic with the
quotient rule, `(X_u - S W_u) / W`, where
`S` is the Cartesian position over the cell. The product `S W_u` keeps the
size of `S`, so the enclosure widened with the cell's distance from the
origin, and a moved face was cut into more and smaller charts.

`BSplineSurface::derivatives_on_span_centred` now moves the span's
homogeneous control net before it evaluates the bound. Each control
`(x, y, z, w)` is read as `(x - c_x w, y - c_y w, z - c_z w, w)`, where `c` is
the midpoint of the span's first control, taken from the enclosure the bound
already reads. The moved net has the same first derivatives, because
`(X - cW)_u W - (X - cW) W_u = X_u W - X W_u`. Only the position term changes:
it now measures from a point of the span's own net. The bound reads the same
controls as before and charges nothing more; the move is ball arithmetic on
balls it already holds.

Covers with polynomial bounds, ball bounds, graph proofs or projected
Jacobians form exact numerators or read no position term. They are unchanged.

A first version took `c` from `Real::to_f64` of the cell's first control. On
a rotated patch the controls are algebraic, and that call refined and charged
every cell: the SSI corpus pair `c9n_rational_deg5_cyl_arc` spent 187 million
units admitting its patch in the turned pose, against 53 million on main.
Taking the centre from the enclosure removed that cost.

## A moved patch

The regression `a_moved_rational_patch_keeps_its_chart_cover` in
`crates/catallax-shapes/tests/atlas_polynomial_bounds.rs` builds a rational
biquadratic, a quarter arc swept along a quarter arc about three units from
the origin, and moves every control by `(t, t, t)`. It asserts the same chart
counts and the same admission work for every shift. On main it fails:

| Shift `t` | Main charts | Main admission work | Head charts | Head admission work |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 512 | 1,369,954 | 120 | 367,547 |
| 10 | 13,312 | 45,802,997 | 120 | 367,547 |
| 100 | refused | 33,164,177 | 120 | 367,547 |
| 1,000 | refused | 9,123,371 | 120 | 367,547 |
| 100,000 | refused | 6,749,446 | 120 | 367,547 |

Main refuses with `shapes.rational-atlas-unproven` from a shift of 100. The
cover at the origin is coarser too, because the old bound measured from a
point about three units away and the new one measures from inside the span.

## Measurement on coarser charts

Integration and STEP export read the chart faces, so a coarser cover gives
larger faces to measure. One test that built on main then refused:
`natural_three_circle_loft_builds_inside_the_default_allowance` in
`crates/catallax-app/tests/rational_lofts.rs`. Its volume and centroid still
reached the requested width. Its area did not get a first enclosure: every
rectangle round up to depth 2 split, because the area integrand's enclosure
over the larger panels was not separated from zero. The Gauss rounds that
follow split as well, on main too, until the area allowance is spent; main's
area answer is its depth-2 rectangle enclosure.

`engine::refine` now runs one more rectangle round at the finest depth when
that round split and no round has an enclosure yet, and some face is a rational
patch. In that round a rational patch panel whose integrand splits halves both
ways, at most four times; panels that do not split cost what they did. A round
that still splits returns its charges, so a body it does not help costs what it
did before. The rounds after it are the ones that followed the split on main.

With this round the loft test passes again. Its area enclosure is 14.41 wide
from the local round, against 12.23 from main's depth-2 rectangle round; the
test checks volume and centroid, which both reach the 1e-6 target. Its mass
properties cost more:

| Revision | Mass-properties work |
| --- | ---: |
| main `20084a004` | 117,065,148 |
| head | 156,267,450 |

That is 33.5% more. The volume needs one more refinement depth on the larger
faces (main reaches 1.1e-8 at depth 0, head 8.0e-11 at depth 1), and so do
the centroid moments. This is the only work rise over 10% that the checks
below found on a body that builds.

## Checks

Each comparison is main `20084a004` against this branch, both built on one
shared Linux build station.

The 477 frozen replay requests, run fresh at 100,000,000 units each with the
merge check's driver, match every accepted answer digest in
`tools/checks/earlier-answers.json`.

The rounded STEP probe of the filleted boss writes the same STEP bytes and
report on both, for 193,870 units each. The five edit recipes of the hosted
edit comparison, taken from a green run's artifact and run through
`examples/edit_answer`, give the same answers, operation logs, meshes, names
and work: 2,524,841, 2,529,039, 2,467,700, 1,264,306 and 1,326,888 units.

The 822 census controls, from the public ABC chunk 0000 archive and checked
against `docs/research/step-census/source-hashes.json`, ran through the P1
profile's collector with its 600-second deadline and the raw builder check,
one process per file and one kernel thread. At the default 20,000,000-unit
allowance all 822 rows are identical on both: outcome, tier, export
validity, exported STEP digests and work, 2,755,002,062 units in total.
With no work limit they are identical as well, 1,538,295,968,910 units in
total.

The SSI corpus ran all 119 pairs in all four poses on both builds, with
scorer mode `gsi`, tolerance `1e-6` and 100,000,000 units per pair and pose,
on corpus revision `b04c8a6093a8b3505d865d1dd874ec3879ccb1f9`.

| Scorer verdict `PASS` | As given | Moved | Turned | Scaled |
| --- | ---: | ---: | ---: | ---: |
| main | 68 | 67 | 66 | 68 |
| head | 68 | 68 | 66 | 68 |

Exact answers go from 277 to 278: `c9n_rational_deg5_cyl_arc` answers when
moved. No answer changed, and no case that answered refuses. One refusal
changed its code: `y23_fig1f_high_order_contact`, moved, refused
`shapes.rational-atlas-unproven` after 24,497,356 units on main. Its cover
now admits, and the pair search spends the allowance as it does in the other
three poses.

| Pair, pose | Main work | Head work |
| --- | ---: | ---: |
| `c5n_cylN_quilt_seam`, as given | 24,214 | 24,214 |
| `c5n_cylN_quilt_seam`, moved | 10,736,798 | 24,912 |
| `c5n_cylN_quilt_seam`, turned | 83,856 | 71,717 |
| `c9n_rational_deg5_cyl_arc`, as given | 36,120,371 | 36,120,371 |
| `c9n_rational_deg5_cyl_arc`, moved | refused at 100,000,000 | 36,341,564 |
| `c9n_rational_deg5_cyl_arc`, turned | 91,171,395 | 62,173,899 |

Main still refuses `c9n_rational_deg5_cyl_arc` moved with a 400,000,000-unit
allowance. Of the 476 runs per build, 458 have the same work. The other
rises are refusals at the 100,000,000-unit limit, by a few units, and
`y23_fig1g_three_points` turned, by 29,786 units (0.14%).

`cargo fmt --all --check` and `cargo clippy --workspace --all-targets -- -D
warnings` pass. The shapes, measure, mesh, topology, app, features, import,
step, boolean, field and intersect suites pass, with one exception that main
shares: `guided_lofts::three_rails_guide_a_chord_to_a_quarter_arc` refuses
`ResourceLimit` on both revisions, because building its ruled loft takes
149,869,493 units on each, past the application's 100,000,000-unit allowance.

## Limits

- Chart covers change at the origin too, wherever the old bound's distance
  from the origin was larger than the distance from the span's first control.
  Exported cells and measured faces of such bodies change with them.
- Measuring a body on coarser charts can cost more, because each face needs
  finer panels. The loft above is the one case the suites and checks found.
- The local rectangle round acts only when no rectangle round found an
  enclosure. It gives a first enclosure; it does not make the Gauss rounds
  converge where they split.
