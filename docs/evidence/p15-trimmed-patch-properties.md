# P15: trimmed patch faces and certified section integration

ROADMAP 6.5 P15, the whole P8 part. This change measures the faces the
whole part needs and main refused. It does not yet meet the done-when line
for the whole part: properties and display at the default accuracy within
the 100M allowance. The sections below record what it does and where the
whole part stands.

## What changes

- **Trimmed patch faces.** Where the plate cuts the spring, the spring's
  wall faces are rational patch faces bounded by patch rows and by sections
  of the patch's own chart. Main refused them in the complete-patch path
  (`numbers.geometric-gap-unproven`). Such a face is now measured by Green's
  theorem in the patch chart: the integral of a form over the trimmed domain
  is the loop integral of `F dv`, with `F` the integral of the form from the
  first row. Each boundary piece adds one integral over its own parameter and
  the reach from the first row, in each Bezier span's own parameters, so span
  lines inside the face are never found.
- **Section models.** Along a section the solved chart coordinate is the
  root of the cut. At the middle of each panel it is now a Taylor model of
  order 24, from the implicit recurrence at that point. Rouche's theorem on
  the model bounds the root's analytic continuation on a complex disk round
  the panel, and a continuity check ties it to the certified cell root. No
  derivative of the root is bounded over a range, which is what made the
  earlier bounds wrap.
- **Disk-bounded Gauss panels.** A sixteen-point Gauss rule, generated and
  certified by `tools/gauss-quadrature`, takes its error from the bound
  `h (64/15) M rho^-32 / (rho^2 - 1)` for an integrand bounded by `M` on
  the Bernstein ellipse `rho` round the panel. `M` comes from complex-disk
  Taylor models of the measure program (degree 2 with a rest). A panel tries
  `rho = 4`, doubles it while the bound closes and keeps falling, and halves
  where no ellipse settles it. Trimmed faces use the product rule over the
  piece and the reach.
- **Tolerance.** A panel may use `2^-12` of the request's relative accuracy
  of its size and `2^-12` of the absolute accuracy, per unit of its area. A
  trimmed face whose width is no longer far inside the rest of its body runs
  again `2^-10` finer. Work along sections runs at 128 bits or more.
- **Scope.** Only a body with a trimmed patch face takes the new section
  panels. Every body measured before keeps its panels, its answers and its
  work.

## Witnesses

`plane_cut_domes_keep_their_volumes_and_centroids` in
`crates/catallax-app/tests/rational_patches.rs` cuts the dome
`z = 1 + 4 x(1-x) y(1-y)`, one biquadratic span and the same dome split
into two spans, with the plane `z = 9/8`. The section is a closed curve of
genus one. Both sides of the cut, on both domes, are measured with
`mass_properties` at an absolute accuracy of `1e-6`. Volumes and centroid
heights match 50-digit mpmath values (tanh-sinh quadrature with the inner
integral in closed form) and `x = y = 1/2` by symmetry; the trimmed roof is
checked to be the one face the complete-patch path refuses.

The whole P8 part's answer below was compared with OpenCASCADE (OCP
8.0.1.1, `BRepGProp` with tolerance 1e-9, no reuse of the shape's cached
properties) on the part's numerical STEP export. The same comparison on the
threaded boss gives the noise floor of the export and of OpenCASCADE's
integration on these walls.

| | Catallax, whole part | OpenCASCADE, whole part | Difference |
| --- | ---: | ---: | ---: |
| Volume | 15765.921984833 | 15765.919196684 | 1.8e-7 relative |
| Area | 10030.172139526 | 10030.172710679 | 5.7e-8 relative |
| Centroid x | 0 within 2.1e-19 | 9.1e-7 | |
| Centroid y | -0.0889475351113 | -0.0889472336096 | 3.0e-7 |
| Centroid z | 6.0633687613186 | 6.0633681835922 | 5.8e-7 |

OpenCASCADE's own volume moves by 1.2e-6 relative between its tolerances
1e-6 and 1e-9 on the whole part, and its threaded-boss volume differs from
the closed form of the authored helix by 3.8e-8 relative.

## The whole P8 part at the default accuracy

Measured in a release build on one thread, one properties request
(`numerical_sweeps::SweepBody::properties`) under a 1G allowance. The
request work column is cumulative.

| Property | Width needed | Width reached | Request work when done |
| --- | ---: | ---: | ---: |
| Volume | 1.6e-8 | 6.7e-9 at depth 2 | 48.2M |
| Area | 1.0e-8 | 4.0e-11 at depth 3 | 261.9M |
| Centroid x | 1e-30 | 4.3e-19 | 604.0M, then stops with `measure.accuracy-not-reached` |
| Centroid y | 8.9e-14 | below 1e-17 | |
| Centroid z | 6.1e-12 | below 1e-16 | |

Main refuses the request at once. Here the volume costs 48.2M, area 213.7M
and the centroid 342.1M; the request answers at 604.0M with the centroid
marked as wider than asked. Under the 100M allowance it exhausts. The
area's first Gauss round alone costs 166M, almost all of it in the 16
trimmed faces: their area forms carry a square root, and its disk models
close only on much smaller panels than the volume forms.

The centroid's x is exactly 0, though no symmetry of the part shows it.
The spring's five whole turns have no x moment. The plate top cuts the tube
between 60 and 300 degrees of the coil, where the coil's axis crosses the
plate top at 180 degrees, so the parts inside the plate of the slices at
`180 + p` and `180 - p` add to one whole section. The stretch inside the
plate then has the x moment of a whole tube over the first half turn, which
is 0. The default accuracy asks for an absolute width of `1e-30` there, as
it does for the x and y of the threaded boss, whose properties alone take
88.0M of the 100M allowance (75M of it the centroid, at 128 bits).

## Follow-up: precision from the target, and separable trimmed faces

Two changes cut the whole part's request from 604.0M to 449.3M. It still
answers with the centroid marked, and still exhausts under 100M.

- **Precision from the target.** A fitted body starts its Gauss rounds at
  64 bits. After a round whose enclosures are narrower than the body's
  largest component, later rounds run at the precision the target needs at
  that scale: 8 bits more than the size over the target, in whole 64-bit
  limbs. A centroid coordinate that is 0 needs 128 bits, and the rounds that
  could not narrow at 64 bits are skipped. The allowance counts operations,
  not bits. Only fitted bodies change; the others start at 128 bits already.
- **Separable trimmed faces.** Where a trimmed patch's weight is `a(u) b(v)`,
  as every trimmed span of the P8 spring's is, volume and centroid forms are
  sums of `c(u) h(v)`. The integral of `c` from the first row comes from
  Taylor expansions about the middles of eight parts of the span. Each is
  certified by Cauchy's bound, with `|c|` at most `|N|` over the least
  `|a|^k` on a disk of radius 1/2, and chained from the first row. Each
  boundary piece is then one Gauss integral over its own parameter instead
  of a product over the piece and the reach. Area keeps the product panels.
  The plane-cut domes take this path, since a constant weight separates.

| Request | Before | After |
| --- | ---: | ---: |
| Threaded boss, properties | 88.0M | 64.4M |
| Whole part, volume | 48.2M | 12.6M |
| Whole part, area | 213.7M | 213.7M |
| Whole part, centroid | 342.1M | 222.0M |
| Whole part, request | 604.0M | 449.3M |

The rest of the whole part's request, without any trimmed area or trimmed
moments, already takes about 111M: volume 12.6M, the other faces' area
about 48M, and the threaded boss's share of the centroid about 51M. So no
route for the trimmed faces alone can bring the whole part under 100M.

## Known limit, carried to phase 7

The whole part keeps a 500M allowance for its properties at the default
accuracy, and the default per-property work limit (`BudgetPolicy::max_work`,
1e9, charged per operation times limbs squared). Within it the request
answers with the centroid marked `measure.accuracy-not-reached`, and
`whole_part_properties_at_default_accuracy_mark_the_centroid_within_500m`
in `crates/catallax-app/tests/p8_threaded_boss.rs` pins that outcome. The
done-when line's 100M allowance is not met for the whole part; the thread
and the threaded boss meet it.

| Allowance | Per-property limit | Operations used | Answer |
| --- | ---: | ---: | --- |
| 500M | 1e9 (default) | 450.4M | centroid marked |
| 500M | 2e10 | 500M, exhausted | none |
| 5G | 2e10 | 607.6M | no marks |

The centroid reaches depth 5 at 128 bits after 419.8M operations of the
request, having used 680M of its limit. At depth 6 it needs more precision,
and the 256-bit round costs 182M operations and 2.66e9 of the limit. The
rerun that keeps faces already narrow enough, which fits the threaded boss
in 100M, keeps only curved faces, so under 500M with the limit lifted the
request still exhausts. A full answer costs 607.6M operations, the centroid
using 3.35e9 of the limit.

## Census controls

All 822 published Phase 6 passes ran on base
`20084a00462ded9492e98a46be0e05f492e7e4fc` and on this change, opening and
export, at the default allowance of 20 million and at `u64::MAX`, with the
[rerun procedure of the hole-nesting evidence](numerical-circular-hole-nesting.md#rerun-procedure)
(the observer's `--work-limit` argument in place of the allowance patch).
Imports never build a trimmed patch face, so nothing reaches the new path.
The follow-up ran the same controls against this change's first head
(`798d20fd3689b0fd434088e439ce34fe5c13790c`) with the same result: 822
identical responses and identical total work at both allowances.

| Work allowance | Identical responses | Controls with different total work | Total work, base | Total work, head |
| --- | ---: | ---: | ---: | ---: |
| Default (20 million) | 822 / 822 | 0 | 20,305,632,056 | 20,305,632,056 |
| Uncapped (`u64::MAX`) | 822 / 822 | 0 | 2,401,311,166,884 | 2,401,311,166,884 |

## Tests

- `crates/catallax-measure/src/integrate/section/tests.rs`: the
  sixteen-point rule integrates every power through 31; partial evaluation
  agrees with whole evaluation; the ellipse bound and radius.
- `crates/catallax-measure/src/integrate/disk/tests.rs`: disk bounds hold
  on the disk and follow the function; models contain the function at
  sampled points; disks that reach a pole or a branch cut ask for smaller
  ones.
- `crates/catallax-intersect/src/section_trace_tests.rs`: section models
  hold the root on their panels and close only on small disks.
- `crates/catallax-measure/src/trimmed_patch/separable/tests.rs`: an
  expansion and its tail hold the arctangent at every sampled point; a
  weight with a root on the disk has no expansion.
- `crates/catallax-app/tests/rational_patches.rs`: the plane-cut domes.
- `crates/catallax-app/tests/p8_threaded_boss.rs`: the whole part at the
  default accuracy within 500M, volume and area against OpenCASCADE and the
  centroid marked.
