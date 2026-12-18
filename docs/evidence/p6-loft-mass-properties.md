# Mass properties of elliptic lofts

SolidDraft asked for exact mass properties of elliptic lofts within the
normal 100M work allowance. At the default accuracy every elliptic loft it
tried ran out of that allowance on main, and the ruled loft of two similar
ellipses took about four and a half minutes and 882M units without one.

## Cause

A station profile of that loft put 98% of the time in Gauss tensor
quadrature over its side face, in 128-bit ball arithmetic. The side face is
a rational patch whose weight varies only along the profile. For such faces
the measure already had marginal programs, which integrate each moment
exactly along the travel and leave quadrature along the profile only, and
binary64 interval panels for the area. Only fitted sweeps used them.
Through the sweep entry point the same loft's volume, area and centroid
took 6.8M units and 2 s. Inertia had no reduced program at all.

## What changed

- An exact rational patch face whose rational weight is free of the
  travel, or a product of a profile and a travel factor, takes the marginal
  programs for volume and centroid, and for the second moments, which the
  marginal programs now cover: `h_i h_j (h . N)` over the sixth power of
  the weight.
- Such a face reads its area from binary64 interval panels, as a fitted
  sweep's face does, when its degrees are at most three.
- A span whose weights become rational under a Möbius rescaling of its
  parameters is rescaled first. A conic arc's middle weight `sqrt(1/2)`
  becomes 1. The rescaled span has the same surface, and over its whole
  square the same integrals.
- Inertia is taken about the point of the centroid's enclosure with the
  fewest binary fraction digits, instead of its midpoint. The second
  moments' polynomial coefficients carry that point; with the midpoint's
  128-bit fractions most of the inertia time went to rational gcds.

Faces whose weight varies along the travel keep the tensor programs, and
fitted bands keep theirs.

## The lofts

Mass properties at `Accuracy::default()` through the application, as
SolidDraft calls them, on the build station. Main refused each with
`numbers.operation-budget` at 100,000,000 units.

| Loft | Main | After: work | After: time |
| --- | --- | ---: | ---: |
| ruled, ellipses 4 by 2 at z = 0 and 2 by 1 at z = 10 | refused at 100M (unbounded: 882,199,977 units, 270 s) | 15,802,419 | 6.3 s |
| ruled, ellipses 4 by 2 and 3 by 2 | refused at 100M | 19,508,156 | 7.3 s |
| smooth, ellipses 4 by 2, 6 by 3 and 3 by 2 at z = 0, 10, 20 | refused at 100M | 24,039,380 | 16.1 s |
| ruled, circles of radius 4 and 2 | refused at 100M | 28,677,608 | 8.7 s |

Times are wall times on a shared, loaded machine.

## Witnesses

The test `elliptic_lofts_measure_inside_the_default_allowance` in
[rational_lofts.rs](../../crates/catallax-app/tests/rational_lofts.rs)
checks each ellipse loft against section integrals computed outside the
kernel. The section at station `s` is the ellipse of semi-axes `a(s)`
and `b(s)` at height `10 s`, with `a` and `b` linear for the ruled
lofts and natural cubics through the three stations for the smooth one.
Its area is `pi a b`, its `x^2` moment `pi a^3 b / 4` and its `y^2`
moment `pi a b^3 / 4`. Simpson's rule on 2000 steps gives the volume, the
centroid height and the diagonal of the centroidal inertia, and each
enclosure must hold them within `1e-9` relative. The off-diagonal terms
and the centroid's `x` and `y` must hold zero. For the ruled lofts the
volume is also a closed form: `140 pi / 3` and `70 pi`.

## Answers and work elsewhere

The enclosures of other exact faces with such weights, and every body's
inertia, change while still holding the exact values. On the build station `catallax-measure` passes in full, and so do the `catallax-app` and `catallax-features` suites that measure spline bodies, sweeps and fillets (listed in the pull request), with one change. `tight_bilinear_area_keeps_truth_and_reports_the_unmet_width` in `rational_patches.rs` asked for the area of a bilinear roof to 1e-7 and expected that request to stay unmet. The roof's area now reaches about 4e-20, so the test asks for 1e-22 and still checks the true area and the unmet-width mark.
