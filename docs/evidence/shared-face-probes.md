# Shared-face probes on 5 degree cones

A post run up to a 5 degree tapered frustum built within the 100,000,000 work
allowance after [the number-field zero tests](number-field-zero-tests.md), but
the union of the post with its frustum still ran out (ROADMAP 6.9, P17). This
page gives the cause, the three changes that close it, and the measurements.

## What the joins spent

The union's section graph samples points on the shared carriers and locates
each one on the faces of both operands (`graph::shared_faces`). Most samples
lie far from the faces asked about: points on the frustum's top and bottom
circles, or meets of section carriers on the far side of the cone. At a
1,000,000,000 allowance the widening join located about 30 such points, and
three things made those locates costly.

- **No hardware enclosure.** The cosine of 5 degrees is a root of a degree 12
  polynomial, kept with its isolating interval as its cached hardware
  enclosure. That interval reached past 1, so the sine `sqrt(1 - cos^2)` had
  no finite enclosure, and neither had any coordinate built on the angle: the
  sample points showed `y` in `[-inf, inf]`. Hardware filters and the
  interval stage of each sign decided nothing for these models.
- **No box for cone and cylinder faces.** Plane faces and spline patches had
  hardware boxes. Cone and cylinder faces had none, and `containing_faces`
  applied only the spline nets. A point 12 units from the post's cap was
  located on the cap exactly.
- **Costly exact probes on a cone with no rational definition.**
  `probed_region::locate` followed planes through the point. Their sections
  have coefficients in the point's field, and each try reduced a polynomial
  system per boundary carrier: 6M to 43M a try, five or six misses before a
  hit, about 185M a point. One sample on the frustum's top circle had a
  1,185-node definition over `cos 5` with four square roots, and one sign
  decision on it took 900M and was refused.

## Changes

- `angle.rs` refines a copy of the cyclotomic cosine root to width `2^-64`,
  charged to the angle's own allowance, and the `Real` takes that interval as
  its hardware enclosure (`Real::from_algebraic_within`). The root keeps its
  isolating interval, so exact refinement takes the same steps as before. The
  angle costs 994,814 units instead of 951,849.
- `graph.rs` gives cone and cylinder faces a hardware box, and
  `containing_faces` now applies every face filter before an exact locate.
  Every point of a ruled face lies on a ruling whose part in the face ends on
  the boundary or, on a cone, at the apex, so the face lies in the convex hull
  of its boundary and the apex. When the boundary's box misses a cone's axis,
  the boundary leaves out some direction about the axis; the bounded face can
  then hold none of the cone's ray in that direction, so it cannot reach the
  apex either, and the boundary alone bounds it. A circle arc or a plane
  section of a cone, cylinder or sphere is a conic arc. One that turns less
  than half a turn lies in the triangle of its ends and the meeting point of
  its end tangents (`conic_triangle`); the three products that test this are
  in the function's documentation. The box is filled in hardware arithmetic
  from the cached enclosures, like the plane box, so it costs no work and does
  not depend on which thread fills it.
- `probed_region.rs` places a point of a cone face with no rational
  definition along the ray from the apex through the point, which lies on the
  cone. Each boundary carrier then meets a ray. The nearest transverse
  crossing away from the apex, or else towards it, places the point. A ray
  that meets no boundary arc places it outside, since the bounded face cannot
  hold the unbounded ray.

Each change is needed. With the first two but without the ray probe, both joins
still ran out and the slot took 21,163,007 units.

## The 5 degree cases

Build work at the 100,000,000 allowance, from
`cargo test --release -p catallax-features --test extrusion_options five_degree -- --nocapture`.
The base is the number-field branch at `8229d093d`.

| Case | Base | This branch |
| --- | ---: | ---: |
| Window cut through the widening frustum | 10,602,120 | 5,387,371 |
| Slot past a bore, up to the widening frustum | 24,693,530 | 8,021,567 |
| Post up to the widening frustum | 14,558,320 | 7,819,955 |
| Post up to the narrowing frustum | 14,669,632 | 7,934,406 |
| Post joined to the widening frustum | runs out at 100,000,000 | 58,964,878 |
| Post joined to the narrowing frustum | runs out at 100,000,000 | 59,491,087 |

The join test checks each joined body's volume against the frustum's closed
form plus the post's. The same work comes out with one kernel thread and with
the default thread count, and after merging main at `db6acb1d5` and at
`7ce79e9f4`.

## Measurements

The base `8229d093d2dd2fea1f71e1391c09098cc99d15c8` against this change at
`3c1c1783b`, before it was rebased onto main, on a shared build host, by the
procedure of [the number-field page](number-field-zero-tests.md#rerun).

**Census controls.** All 822 published Phase 6 passes, opening and export, at
the default 20,000,000 allowance and uncapped. Every outcome and every charged
and total work counter is the same; the totals are those of the number-field
page. Three records differ only in import diagnostics that are not charged:

- `00009819` resolves one more source intersection check. It was unresolved,
  refused after 704,796 units of its attempt allowance, and is now checked
  with no crossing in 595,501 units; two more pairs are attempted, with 61
  left unattempted instead of 63.
- `00005046` and `00008051` spend 999,948 units instead of 999,925 on an
  intersection check that stays unresolved.

**Rounded STEP probe.** `rounded_step` writes the same `work.txt`,
`answer.step` and `answer.txt` on both: 193,870 units.

**Deep capability suite.** 607 job variants. No kernel outcome, refusal code
or check verdict changed, and no measured value moved. 53 variants changed
work, all down: `F4-cone` from 658,643, 670,763 and 1,357,953 units to
604,421, 614,961 and 1,161,416; `F5-positive` and `F5-negative` by 4 to 7
percent in their base and scaled poses; 46 more by up to 2.7 percent. Total
kernel work fell from 6,359,251,421 to 6,358,785,687 units.

**First-hit baselines.** `end_condition_baseline` pins main's build work
with face and STEP signatures. Build work falls on 20 of its rows, by 4 to
1,300 units, and every signature is unchanged; the fixture records the new
work.

## Tests

`angle.rs` checks that sine, cosine and tangent at eight cyclotomic angles
have hardware enclosures narrower than `10^-12` that hold their values.
`graph.rs` checks that `misses_line` claims a miss only when no point of the
line is in the box, also when a direction may be zero; that a short circle arc
and a hyperbola arc lie in their triangles while the long arc and reversed
tangents get none; and that a frustum's full side face keeps the apex in its
box. `extrusion_options.rs` builds both joins inside 100M and checks their
volumes.
