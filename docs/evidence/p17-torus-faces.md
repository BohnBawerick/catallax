# Extrusions up to and from a torus face

SolidDraft's extrusion options (6.9) refused two cases on a ring of major
radius 30 and tube radius 10 about the z axis, as "Coming soon": a 2 by 2
column from 20 above the ring down to its tube, and a 4 by 4 square started on
the tube's underside. On main, a flat profile wall that is neither square to
the torus axis nor through it needs that plane's section of the torus, and the
intersector refused it with `intersect.traced-pair-required`. A start on a
stock torus took only a coaxial annulus. Both cases now build exactly.

## What changed

- **A plane's section of a ring torus.** On the torus circle at minor angle
  φ, of radius ρ = R + r cos φ at height r sin φ, the plane fixes the
  coordinate across the axis as x = base + slope sin φ. The section is then
  y = ±√((ρ − x)(ρ + x)): one square root of the minor angle with two
  factors, as for a cone whose axis is parallel to the torus axis. The
  existing cone and torus frame (`pair/cone_torus.rs`) now takes this law
  too, with the same quarter charts, domains and singular points. The
  intersector builds it in its traced pass only, so a Boolean still tries
  its trimmed-pair exclusion proofs first; pairs they separate keep their
  path and work. A Boolean takes that pass only when every face of both
  operands lies on a plane or a torus. A section meets another plane on the
  two planes' line, another torus through the general solver, and refuses
  any other surface quickly: the general elimination ran for minutes on
  these quartics against the cylinders of a filleted boss, in the clash
  assembly's tray and boss pair. Mixed parts such as that boss keep main's
  path and work. RECIPE section 4.1.2 states the rule, and the
  [interface change](../interface-changes/2026-12-18-traced-plane-torus-sections.md)
  records the new entry point.
- **Where such a section meets another plane.** The hit lies on the two
  planes' line, so it is a root of one quartic along that line rather than
  of three eliminated equations.
- **Which side of a trimmed torus face is material.** The fixed fan of 64
  meridian planes leaves gaps of tens of degrees about the axis, and the
  column's footprint lay in one. After the fan finds no transverse crossing,
  meridians aimed at the middle of each boundary loop and edge are tried,
  under the same exact checks.
- **The torus chart's omitted parallel.** A chart whose omitted tube
  parallel runs through the face could spend the whole 4096-cell sampling
  allowance before the fixed order reached a clear chart. When that
  happens, the charts are tried again, farthest from the boundary's
  vertices first, with a fresh allowance.
- **A start on a stock torus.** A profile other than a coaxial annulus takes
  the selected curved face path of RECIPE section 4.1.2a.

Each change runs only where main refused: the traced pass after the
untraced refusal, the aimed meridians after the fan failed, the second chart
pass after `boolean.sampling-budget`, and the start path after the annulus
declined. No exact answer, refusal or charged work changes on a case that
built before.

## The cases

The tests are in
[torus_limits.rs](../../crates/catallax-features/tests/torus_limits.rs). Each
ring is built twice, as SolidDraft revolves it (a circle of radius 10 about
`(30, 0)` in the front plane, turned a whole turn about z) and as a stock
`torus`. Every build passes the topology check with no marks; every face of
an extrusion carries the extrusion's start, end or side origin.

| Case | Main | After | Build work after |
| --- | --- | --- | ---: |
| 2 by 2 column up to the revolved ring | `intersect.traced-pair-required`, 121,211 | builds | 4,941,159 |
| the same, joined to the ring | refused | builds | 13,128,863 |
| 2 by 2 column up to a stock ring | `intersect.traced-pair-required`, 120,834 | builds | 4,940,614 |
| the same, joined to the ring | refused | builds | 13,123,876 |
| 4 by 4 square from the revolved ring's underside, distance 2 | `intersect.traced-pair-required`, 126,691 | builds | 7,955,374 |
| the same, joined to the ring | refused | builds | 35,517,749 |
| the same, distance -2 | `intersect.traced-pair-required`, 126,691 | builds | 7,955,374 |
| the same, joined to the ring | refused | builds | 38,877,748 |
| 4 by 4 square from a stock ring's underside, distance 2 | `features.unsupported-curved-limit`, 356 | builds | 7,955,032 |
| the same, joined to the ring | refused | builds | 35,512,911 |
| the same, distance -2 | `features.unsupported-curved-limit`, 356 | builds | 7,955,032 |
| the same, joined to the ring | refused | builds | 38,866,416 |
| 4 by 4 arm from beside a stock ring, up to its outside | `intersect.traced-pair-required`, 125,174 | builds | 6,856,749 |

## Witnesses

The volumes are checked against values computed outside the kernel.

- A column up to the tube: Simpson's rule on 400 steps each way of
  20 − h(x, y) over the column's footprint, where h is the closed-form height
  of the torus's upper sheet. The volume enclosure must hold that value
  within 1e-6, alone and as the ring's 2π²Rr² plus the column when joined.
- A square from the tube's underside: its end cap is the start cap
  translated by 2, so the boss's volume is exactly 32, which the exact
  enclosure must contain. Joined, the ring alone for distance 2 (the boss
  lies inside the tube) and the ring plus 32 for distance -2.
- The arm: Simpson's rule of 60 minus the closed-form outside radius of the
  tube over the arm's profile.

The intersector tests in
[cone_torus.rs](../../crates/catallax-intersect/tests/cone_torus.rs) trace
each section and check every piece on both supports: one oval for x = 3 on
the torus of radii 3 and 1, an oval on each side of the axis for x = 1, two
loops through one node where x = 2 touches the inner equator, an outer and
an inner loop for the tilted plane z = x / 10, and Villarceau's two circles
through two nodes for the bitangent plane z = 3x / 4 on the torus of radii 5
and 3. The plane y = 1/2 meets each loop of the z = x / 10 section twice.

## Work

The new paths run only where main refused, so no build that passed on main
charges more. One refused case now refuses differently: a column swept along
`(0, 1, -4)` has two walls at an angle to the torus axis. Main refused it
with `intersect.traced-pair-required` at 96,550 units. It now reaches the
Boolean arrangement and exhausts the 100,000,000-unit allowance, in about a
tenth of a second, where two such walls meet on the torus. That case stays a
limit of this change; it is not among SolidDraft's cases.
