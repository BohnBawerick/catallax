# P5 app half: countersinks beside parallel walls

Phase 6 item P5, step 6.4. SolidDraft's countersink scenario refused on
Catallax main with `intersect.trace-native-window`. This change builds it
exactly, along with the general cases behind it: a cone beside a parallel
cylinder wall, and two cones of one angle with parallel axes.

## The scenario

The scenario is a 60 x 40 x 5 plate with two countersinks, a boss of radius
8 and height 10, and a third countersink. A 90 degree countersink then
goes into the boss end, 6 from the boss axis. Its cone mouth has radius 4,
so it reaches 10 from the axis and cuts the boss wall. The countersink and
the boss have parallel axes. The cone also meets the earlier countersink's
cone, again with parallel axes and the same slope.

Main refuses the first pair. Its traced cone/cylinder plan only has a
native window for axes at right angles, so a parallel pair stops with
`intersect.trace-native-window`. With that pair answered, the second pair
refuses with `intersect.traced-pair-required`: no plan covers two
non-coaxial cones.

## What changed

- **A cone beside a parallel cylinder.** Put the frame on the cylinder axis
  at the apex height, with `e1` toward the apex at distance `d` and
  `e3` along the cone axis. Subtracting the cylinder's equation from the
  cone's leaves `s^2 z^2 = R^2 + d^2 - 2 d x`, linear in `x`. On the
  cylinder circle `x` runs over `[-R, R]`, so for an apex off the wall
  the meeting is one closed branch over the whole circle. It is the
  one-sheet form of the cylinder/sphere chart, and both frames now share
  its four quarter charts
  ([chart.rs](../../crates/catallax-intersect/src/chart.rs)). The plan is
  `parallel_cone_cylinder` in
  [pair/conics.rs](../../crates/catallax-intersect/src/pair/conics.rs). An
  apex on the wall makes the branch pass through the apex; that pair keeps
  its refusal.
- **Two parallel cones of one slope.** Their equations differ by an affine
  function, so the pair meets in a conic of the plane it defines.
  `parallel_cones` cuts the first cone by that plane with the existing
  plane/cone plan and keeps the conic only on the second cone's nappe.
- **Only on the traced path.** Both plans answer only the traced pair. The
  Boolean asks for it only after the plain pair refuses and the trimmed
  faces' boxes fail to part the pair, so parts that build today keep their
  path and their work. Each plan first tests whether the axes are parallel
  on outward-rounded enclosures, which charge nothing, so traced pairs
  with axes visibly apart pay no work for it. Curve queries on the new branches read the traced
  plan when the plain plan leaves the pair to tracing
  ([query.rs](../../crates/catallax-intersect/src/query.rs)).
- **Callers that hold a branch.** Point classification and sewing ask where
  an existing branch's two supports meet, to collect its singular points.
  They now call `intersect_branch_supports`, which answers these two pair
  kinds from the traced plan
  ([curve_pair.rs](../../crates/catallax-boolean/src/curve_pair.rs),
  [sewing.rs](../../crates/catallax-boolean/src/sewing.rs)).
- **Rays through a cone apex.** A classification ray can pass through the
  apex of a countersink cone, where the support has no tangent plane.
  Locating that hit on the face could refuse, and the refusal ended the
  classification. Such a ray now gives way to the next direction
  ([containment.rs](../../crates/catallax-boolean/src/containment.rs)).
  The check runs only after a refusal.

## Tests and independent witnesses

[parallel_cones.rs](../../crates/catallax-intersect/tests/parallel_cones.rs)
checks the new plans directly. Five cones beside a radius 8 cylinder, with
apexes inside and outside the wall, opening up and down, in both argument
orders, each give one closed branch. The shared `check_trace` helper
checks that the traced pieces join up, stay on both equations and run along
the first surface's normal crossed with the second's. Parallel cones of one
slope give a hyperbola branch side by side and an ellipse between an upward
and a downward apex, both oriented the same way. Cones whose conic lies on
the other nappe are disjoint. Unequal slopes and an apex on the wall keep
their refusals.

[hole_neighbours.rs](../../crates/catallax-features/tests/hole_neighbours.rs)
builds the parts. Each body passes the model check and carries no marks.
Its volume enclosure is at most 1e-6 wide and holds an independent value
to within 1e-9. Each probe point agrees with both the exact classifier and
the independent field. The independent values come from mpmath at 40 to 50 digits,
integrating the area of each hole's cross-section over its height, with
the circle-overlap area in closed form:

| Part | Independent volume |
| --- | ---: |
| SolidDraft's countersink scenario, as SolidDraft writes it and from solids | 13472.321415862962433 |
| Two 90 degree countersinks 6 apart, in one feature and one after the other | 11840.505598129563267 |
| The same countersinks 8 apart, mouths touching | 11837.684379564527349 |
| A plain hole through a frustum boss's wall | 13946.919845035816156 |
| A hole meeting both bevels of a collar, 21/2 from its axis | 3960.762306088196772368338 |
| The same hole at 10, touching each bevel at one point | 3782 pi / 3 |

The collar rows replace `a_hole_meeting_a_bevel_keeps_its_typed_refusal`,
which pinned `intersect.trace-native-window` for these parallel holes. The
skew hole in that test still refuses with `intersect.trace-native-cover`.
No exact answer that main gave changes: each of these parts refused on main.

## Main against this change

Each part built from a recipe in a scratch probe test, under a 400M
allowance, release build on the build station:

| Part | Main | This change |
| --- | --- | --- |
| Scenario, as SolidDraft writes it | refuses `intersect.trace-native-window` at 156,530 work | builds in 1,435,566 work |
| Scenario from solids | refuses `intersect.trace-native-window` at 175,153 | builds in 1,541,517 |
| Scenario from solids, before the last countersink | builds in 161,304 | builds in 161,304 |
| Two countersinks 6 apart, one feature | refuses `intersect.trace-native-window` at 23,905 | builds in 718,078 |
| The same, one after the other | refuses `intersect.trace-native-window` at 23,905 | builds in 718,078 |
| Two countersinks 8 apart, mouths touching | refuses `intersect.trace-native-window` at 23,905 | builds in 289,655 |
| Plain hole through a frustum boss's wall | refuses `intersect.trace-native-window` at 73,901 | builds in 437,513 |
| Countersink through a frustum boss's wall | refuses `intersect.trace-native-window` at 74,825 | refuses `intersect.traced-pair-required` at 75,434: the cones' slopes differ |
| Oblique countersink into a rod | refuses `intersect.trace-native-window` at 5,906 | the same |
| Countersinks at right angles into a rod, straight and tilted | exhaust 400M | the same |

## Other done-when parts

- **Equal-radius crossing cylinders build.** They already did on main and
  still do: [equal_crossing_fillets.rs](../../crates/catallax-features/tests/equal_crossing_fillets.rs)
  unions radius 8 cylinders with crossing axes before filleting them. It
  passes at this head.
- **The SSI corpus quadric rows lose no answer.** The corpus runner
  ([tools/ssi-corpus](../../tools/ssi-corpus/README.md)) ran on main and on
  this change. All 119 pairs in all four poses give the same outcome,
  refusal code and work. As given, both score 68 answered, 26 refused, 1
  wrong and 24 runner errors. The wrong pair, `c2n_quartic_contact_parabola`,
  is wrong on main too. `c2_cones_tangent_ruling`, the corpus's only cone
  pair, has crossing axes and still refuses with
  `intersect.traced-pair-required`. The runner calls only
  `intersect_surfaces` and `intersect_surfaces_traced`, so the later
  classification changes do not reach it.

## Census controls

All 822 published Phase 6 passes ran through the opening observer twice:
on main `ff8c9ca1234e`, and on main with this change and the P8 control
net change (#893) together. Each ran at the default allowance of 20
million and at `u64::MAX`. Each response records every body's admission,
tier and proof, every charged work counter and the SHA-256 of each
exported STEP file. No response changed, and no control's total work
changed.

| Work allowance | Identical responses | Controls with different total work |
| --- | ---: | ---: |
| Default (20 million) | 822 / 822 | 0 |
| Uncapped (`u64::MAX`) | 822 / 822 | 0 |

| Work allowance | Stage | Charged work, main and head | Total work, main and head |
| --- | --- | ---: | ---: |
| Default | Open | 2,385,393,892 | 13,528,005,319 |
| Default | Export | 358,424,116 | 4,399,876,098 |
| Uncapped | Open | 1,537,714,946,438 | 2,392,266,843,370 |
| Uncapped | Export | 531,787,472 | 6,497,755,117 |

Opening and export never reach the traced surface pairs or Boolean
classification, so equal work is the expected result. The rerun follows
the [hole nesting census procedure](numerical-circular-hole-nesting.md#rerun-procedure),
except that the observer now takes `--work-limit=N` itself. Its edit adds
only the refunded and uncharged counters to each response.

## Limits

- A cone and a cylinder whose axes are neither parallel nor at right angles
  still refuse with `intersect.trace-native-window`.
- Parallel cones of different slopes still refuse: their pencil has no
  plane.
- A countersink at right angles into a rod still exhausts its allowance in
  the native window, as on main.
- Classifying a point that is itself a cone's apex can still refuse:
  locating the apex on a face needs probes along the cone's rulings.
