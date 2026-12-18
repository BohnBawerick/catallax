# Rounded incidence on curved faces

A STEP file holds decimals. Where a curved carrier meets another at points no decimal can hold, a writer can only round the edges and vertices there. A recess floor 7 mm from the axis of a radius 10 bar meets the bar along the lines x = ±√51. The exact writer writes those lines and their ends as 7.14142842854285, about 2e-17 mm off the cylinder.

The exact reader takes every decimal as an exact rational, so each rounded line and vertex missed the cylinder. Its incidence checks refuse any miss. Before they ran, its pair check spent the whole work allowance on the rounded geometry: point classification near the rounded corners raised its precision until the allowance ran out. Every such file refused, whatever the allowance.

## The rule

The faces' carriers define a solid. An edge is where its two faces meet and a vertex is where its edges meet, so their written coordinates are derived values. This is how [the architecture](../ARCHITECTURE.md) treats rounded coordinates.

While `apply_source` runs, [`build::derived`](../../crates/catallax-import/src/build/derived.rs) rebuilds such a solid on its carriers.

- A straight edge whose written line misses one of its two faces becomes the one component of the faces' carrier intersection that passes within 1 nm of both written ends. Each other component must be proven farther than 1 nm from an end. The rebuilt line runs the way the written one runs.
- An elliptic arc on a curved face, such as the mitre where two rounds meet, becomes the one ellipse of its faces' carrier intersection that passes within 1 nm of both written ends, with the same proof for the other components. It turns about its plane's normal the way the written ellipse does. Its semi-axes need not be decimals: two rounds of radius r meet in a mitre with the semi-axis r√2.
- Each vertex on a rebuilt edge, or off one of its written edges, becomes the one point within 1 nm of the written vertex where an incident edge meets an incident face that does not hold that edge.
- Every rebuilt vertex is then proved, exactly, to lie on all its edges and all its faces.
- 1 nm is the architecture's near-coincidence limit. Distances are decided on 128-bit enclosures, and a distance the enclosure cannot place on one side of 1 nm leaves the solid as written.

The pair check and the builder both read the rebuilt geometry. A face with a rebuilt vertex or edge is checked on its built geometry rather than its written polygon, and its box grows by 1 nm. Pair verdicts kept for an opening record whether rebuilding was on.

Only what no recorded repair reads is rebuilt.

- Every rebuilt edge and vertex touches a curved face. Planar misses keep the planar incidence repair, which records its change.
- Only straight edges and elliptic arcs are rebuilt. A rounded circle, such as a rim that the cylinder radius refit reads, is left as written.
- A solid that the binary-noise cleanup alone would bring onto its carriers is left to that cleanup, which records its change. Its retry rebuilds any miss the cleanup leaves.
- A solid with spline edges, a closed ellipse on a curved face, spline faces, vertex loops, or a miss on a seam is left as written. A closed ellipse has one vertex, which cannot choose between two components that cross near it.

Rebuilding changes nothing the file defines, so the import record gains nothing and the result is exact. The tolerant opening, `open_step`, rebuilds only when its strict build of a single solid refuses. It then builds that solid once more with the rebuild, before it turns to tolerant admission; see [app-written rounded top](app-written-rounded-top.md).

## Tests

[`rounded_step_incidence.rs`](../../crates/catallax-app/tests/rounded_step_incidence.rs) builds each part from a recipe as SolidDraft does, writes it with SolidDraft's export options and reads it back through `apply` within a 100 million work allowance. It checks that the import has no repair record or derivative, the face count, that every original carrier, curve and vertex is proven coincident with one of the reopened body's, and the volume.

| Part | Irrational meeting | Work to reopen | Faces |
| --- | --- | ---: | ---: |
| Radius 10 bar, recess floor 7 mm from the axis | x = ±√51 | 3,295,436 | 6 |
| The same recess along the whole bar | x = ±√51 | 1,269,430 | 4 |
| Keyway 6 mm wide, floor 8 mm from the axis | y = √91 on the walls; the floor meets the bar at rational points | 4,757,482 | 8 |
| Plate with a radius 10 boss and a side pocket 7 mm from the boss's axis | x = 20 ± √51 | 3,470,588 | 11 |
| 35 x 25 x 25 block with rounds of radius 2 on its four top edges | elliptic mitres with the semi-axis 2√2 | 613,253 | 10 |

Unit tests in `build::derived` cover the rebuilt points and lines of the first part's file, that nothing is rebuilt outside a scope, that a bar whose rational floor corners are written with binary noise is left to the cleanup, and where written points lie against an exact mitre.

## Independent check

OpenCASCADE 8.0.1 (cadquery-ocp 8.0.1.1) read each written file, with `BRepCheck_Analyzer` on the shape and on every face and edge, and adaptive volume properties.

| Part | Valid | Faces | OpenCASCADE volume (mm³) | Catallax volume of the reopened body (mm³) |
| --- | --- | ---: | ---: | ---: |
| Bar, floor 7 mm from the axis | yes | 6 | 11,975.373 | 11,975.373 |
| Bar, floor 7 mm from the axis, whole length | yes | 4 | 11,384.375 | 11,384.375 |
| Bar with a keyway | yes | 8 | 12,344.622 | 12,344.622 |
| Plate and boss with a side pocket | yes | 11 | 21,987.686 | 21,987.686 |
| Block with mitred top rounds | yes | 10 | 21,775.059 | 21,775.059 |

Each OpenCASCADE volume lies within Catallax's enclosure of the reopened body's exact volume, which is also the original part's.

Main refuses the first four files under the same 100 million allowance with `SelfIntersectionNotVerified`, its allowance exhausted in the pair check.

## Census controls

All 822 published Phase 6 passes ran through the census observer on main `1e65ba4bc68e9a50d16d998578999a8630eb1274` and on `4988483e066dac5f3ff2f4a769a3448fd161d4e4`, at the default allowance of 20 million and at `u64::MAX`. Every response was identical, work included. The observer opens through `open_step`, which does not rebuild, so this shows that the shared checks and builder answer as before without a scope.

| Work allowance | Identical responses | Charged work, main | Charged work, this change |
| --- | ---: | ---: | ---: |
| Default (20 million), opening | 822 / 822 | 2,396,368,926 | 2,396,368,926 |
| Default (20 million), export | 822 / 822 | 358,633,136 | 358,633,136 |
| Uncapped, opening | 822 / 822 | 1,537,763,874,202 | 1,537,763,874,202 |
| Uncapped, export | 822 / 822 | 532,094,708 | 532,094,708 |

The rerun follows the [circular hole nesting procedure](numerical-circular-hole-nesting.md#rerun-procedure); the observer now takes `--work-limit=N`, so it needs no patch.

The later rebuild in `open_step` changes five of these controls, which open uncapped as certified solids; see [app-written rounded top](app-written-rounded-top.md#certified-reopening).

## Not covered

- `open_step` still reads the first four parts as surface bodies. Under 100 million work, its file admission spends the allowance in the pair check before the strict build and its rebuild run, so direct face edits on them still refuse.
- An oblique cut through a whole cylinder writes its section as a closed ellipse, which is not rebuilt.
- A recess whose hole crosses the cylinder's seam also needs the seam chain rule of #899.
