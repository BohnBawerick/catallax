# P15: a screw sweep, and the P8 thread on its boss

Phase 6 item P15, kernel half, step 6.5, second batch. P15 is not complete:
the P8 thread now builds on its boss, and the last union of P8, where the
spring passes through the plate, still refuses. The SolidDraft half is a
later task. RECIPE sections 4.11 and 4.11.2 state the rules.

The last union builds since the third batch:
[p15-spring-junction.md](p15-spring-junction.md) has its measurements and
the properties path. The sections below record the second batch as it
merged.

## Where the result lives

A helix has no exact algebraic form, so a screw sweep is not an exact
application body. It is built by the numerical sweep builder of RECIPE
4.11.2, `catallax_app::numerical_sweeps::build`, and nowhere else. The exact
evaluator reports `sweep.screw-path` for it.

- The wall is a set of rational patches. Each span is an exact circular arc,
  and the only approximation is the rise along the axis. The builder proves a
  bound on the distance between the wall and the authored screw surface at
  the same angle and reports it as `proved_wall_bound_mm`. For the P8 thread
  at 0.01 mm the bound is 0.000704 mm with nine spans a turn.
- Booleans run exactly on those patches, as for the other numerical sweeps.
  Their answers are exact about the fitted body, not about the helix.
- Numerical STEP writes the patches as rational B-spline surfaces and the
  body's tolerance with them. Display meshes the fitted body. Properties
  measure the fitted body, and are slow on these walls (see below).

## The screw orientation

`sweep.orientation` gains `"screw"`, read in `catallax-recipe/6` only, for a
path of one helix segment. The section turns about the helix axis by the
path's own angle. The rotation-minimising frame turns the section about the
tangent instead, so it cannot stand for a screw:

| Sweep of P8 | Turn about the tangent | End sections apart |
| --- | --- | --- |
| thread, 8 turns, pitch 1.5 | 85.9 degrees | 0.0244 mm |
| spring, 5 turns, pitch 3 | 50.5 degrees | 0.0240 mm |
| spring after the edit, pitch 3.5 | | 0.0322 mm |

Each distance is more than P8's 0.01 mm tolerance. Away from the ends the
two walls differ by 0.0003 to 0.0005 mm. The P8 recipe therefore uses
`"screw"` for both sweeps and has a new hash. P8 did not build before, so
no exact answer changes, and saved `rotation_minimising` recipes keep their
meaning.

## The P8 union gap

On main the thread sweep builds as a cubic fit and its union with the boss
refuses `intersect.parametric-surface`: a section curve of the boss
cylinder on one fitted patch has to be cut by the next patch, and no
solver does that. With the exact arcs the cylinder meets the thread along
rows of the patches, so a smaller exact-arc net does clear the gap, but the
union then needed work in the Boolean at eight more places, listed below.

Measured at 0.01 mm in a release build on one thread:

| Step of P8 | Main | This change |
| --- | --- | --- |
| thread sweep, admitted | 42.7M work, 238 faces | 6.8M work, 290 faces, 2 s |
| threaded = base and thread | refuses at 56.2M work | 35.4M work, 170 faces, 10 s |
| part = threaded and spring | not reached | refuses, see below |

On the threaded boss, preview and display take 68M work and 2 s, numerical
STEP 15M work and under a second. Properties exhaust a 400M allowance after
two minutes: the integrator's fast path needs weights that depend on the
profile parameter alone, and these walls have weights in both parameters.

## What the union needed

- [rational_patch/section.rs](../../crates/catallax-shapes/src/rational_patch/section.rs):
  a cut equation that is a product of one factor in each parameter gives its
  section as whole rows, with no cell search.
- [curve_pair/patch/wall.rs](../../crates/catallax-boolean/src/curve_pair/patch/wall.rs):
  the screw builder records each row on its patches. A carrier on one patch
  of such a wall meets another patch of it only along shared rows.
- [carrier_bounds/patch_net.rs](../../crates/catallax-boolean/src/carrier_bounds/patch_net.rs):
  control nets, halved as needed in outward-rounded hardware intervals,
  prove that a point, a ray, a box, a surface or another patch misses a
  patch. They charge no work and never claim a meeting.
- [containment.rs](../../crates/catallax-boolean/src/containment.rs): a point
  is classified against a body with such a wall by a ray the nets prove
  clear of every wall patch, or by a ray aimed at a known point of one patch
  and proved to cross it once.
- [rational_patch/query.rs](../../crates/catallax-shapes/src/rational_patch/query.rs):
  a patch that is a profile turned about an axis gives up a point's
  parameters one at a time, through a polynomial in the turning parameter
  alone, where the general path eliminates between two equations of degree
  2 by 2.
- [points.rs](../../crates/catallax-boolean/src/points.rs),
  [imprinting.rs](../../crates/catallax-boolean/src/imprinting.rs): a whole
  wall patch gives its middle as an interior point and keeps its boundary
  when the cuts follow its rows.
- [store.rs](../../crates/catallax-shapes/src/store.rs): a patch is told
  apart from an analytic surface by a corner off it, and from another patch
  by a corner outside the other's control box.
- [general_sweep/meridians.rs](../../crates/catallax-features/src/general_sweep/meridians.rs):
  the boss wall around the thread has two rings and a loop that winds eight
  turns, so it has no single sheet of parameters. It is cut along two
  meridians through its own vertices before the numerical embedding. On
  main the numerical embedding refuses every face the cut selects, a
  cylinder face with a whole ring and three or more loops, in `close_band`
  of [numerical_embedding/rings.rs](../../crates/catallax-features/src/numerical_embedding/rings.rs)
  with `features.numerical-embedding-unsupported`, "a complete native band
  needs two winding boundaries". The cut therefore changes no body that
  built before. Before the cut was added, the threaded boss itself refused
  there with that code.

## What still refuses

The last union of P8. The spring starts inside the plate, so the plate's
top face cuts 16 wall patches at an angle, along curves that are not rows.
The intersect stage of that union completes in 78M work and 20 s. The
imprint stage then exhausts the fixed 4096-cell sampling allowance on the
plate's top face (`boolean.sampling-budget`). With that allowance raised in a
scratch build, one cell of that face took 43M work and 14 s, and the next
reserved more than 1.8G work in a two-equation solve. Classification, sewing
and the embedding of the section edges were not reached, nor was the edit.
ROADMAP lists this and the properties cost as follow-ups of P15.

Also not built: a radial law for a thread run-out, and turns that overlap,
which report `sweep.screw-turns-meet`. An ellipse section reports
`sweep.ellipse-profile`.

## Tests

- [p8_threaded_boss.rs](../../crates/catallax-app/tests/p8_threaded_boss.rs):
  the thread sweeps with its proved bound; the thread unites with the boss,
  admits and writes STEP, which refuses on main; a twist, meeting turns and
  a section plane off the axis each report their code.
- [screw_sweeps.rs](../../crates/catallax-recipe/tests/screw_sweeps.rs): the
  orientation reads in version 6 only.
- [turned_patch.rs](../../crates/catallax-shapes/tests/turned_patch.rs): a
  turned patch finds its own point's parameters and misses a point off it.
- `nets_exclude_only_what_misses_the_patch` in patch_net.rs: the nets
  exclude a lifted point, a ray beside the patch and a far plane, and
  exclude nothing that meets it.
