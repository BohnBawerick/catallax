# One way to work out a point of a curve or surface

Measured on 28 December 2026 on GitHub's Linux runners, release builds, against main at `1a49630e0`.

- **Root cause.** A point of a spline was worked out in ten places, each with its own search for the knot span, its own basis functions and its own way to look for a nearest point. Most of those searches began from a grid of starts, so a narrow part between two starts stayed unseen. Two places could also give one point different last digits.
- **Class.** Every curve and surface that ordinary binary64 numbers are asked about: opening, edits, drawing, hidden lines, the skin the feature finder reads, fits and measured gaps. Exact and interval evaluation, which proofs use, is unchanged.
- **Method.** [`catallax_shapes::binary64`](../../crates/catallax-shapes/src/binary64.rs), about 2,300 lines:
  - Basis functions by the Cox-de Boor recurrence, and derivatives of a quotient (Piegl and Tiller, *The NURBS Book*, 1997, algorithms A2.2 and A4.4). A knot keeps what its rounding left out, so a very narrow span keeps its width.
  - A nearest point by branch and bound over Bézier pieces. A piece is left out once a bound from its control points shows it has nothing nearer (Chen, Xu, Yong, Wang and Paul, *Graphical Models* 71, 2009). The piece round the point itself is closed by a bound on how its slopes turn. A search that meets its limit says by how much another point could still be nearer.
  - Closed forms for the plane, the round surfaces and the conics.
- **What it replaces.** The importer's native, chart and compiled evaluators and their seeds; the point and foot code of the edit, the opening, the fits and the measured gaps; the Boolean's and the deformation's own spline code; the display's and the hidden lines' evaluators. The code is about 5,200 lines shorter. [`test_one_evaluator.py`](../../tools/checks/test_one_evaluator.py) runs with `ci/run fmt` and fails when a replaced file comes back or other code works out a spline from its knots.

## Against exact arithmetic

[`crates/catallax-shapes/tests/binary64.rs`](../../crates/catallax-shapes/tests/binary64.rs) compares every kind with the exact evaluator at random places.

| Kind | Compared with | Held to |
| --- | --- | --- |
| Plane, cylinder, elliptic cylinder, cone, sphere, ring, ring over its own axis, in turned and far positions | exact points and slopes | twice the rounding it states for the point, 1e-13 for slopes |
| Spline surfaces of degree 1 to 30, with and without weights | exact points and slopes | the rounding it states for the point, 1e-12 for slopes |
| Lines, circles, ellipses, and spline curves of degree 1 to 40 | exact points | a few units in the last place, or the rounding it states |
| Any part of an ellipse, hyperbola or parabola as a spline, 12,000 random parts | the conic's own form, and its ends bit for bit | 1e-12 |
| Nearest points of all of these, and of a curve swept or turned | the least distance over a grid of up to 57,600 places | no grid place is nearer |

## The 422 public files

Every file was opened, drawn, saved, opened again and edited in up to a dozen ways by both builds. OpenCASCADE 8.0 measured each written body.

| | Before | Now |
| --- | ---: | ---: |
| Files that open | 422 | 422 |
| Time to open them all | 926 s | 914 s |
| Work to open them all | 3.62 billion | 3.63 billion |
| Files whose bodies are all saved, and opened again | the same | the same |
| Time to draw them all | 289 s | 32 s |
| Work to draw them all | 1.24 billion | 0.53 billion |
| Edits right or exact | 4,411 | 4,424 |
| Edits refused with a reason | 96 | 97 |
| Edits that run out of allowance | 51 | 37 |
| Edits whose volume OpenCASCADE reads otherwise | 66 | 66 |
| Time for the 4,478 edits both build | 9,368 s | 6,515 s |
| Work for them | 8.69 billion | 6.84 billion |

Drawing is nine times faster and edits a third. Some short edits of parts with many spline faces are slower: the worst are two cuts of `nir-193`, 1.6 s before and 3.0 s now, and two fillets of `fen-010`, 0.5 s before and 0.9 s now. The new search does more there: it also shows that nothing is nearer.

Freeform solids are cut, drilled, rounded and joined in [`form_edits.rs`](../../crates/catallax-features/tests/form_edits.rs) and built in [`forms.rs`](../../crates/catallax-features/tests/forms.rs). Their volumes are worked out another way in the tests, and all agree.

The display check compares 338 meshes of the project's own parts with main's. 337 are the same and one has other points of the same surface. Every other recorded answer, replay and STEP regression is unchanged. The recorded work of two tests went down: a blend by 29 units of 7.5 million, and the opening of a face with a rim between two arcs from 9,998 to 9,896.

## Every changed answer, by cause

| Answer | Files | Cause | Judged |
| --- | --- | --- | --- |
| 13 edits that ran out of allowance are now right | `aut-001`, `fen-004`, `gas-001`, `nir-008` (3), `nir-012`, `nir-017`, `nir-018`, `nir-156`, `nir-157`, `nir-215`, `nir-216` | The nearest point costs less work | Better. Each volume is within 1e-6 of OpenCASCADE's |
| One more is built, and OpenCASCADE reads its volume 3e-4 off | `tur-009` mirrored | The same | Not a fault: OpenCASCADE's own readings of this turned part lie between 12,411 and 12,421 mm³ |
| One more body is drawn | `az9-001` | Drawing it ran out of allowance before. It now takes 6.3 of the 20 million units | Better |
| Two parts are drawn 1.5 % larger | `nir-215`, `nir-216` | The old drawing used 19.8 of the 20 million units and has 6,506 triangles. The new one uses 5.0 million and has 28,442 | Better: 6,856.5 mm³ where the solid has 6,862.1. It was 6,757.2 |
| Two turned parts are drawn 0.04 % larger | `tur-004`, `tur-009` | Points on the surface instead of beside it | Better, nearer to OpenCASCADE's 12,411 to 12,421 |
| One part is drawn 0.006 % smaller | `nir-030` | Other points of the same surface, inside the drawing tolerance | Neither better nor worse |
| One fillet is refused | `nir-029` | See below | A loss |

**The lost fillet.** On `nir-029` the fillet's strip leaves a face at a shallow angle, beside a corner. The new build finds one more curve there that two faces share, 0.0009 mm long. It lies between two corners that a piece of an edge of 0.0000004 mm also joins. The Boolean orders the lines round a corner by their directions, gives two of them the same next line, and refuses. The old build did not find the short curve and went on. Nothing confirms its result: OpenCASCADE takes 6 % less material off for the same fillet. The step says where it stops. What fails is the order at a corner with lines this short, and that belongs to the step of the plan that rebuilds the Boolean.

## What stays

| Code | Why |
| --- | --- |
| Exact and interval evaluation | Proofs use it. |
| `catallax-trace` | Ported from SMLib and checked against it step by step. |
| `catallax-topology/src/numerical/surface/skin/carrier.rs` | Its foot is part of a bound with stated widths, from four starts on a Bernstein form. |
| `catallax-field/src/patch_distance.rs` | A distance bound with intervals. |
| Bernstein forms that bound or solve an equation | They place no point. |

The check lists each one with its reason.
