# P9 evidence: shells of a spline prism

Roadmap step 6.3, item P9, the spline-face half of "the agreed shell cases
with a spline face and an oblique cylinder build as checked solids". The owner
agreed the case list on 17 Dec 2026. It puts the Bezier arch prism of
[spline-cap-shell.json](../../crates/catallax-features/tests/fixtures/spline-cap-shell.json)
on it, shelled 1/2 with its arch kept and open at its end cap. A closed shell
left the list: its cavity is a void, which this construction does not build. The
list's other spline case, the revolved vase of P2, comes in a later change.

## The prism

A cubic Bezier from (0, 0) over (0, 4) and (4, 4) to (4, 0), closed by its base
and extruded 4 along z. The arch's tightest radius of curvature is 3/2, at its
top. The exact construction refuses every shell that keeps the arch, with
`distance.unsupported-envelope` ("retained spline prism sides need normal
offsets and finite rim envelopes"), and every nonzero offset, with
`distance.spline-offset-unsupported`. It still does.

## The construction

RECIPE [section 7.15](../RECIPE.md#715-distance-feature-coverage) states the
family and the argument. The section is convex, so the material farther than
1/2 from the sides is the section eroded by 1/2. Its boundary is the base's
offset, the line y = 1/2, and the arch's inward offset, trimmed where the two
meet. The arch's offset is the
[certified offset net](../SURFACE-BODIES.md#certified-spline-offset) of its
support, proved free of folds by the [fold test](../SURFACE-BODIES.md#fold-test),
fitted to nine tenths of rule T2's 1e-6 mm target: a cubic net of several
dozen spans. Its row on one cap level, extruded exactly, cut to the corners'
parameters and moved onto the corners, is the cavity's arch wall: one face.
The cavity is sewn into the prism through its open caps without a Boolean, and
the result is admitted as a numerical body. The kept arch is written as an atlas
of its own carrier, so the numerical STEP writer takes it.

## Witnesses

[test_spline_prism_shell.py](../../tools/step-regressions/test_spline_prism_shell.py)
builds each case through the verifier at the 20M application allowance. It
reads `answer.step` with OpenCASCADE's raw translator, without healing. Each
answer is one valid solid with one shell. The reference volume integrates the
exact offset curve in binary64 inside the test, sharing nothing with Catallax:
a section of 9.6 mm² and an eroded section of 4.500688 mm². On a 25 by 5 grid
of each fitted wall, OpenCASCADE's distance to the kept arch face, or the
test's own distance to the arch for the inset, is 1/2 within the stated bound.

| Case | Faces | OpenCASCADE volume (mm³) | Reference (mm³) | Largest wall error (mm) | Stated bound (mm) | Work used |
| --- | --- | --- | --- | --- | --- | --- |
| shell open at the end cap | 7 | 22.647590559 | 22.647590734 | 1.03e-7 | 8.70e-7 | 12,746,993 |
| shell open at both caps | 6 | 20.397246353 | 20.397246554 | 1.03e-7 | 8.70e-7 | 12,815,503 |
| inward offset by 1/2 | 4 | 13.502065235 | 13.502065085 | 1.03e-7 | 8.70e-7 | 12,387,488 |

The volumes agree within 2.0e-7 mm³. The stated bounds allow up to 3e-5 mm³
over the arch wall's 30 mm². The base wall is exact, with a bound of zero.

[spline_prism_shell.rs](../../crates/catallax-features/tests/spline_prism_shell.rs)
builds the same three cases through `evaluate_incremental_outcome`, the
application's build, at its 100M allowance. It checks the face counts, the
bounds and the names. A cavity face keeps `inner.of` its side, and an inset
face keeps its side's origins. On a grid of each atlas face it checks the
distance from the arch, found independently of the kernel, and it writes and
rereads the numerical STEP. It also pins two refusals. A closed shell would
leave a void, which a numerical body cannot hold. A shell of 3/2 reaches the
arch's tightest radius, so its offset is not proved free of folds
(`surface-body.offset-may-fold`).

## Limits

The family is convex sections of lines and polynomial Bezier spans, with every
side kept. A shell open at a side keeps its exact construction or refusal, and
a closed shell refuses. Arcs and ellipses in the section, nonconvex sections
and outward offsets need more construction.

The P2 revolved vase, also on the agreed list, needs a revolve of Bezier spans,
a cone point on its axis in numerical bodies and a nonconvex section. It comes
in a later change.
