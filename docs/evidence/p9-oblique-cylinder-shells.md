# P9 evidence: shells of an oblique cylinder

Roadmap step 6.3, item P9, the oblique cylinder half of "the agreed shell
cases with a spline face and an oblique cylinder build as checked solids".
The owner agreed the case list on 17 Dec 2026. It puts two shells of the
`oblique-cylinder` stock from the [fillet cases](../../parts/fillets/cases.jsonl)
on it: closed, and open at the flat base, both 1 mm thick.

## The stock

A cylinder of radius 5 and height 16, cut by the plane through (0, 0, 8) with
unit normal (336/625, 0, 527/625). The cap meets the wall along an ellipse.
Before this change the B-rep evaluator refused every shell of it: a closed
shell and the shell open at the base with `distance.cylinder-domain`
("noncoaxial or oblique cylindrical joins need a finite edge-pipe trim
arrangement"), from the convex circular skin.

## The construction

RECIPE [section 7.15](../RECIPE.md#715-distance-feature-coverage) states the
family: a cylinder between two planar caps at any angle to the axis, where each
cap crosses every generator and the caps do not meet inside the cylinder. The
solid is the cylinder's inside between the caps' insides, so the material
farther than 1 mm from the kept faces is the cylinder of radius 4 between the
kept caps moved 1 mm inwards. An open face stays where it is. That cavity is
again a capped cylinder. It is built directly with an exact circle or ellipse
at each cap and sewn to the input as a void or through the open cap, without a
Boolean.

The distance definition needs one more fact. From any point of the solid, the
segment to its nearest point on a kept support must not leave through an open
face, or the cavity needs a pipe about that face's rim. The B-rep proves this
from the face normals: an open cap must be perpendicular to a kept wall, a kept
cap must not lean over an open cap, and an open wall needs perpendicular kept
caps. Opening the oblique cap, the wall, or both caps still refuses, now with a
detail that names the pipe.

## Witnesses

The volumes have closed forms. A cylinder of radius `r` between two planes
has volume `pi r^2 h`, where `h` is the axial height between the planes on
the axis. The cap is 8 above the base on the axis. The cap moved 1 mm inwards
is `625/527` lower there, since the axis meets it at cosine `527/625`.

| Case | Closed form | OpenCASCADE volume (mm³) | Work used |
| --- | --- | --- | --- |
| closed shell | `200 pi - 16 pi (7 - 625/527) = 56376 pi / 527` | 336.07291734113505 | 345,417 |
| shell open at the flat base | `200 pi - 16 pi (8 - 625/527) = 47944 pi / 527` | 285.8074348836983 | 344,486 |
| inward offset by 1 | `16 pi (7 - 625/527) = 49024 pi / 527` | 292.2456133768233 | 227,303 |

[test_oblique_cylinder_shell.py](../../tools/step-regressions/test_oblique_cylinder_shell.py)
builds each case through the verifier at the 20M application allowance and
reads `answer.step` with OpenCASCADE's raw translator, without healing. Each
answer is exact and carries no marks. OpenCASCADE finds one valid solid with
valid faces. The closed shell has two shells. The test checks the plane and
cylinder face counts, two ellipses (one for the inward offset), the volume
within 1e-7 mm³ of the closed form, and points in the walls and the cavity.

[oblique_cylinder_shell.rs](../../crates/catallax-features/tests/oblique_cylinder_shell.rs)
checks the same answers in Catallax. It runs the topology checker, the measured
volume enclosure against the closed form, exact point classification and STEP
export without marks, and it pins the refusals that need a pipe.

The field compiler does not take this family. These shells refused before, so
no earlier exact answer changes.
