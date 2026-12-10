# Kernel case lists from SolidCraft

`lists.py` writes the P2 case lists for phase 6 steps 6.3, 6.2 and 6.9. See
the [evidence page](../../docs/evidence/p2-case-lists.md) and
[its data](../../docs/evidence/p2-case-lists.json). The owner agreed the original
proposal on 10 December 2026.

```sh
python3 -B tools/kernel-cases/lists.py
```

The script fetches the case records, blend operands and extent test source
from SolidCraft at a pinned commit. It removes the scratch checkout after
reading the data.

## Kernel cases

The 370 fillet and chamfer cases and 72 shell, offset and thicken cases come
from solidcore's `solidcore/crates/solidcore/tests/kernel_cases` corpus.

Curvature-continuous blends and traced variable-radius fillets go to 6.13.
Without a blend trace, the script uses G2 or curvature wording to identify
curvature-continuous cases. The evidence marks the missing trace.
A judgement can route an app-only pick test to SolidDraft.

For each traced blend, the script reads the selected edges and their incident
faces from the saved operand. Copies and tagged bodies keep the source
topology. A round with a spline contact face goes to 6.2. A planar spline
control net describes a plane. The analytic-face judgements identify
carriers from the operand geometry, including the degree-one loft between
coaxial circles, the conical chamfer, the toroidal rounds at circular
shoulders, and the cylindrical cove extruded from a circular arc.

A circular rim between a plane and a cylinder has radial and axial setbacks
under RECIPE 4.6. The points at those setbacks lie the specified distances
from the original edge, so the local bevel agrees when the donor uses the
same distances. A volume still needs a matching construction with its end
trims, continuations and overlapping cuts accounted for.

When the final Boolean body is absent, a judgement can point to
a saved operand edge whose contact survives at the selected location. The notch,
cross-hole and boss cases use the far side of the preserved top rim, away
from the Boolean tool. That witness identifies a contact without establishing
the final topology. Cases with incomplete contacts stay deferred.

The script counts each picked edge once. At shared vertices it checks for a
continuation around a common face with matching tangent contacts before
assigning a corner reason. It defers volumes for unresolved junctions,
unverified curved setbacks, distance-angle chamfers, and donor refusals.
`judgements.json` records other differences and why a closed-form volume
applies to Catallax. A proposed volume requires that justification, a
formula in `lists.py`, and no deferral reason. The generator evaluates the
formula from the case dimensions using double precision. Cases deferred
for a numerical volume need a Catallax value and error bound.

Shell judgements account for the inner rounds at concave kept edges and the
rims at open faces under RECIPE 4.7. Thicken judgements account for how the
face-normal sweeps meet at seams under RECIPE 4.9. Offset Face, Replace Face,
Move Face and Delete Face belong to 6.7.

## Extent tests

The 6.9 list includes all 100 test names from
`crates/engine/src/extent_tests.rs`. The evidence page keeps any suggestion
to drop or split a test as a note beside its name.

## Moving the pin

Update `SOLIDCRAFT_COMMIT`, review the input changes, and update the
judgements and counts as needed before running the generator. A judgement
must name a case at the pin, and each shell case needs a judgement.
The generator marks both outputs as agreed only when the source revision and
generated case data match the 10 December proposal.
`tools/checks/test_p2_case_lists.py` checks proposal sizes, worked blends
and the rendering of the committed data. Its pinned inputs cover a cone
from a degree-one loft of two coaxial circles, a loft of two fit-point
spline profiles, and a split sphere-plane rim.

## Licences

See the [third-party attribution](../../docs/THIRD-PARTY.md#solidcraft-and-solidcore-case-collections)
for donor sources and licence terms.
