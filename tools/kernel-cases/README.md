# Kernel case lists from SolidCraft

`lists.py` writes the proposed P2 case lists for phase 6 steps 6.3, 6.2 and 6.9:
[docs/evidence/p2-case-lists.md](../../docs/evidence/p2-case-lists.md) and its data,
[p2-case-lists.json](../../docs/evidence/p2-case-lists.json). It fetches only the
files it reads from SolidCraft (<https://github.com/tangency-labs/solidcraft>) at a
pinned commit, into a scratch folder it removes afterwards. No case record is
copied into this repository. The evidence holds case and test names,
closed-form volumes, body counts and Catallax's own sorting.

```sh
python3 -B tools/kernel-cases/lists.py                     # fetch the pin and write
python3 -B tools/kernel-cases/lists.py --check             # fetch the pin and compare
python3 -B tools/kernel-cases/lists.py --solidcraft PATH   # read a checkout at the pin
```

The lists are proposals. The owner agrees them; nothing here marks a list
agreed.

## What it reads

- `solidcore/crates/solidcore/tests/kernel_cases/fillets/*.json`: 370 fillet and
  chamfer cases from solidcore's operation-level corpus.
- `solidcore/crates/solidcore/tests/kernel_cases/shell/*.json`: 72 shell, offset
  and thicken cases.
- `solidcore/crates/solidcore/tests/kernel_cases_known_failing/`: the cases
  SolidCraft lists as failing, for the SolidCraft column.
- `crates/engine/src/extent_tests.rs`: 100 extent tests.

Each corpus entry carries a closed-form volume, derived by hand from the
construction, or counts and an outcome. `lists.py` carries a volume over as
Catallax's expected value only where Catallax's recipe definition and the one
the derivation used agree.

## Fillet and chamfer rules

1. A case with no traced blend call is not proposed (`no-trace`).
2. A curvature-continuous blend, or a case named for G2, G3, G4 or curvature,
   goes to 6.13. So does a variable-radius fillet.
3. A case whose name or description mentions a spline or a loft goes on the 6.2
   list. Every other case goes on the 6.3 list.
4. The script adds a reason code when two picked edges share an end point
   (`corner`), when one call uses more than one size (`radii`), when a chamfer's
   name or description names a curved face (`chamfer-curved`), for a
   distance-angle chamfer (`chamfer-angle`), when SolidCraft expects a refusal
   (`refused`) and when the case has no closed-form volume (`no-closed-form`).
5. `judgements.json` adds reasons to cases the rules see as clean but whose
   description shows another Catallax rule at work: an event radius, a tangent
   end, a cliff, a chamfer continuation or overlapping runs.
6. A case with no reason is proposed, with its closed-form volume and body
   count as Catallax's expected values.

The picks show shared end points but not tangency, so a tangent join also gets
`corner`. The curved-face test reads words, so it can miss a curved face;
`judgements.json` adds the ones found by reading the cases.

## Shell and extent judgements

Every shell, offset and thicken case and every extent test has a hand
judgement in `judgements.json`.

A shell case is proposed only where its kept faces have no concave edge or
vertex and every open face meets the kept faces at 90 degrees or less inside
the material. Elsewhere Catallax's distance shell (RECIPE 4.7) differs from the
mitred offset the derivations use. Offset Face, Replace Face, Move Face and
Delete Face are direct edits for 6.7.

An extent test is proposed when RECIPE 4.1.2 gives its outcome: a solid as the
test computes it, or a refusal. RECIPE 4.1.2 stops each ray at the first hit on
the trimmed To face. Where SolidCraft ends a profile on the face's plane or on
its surface carried on, Catallax refuses, and the entry says so. Tests of
picks, saving, undo, construction geometry and old designs belong to
SolidDraft.

## Moving the pin

Change `SOLIDCRAFT_COMMIT` and, if the collections grew, `COUNTS`. Then run the
script, read every new or changed case, and add judgements. The script stops
when a shell case or extent test has no judgement, or when a judgement names a
case the pin does not have. `tools/checks/test_p2_case_lists.py` checks that the
page matches its data.

## Licences

solidcore's corpus is Apache-2.0. SolidCraft offers its tests under MIT OR
Apache-2.0, and Catallax uses the MIT terms. See
[docs/THIRD-PARTY.md](../../docs/THIRD-PARTY.md).
