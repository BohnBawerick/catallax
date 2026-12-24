## 2026-12-24: steps on parts that are not exact are checked, and refuse what they cannot use

Pieces: 5, 8
Change: Booleans, holes, fillets and chamfers on a part with stored tolerances gain the refusal code `tolerant.check`: a line through the result does not match the bodies it was made from. A curve two faces share that cannot be used now refuses with `tolerant.section`, where it was left out. `tolerant.void` also covers a hollow that lies in two bodies that run into each other. This follows [the first fragment](2026-12-24-steps-after-a-tolerant-part.md); [the rules](../RECIPE.md#4183-steps-after-a-part-that-is-not-exact) are updated.
Why: some inputs gave a wrong solid with a good status.
Migration: none for signatures. Callers that show a reason for each code add one for `tolerant.check`.
