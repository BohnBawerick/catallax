## 2026-12-28: Contacts along old edges are listed, bodies fall apart at contacts, and strips have a limit

Pieces: features, import, SolidDraft

Change, on bodies with stored tolerances:

- `TolerantEvaluation::touches` and `EditSolid::touches` also list a contact along an edge that was there before, such as a bore that touches an older bore along that bore's own seam.
- A cut or an intersection that leaves two parts of a body joined only by a wall of no thickness gives two bodies. A bore as wide as its block gave one body that touched itself, and gives two, as the exact way does.
- A round or bevel whose strip rests nowhere on a wall beside its edge refuses with `fillet.radius-too-large` or `chamfer.tolerant-clearance`. It was cut off at the wall's far border and given out as a result.

Why: each gave a shape or a report that was not true.

The rules are in [RECIPE.md section 4.18.3](../RECIPE.md#4183-steps-after-a-part-that-is-not-exact).

Results that change: rounds and bevels wider than a wall beside their edge refuse where they built. A size up to the wall's own height still builds.

Migration: an application that looks for coincident edges of one body to find such contacts, or that checks by itself whether a strip ends on a face, can read `touches` and the refusal code.
