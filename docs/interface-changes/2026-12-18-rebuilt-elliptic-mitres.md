## 2026-12-18: exact rebuild of elliptic mitres, and the rebuild in open_step

Pieces: import, SolidDraft

Change: the exact reader's rebuild of rounded incidence (`build::derived`) also takes an elliptic arc on a curved face, such as the mitre where two rounds meet, from the exact intersection of its faces' carriers, and the builder builds the rebuilt ellipse. `open_step` builds a single solid once more with the rebuild when its strict build refuses, before tolerant admission. See the [evidence](../evidence/app-written-rounded-top.md#certified-reopening).

Why: a block with mitred rounds, as Catallax's exact writer writes it, reopened only as a numerical solid.

Migration: five of the 822 census controls (`00002421`, `00003676`, `00003906`, `00007944`, `00008470`) open as valid solids instead of repaired solids when the work allowance is unlimited, and their exports come from the exact STEP writer. OpenCASCADE reads each export as valid, with its source's counts and volume. Eleven more charge slightly more work for the same answer. Callers that pinned these tiers or export bytes need to update them.
