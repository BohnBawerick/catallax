## 2026-12-28: Booleans, rounds and copies go on from any body with stored tolerances

Pieces: features, SolidDraft

Change: `boolean`, `fillet`, `chamfer`, `mirror` and `pattern` steps now run on a body made by a form, bend or twist, and on a body after a numerical fillet where its own construction has no answer: an intersection, a tool that has tolerances itself, a union with a tool of several lumps, and a copy of the body. They refused with `features.tolerant-input` before. The result is `EvaluationOutcome::Tolerant`, with a stated tolerance. See [the rules](../RECIPE.md#4183-steps-after-a-part-that-is-not-exact) and [the evidence](../evidence/rounds-over-many-faces.md).

Why: a smooth form could be made and then not cut or rounded.

Work: the pieces of a spline in a file that its own writer has just written are worked out only where something reads a point of them. A Boolean, round or bevel on a body with spline faces is charged less. No shape changes by it.

Refusals: a round whose ball cannot go on along a rim now refuses with `fillet.radius-too-large` and the place where it stops. Some of these refused with `fillet.tolerant-end` or `fillet.tolerant-support` before. The refusal for strips that do not meet, `fillet.tolerant-end`, names the place, the distance and the reason.

Migration: none in code. A caller that expected a refusal, or `EvaluationOutcome::Numerical`, after these steps has to read the outcome.
