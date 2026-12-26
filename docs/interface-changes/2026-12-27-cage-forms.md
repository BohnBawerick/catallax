## 2026-12-27: smooth forms from a cage

Pieces: shapes; the recipe and feature crates; command line

Change: Recipe format 6 adds `form` ([RECIPE.md section 4.28](../RECIPE.md#428-form)): one closed body of bicubic spline faces from a cage of four-sided faces.

- recipe: `Operation::Form { cage }`, `Role::Form { face }` and the types `Cage`, `CageMirror` and `CageAxis`.
- shapes: a new module `form` with `FormCage` (a legal cage), `FormLayout` (what follows from the faces alone), `FormSurface` and `FormFace` (binary64), `ExactFace` (rational) and `skin_crossing`, which looks for a place where a closed skin of spline faces meets itself.
- features: a new module `form` with `form_surface` for drawing, `form_solid` for the checked solid, `form_cage` and `form_crossing`. The numerical evaluator builds the step.
- command line: a recipe that stops at `form.requires-numerical-evaluation` goes to the numerical evaluator, as one that stops at a bend does.

New refusals: `form.cage`, `form.not-closed`, `form.face-sides`, `form.point-faces`, `form.mirror`, `form.crosses-itself` and `form.requires-numerical-evaluation`.

Why: ROADMAP 8.9 builds organic parts from a control cage. See [the evidence](../evidence/cage-forms.md).
Migration: none for saved recipes. `Operation` and `Role` gain a variant each; code that matches them without a wildcard names it.
