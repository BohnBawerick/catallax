## 2026-12-27: smooth forms from a cage

Pieces: shapes; numbers; topology; the recipe and feature crates; command line

Change: Recipe format 6 adds `form` ([RECIPE.md section 4.28](../RECIPE.md#428-form)): one closed body of bicubic spline faces from a cage of four-sided faces.

- recipe: `Operation::Form { cage }`, `Role::Form { face }` and the types `Cage`, `CageMirror` and `CageAxis`.
- shapes: a new module `form` with `FormCage` (a legal cage), `FormLayout` (what follows from the faces alone), `FormSurface` and `FormFace` (binary64), `ExactFace` (rational) and `skin_crossing`, which looks for a place where a closed skin of spline faces meets itself. The search is charged to the `Decider` it is given.
- features: a new module `form` with `form_surface` for drawing, `form_solid` for the checked solid, `form_cage` and `form_crossing`. The numerical evaluator builds the step.
- shapes: `RationalAtlas::partition_with_polynomial_bounds` proves a spline with one weight from its control differences, mostly with one test for the whole face. Its charts can be fewer than before and their projections others. `RationalPatch::embedding_lower_bound` is then the least part of `u x v` along the projection. `RationalAtlas::covers_source` says whether the charts cover the whole source.
- shapes: `form::form_crossing` asks a form whether it meets itself after its stretch is taken out; `skin_crossing` asks a skin as it is. `clear_by` says whether a plane parts two sets of points by more than a distance.
- features: a step after a body with tolerant entities that no construction of its own kind continues, such as a form or a bent or twisted part, goes to the construction for parts within a tolerance and gives `EvaluationOutcome::Tolerant`. It refused `features.tolerant-input` before. Nothing changes after a rolling-ball fillet.
- numbers: saved body records move to version 6, in which a chart can name the source its controls are written out from. Versions 1 to 5 still read. Earlier readers refuse version 6 as newer.
- command line: a recipe that stops at `form.requires-numerical-evaluation` goes to the numerical evaluator, as one that stops at a bend does.

New refusals: `form.cage`, `form.not-closed`, `form.face-sides`, `form.point-faces`, `form.mirror`, `form.crosses-itself`, `form.unproven-face` and `form.requires-numerical-evaluation`.

Why: ROADMAP 8.9 builds organic parts from a control cage. See [the evidence](../evidence/cage-forms.md).
Work: every body with polynomial spline faces costs less to build and to write. The recorded work of the G2 round on a stepped band falls from 13.6 to 7.5 million units, and of its refused neighbour from 21.5 to 12.9 million. A file whose edges are sides of its spline surfaces opens without a search for each edge. No recorded shape changes.
Migration: none for saved recipes. `Operation` and `Role` gain a variant each; code that matches them without a wildcard names it. A caller that took `features.tolerant-input` as the answer after a bend or a twist now gets a body or the refusal of the construction, such as `tolerant.gate`.
