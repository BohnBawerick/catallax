## 2026-12-28: A hole no longer cuts what stands in front of its start face

Pieces: recipe, features, field, SolidDraft

Change: the tool of a `hole` step goes above its placement point only as far as its start face rises there. Until now it went on without end, so a hole in a pocket floor or between two plates also drilled the other wall. The rule is in [RECIPE.md section 4.3](../RECIPE.md#43-hole-and-countersink), and is the same for exact bodies, bodies with stored tolerances and the field. `HolePart` has a new value, `start`: the flat left under a wall that stands beside the mouth. `HoleTool::build` takes a decider and can refuse, and `EditSolid::drill` takes the origins of its first flat.

Why: the result was a wrong part shown as good.

Results that change, each for the better:

- Something stands in front of the start face, across open space: it is no longer drilled. Place the point on the first plate to drill several.
- A wall stands beside the mouth, as with a counterbore wider than its pocket: the wall stays above the start face and is cut only below it.
- The start face is the nearest one the axis crosses, so a point written a little above or under a slanted or curved face starts on that face.

A hole with nothing in front of its start face keeps its shape and names.

Refusals: `hole.start-beside-wall`, where the start face is curved and a wall stands within the mouth, and `hole.start-unclear`, where no start face is found. The field refuses with `field.hole-start`.

Migration: handle `HolePart::Start` where the parts of a hole are matched. [The patch for the released application](../../ci/edit-app/patches/2026-12-28-where-a-hole-starts.patch), which the `edits` job builds with, shows it for SolidDraft. An application that made its own shorter tool to keep a drill out of an opposite wall can use the `hole` step again.
