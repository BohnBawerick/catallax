## 2026-12-18: Tapered extrusions of line and arc outlines

Pieces: 7 (features), recipe

Change: `extrude_tapered` builds outlines of lines and circular arcs that the
draft arrangement refuses, such as slots, D shapes and rounded rectangles with
holes. Line walls become drafted planes and arc walls cones of the draft
angle, with straight seams at tangent junctions and exact plane and cone
intersection curves at sharp corners. The [tapered extrusion
section](../RECIPE.md#413-tapered-extrusion) states the rule and its
refusals.

Why: SolidDraft's taper of any outline refused `draft.unsupported-arrangement`
for every outline with an arc that the draft arrangement could not place.

Migration: None. Every outline the draft arrangement answers keeps its answer
and work. Outlines it refused now build, or refuse with the same code and a
detail naming why the taper cannot be built.
