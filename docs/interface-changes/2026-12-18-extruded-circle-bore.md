## 2026-12-18: Extruded circles bore a fitted corner

Pieces: 7 (features), recipe

Change: A `boolean` subtraction from a body with a fitted curvature corner takes
the certified through-bore for an `extrude` of one circle along its sketch
normal, as it does for a `cylinder` tool. The bore's walls carry the
extrusion's `side` origin. The [Boolean section](../RECIPE.md#44-boolean)
states the rule.

Why: SolidDraft sends a sketched circle as an extrusion. That cut took the
general tolerant Boolean and ran out of the 100M allowance on the
rolling-corner bar.

Migration: None. Recipes with a `cylinder` tool keep their path and work. A
circle extrusion that missed the bore before now builds where the certificate
holds; where it fails, the general Boolean runs as before.
