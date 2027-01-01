## 2027-01-01: wrap, imprint and changing radii on parts that are not exact

Pieces: catallax-import (edit solid), catallax-features (evaluation), SolidDraft's Catallax kernel adapter

Change:
- `wrap` raises, sinks or scribes a sketch on a flat face, and on any cylinder or cone face by unrolling it: the sketch plane is parallel to the cylinder's axis or to a tangent plane of the cone, and the outline stays on the face. On a cone, and on a part of a cylinder's band, exact parts take this route too and come back within a tolerance.
- `imprint` takes a tool body, a path on the faces (straight or curved, on flat or curved faces) or a path cast along a direction, on the chosen faces or on all.
- `fillet_variable` builds on every edge the one-radius `fillet` takes, with laws that may reach zero.

Refusals left: wrapping onto any other kind of face (`wrap.face`: it does not unroll); an outline that leaves its round wall or cone (`wrap.outside-face`; on a flat face the pad hangs over, as on an exact block), overlaps itself (`wrap.overlap`) or reaches the axis (`wrap.height`); a path curve on no face (`boolean.imprint-off-body`) or a cut that stops inside a face (`boolean.imprint-open-end`); a law on an edge that runs on into one without (`fillet.unsupported-variable-contact`), and changing radii that meet at a corner (`fillet.unsupported-corner`). `imprint.no-contact` is new: the tool crosses no face.

Why: these steps refused on parts that are not exact, and wrap refused cones everywhere.

Migration: none. A caller that picks a fallback by refusal code has the new codes.
