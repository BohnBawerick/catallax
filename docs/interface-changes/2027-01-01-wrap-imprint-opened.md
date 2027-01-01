## 2027-01-01: wrap, imprint and variable rounds on parts that are not exact

Pieces: catallax-features (evaluation), catallax-import (edit solid), SolidDraft's Catallax kernel adapter

Change: on a part that is not exact,
- `wrap` raises, sinks or scribes a sketch on a flat face or on a whole band of a cylinder whose axis runs along X, Y or Z;
- `imprint` with a tool body or a path cuts the faces it crosses (a path without a direction has to be straight and lie on a flat face);
- `fillet_variable` rounds straight edges between two flat faces that run along an axis, and arcs of a quarter turn or less round a boss, between its end face and its wall, where the faces at both ends hold the axis. A radius that is the same everywhere rounds as `fillet` does, on any edge it takes.

The rest refuses with a sentence that says it is coming: wrap onto another kind of face or a tilted cylinder (`wrap.face`), imprint on chosen faces, or by a curved path without a direction (`imprint.tool`), a changing radius on another kind of edge (`fillet.tolerant-support`) and `fillet_g2` (`fillet.tolerant-g2`). A part of a band refuses as on the exact side (`wrap.face-shape`). Where the exact side refuses, the refusal is the same (`fillet.unsupported-variable-contact`, `imprint.path-end`). `imprint.no-contact` is new: the tool crosses no face.

Why: these steps refused on every such part.

Migration: none. A caller that picks a fallback by refusal code has the new codes.
