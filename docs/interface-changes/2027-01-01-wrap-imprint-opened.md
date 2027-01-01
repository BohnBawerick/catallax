## 2027-01-01: wrap, imprint and variable rounds on parts that are not exact

Pieces: catallax-features (evaluation), catallax-import (edit solid), SolidDraft's Catallax kernel adapter

Change: on a part that is not exact, `wrap` onto a flat face raises, sinks or scribes the sketch, `imprint` with a tool body or a path cuts the faces it crosses (a path without a direction has to be straight and lie on a flat face), and `fillet_variable` rounds straight edges between two flat faces that run along an axis (a radius that is the same everywhere rounds as `fillet` does, on any edge it takes). The rest refuses with a sentence that says it is coming: wrap onto a face that is not flat (`wrap.face`), imprint on chosen faces, or by a curved path without a direction (`imprint.tool`), a changing radius on another kind of edge (`fillet.tolerant-support`) and `fillet_g2` (`fillet.tolerant-g2`). `imprint.no-contact` is new: the tool crosses no face.

Why: these steps refused on every such part.

Migration: none. A caller that picks a fallback by refusal code has the new codes.
