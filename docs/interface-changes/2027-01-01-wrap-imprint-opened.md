## 2027-01-01: wrap, imprint and one-radius rounds on parts that are not exact

Pieces: catallax-features (evaluation), catallax-import (edit solid), SolidDraft's Catallax kernel adapter

Change: on a part that is not exact, `wrap` onto a flat face raises, sinks or scribes the sketch, `imprint` with a tool body cuts the faces it crosses, and `fillet_variable` with the same radius everywhere rounds as `fillet` does. The rest refuses with a sentence that says it is coming: wrap onto a face that is not flat (`wrap.face`), imprint by a path or on chosen faces (`imprint.tool`), a radius that changes (`fillet.tolerant-variable`) and `fillet_g2` (`fillet.tolerant-g2`). `imprint.no-contact` is new: the tool crosses no face.

Why: these steps refused on every such part.

Migration: none. A caller that picks a fallback by refusal code has the new codes.
