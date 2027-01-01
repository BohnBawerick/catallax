## 2027-01-01: continuous-curvature rounds on parts that are not exact

Pieces: catallax-import (edit solid), catallax-features (evaluation), SolidDraft's Catallax kernel adapter

Change: `fillet_g2` builds on a part that is not exact, with the section of docs/RECIPE.md 4.5.3, on straight and curved edges, closed rims and curved faces. Three edges of a corner between planes square to each other close on the recipe's patch. Rounds that meet at any other corner refuse with `fillet.unsupported-corner`. The code `fillet.tolerant-g2` is gone. `catallax_import::tolerant::edit::Blend` has the variant `Curvature { radius, fullness }`.

Why: the step refused on every such part.

Migration: a `match` on `Blend` takes the new variant.
