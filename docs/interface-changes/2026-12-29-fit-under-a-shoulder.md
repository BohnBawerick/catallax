## 2026-12-29: plugs with a shoulder, and contact faces listed at once

Pieces: measurement (`catallax_measure`), application queries (`catallax_app::queries`)

Change: `catallax_measure::fit` and the relations built on it prove a contact where a part goes through a face with corners and lies on that face as well, such as a hexagon plug with a wider head. The proof keeps the halves of an edge for the next question, which takes about a third of the time for a lid with three pins and changes no charge.

`queries::contact_faces` answers at once, with no faces, where no face of one body lies on the same surface as a face of the other. It asked first where all the faces meet, which for faces apart by rounding alone took the whole allowance and then refused.

Why: a place of the face beside a corner needs two reasons at once. The head is behind the face, and the stem is behind each of its own sides, of which the place is in front of one or another. The proof took either reason alone, so it cut the face down to the tolerance at every corner until its allowance ran out, and the answer was `app.relation-overlap`.

Migration: none. A list of contact faces that refused `numbers.operation-budget` for such parts is now empty. A pair that refused `app.relation-overlap` for this may now be `Contact` with the mark `app.contact-within`.
