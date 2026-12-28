## 2026-12-28: contact within a tolerance

Pieces: the Boolean engine (`catallax_boolean`), application queries (`catallax_app::queries`)

Change: new `queries::body_relation_within` takes a contact tolerance. Two solids are in contact where they share nothing thicker than it, and come that near each other, in every place they meet. `queries::contact_tolerance` is the value to pass: 1e-6 mm. Parasolid takes 1e-5 and OpenCASCADE 1e-7. The tolerance grows only by the rounding of binary64 coordinates as large as those where the parts meet, four units in the last place. Placements are used exactly as given, and no part is moved, turned or rounded, so parts that no single motion could seat in all their places at once are decided too.

Contact without the mark `app.contact-within` is exact. With it, the bound of the mark is the thickness proved, with the bounds of imported or fitted faces added. A tolerance of zero is `body_relation`, and a negative one refuses `app.relation-tolerance`. New `queries::material_relation` is `relation_within_bounds` with a tolerance. An overlap or a gap that is not proved that thin keeps the answer `body_relation` gives.

`catallax_boolean::share_no_interior` takes the tolerance as well. Two faces of different solids may each miss the surface that tells them apart by that much, and faces of one solid by nothing. Places up to 16 tolerances apart are still compared, and a place that is neither within one tolerance nor that far away leaves the pair open.

Why: parts that are made to fit are placed in binary64, so almost no contact is exact to the last digit. Three pins on a bolt circle turned by 120 degrees, a plug turned by 60, a bar on a plate by a tangent mate, and two radii that differ in the last digit all read as a clash or stayed undecided.

Migration: `share_no_interior` has a new argument before the decider. Pass zero for the old meaning. `body_relation`, `relation_within_bounds` and the assembly's interference report are unchanged. A clash check that should call fitted parts touching calls `body_relation_within` or `material_relation` with `contact_tolerance()`.
