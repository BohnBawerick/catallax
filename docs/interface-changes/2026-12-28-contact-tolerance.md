## 2026-12-28: contact within a tolerance

Pieces: measurement (`catallax_measure`), application queries (`catallax_app::queries`), assemblies (`catallax_app::assembly`)

Change: new `queries::body_relation_within` takes a contact tolerance, and `queries::contact_tolerance` is the value to pass: 1e-6 mm. Parasolid takes 1e-5 and OpenCASCADE 1e-7. Two lengths decide, measured for any faces in any position: how deep a place of either boundary lies in the other solid at most, and how far apart the boundaries are at least. Two solids are in contact where neither is more than the tolerance. Solids with the same room inside have no boundary deep in either, so where the boundaries run together their insides are also shown to be on opposite sides. A clash has a place deeper than that, and a gap a lower end above it. The measuring is charged to the request like exact work. Solids too near the tolerance to tell refuse `app.relation-overlap` with the bounds that are known. The tolerance grows only by the rounding of binary64 coordinates as large as those where the parts meet, four units in the last place, and by the bounds of imported or fitted faces where those faces meet. Placements are used exactly as given, and no part is moved, turned or rounded.

Contact without the mark `app.contact-within` is exact. With it, the bound of the mark is the length proved. A tolerance of zero is `body_relation`, and a negative one refuses `app.relation-tolerance`. New `queries::material_relation` is `relation_within_bounds` with a tolerance, and new `ApplicationBody::body_relation_within` is its `body_relation` with one.

`assembly::interference` now takes the contact tolerance, so parts that are made to fit are in contact in its report. `body_relation`, `relation_within_bounds` and `contact_faces` stay exact, and say so.

New `catallax_measure::fit` measures the two lengths. It answers `Fit::Touching` with the length proved, `Fit::Apart` with the gap, `Fit::Deep` with a place that is deeper than asked and a ball that both solids hold, or `Fit::Open`.

Why: parts that are made to fit are placed in binary64, so almost no contact is exact to the last digit. Three pins on a bolt circle turned by 120 degrees, a plug turned by 60, a ball in its cup, a drilled shaft on a plate and a spline wall on another all read as a clash or stayed undecided.

Migration: a clash check that should call fitted parts touching calls `body_relation_within` or `material_relation` with `contact_tolerance()`. A reader of the interference report may now get contact, with the mark, where it got a clash or a gap of less than 1e-6 mm.
