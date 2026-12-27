## 2026-12-27: solids that touch are in contact

Pieces: the Boolean engine (`catallax_boolean`), application queries (`catallax_app::queries`), topology (`catallax_topology`)

Change: `body_relation` decides two solids where their boundaries meet, before any Boolean. New `catallax_boolean::share_no_interior` looks at every pair of places that may meet, a face, an edge or a corner of each solid, and proves that the faces round one lie on the outer side of the faces round the other. It answers a `Contact`, or nothing where these places do not settle the pair. It needs no curve where two surfaces cross, so parts whose rounds the overlap Boolean cannot cut are decided too. New `catallax_boolean::boundaries_meet` says whether two boundaries share a point, for a pair whose overlap is proved to be nothing and whose gap no search can settle.

A distance bound now belongs to the faces that have it. A part with a fitted round is in contact where its exact faces touch another part, as any part is. Where a fitted face is among those that meet, `BodyRelation::Contact` carries the new mark `app.contact-within` (`queries::CONTACT_WITHIN`): the parts touch, and are no farther apart or deeper in each other there than its bound. Such a part also clashes where a ball larger than the bounds lies inside both solids. Tolerances that faces, edges and corners store count as bounds, which they did not before. `contact_faces` keeps the fit mark only where a patch is a fitted face or ends at one. New `catallax_topology::fitted_bound` gives the bound of one face.

A plane that a Boolean merged with another below the modelling tolerance is no bound: the merged solid is the one the model means. `body_relation` answers for that solid and passes the mark `boolean.sub-tolerance-merge` on, and `contact_faces` leaves it out.

Why: a cover on a bearing block was undecided, because the block's front had been drawn flush by hand and the whole body carried the bound of the merge. The same happened to any part with a fitted round, and where the Boolean could not cut two rounds with each other.

Migration: none for a caller that matches the three relations. A caller that took `app.relation-construction-bound` as final for a fitted part may now get a contact or a clash. A caller that shows a contact reads the mark and says that it holds to within that distance.
