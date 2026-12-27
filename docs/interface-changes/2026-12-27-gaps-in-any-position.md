## 2026-12-27: gaps between parts in any position, and spline walls at any turn

Pieces: numbers, intersect, topology, boolean, measure, application

Change: `catallax_measure::solid_gap` and `catallax_app::queries::body_relation` answer for two parts in any position, whatever faces they have. No type or function was removed and none changed its form.

How: one search replaces the search by strata without closed forms, the interval search between two faces and the plan search for spline walls. Every edge and face is a set of pieces with a hull, places on it and halves. The search takes the pair with the least bound and halves it (interval global optimization, Hansen and Walster 2004, over Bezier hulls, Sederberg and Nishita 1990). Flat and round faces give their whole surface's distance in closed form. The exact closed forms stay and turn the range into a number where they cover it.

What the pieces now answer:

- measure: `clear_gap` is `solid_gap` for two solids of which nothing is known. It gives an answer only where it proves that they share nothing.
- application: `body_relation` asks `clear_gap` first, so a clear pair needs no Boolean and no exact box.
- topology: `transformed_body` records where a turned copy came from and how it was moved (`Model::placement`, `made_from`). `common_frame` rebuilds two such copies where the first was made. A model that was written and read back has no record, which costs work and changes no answer.
- boolean and application: two solids that share a turn are compared without it. The result is moved back.
- intersect: two parallel spline walls whose relative turn has square roots in its sine and cosine meet by the method of `plane_spans` with coefficients in the field of the turn. The angle plan keeps multiples of 15 and 22.5 degrees exact, so that field is small.
- numbers: `RealPoly::unit_roots_in_tower` gives the roots in the unit interval of a polynomial with such coefficients.

This lifts the first and third limits that `2026-12-26-parallel-spline-walls.md` names, and the second for two parts that share their turn.

Refusals: `intersect.bezier-frame` stays for a turn that has no form in square roots. Walls along directions that are not parallel still refuse in a Boolean. Their gap is answered.

Limits:

- A gap is known to about 16 units in the last place of the parts' largest coordinate. A gap of a thousandth of a millimetre at coordinates of 100 mm is right to ten digits and carries the accuracy mark at the default accuracy.
- A face on a fitted or rational surface that does not fill its patch bounds the gap from below by the whole patch. The answer stays true and can be wide.
- Walls turned by an exact 30 or 45 degrees give their overlap for 20 to 32 million units of work in the tested parts, inside the app's allowance of 100 million. At 15 degrees, where the turn has two square roots, walls of splines alone took 72 million, and a part with arcs beside its splines uses up the allowance. The same is to be expected at 75 degrees.
- The search proves no gap of zero. Parts that touch are left to the Boolean or refuse `app.relation-gap`.
