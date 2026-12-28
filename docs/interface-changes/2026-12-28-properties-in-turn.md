## 2026-12-28: Mass properties one after another, each with its own share of work

Pieces: measure, app, SolidDraft

Change: new `catallax_measure::properties_in_turn` and `ApplicationBody::properties_in_turn`. They ask for the volume, the area, the centroid and the inertia in that order, each with at most `each` units of work, and return each one proven or with its own refusal. A property that runs out refuses with `numbers.attempt-cap` and gives its work back. `mass_properties` is unchanged and still answers all or nothing.

Why: on a body with a round on a spline wall the volume takes 1.3 to 13 million units, and the six second moments more than the 100 million a request has. Asked for together, the request ran for 50 to 230 seconds and its refusal threw away the volume it had proven at the start.

Migration: none in code. An application that shows a volume, and measured the faces after `mass_properties` refused, can ask in turn and show the proven volume.
