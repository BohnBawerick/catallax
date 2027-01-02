# A loft that was cut along its length has a weight and a file

A smooth loft with a bore along it is exact, but its walls are parts of one creased surface
that neither the proved integrals nor the STEP writer took once the body was no longer the
loft as it was built.

| Before | Now |
| --- | --- |
| `volume`, `area`, `centroid`, `inertia`, `volume_area_centroid` and `mass_properties` refused with `measure.unsupported-surface` | they answer from `weigh_body`, with its stated error and the mark `measure.within-a-tolerance` |
| `write_step` refused with `step.unsupported-geometry` | it writes each wall as one spline surface, where the wall still has all its edges |

A plain loft is proved and written as before.
