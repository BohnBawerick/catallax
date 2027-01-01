# Each step is built once

A cut, a round or a shell was tried exactly to the end before the construction within a
tolerance started. Now the exact construction says no before it builds
([the table](../EXACT-OR-FITTED.md)).

| Before | Now |
| --- | --- |
| a cut whose faces meet in a curve without a closed form ran until its work was spent and refused with `numbers.operation-budget` | it refuses at once with `intersect.traced-pair-required`, and names the two faces' kinds |
| `intersect_surfaces_traced` is what a Boolean asks | a Boolean asks `intersect_surfaces_closed`. `intersect_surfaces_traced` still proves such a curve for whoever asks it |
| `volume`, `area`, `centroid`, `inertia`, `volume_area_centroid` and `mass_properties` of a solid that stores a tolerance gave a proved interval that could be wrong, or refused with `measure.unsupported-surface` | they answer from `weigh_body`, with its stated error and the mark `measure.within-a-tolerance` |
| `write_fitted(model, body, within, dec)` | `write_fitted(model, body, name, within, dec)`. The solid and its product get the name, and an empty one is `part` |
| `weigh_body` refused extruded, turned and offset faces | it weighs them |
| `mesh_body` of a body within a tolerance refused without a way out | the code is the same, and the detail names `preview_body`, which draws it |
| `numerical.shell-nesting` for a solid with a face missing | `topology.edge-use`, which names an edge with one face |
