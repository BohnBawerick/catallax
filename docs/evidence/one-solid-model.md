# One model for every solid

28 December 2026. This is the first slice: the model can hold what a file or a fit gives. The readers and the fitted parts move into it in later slices.

- **Root cause.** The model could not hold an opened or a fitted part, so each source of parts kept a solid type of its own. Three things were missing. An edge had no place for its copy on a face. A tolerance did not say whether it was a bound or a sample. Curves and surfaces needed a proof to be stored at all, and five surface kinds of STEP had none.
- **Class.** Every solid whose edges lie near their faces and not on them, on every curve and surface kind of ISO 10303-42 that has parameters.
- **Method.** Tolerances and copies belong to the topology and geometry stays as given (Jackson, *Boundary representation modelling with local tolerances*, 1995). A solid is valid when what is clearly inside and what is clearly outside still describe one solid (Qi and Shapiro, *Topological formulation of tolerant solid modeling*, 2006). They give no cheap test, so the one used here is ours and is stated in [piece 3](../pieces/03-topology.md#when-a-solid-with-tolerances-is-valid). Points come from the one binary64 evaluator.
- **What it replaces.** The import, edit and fitted solid types, in the slices that follow. In this one the readers of earlier saved formats go, with their stored records: 10,285 lines. Only the present format is read.

## Checked against formulas

| Solid | Compared with | Held to |
| --- | --- | --- |
| Block, cylinder, ball, ring and cone of the builders, without a seam or a trace | volume and area of the formula, also turned and mirrored | 1e-7 |
| A swept circle, a turned line and a turned spline as walls between two flats | the same, also after saving and reading back | 1e-7 |
| A bowl with one rim that ends in a pole; the closed inside of a ring that crosses its axis | the same | 1e-7 |
| Every new curve and surface kind | the exact enclosure of its points; a grid of up to 26,000 places for the nearest point | 1e-13; no grid place is nearer |

## Planted faults

| Fault | Found as |
| --- | --- |
| Two rims 0.01 mm apart with tolerances of 0.003 mm | `topology.zones-touch`; not at 0.002 mm |
| Every face turned over | `topology.inside-out` |
| A wall without traces | `topology.missing-trace` |
| A rim drawn 0.001 mm off on the wall | a measured gap of 0.001 mm |

## What it does not do yet

- The rule about zones has only been run on made solids. It is run on opened files when the reader writes the model.
- The volume and the area have no stated error. A loop that goes round a surface both ways, and a face that goes on without end, are not measured.
- A face on a turned curve that crosses its axis without ending there, such as a whole parabola, is not measured.
