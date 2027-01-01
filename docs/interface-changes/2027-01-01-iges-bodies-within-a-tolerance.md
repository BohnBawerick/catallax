## 2027-01-01: IGES bodies open within a tolerance, with the file's stated accuracy

Pieces: IGES exchange (`catallax_import`)

Change: `iges_solids_as_step` and the new `iges_bodies_as_step` write an IGES file's global resolution as the STEP uncertainty. `iges_bodies_as_step` writes every surface model as well as every solid. New: `tolerant::opened::open_iges` opens any IGES file through that text within the measured tolerances, so a face the exact build refuses still opens; `OpenedStep::stated_accuracy_mm` reports the IGES resolution.

Why: a folded spline face, a loose spline face, and a rectangularly trimmed spline face were refused by the exact build, and only solids had a tolerant IGES route, which lost the file's stated accuracy.

Migration: callers of `iges_solids_as_step` keep calling `open_step` and now see the file's stated accuracy; callers with surface models use `iges_bodies_as_step`, or open the IGES bytes directly with `open_iges`.

## 2027-01-01: a spline surface says whether the reader swept it

Pieces: IGES exchange (`catallax_import`)

Change: `StepSplineSurface` has a new field `swept`, true where the reader made the surface from a surface of revolution or of extrusion.

Why: a STEP spline written closed one way and a swept surface take different ways to open.

Migration: code that builds a `StepSplineSurface` sets `swept: false`.
