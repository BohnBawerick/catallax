# A boss wall offset carries its fillet's tube seam

SolidDraft writes its parts with Catallax's exact STEP writer, reopens them and edits them directly (roadmap 6.7, P13). Offsetting the wall of a filleted boss refused.

The part is a 60 x 40 x 10 box with a boss of radius 10 and height 10 at (30, 20), and a fillet of radius 2 round the boss's root. The fillet is a torus of major radius 12 and tube radius 2. The writer closes the periodic torus face with a seam across its tube: a circle of radius 2 in the plane y = 20, centred on the tube's centre circle at (42, 20, 12).

`OffsetFace` on the boss wall grows the wall's cylinder together with the coaxial tori tangent to it, as [P13 move, offset and replace](p13-move-offset-replace.md) describes. The grown faces could carry only coaxial circular rims and straight seams, so the tube seam refused with `direct.boundary-curve` ("a grown face needs coaxial circular rims and straight seams"). The direct-edit fixture for this case builds its fillet without such a seam, so it passed.

## The rule

A circle on a grown torus is a meridian when its radius is the tube radius, its centre lies on the tube's centre circle and its plane holds the axis. A meridian that only grown faces use moves out by the offset along its plane's radial direction, as the tube's centre circle does, and keeps its radius. Its ends move the same way. An end on a rim takes the rim's placement, which is the same point when the end lies exactly on both. The construction stays rational.

## Test

`a_boss_wall_offset_carries_its_fillet_seam` in [`app_written_step.rs`](../../crates/catallax-app/tests/app_written_step.rs) builds the part from a recipe as SolidDraft does and writes it with SolidDraft's export options. With SolidDraft's product name, the recipe writes the same bytes as SolidDraft's own export of the part. The test reopens the file with `open_step` as a valid solid and offsets the boss wall out by 1 mm. The construction is rational, and the wall, the fillet, the boss's cap and the box's top change. The torus grows from major radius 12 to 13 with its tube kept, the seam's centre moves to (43, 20, 12), and its ends move to (41, 20, 12) and (43, 20, 10). The result writes a checked numerical STEP file.

## Independent check

OpenCASCADE 8.0.1 (cadquery-ocp 8.0.1.1) read each file with its raw builder at 1e-7 mm and with its default transfer, with `BRepCheck_Analyzer` on the shape and on every face and edge, and adaptive volume properties (relative accuracy 1e-9). The expected volume is the box, the boss's cylinder and the fillet's ring by Pappus' theorem: 2π(ρ²(R + ρ/2) - πρ²(R + ρ)/4 + ρ³/3) with tube radius ρ = 2 and boss radius R.

| File | Raw read valid | Default read valid | Faces | OpenCASCADE volume (mm³) | Expected volume (mm³) |
| --- | --- | --- | ---: | ---: | ---: |
| Filleted boss as written | yes | yes | 9 | 27,197.937462 | 27,197.937462 |
| Boss wall offset 1 mm | no, one face | yes | 9 | 27,863.065452 | 27,863.065452 |
| Box bottom offset 1 mm (fillet untouched, edit that already worked) | no, one face | yes | 9 | 29,597.937462 | 29,597.937462 |

The face the raw builder flags in both edited files is the fillet's torus: its u/v loop does not close. The bottom offset leaves the fillet unchanged and does not use the new rule, and its file has the same finding. It comes from how the numerical writer closes a torus band. The default transfer reads both edited files as valid solids, with the expected volumes.

## No changed answer

The new rule runs only where the old one refused: a circle that is not a coaxial rim returned `direct.boundary-curve`. Every edit that built before takes the same path and charges the same work. Opening is unchanged, so the census controls are unaffected.
