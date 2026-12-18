# A block with mitred rounds reopens and takes direct edits

SolidDraft writes its parts with Catallax's exact STEP writer, reopens them and edits them directly (roadmap 6.7, P13). A block whose top edges are rounded neither reopened as a solid nor took an offset or a move. This is the agreed case `4492-offset-top-face-of-block-with-rounded-top-edges` with all four rounds; [P13 move, offset and replace](p13-move-offset-replace.md) listed it as still refused.

The part is a 35 x 25 x 25 block whose four top edges have rounds of radius 2. Each pair of rounds meets in an elliptic mitre: the ellipse where the two cylinders cross, with semi-axes 2 and 2√2. The writer gives each round's u/v curves as degree 7 splines over the mitre's angles, from π/2 to π, with decimal knots.

`open_step` gave a surface body. The exact reader refuses the file with `SelfIntersecting`, because the decimal semi-axis 2.8284271247461901 is not 2√2. The tolerant reader then refused at its surface fit with `shapes.bspline-domain` ("exact parameter leaves the finite curve"). Deleting the whole chain of rounds worked, because the mitres go with it. Offsets and moves refused at numerical admission, which took an ellipse only as a complete rim of an elliptic extrusion.

## The rules

**The tolerant reader reads a u/v spline inside its own interval.** It compares a file's u/v spline with its own reading of the use at the ends and the middle of the edge, and reads the spline exactly there. The edge's parameters were clamped to the spline's interval rounded to the nearest binary64 values. The nearest binary64 value of the first knot, 1.5707963267948966, lies below the knot, so the exact read left the spline and refused the whole body. The interval is now rounded inwards, to the widest binary64 interval inside it.

**Numerical admission takes elliptic arcs on planes and circular cylinders.** An arc of an ellipse between two distinct vertices, such as a mitre, takes the eccentric angle from the major axis as its parameter, as the kernel's ellipse has it, and runs the way the file's curve runs. Its copy in a cylinder's chart is not straight, so a use on a cylinder gets a u/v curve fitted the way a spline edge's is, and admission measures it. A use on a plane takes its straight ends, as a circle's does. A complete ellipse still has to bound an elliptic extrusion. The numerical STEP writer keeps both written ends of an arc. Direct edits keep the fitted u/v curves when they sew the edited faces.

## Test

`a_block_with_mitred_rounds_reopens_and_takes_the_p13_edits` in [`app_written_step.rs`](../../crates/catallax-app/tests/app_written_step.rs) builds the part from a recipe as SolidDraft does and writes it with SolidDraft's export options. With SolidDraft's product name, the recipe writes the same bytes as SolidDraft's own export of the part. The tolerant reader alone admits its one body. `open_step` admits it as a numerical solid with no refusal. The test then makes four direct edits, and each result writes a checked numerical STEP file:

- offset the top up 1 mm;
- move the x = 35 wall out 1 mm;
- offset the y = 0 wall out 1 mm;
- delete a round, which removes the chain and restores the sharp block.

A unit test in the tolerant reader covers the inward rounding of a spline interval at both ends, and an interval that holds no binary64 value.

## Independent check

OpenCASCADE 8.0.1 (cadquery-ocp 8.0.1.1) read each file with its raw builder at 1e-7 mm and with its default transfer, with `BRepCheck_Analyzer` on the shape and on every face and edge, and adaptive volume properties (relative accuracy 1e-9). With A = 4 - π the cross-section a round removes and 40/3 - 4π the volume two rounds remove twice at a mitred corner, the block as written holds 21,875 - (120 A - 4 (40/3 - 4π)) mm³. A raised top adds 875 mm³. A wall moved out by 1 mm adds its face's area and takes A mm³ more for each of the two rounds that grow by 1 mm.

| File | Raw read valid | Default read valid | Faces | OpenCASCADE volume (mm³) | Expected volume (mm³) |
| --- | --- | --- | ---: | ---: | ---: |
| Block as written | yes | yes | 10 | 21,775.058969 | 21,775.058969 |
| Top offset 1 mm | yes | yes | 10 | 22,650.059337 | 22,650.058969 |
| y = 0 wall offset 1 mm | yes | yes | 10 | 22,648.342527 | 22,648.342155 |
| x = 35 wall moved 1 mm | yes | yes | 10 | 22,398.342527 | 22,398.342155 |
| One round deleted | yes | yes | 6 | 21,875.000000 | 21,875 |

The edited files differ from the expected volume by about 3.7e-4 mm³. They carry the fitted u/v curves of the mitres on the rounds, which OpenCASCADE's volume integration follows. Sampled 201 times along each edge, those curves stay within 2.1e-6 mm of their edges, inside the 7.8e-5 mm tolerance each file records.

## Census controls

All 822 published Phase 6 passes ran through the census observer (`opened_import`, opening and export) on main `3c5aeec46310d1d8e91c2850453334e387a8e543` and on this change, `7b9a6ad5cadb7192a94f0099e9f0348f86c10861`, at the default allowance of 20 million and at `u64::MAX`, with the sources extracted from the pinned public archive. Every response was identical, work included.

| Work allowance | Identical responses | Charged work, main | Charged work, this change |
| --- | ---: | ---: | ---: |
| Default (20 million), opening | 822 / 822 | 2,396,368,970 | 2,396,368,970 |
| Default (20 million), export | 822 / 822 | 358,633,136 | 358,633,136 |
| Uncapped, opening | 822 / 822 | 1,537,763,874,246 | 1,537,763,874,246 |
| Uncapped, export | 822 / 822 | 532,094,708 | 532,094,708 |

The rerun follows the [circular hole nesting procedure](numerical-circular-hole-nesting.md#rerun-procedure); the observer takes `--work-limit=N`, so it needs no patch.
