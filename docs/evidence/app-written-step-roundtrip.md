# App-written STEP round trip

SolidDraft writes its parts with Catallax's exact STEP writer and reads them back for its phase 6 work. Two kinds of part failed to come back.

- **Direct edits refused every face.** The exact writer marks no bound `FACE_OUTER_BOUND`; STEP allows a face to mark none. The tolerant healing check took every unmarked bound for a hole and reversed the outer loop, and numerical admission then refused it with `numerical.invalid-trim`. Catallax's own direct-edit fixtures mark their outer bounds, so they passed.
- **A recess across a bar's seam did not reopen exactly.** The writer walks a cylinder's seam pieces both ways around a hole that the seam crosses. The exact reader removed the seams and then expected the rest of the bound to be contiguous, so it refused with "not a connected cycle".

## The rules

A face's outer bound is its declared `FACE_OUTER_BOUND`. With none declared, a single bound is the outer bound. On a plane whose bounds are all straight polygons, the bound enclosing the largest area is the outer bound, and a tie leaves the role unknown. [`Face::outer_bound`](../../crates/catallax-import/src/recognize.rs) gives this rule, and direct-edit hole removal and numerical import read it. The healing check reverses only a bound whose role it knows and that runs the wrong way. It applies the same rule through its own helper, which landed in #890 while this change was in review.

A cylinder bound that is one cycle in file order splits into chains by its edges' end points once its seams are removed. Where several kept edges start at one point, the next one in bound order continues the chain, so contiguous chains come out as before. A bound whose edges are out of order keeps the old contiguous rule, so a recorded wire repair still reorders it.

Numerical import pairs a cylinder band's two complete rims through a derived seam when the band also has holes. Each hole is shifted by whole turns so that it lies strictly inside the band's cell.

## Tests

[`app_written_step.rs`](../../crates/catallax-app/tests/app_written_step.rs) builds each part from a recipe as SolidDraft does and writes it with SolidDraft's export options.

| Test | Parts | Checks |
| --- | --- | --- |
| `recesses_across_the_cylinder_seam_reopen_exactly` | A radius 10 bar with a box recess: across the seam, wide and narrow; away from the seam; along the whole bar | Exact reopening with no repair record or derivative; every original carrier, curve and point proven again; equal volume; the tolerant opening is a valid solid |
| `app_written_planar_parts_take_the_p13_edits` | SolidDraft's P13 pocket part and a chamfered boss | Move and offset a wall, replace a pocket floor, delete the chamfer; each result writes a checked numerical STEP file |
| `a_bar_with_a_recess_takes_end_edits` | The bar with its recess away from the seam | Offset and move the end face |

[`direct.rs`](../../crates/catallax-import/tests/direct.rs) repeats the box and boss edits with every `FACE_OUTER_BOUND` rewritten to `FACE_BOUND`. Unit tests cover the outer-bound rule and a seam-crossing hole's chains.

## Independent check

OpenCASCADE 8.0.1 (cadquery-ocp 8.0.1.1) read each file the tests write, with `BRepCheck_Analyzer` on the shape and on every face and edge, and adaptive volume properties.

| File | Valid | Faces | OpenCASCADE volume (mm³) | Catallax or expected volume (mm³) |
| --- | --- | ---: | ---: | ---: |
| Pocket part | yes | 16 | 8,480.000 | 8,480 exact |
| Pocket part, wall moved 1 mm | yes | 16 | 8,768.000 | 8,768 expected |
| Pocket part, wall offset 1 mm | yes | 16 | 8,768.000 | 8,768 expected |
| Pocket part, deep floor replaced by the shallow floor's plane | yes | 16 | 8,512.000 | 8,512 expected |
| Chamfered boss | yes | 12 | 13,160.000 | 13,160 exact |
| Chamfered boss, chamfer deleted | yes | 11 | 13,200.000 | 13,200 expected |
| Bar, recess across the seam, wide | yes | 6 | 11,671.780 | 11,671.780 exact enclosure |
| Bar, recess across the seam, narrow | yes | 8 | 11,759.368 | 11,759.368 exact enclosure |
| Bar, recess away from the seam | yes | 6 | 11,671.780 | 11,671.780 exact enclosure |
| Bar, recess along the whole bar | yes | 6 | 10,952.366 | 10,952.366 exact enclosure |
| Bar, end face moved 1 mm | yes | 6 | 11,985.939 | 11,671.780 + 100π |
| Bar, end face offset 1 mm | yes | 6 | 11,985.939 | 11,671.780 + 100π |

Each OpenCASCADE volume lies within Catallax's enclosure of the original part's exact volume, or matches the volume the edit should give.

## Census controls

All 822 published Phase 6 passes ran through the census observer on main `1e65ba4bc68e9a50d16d998578999a8630eb1274` and on this change merged with it, `f71af407273588d506f69e5ae12f629d32ba6846`, at the default allowance of 20 million and at `u64::MAX`. Every response was identical, work included. An earlier run against main `b932fbe2bcd8fd3e1965c8f07e00c455fee78e78` gave the same result.

| Work allowance | Identical responses | Charged work, main | Charged work, this change |
| --- | ---: | ---: | ---: |
| Default (20 million), opening | 822 / 822 | 2,396,368,926 | 2,396,368,926 |
| Default (20 million), export | 822 / 822 | 358,633,136 | 358,633,136 |
| Uncapped, opening | 822 / 822 | 1,537,763,874,202 | 1,537,763,874,202 |
| Uncapped, export | 822 / 822 | 532,094,708 | 532,094,708 |

The rerun follows the [circular hole nesting procedure](numerical-circular-hole-nesting.md#rerun-procedure) with one difference: the observer now takes `--work-limit=N`, so it needs no patch, and its responses carry no refunded or uncharged counters.

## Not covered

A recess whose floor or walls meet the bar where a decimal cannot hold the point, such as a floor 7 mm from the axis of a radius 10 bar, still does not reopen exactly. Its rounded vertices miss the cylinder, and the exact checks refuse them. That is the subject of a separate change. Direct edits of a bar whose recess crosses the seam still refuse, because a paired seam must span one whole turn and the recess splits it.
