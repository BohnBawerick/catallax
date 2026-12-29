# Rounded public parts

An investigation opened 422 public STEP files made with Claude 3D Builds. Many held good geometry that Catallax kept approximate because of rounding. This change fixes four causes. The files are other people's work, so none is stored here. The regression tests use generated parts of the same shapes.

## Result

Both revisions ran `apply_source` on every file at the default allowance of 20 million, one thread per file. "Exact" means it returned within the allowance. The census files are the 822 that pass the [phase 6 check](../research/step-census-phase-6/README.md).

| Files | Exact on `123d6a38b` | Exact on this change | Lost |
| --- | ---: | ---: | ---: |
| 422 public files | 40 | 72 | 0 |
| 822 census files | 277 | 464 | 0 |

Every file that was exact before gives the same record, volume, face count, edge count and vertex count. No such file does more charged work.

The total volume of each of the 219 newly exact files agrees with OpenCASCADE 8.0.1.1 on the same file to within 3e-9 of its value. Each repair record replays from its source to an equal record. [Per-file volumes and movements](public-part-rounding.csv) name the public files by the investigation's ids and the census files by model id.

## Causes

- **Face pairs were proved before rounding was checked.** The proofs of near-tangent faces could spend the whole allowance, so the noise cleanup never ran. Where a solid has no gap to close, its edges are now checked against their faces first. The cleanup also runs after a refused planar repair. It opens 14 public and 141 census files.
- **Two bands of one cylinder were not known to be apart.** A cylinder face's box reaches a radius past each rim, so the bands either side of a groove overlapped and went to a proof that cannot separate coincident cylinders. Bands of parallel cylinders are now compared along their axis. This opens 1 public and 3 census files.
- **A flat's shared line was not refitted beside a round hole.** Flats and cylinders were refitted through the written vertices, which [one fit of the whole solid](../pieces/08-step-import-repair.md#how-a-solid-becomes-exact) has since replaced. This opened 17 public and 43 census files, 10 of them after a cleanup.
- **A failed search was stored as a tolerance.** In an approximate opening, the search for the nearest point on a face can stop on the wrong side of the face or at no nearest point. Three button-head screws opened with tolerances of 1.3 to 2.1 mm that way. The search now starts again from other points before its distance grows a tolerance, and the screws open at 2e-7 mm. It searches again once for each gap, and one file may spend 2 million units of work on it. So a file with real gaps still opens, with their widths as its tolerance. Where a search still finds no nearest point, the opening records `native-fit-unproved` with the face and edge. The distance it did find is an upper bound on the gap and counts as the tolerance up to 0.01 mm. Past that, no tolerance is claimed there. No file in either set needs that.

## Limits

- 65 files that still refuse now spend their whole allowance first, mostly in the face-pair proofs after a refit. The largest rise was 10 seconds. None was exact before.
- Side-by-side pieces of one cylinder that share a height still need a proof the kernel lacks.
- Flats whose written vertices do not lie in one plane are not refitted.

## Tests

[`rounded_parts.rs`](../../crates/catallax-import/tests/rounded_parts.rs) holds one generated part for each cause: a rounded block, a grooved bar, a hex standoff with a bulged side, and a dome swept about an axis 0.034 mm off its arc's centre. Three more tests cover the limits of these fixes: the dome with a real gap opens within the allowance at the gap's own width, a refit from a refused attempt does not reach the result unrecorded, and a search that finds no nearest point is named. The first four fail on `123d6a38b`. The rounded block spends its allowance, the bar's bands are undecided, the standoff's planar repair is refused, and the dome opens with a 0.02 mm tolerance that no gap explains.
