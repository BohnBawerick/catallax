# A closed edge that touches its own face's boundary

The writer that this note measures was replaced on 30 December 2026 by the one writer of solids within a tolerance, [write.rs](../../crates/catallax-import/src/tolerant/edit/write.rs). The files and tests named below as its own are gone, and the figures stay as they were measured.

A plane face can have a hole that is one closed circle, and the outer boundary
can pass through that circle's only vertex. A countersink whose rim touches the
edge of its plate does this. Census file `00009392` has it in one of its 147
solids. OpenCASCADE 8.0.1's normal read refused that solid from Catallax's
export and accepted it from the source.

## Cause

The reader checks every pair of edges of a face for a crossing away from a
shared vertex. It finds the touch from the two curves, so rounding decides
whether the touch lies at the start of the circle or at its end. It then looks
for the circle's vertex at the start of the edge only. A touch found at the end
is called `IntersectingWires`, though both ends are the same vertex.

For the source file, the reader's healing had cut the circle in two for another
reason, so the question did not arise. The exporter's better traces removed
that reason. Leaving the band beside the circle open again would bring the cut
back, at the price of the strict raw check on four other files.

## Change

- The exporter writes a closed edge as two halves when another edge of the same
  plane face uses its vertex. Each half has a vertex of its own at either end.
  No other edge is cut. The rule is in
  `admission/step/halves.rs`.
- Each half carries its own part of a polygonal trace on the surface beside it.
  Two halves that share one trace round the whole surface are not enough:
  OpenCASCADE's raw builder projects the shared vertex onto the trace, finds
  its start for both ends, and gives one half the other's range.
- A circle's trace on a round face is written at the latitude that its
  neighbours in the same boundary meet, where the two lie within 1e-8 of each
  other.

## Results

The normal read is OpenCASCADE 8.0.1's default STEP transfer. Strict raw is its
raw builder without healing.

| File | Base `c86ce7ccd` | This change |
| --- | --- | --- |
| `00009392`, normal read | 145 of 147 solids valid, refused | 147 of 147 valid, accepted |
| `00009392`, strict raw | refused | refused |
| `00009392`, export work | 145,235,696 | 145,247,181 |

Merged with main `eef441f97` and the [work on large files](large-files.md) at
`847f1361d`, the file has the same two answers, 147 of 147 solids valid in the
normal read, at 16,544,851 units of export work.

`00002382`, which is not one of the carried files, gains as well: 13 of its 13
solids are valid in the normal read instead of 12, and it is accepted.

Sixty plates with one countersink that touches an edge, each turned to another
position in space, show the same rule away from that file:

| Sixty turned plates | Normal read | Strict raw |
| --- | ---: | ---: |
| Source files | 55 | not measured |
| Exports, base | 55 | 26 |
| Exports, this change | 59 | 30 |

No plate loses a check that it passed before. The one plate that still fails has
a circle that crosses the edge after its coordinates were rounded in the source.

## What it does not do

It changes how a body is written, not the body. A file whose reader fails for
another reason stays as it was. The strict raw score of the census has not been
counted again.

## Tests

- `a_rim_touching_the_boundary_beside_it_is_written_as_two_halves` in
  [native_tolerant.rs](../../crates/catallax-import/tests/native_tolerant.rs)
  reads the [plate](../../crates/catallax-import/tests/fixtures/countersink-touching-its-edge.step),
  counts the edges and curves of the export, checks its seams and opens it
  again as one solid.
- `a_whole_turn_takes_the_latitude_its_neighbours_meet` and
  `a_polygonal_trace_is_cut_on_itself` in
  `admission/step/uv.rs`.
