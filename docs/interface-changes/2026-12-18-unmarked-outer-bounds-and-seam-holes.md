## 2026-12-18: unmarked outer bounds and holes across a cylinder seam

Pieces: import, SolidDraft

Change: `catallax_import::Face::outer_bound` gives a face's outer bound when the file marks none: the declared `FACE_OUTER_BOUND`, else a single bound, else on a plane bounded by straight polygons the one enclosing the largest area. Direct-edit hole removal and numerical import use it, as tolerant healing already does through its own helper, so an unmarked outer loop is no longer taken for a hole. The exact reader splits a cylinder bound whose hole crosses the seam into chains by end points, and numerical import pairs a cylinder band's rims through a derived seam when the band also has holes. See the [evidence](../evidence/app-written-step-roundtrip.md).

Why: Catallax's exact STEP writer marks no outer bound, as STEP allows. Its files refused every direct face edit with `numerical.invalid-trim`, and a bar with a recess across its seam refused exact reopening with "not a connected cycle".

Migration: none for files that mark their outer bound or have no seam-crossing hole; the 822 census controls give identical responses. Files that refused for these reasons now open and take direct edits. A caller that pinned one of those refusals must expect a solid.
