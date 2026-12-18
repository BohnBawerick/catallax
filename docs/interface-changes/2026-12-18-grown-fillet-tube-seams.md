## 2026-12-18: a boss wall offset carries its fillet's tube seam

Pieces: import, SolidDraft

Change: `DirectSolid::apply` with `Edit::OffsetFace` on a cylinder still grows the coaxial tori tangent to it. It now also moves a seam across a grown torus's tube, a meridian circle that only grown faces use, out with the tube's centre circle; the seam keeps its radius. See the [evidence](../evidence/app-written-boss-fillet-seam.md).

Why: Catallax's exact STEP writer closes a fillet's torus with a seam across its tube, so offsetting the wall of an app-written filleted boss refused with `direct.boundary-curve`.

Migration: none for edits that built before; they take the same path. A caller that pinned the `direct.boundary-curve` refusal for such a part must expect the offset solid.
