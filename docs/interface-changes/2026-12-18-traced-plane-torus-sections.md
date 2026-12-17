## 2026-12-18: traced plane sections of a ring torus

Pieces: 4 (intersections), 5 (Boolean engine)

Change: `intersect_surfaces_traced` now answers a plane and a ring torus when the plane is neither square to the axis nor through it, with one exact branch frame along the torus's minor angle. A Boolean asks for it only when every face of both operands lies on a plane or a torus. Such a section's hits with a surface other than a plane or a torus refuse with `intersect.traced-pair-required`. `intersect_surfaces` still refuses that pair with `intersect.traced-pair-required`. The new `intersect_surfaces_or_traced` returns the untraced answer, or the traced one for such a pair. Curve queries on an intersection curve of such a pair read the traced plan.

Why: SolidDraft's extrusions up to and from a torus face need the sections of a profile's flat walls. Keeping the untraced refusal lets Boolean callers run their trimmed-pair exclusion proofs first, so pairs those proofs separate keep their path and work. See [the torus face evidence](../evidence/p17-torus-faces.md).

Migration: A caller that already holds a curve of a plane and a torus, or that has no exclusion proof to try first, should read the pair through `intersect_surfaces_or_traced`. Callers that branch on `intersect.traced-pair-required` from `intersect_surfaces` see no change.
