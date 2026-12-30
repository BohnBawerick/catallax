## 2026-12-29: what is not sure to be a solid is none

Pieces: 6 (measurement), 7 (meshes), 8 (STEP import)

Change:

- A body with an `OpenedStep::unsure_side` opens as `Tier::SurfaceBody`, and `BodyOutcome::refusal` names the face. It is drawn as its surfaces, and has no weight, as before. `EditSolid::of_opened` refuses it with `tolerant.side-not-sure`, and so does every step on it.
- A body whose edges close only once it is sewn has its marks put right after sewing. Its changes list what was turned, as `FaceReversed` and `BoundaryReversed`. It gets a weight and can be proved exact.
- New refusal `tolerant.no-volume`: a result that closes and holds no volume, or less than none, is not written. The same holds for saving an opened body that was too much to look at while its file opened.
- New refusal `mesh.preview-no-volume`: `preview_tolerant_body` and `preview_numerical_body` do not draw a solid whose faces all look into it.
- `weigh::volume` gives the volume of a boundary with its sign. `weigh` still refuses one that is not above zero.
- `TolerantImport::unsure_side` gives what `OpenedStep::unsure_side` gives, by the body's place in the import.

Why: a file whose marks contradict each other can hold a ball less a cap, or the cap. An edit wrote its guess with marks that agree, so the reopened result was taken for sure and had a wrong volume. And a closed surface model that looks inward was shown with a volume below zero.

Migration: show the reason of `BodyOutcome::refusal` for a body that opens as surfaces. Do not retry a `tolerant.side-not-sure` or `tolerant.no-volume` step on a mesh: the solid it would start from is not known.
