## 2026-12-27: moving a whole skin

Pieces: 3 (topology)

Change: `catallax_topology::numerical::surface::skin` adds `move_skin` with `Skin` and its parts, `SkinOptions`, `MovedSkin`, `SkinRefusal` and `WallLimit`. It moves a skin of tangent spline faces by a signed distance. Neighbours keep one shared edge, and one proof covers folds and parts of the skin that meet. A distance that is too large refuses with the place and the largest distance proved to work, if one was proved before the work ran out. See [moving a whole skin](../SURFACE-BODIES.md#moving-a-whole-skin). New refusal codes: `surface-body.skin-too-far`, `surface-body.skin-crease` and `surface-body.skin-malformed`.

Why: hollowing a body needs its whole skin moved. `certified_offset` and `certify_offset_regularity` answer for one face at a time.

Migration: none. These are additions.
