## 2026-12-17: Numerical surface bodies from STEP surface models

Pieces: 3 (topology), 8 (STEP import), the census observer `opened_import`

Change: `tolerant::opened::open_step` and `open_checked_step` can admit the sheet of a surface model as a numerical surface body. `BodyView::Numerical` then holds a `NumericalBody` whose `kind()` is `BodyKind::Surface`, and the body's `Tier` is `SurfaceBody`. Before, numerical storage always meant `RepairedSolid`. `catallax_topology::numerical::admit_import_kind_under` admits an import definition of either kind; `admit_import` and `admit_import_under` still admit solids. The selected document writes such a body's `SHELL_BASED_SURFACE_MODEL` under the source body's name, as it does for a reopened sheet. The census observer reports `"kind": "surface"` for these exports, so its raw check reads them as surfaces.

Why: decision D5 asks import to publish every surface model of the 27 non-manifold census files as a named surface body. Most of them failed the strict incidence proof on rounded decimals and stayed retained source surfaces, with no B-rep and nothing to export. See the [import contract](../pieces/08-step-import-repair.md#surface-bodies) and the [D5 measurements](../research/step-import-repairs/README.md#d5-which-27-files).

Healing also changes for files that write a face's bounds as `FACE_BOUND` only. Its planar orientation check reads a lone unmarked bound as the outer boundary, and among several unmarked polygonal bounds the one of largest area. It no longer reverses such an outer bound as if it were a hole, so `HealingReport` lists fewer `BoundaryReversed` changes for those files.

Migration: code that reads `BodyView::Numerical` from an opened file as a solid must check `kind()`. `DirectSolid::from_opened` already refuses a surface body with `direct.not-solid`. A body an exact repair or a left-out face took keeps that answer, so no certified body changes.
