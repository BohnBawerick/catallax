## 2026-12-29: ask whether a drawing closes before it leaves

Pieces: 8 and mesh display
Change: `PreviewMesh` gains `closed()`. It refuses with `mesh.preview-not-closed` a drawing that has a side with no triangle on its other hand, and names the faces that are missing, with the reason, or open. A face left out because it has no area leaves nothing open and is no fault. `preview_tolerant_body` also names in `omitted` a face that has no triangles where the drawing is open, whatever let it through.
Why: `omitted` says what is missing, but nothing asked it. An opened plate was saved as an STL without two of its walls.
Migration: none for a caller that only shows the drawing. Call `closed()` before writing an STL, a 3MF or a 3D PDF of a solid from it, and show the refusal in place of the file.
