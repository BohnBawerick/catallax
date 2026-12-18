# P6 6.13: mesh Booleans on general input

Roadmap step 6.13 lists mesh Booleans among its rare tools, done when "each works on the agreed cases through the app". COVERAGE Q8 sets the bar as general input, not a first build. This page is the kernel half. The SolidDraft command is separate.

The first build ([RECIPE.md section 4.21](../RECIPE.md#421-mesh-booleans)) refused any two triangles that overlap in one plane with `mesh-boolean.coplanar`. Boxes that share a face plane, a pocket flush with a face and a mesh combined with itself all refused. That refusal is gone.

## Construction

[boolean.rs](../../crates/catallax-import/src/mesh/boolean.rs). Two triangles that overlap in one plane now cut each other along the parts of their edges that lie inside the other. Each clipped end is the exact rational point `u + t (v - u)` on the edge, with `t` from exact projected orientations, so both triangles beside an edge get the same points. After the cut, every piece lies either in the other surface or off it:

- A piece in the other surface lies in a triangle of the other mesh that overlaps its own, and its normal agrees with that triangle's or is opposite. The result keeps one copy, the target's, when the normals agree and the operation is `union` or `intersect`, or when they are opposite and the operation is `subtract`. Otherwise it keeps none, because material then lies on both sides of the face or on neither.
- Every other piece is decided as before, by one exact winding number per flood-filled set of pieces.

The result still passes the full closed-mesh check of section 4.19. A result that touches itself along an edge or at a point still refuses with `mesh-boolean.non-manifold`, because no manifold solid holds it, and a mesh import refuses the same surface.

## Agreed cases

The case list is proposed and waits for the owner. The ids below are those of the proposal.

Tests: `catallax-features` [tests/mesh_boolean_general.rs](../../crates/catallax-features/tests/mesh_boolean_general.rs). Each case builds the union, the difference and the intersection under the application's 100M allowance. Every built triple is checked against the two exact volume identities V(A u B) + V(A n B) = V(A) + V(B) and V(A - B) + V(A n B) = V(A).

| Id | Case | Union | Subtract | Intersect |
| --- | --- | --- | --- | --- |
| M1 | Two sphere meshes in general position (the first build's test) | 374 faces | 290 faces | 152 faces |
| M2 | Box 0..2 and box 1..3 along x, sharing four face planes | 12, one lump | 4 | 4 |
| M3 | Two 2 mm boxes face to face | 16, one lump | 8 | empty |
| M4 | 4 mm box with a 2 x 2 x 2 pocket flush with its top | 64 | 56 | 8 |
| M4 | The same box with a slot flush with its top and two sides | 64 | 48 | 16 |
| M5 | A 4 mm box with itself | 64 | empty | 64 |
| M5 | A sphere mesh with itself | the sphere | empty | the sphere |
| M6 | A 2 mm box on another, moved half its width | 16, one lump | 8 | empty |
| M7 | A 32-sided prism through an 8 x 8 x 4 box, both caps flush | 256 | 256 - prism | the prism |
| M9 | Two sphere meshes of 19,800 triangles each | 22.5M work | 22.0M work | 21.9M work |
| M10 | Two 2 mm boxes sharing one edge | `mesh-boolean.non-manifold` | 8 | empty |

Volumes are in mm³ and exact. The prism's volume is worked out from the corners the STL file writes, by the shoelace formula. M2 refused with `mesh-boolean.coplanar` on main; so did every other case with a shared plane.

### Generated sets (M8)

Two seeded sets. The generator is a fixed xorshift, so every machine builds the same pairs.

- **Boxes, 200 pairs.** Boxes on a half-unit grid. The tool is turned by one of four quarter turns and moved by half units, so faces coincide often. Each result is also counted in half-unit cells, which share nothing with the Boolean. The cell count gives the exact volume, and it says whether the result touches itself: an edge with only its two diagonal cells filled, or a vertex round which the filled or the empty cells fall apart. Of the 600 Booleans, 589 built and 11 refused with `mesh-boolean.non-manifold`. Every volume matched the cell count, and every refusal was a result the cells call non-manifold. No built result was one the cells call non-manifold.
- **Mixed shapes, 100 pairs.** Boxes, octagonal prisms, sphere meshes and torus meshes on the same grid. Of the 300 Booleans, 293 built and every built triple met both identities. The 7 refusals were checked by hand. Six are a vertex or an edge of one solid lying on a face of the other: a sphere's pole on a prism's cap (cases 13, 27 and 59), a prism's side edge on a face (cases 21 and 98). The seventh, case 35, refuses both its union and its intersection. The torus's inner equator vertex at 270 degrees lies on the prism's cap at y = -1. The torus is a saddle there, so the cap cuts it in an X: the empty region of the union and the material of the intersection each pinch to that point.

The tests pin these counts.

## Checks

### OpenCASCADE read-back

OpenCASCADE 8.0.1.1 (`cadquery-ocp`) read each STEP export with `StepToTopoDS_Builder` at 1e-7 mm, healing off. Each is one solid that passes `BRepCheck_Analyzer`. Volumes are OpenCASCADE's against Catallax's exact ones.

| Export | Volume (mm³) | Relative error |
| --- | ---: | ---: |
| M2 union, subtract, intersect | 12, 4, 4 | 3.0e-16 or less |
| M3 union | 16 | 2.2e-16 |
| M4 pocket, slot | 56, 48 | 1.5e-16 or less |
| M5 union | 64 | 2.2e-16 |
| M6 union | 16 | 0 |
| M7 subtract | 206.056873123 | 2.8e-16 |
| M7 intersect | 49.943126877 | 7.1e-16 |

To repeat: `CATALLAX_MESH_PROOF=out cargo test --release -p catallax-features --test mesh_boolean_general`, then `python tools/step-regressions/check_mesh_boolean_general.py out` with OCP 8.0.1.1.

### No changed answer, no work rise

On the same station, main (`2dc0757de`) and this change ran `mesh_boolean_decimate`. Each of its 18 builds kept its work count to the unit and wrote the same STEP bytes (same SHA-256). The only new line is the shared-plane union that main refused. Pairs that do not overlap in one plane take the same path as before: the coplanar cut and the coincident test run only for pieces whose triangle overlaps one of the other mesh's.

## Status against the done-when line

The kernel half meets the proposed list: M1 to M10 build, or refuse only where no manifold solid exists, and the generated sets back them with independent witnesses. The list itself needs the owner's agreement. The app half, the SolidDraft command, is separate. COVERAGE Q8 also covers decimation, which this change does not touch.
