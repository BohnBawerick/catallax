# Exact or within a tolerance

Each step of a recipe is built once. This table says what makes its result exact and what
takes it within a tolerance. `crates/catallax-features/tests/exact_or_fitted.rs` reads the
table. It builds an example for each cell that does not say "never", and it checks that
every operation has a row.

The rule is the same for all of them. A step that reads a body with tolerances is built
within a tolerance, and nothing else is tried. On exact bodies the exact construction
decides before it builds, from the kinds of the faces and where they meet. Where it says
no, the step goes on within a tolerance, and the no has cost next to nothing. The code is
`evaluate_ways.rs`.

"An opened part" is a body of a STEP file that the caller has opened
([opening a file](pieces/08-step-import-repair.md#opening-a-file)).

| Operation | Exact | Within a tolerance |
| --- | --- | --- |
| `block` | always | never |
| `cylinder` | always | never |
| `sphere` | always | never |
| `cone` | always | never |
| `torus` | always | never |
| `extrude` | always | never |
| `extrude_tapered` | always | never |
| `extrude_through` | on an exact body | never |
| `extrude_from` | on an exact body | never |
| `extrude_to` | up to a face of an exact body | up to another face, or the body has tolerances |
| `extrude_next` | up to an exact body | up to another body, or the body has tolerances |
| `extrude_on_face` | on a face of an exact body | on another face, or the body has tolerances |
| `revolve` | always | never |
| `hole` | every meeting of a wall of the hole with a face has a closed form | any other meeting, or the body has tolerances |
| `boolean` | every meeting of two faces has a closed form | any other meeting, or a body has tolerances |
| `imprint` | on an exact body | any other mark, or the body has tolerances |
| `split` | of an exact body | any other split, or the body has tolerances |
| `fillet` | the rolling ball leaves planes, cylinders, cones, spheres and tori, or an envelope with a proved form | the ball rolls on other faces, or the body has tolerances |
| `fillet_variable` | the edge is between two flats, and the flats at its ends are square to it | any other edge, or the body has tolerances |
| `fillet_g2` | the edge is between two flats, and the flats at its ends are square to it | any other edge, or the body has tolerances |
| `chamfer` | of an exact body | any other edge, or the body has tolerances |
| `shell` | the faces inside have exact offsets | another face is offset, or the body has tolerances |
| `offset` | the faces have exact offsets | another face is offset, or the body has tolerances |
| `thicken` | of faces of an exact body | of other faces, or the body has tolerances |
| `draft` | of an exact body | any other face, or the body has tolerances |
| `sweep` | along lines and arcs | never |
| `loft` | ruled, between straight edges | never |
| `wrap` | onto a plane or a cylinder of an exact body | onto any other face, or the body has tolerances |
| `fill` | a path of its own, or a face of an exact body | a face of a body with tolerances, or one with no exact construction |
| `pattern` | of an exact body | where the exact copies are refused, or the body has tolerances |
| `mirror` | of an exact body | where the exact image is refused, or the body has tolerances |
| `twist` | never | always |
| `bend` | never | always |
| `form` | never | always |
| `import_step` | every number of the solid fits together | the solid is measured and repaired |

These make something else than an exact body or one within a tolerance, and do not choose:
`sketch`, `path`, `offset_path`, `shell_graded`, `thicken_graded`, `lattice`, `gyroid`,
`smooth_blend`, `mesh_boolean`, `mesh_decimate`, `import_iges`, `import_mesh` and
`scan_import`.
