# STEP assemblies

Status: implemented for roadmap step 7.1. The application entries are
`catallax_app::step_assembly::{open, write}`.

## Structure

A STEP file is answered as a list of definitions and one root. A definition is
a part or an assembly, and appears once however often it is placed. An assembly
holds components, each with an instance name, the index of the definition it
places, a translation in millimetres and a unit quaternion `[x, y, z, w]`.
Assemblies nest to any depth up to 256. A definition has a name (the STEP
product name, or the product id when the name is empty) and a part number (the
product id). The shape matches SolidDraft's assembly document: a definition is
a source, a component places it.

A file of one part is a structure whose root is that part, and whose part file
is the input, byte for byte. A file with several top-level products gets a root
assembly named after the file that places each at the origin. An assembly
product that also holds geometry gets that geometry as a part inside it.

## What is read

AP203, AP214 and AP242 write product structure with the same entities.

- `PRODUCT`, `PRODUCT_DEFINITION` and `NEXT_ASSEMBLY_USAGE_OCCURRENCE`.
- Placement by a relationship of two representations, named by a
  `CONTEXT_DEPENDENT_SHAPE_REPRESENTATION` or found between the two products,
  in either order, with an
  `ITEM_DEFINED_TRANSFORMATION` or `CARTESIAN_TRANSFORMATION_OPERATOR_3D`,
  or by `MAPPED_ITEM`, with or without a usage record. Records that state one
  place for one usage are one occurrence. More mapped items or relationships
  than usages place further copies. A product that nothing uses and whose shape
  another product places is left out.
- Each placement frame in the length unit of its own representation context.
  Each part keeps its own context, so an inch part in a millimetre assembly
  keeps its size.
- The one surface colour of a part's solids or faces. Face colours stay in the
  part file.

## Parts

Each part comes as a STEP file that holds that part alone, in its own
coordinates, under the source file's entity numbers, with its colours, layers
and manufacturing information. A style or layer list that covers several parts
is cut to each part's own entries. `open` opens each through
`tolerant::opened::open_step`, the ordinary STEP import, under the step id
`import`. An application keeps the file as it keeps any imported part.

A part that does not open is named in the problems and stays in the structure
with its error. The other parts open.

## What is left out

Placements are rigid. A mirrored or scaled copy places a definition of its own,
named after the part with "(mirrored)" or "(scale 2)", whose part file has the
mirror or the scale in its geometry. A sub-assembly placed so gets such a
definition for each part in it. An occurrence without a stated position is at
its parent's origin. An occurrence whose position cannot be read is left out and
named. So is a part without geometry, every copy of a definition with nothing left
in it, and an occurrence that would make an assembly contain itself. An
assembly whose parts are in other files is refused. PMI that belongs to an
assembly, tessellated STEP and per-occurrence colours are not read.

## Writing

`write` takes the same structure and writes one AP242 file with one copy of
each definition. Every part supplies a single-part STEP file: the one `open`
answered, or the application's ordinary STEP export of a part it built or
edited, exact or numerical. The writer copies that file's entities, names its
product, and adds the usage and placement records. Geometry is not rebuilt. A
colour given for a part is added to its solids unless they already have it. A
structure whose root is a part is written as that part's file, byte for byte. A
part file with an entity number too large to renumber is refused.

`catallax_step::assembly::write_step_assembly` and
`catallax_import::assembly::read_step_assembly` are unchanged entries for
callers that hold kernel models: they build and recognise exact parts with
semantic PMI, and the reader refuses a file it cannot read whole. The reader
now shares the structure walk above, so it also reads mapped-item placements
and takes each frame's unit from its own context. Opening a whole file as bodies
uses the same walk and the same reading of frames, described in
[piece 8](08-step-import-repair.md#bodies-in-their-assemblys-place).

## Evidence

`crates/catallax-app/tests/step_assembly.rs` builds a rig whose subassembly is
placed twice and whose pin is placed five times, writes it, opens it, writes
what it opened and compares definitions, part numbers, instance names and world
poses. It also reads mapped items, a mirrored and a scaled copy, a metre
context, an inch part and an unreadable part.
`crates/catallax-app/tests/step_assembly_readback.py` reads the written files
with OpenCASCADE.

Public AP214 assembly files from [STEPcode](https://github.com/stepcode/stepcode/tree/24783b448511b8f6bce2829286a3f00015430236/data/ap214e3)
were opened, written and opened again on 23 December 2026, and read by
OpenCASCADE before and after:

| File | Definitions | Occurrences | Result |
|---|---:|---:|---|
| `as1-oc-214` | 9 | 27 | All parts open. OpenCASCADE's paths, names and poses match both files, with equal part volumes and boxes. |
| `dm1-id-214` | 4 | 7 | All parts open. Poses, volumes and boxes match. |
| `io1-cm-214` | 1 | 0 | A single part, which opens. |
| `sg1-c5-214` | 1 | 0 | A single part that opens only as surfaces. |
| `s1-c5-214` | | | Refused: its parts are in other files. |
