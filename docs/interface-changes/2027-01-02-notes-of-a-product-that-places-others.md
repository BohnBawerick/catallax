## 2027-01-02: notes of a product that places others

Pieces: STEP writer and reader of product and manufacturing information, assembly exchange
Change: the notes, datums, sizes, distances and tolerances of an assembly's own product are read and written by the code that does it for a part. `catallax_import::read_step_pmi_of` reads those of chosen product definitions. `catallax_step::write_step_with_faces` says which number each face was written as, and `PartDocument` carries them. `compose_step_assembly_with_notes` writes them on a composed assembly; `StepDefinition` has a new `product` field. A datum or datum reference compartment with a name, description, identifier or `.T.` flag is read, as are bounds of a symmetric tolerance listed upper first, a degree given to thirteen digits, and `full angle dimension`.
Why: a second reader and writer for assemblies lost units, datum letters, modifiers and equal dimensions.
Migration: set `product: None` in a `StepDefinition` that has no product to name.
