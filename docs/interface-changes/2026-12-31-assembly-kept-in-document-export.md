## 2026-12-31: a written STEP document keeps its assembly

Pieces: 8 (import), 9 (STEP assemblies)

Change: `OpenedStep::export_step_document` writes the file's assembly as it was read: usages, mapped items, the names of the assembly, of its parts and of its occurrences, and the place and turn of each. Every part is written once, at its own origin, however often the assembly uses it. `SelectedStepFile::bodies` still has one record for each opened body; occurrences of one part share its `source_entity` and `roots`.

Bodies open where the assembly puts them, as before, and `OpenedStep::parsed_source` is still the graph with the bodies in place. This replaces what [the note of 27 December](2026-12-27-bodies-in-their-assemblys-place.md) says of `export_step_document`.

New: `catallax_numbers::scoped_tasks` runs independent items on the kernel's threads where an item may give the charges of a refused attempt back, which `scoped_in_order` cannot replay. The document export writes its bodies through it. Its answer, bytes and work count do not depend on the number of threads.

Why: a saved assembly lost its names, and every part in it was at the origin with no turn.

Migration: a reader of a written document that took each solid for a body in place has to apply the assembly's transforms, as any STEP reader does.

Limit: a file opened with a pose is still written with its bodies in place and without usages.
