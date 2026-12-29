# Memory of a large file's export

Census file `00009272` is a 329 MB STEP file with 20 solids and 676,800
oriented edges. On base `c86ce7ccd` it opens, and its export then reaches the
6,144 MiB memory guard, so there is no document to read.

## Cause

Three copies of the same data were alive when the document was written:

- The parsed source. Every number, enumeration and type name was a heap string
  of its own, at 32 bytes or more each, beside a parameter of 48 bytes.
- Every new entity of every written body, as parameters, until the last body
  was finished.
- The finished text.

The new entities outweigh the text they become several times over, and nothing
reads them again once their references are checked.

## Change

- A finished body is checked and kept as its text
  ([tolerant_step.rs](../../crates/catallax-import/src/geometry_source/tolerant_step.rs)).
  Its parameters are dropped before the next body starts. The checks, their
  charges and the order of the entities are unchanged.
- A parameter's text of up to 22 bytes is held in place
  ([text.rs](../../crates/catallax-import/src/part21/text.rs)). A parameter
  takes 32 bytes instead of 48, and most of them need no heap block. Longer
  texts go to the heap as before. The parsed form is private to the crate, so
  no public interface changes.

## Results

One kernel thread, unlimited work. Live heap comes from a counting allocator,
in runs of their own.

| `00009272` | Base | Text by body | Both changes |
| --- | ---: | ---: | ---: |
| Live heap after opening | not measured | 4,033 MiB | 3,589 MiB |
| Highest resident memory at the end of the export | guard reached | guard reached at 6,157 MiB | 5,650 MiB |
| Document | none | none | 856,048,057 bytes |
| Export work | none | none | 5,974,645,319 |

OpenCASCADE 8.0.1's normal read accepts the document: valid whole, 20 of 20
solids valid, nothing left free. It takes 363 s on a shared host and 7.2 GB of
its own memory. The guard covers Catallax, not that reader. The document was
written about four minutes after the start, inside the census's 600 s.

The file ran again after the merge with main `89f511bea`. The document has the
same length and the normal read accepts it again, 20 of 20, in 157 s. The
resident memory at the end of the export was not measured again.

The strict raw check then reaches the guard, so this file has **no strict raw
answer**. The export is saved before that check starts, as for the census files
whose raw check runs out of time.

On `00009392` the export keeps its length of 24,171,641 bytes and its work of
145,247,181 through the second change. Resident memory after opening falls from
116,084 kB to 99,420 kB.

## What is left

- 676,800 edge traces of 1,496 bytes each, 965 MiB, are the largest block that
  remains. A smaller sample would change a public type.
- The document still carries the source's own topology beside the bodies that
  replace it, about half of its length. Leaving it out would change the bytes
  of every export, so it was not done here.
- The margin under the guard is about 490 MiB. A larger file can still reach it.

## Tests

- `written_entities_end_as_the_graph_would_write_them` in
  [tolerant_step.rs](../../crates/catallax-import/src/geometry_source/tolerant_step.rs):
  the same bytes and the same work both ways.
- `a_text_reads_back_whole_on_either_side_of_the_held_length` and
  `a_parameter_takes_thirty_two_bytes` in
  [text.rs](../../crates/catallax-import/src/part21/text.rs).
