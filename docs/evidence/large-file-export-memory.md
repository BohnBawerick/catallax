# Memory of a large file's export

Census file `00009272` is a 329 MB STEP file with 20 solids and 676,800
oriented edges. On base `c86ce7ccd` it opens, and its export then reaches the
census's 6,144 MiB memory guard, so there is no document to read.

## Cause and change

The [work on large files](large-files.md) holds the parsed source in about half
of the memory. The export still reached the guard with it, at 6,158 MiB. Every
new entity of every written body stayed as parameters until the last body was
finished. They take several times the text they become, and nothing reads them
again once their references are checked.

A finished body is now checked and kept as its text
([tolerant_step.rs](../../crates/catallax-import/src/geometry_source/tolerant_step.rs),
[selected_step.rs](../../crates/catallax-import/src/tolerant/opened/selected_step.rs)).
Its parameters are dropped before the next body starts. The checks, their
charges and the order of the entities are unchanged.

## Results

One kernel thread, unlimited work.

| `00009272` | Large-file work alone, `847f1361d` merged | With finished bodies as text |
| --- | ---: | ---: |
| Highest resident memory of opening and export | guard reached at 6,158 MiB | 4,873 MiB |
| Live heap after opening | not measured | 2,932 MiB |
| Highest live heap of the export | not measured | 4,685 MiB |
| Document | none | 856,048,057 bytes |

The memory in the last column comes from a run of opening and export alone,
with a counting allocator. The census profile saves the same document.
OpenCASCADE 8.0.1's normal read accepts it: valid whole, 20 of 20 solids valid,
nothing left free. That reader takes 6.9 GiB of its own, which the guard does
not cover.

The run then reaches the guard, so this file has **no strict raw answer**. A run
without the guard shows where. The document is saved after 62 s. The observer,
the census's own program, then goes on to more than 18 GB and was stopped before
it wrote its answer. What it does there is compare the saved bytes and list its
evidence as JSON. The list is the likely cause and was not measured apart. The
kernel's opening and export are over by then.

On main `c1ff99d88`, which has the large-file work in its final form, the file
still reaches the guard without this change, at 6,146 MiB and with no document.
With it, the census profile saves the document, and its highest resident memory
up to then is 5,204 MiB. The 4,873 MiB above is from another kind of run, so the
two do not compare. The normal read accepts 20 of 20 solids again.

The exports and weights at `b9df08260` with the work on poles at `5dc0affca`
give the same picture. Without this change they reach the guard at 6,146 MiB
with no document. With it, the document is saved at a peak of 5,174 MiB, has the
same size as above, and the normal read accepts 20 of 20 solids. The run reaches
the guard after that, as before. With the later head `009caadd3` merged the
peak up to the saved document is 5,186 MiB, and the rest is the same.

Six other files were saved with and without the change: `00002382`, `00004710`,
`00005235`, `00005604`, `00008265` and `00009392`. Each document is the same to
the byte, at the same work.

## What is left

- The margin under the guard is about 940 MiB. A larger file can still reach
  it.
- The document still carries the source's own topology beside the bodies that
  replace it. Leaving it out would change the bytes of every export.

## Test

`written_entities_end_as_the_graph_would_write_them` in
[tolerant_step.rs](../../crates/catallax-import/src/geometry_source/tolerant_step.rs):
the same bytes as from the graph, and a reference to an absent entity is
refused.
