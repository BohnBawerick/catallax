# Kernel gap notes

Seven research notes on gaps in the kernel. Each says what was read, gives a method someone could build, says how OpenCASCADE 7.9.3 handles the same problem, and names the code the method would replace. They are readings, not changes to the kernel. File and line references describe the tree when the notes were written.

A source marked "Abstract only", "Not obtained" or "Not read" supplies no step. No OpenCASCADE code is copied.

| Note | Gap |
| --- | --- |
| [Contact in a Boolean](01-boolean-contact.md) | Coincident and touching faces, and shared pieces. |
| [When a tolerant solid is valid](02-tolerant-validity.md) | The acceptance test for a tolerant body. |
| [Proving faces apart](03-faces-apart.md) | Separating planes, hulls and normal cones. |
| [Triangulating a face that closes on itself](04-closed-faces.md) | Seams, poles and a finite cover. |
| [A nearest-point search that cannot miss](05-nearest-point.md) | Exclusion by hulls before any Newton step. |
| [Fitting surfaces together under relations](06-constrained-fitting.md) | Which relations to enforce. The solver is not covered. |
| [Bounding the gap along a whole edge](07-edge-gap.md) | A certificate in place of sampled stations. |

Notes 7, 2 and 1 depend on each other in that order and are the suggested place to start.

## Unread sources that block a step

- Note 3: the Sederberg and Meyers loop test was not obtained, so the note does not say whether a march can miss a closed interior loop.
- Note 4: Caroli and Teillaud's triangulation criterion was not read.
- Note 5: the cone test that finds every distance extremum (Cohen and Johnson) was not obtained.
- Note 6: the simultaneous fit (Benko and others) was not read.
