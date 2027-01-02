# What is told of doubtful sides, closed surface models, and several solids in one part

## Sides

| Before | Now |
| --- | --- |
| in a file of more than about a thousand faces, a face that was marked the wrong way round stayed so, and the body had no weight: `measure.side-not-sure` | the marks are put right when the file is opened, for bodies of up to some three thousand faces. In a larger one they are put right when the body is weighed or edited. In a file with many faces this look has an allowance of its own and takes nothing from the request that opens the file |
| `UnsureSide` has `reason` | it has `advice` too, which says what a person can do. The detail of `measure.side-not-sure` and `tolerant.side-not-sure` and `BodyOutcome::refusal` end with it |
| a body whose faces lie on each other was "no line goes through its shell cleanly" | the reason says how far apart the faces are, and the advice that the body encloses nothing |

## Closed surface models

A file can declare a `SHELL_BASED_SURFACE_MODEL` whose shell closes. Its tier was a solid
already, and the body in the model (`OpenedStep::solid`) was a surface. Now that body is a
solid too. `Declaration::declared_solid` still says what the file calls it, so an
application can tell its user: "the file calls this a surface; it is closed, so it is shown
as a solid". A closed skin too large to be looked at when the file is opened stays a surface in
the model, as its faces may all look into it. Its weight is given all the same.

## Several solids in one part

New: `catallax_import::join_step_solids(product, &[PartFile { name, step }], dec)` joins
finished STEP files into one file with one product that has all their solids. Each solid
stands where its own file has it and has the name that is given. The files may be exact ones
of `write_step` and ones within a tolerance, such as `Published::bytes`, side by side. The
joined file states the widest tolerance of them. Opened again, every solid is a body of the
file with its name, and all have one product. Names may have any letters: they are written as
Part 21 has them and read back the same.

Refusals: `step.join-nothing`, `step.join-source`, `step.join-not-one-part` (an assembly, or
a file without a product), `step.join-units`, `step.join-notes` (datums in more than one of
the files) and `step.join-broken`.
