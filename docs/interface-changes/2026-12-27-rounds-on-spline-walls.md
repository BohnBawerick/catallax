## 2026-12-27: rounds on spline walls, and no crash on any input

Pieces: numbers, shapes, topology, intersect, boolean, measure, features, step, application, command line

Change: a circle extruded from, or up to, the wall of a spline extrusion builds, joins the wall, cuts it, and can be mirrored, patterned and written to STEP. Before, the engine panicked: moving a body moves its curves, and the two curves that only a spline patch has, a patch cut by another surface and a patch against a patch, had no rule for a move. An extrusion from a face makes its end cap by moving the start cap.

How:

- shapes: `Mover` moves the surfaces and curves of one body. It moves each shared patch and atlas once, so curves and faces that shared a definition still do. A patch section keeps its cells, which are in the patch's parameters and do not change with a move. `SectionSurface` takes elliptic cylinders. `PatchSectionBranch` gives its crossings with a line of constant parameter, its box, and a proof that it is clear of a patch. `RationalPatch` inverts a straight sweep of any degree by the remainders of its profile's two equations, with no root to isolate.
- intersect: a section's meetings with a third surface say which only touch. Two patches meet through the patch pair solver when their nets are not apart. An ellipse with rational semi-axes meets a patch as a circle does. A spline with two ends is never a whole line, circle or ellipse.
- boolean: a Boolean refused on an extruded spline wall is tried again with the walls as patches. A second attempt that is refused too gives its work back and keeps the first refusal's code, so a caller with another construction still has its allowance. A point is placed in a trimmed patch face by a line in the patch's parameters. `PatchRegion` and `edge_on_patch` give that reading to other pieces.
- measure: size and volume of a patch face that rounds or planes cut.
- step: a patch face that rounds cut, or a straight swept wall that planes cut, is written with its whole patch and its trimmed edges. Those edges have no curve in the patch's parameters. A caller with `Seams::Required` gets `numbers.geometric-gap-unproven` for such a face, as before, and its own second writer. A long section is fitted in shorter ranges where its derivatives need them.
- numbers: `guard` turns a failed internal check into the refusal `kernel.internal-fault`. Each recipe step and each application query runs in it. `catallax-verify` still reports `internal-error` for it.

Refusals: `kernel.internal-fault` is new, and so are `intersect.linear-order`, `intersect.cyclic-order`, `intersect.branch-witness`, `intersect.contact-order`, `intersect.point-off-curve`, `intersect.infinite-meetings`, `intersect.arc-ends`, `boolean.edge-merge`, `boolean.inexact-section`, `boolean.arc-ends` and `intersect.patch-elliptic-cylinder-*`. Each stands where the engine could panic, or names a slanted round's own limit. Existing codes keep their meaning; a refusal of an end condition on a spline face now also gives the reason below it.

An extrusion up to a spline wall that touches it along edges of its profile builds, with no wall there. It refused `features.unsupported-curved-limit` before.

Migration: `Isometry::curve` answers patch sections and patch pairs. A match on `SectionSurface` needs the elliptic cylinder. Work counts change where a spline wall is met.
