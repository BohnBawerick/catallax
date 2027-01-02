# Piece 10: the editing engine

`catallax-edit` holds the working copy of a solid inside one edit, in binary64, and every operation that is built within a tolerance. [Exact or within a tolerance](../EXACT-OR-FITTED.md) says when a step comes here, and the [architecture](../ARCHITECTURE.md#where-each-operation-is-built) names the place of each operation.

## What it holds

- The working solid (`solid.rs`): vertices, edges and faces with a tolerance on every vertex and edge, its geometry (`geom.rs`) and the readings of it that searches use.
- How two faces meet (`meet/`): the curves two surfaces share, where a curve goes through a surface, bounds on distances that hold for every point of a part, and proofs that two faces keep apart.
- The cut within a tolerance (`cut/`), of two solids and of many faces at once.
- The operations: hollow, wall and offset (`hollow/`), rounds and bevels (`round/`), draft (`draft.rs`), holes and sweeps up to a face (`hole/`), and steps on faces (`face/`).
- The distances that say how close is the same (`close.rs`).

## What it may not do

- It reads and writes no file. It may depend on `catallax-numbers`, `catallax-shapes`, `catallax-topology` and `catallax-recipe`, and on nothing that reads or writes STEP or IGES. `tools/checks/test_one_home.py` holds this.
- It does not judge its own results. `catallax-import` writes each result, reads the bytes again and judges them (`tolerant/edit/gate.rs`), and holds the handle `EditSolid` that ties a working solid to its judged file. An operation here returns a solid and never a handle.
- It decides nothing from points alone. A kind of meeting, a side or a "these keep apart" is decided with a bound over the whole part, or the operation refuses and says where.
- It may propose for an exact body and never decide for it: an exact body's topology is proved by exact predicates.

## Numbers

Work is charged through the `Decider` it is given, so a step ends with the same answer on every machine and at any number of threads. Parallel loops put their results together in a fixed order.

## Tests

The unit tests of each file are beside it. The tests that build whole steps through the recipe are in `crates/catallax-features/tests` and `crates/catallax-import/tests`.
