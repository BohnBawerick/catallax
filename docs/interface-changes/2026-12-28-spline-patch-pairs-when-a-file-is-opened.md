# Pairs of spline patches when a file is opened

What changes for a caller of `open_step` and of `intersect_surfaces`.

- Two spline patches whose sides are written as one curve are refused by `intersect_surfaces` at once, with `intersect.spline-pair-boundary-overlap`. Before, the search for their shared curves ran until the allowance was spent and refused with `numbers.operation-budget`.
- Opening a file whose solid has such faces, or two spline faces of several knot spans that do not meet, no longer spends the operation's allowance on the check of the solid's faces. The body opens in the same tier as before the search was added, for the same work.
- A pair of spline patches that the check of a solid's faces cannot decide within a twentieth of the operation's target is recorded as not decided, with `numbers.attempt-cap`, and what it spent is given back. It shows in `OperationWork::refunded`.
- `RationalPatch::proves_apart_from` now proves patches of several knot spans apart. It returned `false` for every such patch before.
