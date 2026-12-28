# Open first, prove when asked

What was measured for [opening a file in one way](../pieces/08-step-import-repair.md#opening-a-file), on 28 December 2026. The files are other people's work, so none is stored here.

## The cause

Opening a file also tried to prove every solid exact, though nobody had asked. It did so through a queue of attempts, each a reader of its own: exact as written, exact after a repair of one flat, one cylinder or one edge, numerical by three families of splines, and exact again from what those left. A solid that none of them took went through all of them, and each built it again. On nir-049, a part of 23 faces, one of them made the exact surfaces again for every pair of faces, and the file took 82 seconds to open.

- **Class.** Every file, since the queue stood in front of all of them. It cost most where a solid is not exact.
- **Method.** One reader takes each body once and measures it ([every body opens](open-every-body.md)). One exact build proves it ([one way to exact](one-way-to-exact.md)), at opening only as far as that takes little for the size of the part, and in full when a caller asks. The limits count work and not time, so a file opens the same on every machine.
- **What it replaces.** That queue, the numerical readers for files, the repairs of single flats, cylinders, edges and gaps, and the questions about small gaps.

## Opening

1,279 files: 422 public files and the 857 of the import census. Both versions ran on one machine, side by side, and the better of two runs counts.

| | Before | Now |
|---|---:|---:|
| All files | 1,635 s | 81 s |
| Middle file | 161 ms | 17 ms |
| Files over 10 s | 20 | 1 |
| Files over 1 s | 290 | 6 |
| Files slower than before | | 0 |
| Bodies that open only as loose surfaces | 32 | 12 |

A file counts as slower where it takes a tenth more and 30 ms more.

The files that took over 10 seconds:

| File | Bodies | Before, s | Now, s | Full proof on request, s | Exact after it |
|---|---:|---:|---:|---:|---:|
| nir-048 | 1 | 83 | 0.02 | 0.5 | 0 |
| nir-049 | 1 | 82 | 0.01 | 0.5 | 0 |
| nir-046 | 1 | 74 | 0.03 | 0.01 | 0 |
| nir-051 | 1 | 48 | 0.01 | 0.5 | 0 |
| nir-050 | 1 | 48 | 0.01 | 0.5 | 0 |
| 00005594 | 5 | 28 | 10 | 0.8 | 0 |
| nir-054 | 1 | 26 | 0.01 | 0.5 | 0 |
| nir-055 | 1 | 26 | 0.01 | 0.5 | 0 |
| nir-059 | 1 | 23 | 0.01 | 0.4 | 0 |
| nir-058 | 1 | 23 | 0.01 | 0.4 | 0 |
| az9-001 | 14 | 22 | 0.2 | 3.9 | 8 |
| 00002788 | 1 | 21 | 0.2 | 1.6 | 1 |
| 00009391 | 2 | 14 | 0.2 | 0.02 | 0 |
| nir-045 | 1 | 14 | 0.1 | 0.04 | 0 |
| 00005886 | 1 | 12 | 0.1 | 0.9 | 1 |
| nir-191 | 1 | 11 | 0.2 | 0.07 | 0 |
| 00009206 | 13 | 11 | 5.9 | 3.9 | 0 |
| nir-178 | 1 | 10 | 0.2 | 0.09 | 0 |
| 00004060 | 3 | 10 | 0.05 | 0.2 | 0 |
| nir-047 | 1 | 10 | 0.01 | 0.5 | 0 |

## What is exact, and when

676 of these files had every solid exact before, 675 of them by the exact import, which the application ran before it opened a file.

| | Files |
|---|---:|
| Exact before, exact at opening now | 490 |
| Exact before, exact on request now | 185 |
| Exact before, not exact now | 1 |
| Not exact before, exact at opening now | 124 |
| Not exact before, exact on request now | 139 |

- **Changed from opening to request.** 185 files by the way the application opened them, and 38 by `open_step` alone, which had 223 files exact. The proof takes 28 ms for the middle one of these files and 1.7 s for the slowest in a hundred.
- **Lost.** 00007353, which only the opening had as exact. Two of its four solids have a spline edge up to 0.01 mm off a flat, and were exact only because a repair moved the flats. They open within that tolerance now. 00005665 has eight such solids of 135.
- **The six the trial lost.** The trial of the fit lost six files. The fit here loses none of them: its order of directions and distances, and corners placed where no number gives them, came after the trial.
- **The exact import** (`apply_source`), which a recipe runs, has 939 files exact where it had 675, and loses none. It takes 639 million units of work where it took 1,072 million.
- **Same shapes.** 1,223 exact solids were compared with those of the exact import before. All volumes agree within one part in ten million.

## Steps

A cut in half, a corner cut, a boss, a hole, a mirror, a round and a bevel were built on 682 files of one solid: all 522 that opened as numerical before, and 160 others at random. OpenCASCADE 8.0 measured the 4,276 results that both versions wrote.

- **None is invalid**, and all volumes and numbers of solids agree but one.
- **40 steps build that did not before, and one no longer does.** That one is a round of 1.9 mm along a plate 1 mm thick, in 00002629. OpenCASCADE does not make it either.
- **The one that differs** is a round in 00007847. The edge goes on smoothly round the part, and it used to be rounded all the way, as OpenCASCADE does it. The exact builder, which this change does not touch, rounds only the edge that was asked for.

## Parts that did not lead to it

320 files drawn at random from the [FreeCAD library](https://github.com/FreeCAD/FreeCAD-library), fetched after the work was done.

- **Opening:** 151 s before and 8.9 s now. None is slower.
- **Steps:** OpenCASCADE compared 1,639 results. None is invalid and none differs. 25 steps build that did not before.
- **One mirror is lost,** in lib-039: it took 19,996,886 units of the 20,000,000 that the check allowed, and takes a little more now.

## Other things found on the way

- **Large bodies were read twice.** The reader gave each body of a file an even share of the work, and every body larger than that was stopped, thrown away and read again. A body may now take half of what is left, small ones first.
- **Free edges far apart were compared exactly.** A sheet compares each free edge with every other. Binary64 now tells the ones that are plainly far apart. 00008543 takes half as long.
- **Which way made a solid exact depended on the allowance,** so an import could replay differently under another one. It does not now.
- **The faces of a constructed solid were built again for each pair of them** in its own check. They are built once.
- **A point where two faces meet was taken for a curve** when a wall was moved, and refused. It is no curve.
- **A part of an assembly that opened without a face** was not named among the problems of the file. It is.

## What is left

- 48 proofs still run out of 20 million units. A larger allowance may do them.
- 00009206 has more in it than the reader can take on 20 million units: 5 of its 13 bodies stay loose surfaces, as before.
- The proof of whole edges answers for exact and numerical geometry. A body within a tolerance has no such proof yet.
