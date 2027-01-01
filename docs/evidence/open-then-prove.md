# Open first, prove when asked

What was measured for [opening a file in one way](../pieces/08-step-import-repair.md#opening-a-file), on 28 and 29 December 2026. The files are other people's work, so none is stored here.

## The cause

Opening a file also tried to prove every solid exact, though nobody had asked. It did so through a queue of attempts, each a reader of its own: exact as written, exact after a repair of one flat, one cylinder or one edge, numerical by three families of splines, and exact again from what those left. A solid that none of them took went through all of them, and each built it again. On nir-049, a part of 23 faces, one of them made the exact surfaces again for every pair of faces, and the file took 61 seconds to open.

- **Class.** Every file, since the queue stood in front of all of them. It cost most where a solid is not exact.
- **Method.** One reader takes each body once and measures it ([every body opens](open-every-body.md)). One exact build proves it ([one way to exact](one-way-to-exact.md)), at opening only as far as that takes little for the size of the part, and in full when a caller asks. The limits count work and not time, so a file opens the same on every machine.
- **What it replaces.** That queue, the numerical readers for files, the repairs of single flats, cylinders, edges and gaps, and the questions about small gaps.

## Opening

1,279 files: 422 public files and the 857 of the import census. Before is main at `15d7d8530`. Both versions ran on one machine, side by side, and the better of two runs counts. The search for the nearest point on a surface set off by a distance is the later one that leaves out parts by their normals: with the first shared search, 15 of the 24 files that have such surfaces took up to ten times as long, on main as here.

| | Before | Now |
|---|---:|---:|
| All files | 1,473 s | 78 s |
| Middle file | 110 ms | 12 ms |
| Files over 10 s | 20 | 0 |
| Files over 1 s | 277 | 7 |
| Files slower than before | | 0 |
| Bodies that open only as loose surfaces | 32 | 7 |

A file counts as slower where it takes a tenth more and 30 ms more.

The files that took over 10 seconds:

| File | Bodies | Before, s | Now, s | Full proof on request, s | Exact after it |
|---|---:|---:|---:|---:|---:|
| nir-048 | 1 | 63 | 0.02 | 0.4 | 0 |
| nir-049 | 1 | 61 | 0.01 | 0.4 | 0 |
| nir-046 | 1 | 54 | 0.03 | 0.01 | 0 |
| nir-050 | 1 | 34 | 0.01 | 0.4 | 0 |
| nir-051 | 1 | 34 | 0.01 | 0.4 | 0 |
| 00002788 | 1 | 23 | 0.3 | 1.8 | 1 |
| 00005594 | 5 | 23 | 1.4 | 0.8 | 0 |
| az9-001 | 14 | 21 | 0.2 | 4.2 | 8 |
| nir-055 | 1 | 20 | 0.01 | 0.4 | 0 |
| nir-054 | 1 | 20 | 0.01 | 0.4 | 0 |
| nir-058 | 1 | 15 | under 0.01 | 0.4 | 0 |
| nir-059 | 1 | 15 | under 0.01 | 0.4 | 0 |
| 00004060 | 3 | 15 | 0.06 | 0.2 | 0 |
| 00009391 | 2 | 11 | 4.4 | 0.03 | 0 |
| nir-045 | 1 | 11 | 0.1 | 0.03 | 0 |
| nir-178 | 1 | 11 | 0.2 | 0.1 | 0 |
| nir-191 | 1 | 11 | 0.2 | 0.08 | 0 |
| nir-114 | 1 | 11 | 0.03 | 0.05 | 0 |
| nir-110 | 1 | 10 | 0.02 | 0.05 | 0 |
| nir-118 | 1 | 10 | 0.02 | 0.04 | 0 |

## What is exact, and when

676 of these files had every solid exact before, 675 of them by the exact import, which the application ran before it opened a file.

| | Files |
|---|---:|
| Exact before, exact at opening now | 490 |
| Exact before, exact on request now | 185 |
| Exact before, not exact now | 1 |
| Not exact before, exact at opening now | 124 |
| Not exact before, exact on request now | 139 |

- **Changed from opening to request.** 185 files by the way the application opened them, and 38 by `open_step` alone, which had 223 files exact. The proof takes 31 ms for the middle one of these files and 1.8 s for the slowest in a hundred.
- **Lost.** 00007353, which only the opening had as exact. Two of its four solids have a spline edge up to 0.01 mm off a flat, and were exact only because a repair moved the flats. They open within that tolerance now. 00005665 has eight such solids of 135.
- **The six the trial lost.** The trial of the fit lost six files. The fit here loses none of them: its order of directions and distances, and corners placed where no number gives them, came after the trial.
- **The exact import** (`apply_source`), which a recipe runs, has 939 files exact where it had 675, and loses none. It takes 658 million units of work where it took 1,072 million.
- **Same shapes.** 1,223 exact solids were compared with those of the exact import before. All volumes agree within one part in ten million.

## Steps

A cut in half, a corner cut, a boss, a hole, a mirror, a round and a bevel were built on 682 files of one solid: all 522 that opened as numerical before, and 160 others at random. OpenCASCADE 8.0 measured the 4,276 results that both versions wrote.

- **None is invalid.** All volumes and numbers of solids agree but two.
- **41 steps build that did not before, and one no longer does.** That one is a round of 1.9 mm along a plate 1 mm thick, in 00002629. OpenCASCADE does not make it either.
- **The two that differ** are rounds. In 00007847 the edge goes on smoothly round the part, and it used to be rounded all the way, as OpenCASCADE does it. The exact builder, which this change does not touch, rounds only the edge that was asked for. In nir-148 both results are within their tolerance: a spline of 1,319 mm² lies 0.0002 mm apart in them.

## Parts that did not lead to it

320 files drawn at random from the [FreeCAD library](https://github.com/FreeCAD/FreeCAD-library), none of which led to a change here.

- **Opening:** 280 s before and 17 s now. None is slower.
- **Steps:** OpenCASCADE compared 1,640 results. None is invalid and none differs. 27 steps build that did not before, and none is lost.

## Other things found on the way

- **Large bodies were read twice.** The reader gave each body of a file an even share of the work, and every body larger than that was stopped, thrown away and read again. A body may now take half of what is left, small ones first.
- **Free edges far apart were compared exactly.** A sheet compares each free edge with every other. Binary64 now tells the ones that are plainly far apart. 00008543 takes half as long.
- **Which way made a solid exact depended on the allowance,** so an import could replay differently under another one. It does not now.
- **Making the exact surfaces of a spline was hardly charged,** so nothing could stop it. It is charged before each is made, and no file lost its exactness by it.
- **The faces of a constructed solid were built again for each pair of them** in its own check. They are built once.
- **A solid saved before its proof could not be proved after.** The writer cuts a closed wall from rim to rim for readers that want one loop, and wrote the cut as a spline, which hid the wall's own form from the proof. The cut bounds nothing, so it is taken out first. Of 258 parts saved this way 257 are exact on request, where 84 were.
- **A step read a repaired body as the file had it.** It goes on from the body as opening repaired it.
- **A corner off its flats** goes where they meet, and the body says which corner and how far. The numerical reader did this for files, and the one reader does it now.
- **A closed surface that was cut beside one of its knots** had more knots at its end than any reader takes. It is cut at the knot.
- **A point where two faces meet was taken for a curve** when a wall was moved, and refused. It is no curve.
- **A part of an assembly that opened without a face** was not named among the problems of the file. It is.

## What is left

- 48 proofs still run out of 20 million units. A larger allowance may do them.
- 7 bodies stay loose surfaces, all of them in tur-001.
- On the [212 public parts](../PART-CHECK.md) that every change is checked with, 207 of 1,467 recorded answers changed: exact on request or within a tolerance, where they were exact at once. A step on a part that nobody proved is within its tolerance, also where the part can be proved. No answer is refused, drawn open or saved wrong that was not before.
- The proof of whole edges answers for exact and numerical geometry. A body within a tolerance has no such proof yet.

## Later: nothing is proved at opening

On 2 January 2027 the small proof at opening went too. 300 public files on one machine, each the quickest of eight runs:

| | Before | Now |
|---|---:|---:|
| Opening, middle file | 22.7 ms | 8.9 ms |
| Opening, slowest tenth from | 132 ms | 77 ms |
| Opening, all files | 15.0 s | 7.8 s |
| Opening and drawing, middle file | 60.9 ms | 41.4 ms |
| Files slower to open | | 0 |

- **The proof** waits for the first question about exactness, and takes the whole file in one go with work of its own. Asked in any order and with any work left, every answer is the same (`every_answer_is_the_same_whatever_is_asked_first`).
- **The side of each face** is told by one line for each shell where all marks of the file agree, and no longer by a line through every face. A face that could be either part of its surface still gets its own. In 997 other public files the sense of one face, of three, of a boundary or of all faces was turned over by hand: both versions put right the same 1,187 bodies and were unsure of the same 111.
- **The curves and surfaces** that the judge of the sides stored are those that the body is written with. They were worked out twice.

Of 765 bodies, everything that could be asked was compared with the version before: kind, reason, gaps, weight with its error, drawing and written file. 50 bodies are exact that were not, because the opening had no work left to prove them. Two things differ beside that: 14 bodies that are not exact give another reason, since the proof came further or ran apart, and the drawn form of an exact body has the gaps that were measured.
