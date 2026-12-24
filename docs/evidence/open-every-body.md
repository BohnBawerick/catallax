# Every body opens

`open_step` could end a readable file as loose surfaces, because the exact attempt or the measured native passes spent the work allowance first. This change keeps a small part of the allowance for one last pass over the file, so that each body still opens as a solid with stated tolerances. The files below are other people's work, so none is stored here.

## Result

Both revisions ran `open_step` and `apply_source` on every file at the default allowance of 20 million, one thread per file. "Whole" means every body the file declares solid came in as one. "Before" is `20c846907`, which this change stands on. The census files are the 822 that pass the [phase 6 check](../research/step-census-phase-6/README.md).

| | 422 public files | 822 census files |
| --- | ---: | ---: |
| Open whole, before | 246 | 781 |
| Open whole, now | 422 | 822 |
| Bodies left as surfaces, before | 637 | 529 |
| Bodies left as surfaces, now | 0 | 0 |
| Import exact (`apply_source`), before and now | 137 | 538 |
| Files where a body dropped a tier | 0 | 0 |

- No file or body that was exact is lost. Two census bodies more are certified, and 151 more are numerical solids, because an opening that used to run out has work left for the later proofs.
- Work is down 1.3% over the 1,244 files, with what refused attempts gave back counted in.
@@TIME@@
- The largest file, tur-001, has 144 bodies and 29,401 edges in 14 MB. It opens whole with nothing left for an exact attempt.

## Shapes

The 390 files with a tolerant body were written back to STEP and read by OpenCASCADE 8.0.1.1, beside their source. Every solid is valid and every file has as many as its source. The volumes agree within 1e-5 of their value on all but five files:

| File | Difference | Opened by |
| --- | ---: | --- |
| tur-006 | 8.1e-4 | measured pass |
| tur-005 | 1.2e-4 | measured pass |
| tur-009 | 3.6e-5 | last pass, and one body by the measured pass |
| nir-047 | 3.1e-5 | measured pass |
| tur-004 | 1.3e-5 | measured pass |

The last pass opened 1,015 bodies of the two sets. The widest tolerance it stated is 0.0005 mm.

## Why the last pass had to be new

Trying the tolerant opening first would not have been enough. On its own, the as-written measured pass costs more than 20 million on 69 of the 422 files, and 30,000 units an edge on many. The public files carry almost no u/v curves, so nearly every station is a search for the nearest point of a surface, and that search compiles and scans one chart for each knot span. The new pass evaluates the source's own forms in binary64. It takes 70,000 units on a median public file and 14.7 million on the largest.

An opening keeps back 500 units an edge, one a source byte and 50,000. The dearest file measured took seven tenths of what was kept back for it, and the median file a fifth.

Reading a file now charges a unit for four bytes. It charged one a byte, which made tur-001's reading 14.2 million. Parsing takes about 20 ns a byte and a unit of the last pass about 75 ns. Only tur-001 needs this to open whole.

## Public assemblies

The 17 AP214 files of STEPcode's AS1 family (`data/ap214e3` at `24783b448`) ran the same way. OpenCASCADE finds a solid in 12 of them, and all 12 open whole; six did before. The other five name their parts in other files and hold no body, and neither reader finds one. No file is left that OpenCASCADE opens whole and Catallax does not.

Four of the six gave a placement with no reference direction and an axis along x that is not of unit length. The reader took the default reference, x, to be usable there, and refused. Two parts, MAINBODY_BACK and MAINBODY_FRONT, were numerical solids before that repair and are tolerant ones at 0.006 mm now. The native pass takes them, and the numerical upgrade then tries the native definition in place of the healed one.

## What is not changed

- The display of some tolerant bodies is off: 5 files leave out a face, and some meshes enclose too little. The measured openings of the same bodies draw the same, so this is the display's fault and not the opening's.
- An edge that spends its hard work cap still refuses its body. No file here has one.
- With no allowance set, tur-001 opens in 170 s and 1.5 GB on both revisions. The 32 GB that SolidDraft was seen to use for it is not spent in this path.

## Tests

[`step_curves.rs`](../../crates/catallax-import/tests/step_curves.rs) opens a hex nut on a hundredth of the work its proofs take, writes it back, and refuses the same nut with one edge half a millimetre off. A unit test compares every curve and surface form of the new reader with the native charts, in inches and degrees. Another covers work kept back in `catallax-numbers`.
