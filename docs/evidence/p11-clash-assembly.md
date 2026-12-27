# P11: clash with no unresolved pairs

Roadmap 6.6, item P11, kernel half. The test assembly of [3.3](../archive/milestones/3.3-clash-clearance.md) places the target parts P1 to P6, two pins, a bolt, a block and a ball in one model: 13 parts and 78 pairs. `crates/catallax-app/tests/clash_assembly.rs` pins every pair's answer at 1, 2 and 4 threads:

```sh
cargo test -p catallax-app --release --test clash_assembly
```

## Before

On main at `67e579b06`, 40 pairs answered and 38 were unresolved:

- 23 pairs with a P6 refused `app.relation-envelope`. The B-rep holds P6's lattice as its region's solid envelope.
- 10 pairs with P5 refused `app.relation-construction-bound`. P5's radius 2 fillet is fitted, with a distance bound of 4.2e-6 mm.
- 4 pairs, the tray and the collar against each turned P3, refused `numbers.operation-budget`. Against the collar, the overlap Boolean spent the 100M allowance. Against the tray, the Boolean refused and the arrangement search spent it: 13.5M classifying the tray's vertices against P3 and 84M on grid points, or one rounded-corner vertex whose classification reserved more than was left.
- The block resting on the bracket plate refused `assembly.contact` with a proven zero gap.

## What changed

- Contact is an answer, `BodyRelation::Contact`.
- A part with field-only steps is held between its envelope and its solid core, the part's steps without the field-only ones. P6's core is its 1 mm shell less the bore. The part's gap lies between the envelope's gap and the core's, and its overlap between the core's overlap and the envelope's.
- A body with a construction distance bound answers clear when its boxes and the other solid's are apart by more than the bounds. The gap runs from that separation less the bounds to the nearest pair of boundary samples plus the bounds. Where a fitted face has no proven box, an outer box comes from its edges and its surface, or from its control points.
- The overlap Boolean and the arrangement search run first as on main. Only where that path spends the request does its work go back to the allowance, and a staged search runs in its place. With no sample inside the other solid, the staged search compares the solids' boxes in the frame of each planar face normal, so a part turned by a rational rotation is boxed along its own sides. A sample whose classification spends the request is unknown there, and its work goes back, up to the work the first path spent. This idea follows solidcore's staged `interiors_disjoint` separations; no code is taken from it.
- A step that subtracts a field-only step's material refuses `app.relation-envelope`: its body holds less than the material, so it is no outer bound.
- Order and scope. The roadmap line asks for staged proofs before the overlap Boolean. Here the new stages run after main's Boolean and arrangement path, and only where that path exhausts the request, so every exact answer main gives, at any allowance, stays the same. The tight-allowance regression in clash_assembly.rs holds this. This change adds one staged proof, solids' boxes apart in the frame of a planar face normal. Pin-in-bore and tenon-in-window proofs are a follow-up: the one pair left unresolved, the pin in P5's fitted bore, is the case a pin-in-bore proof would settle.

## After

77 pairs answer. Every pair that answered on main gives the same exact enclosure, marks and work, compared as exact rationals. The field yardstick agrees on 45 pairs and answers no pair the B-rep leaves unresolved.

| Pair | Before | After | Work |
| --- | --- | --- | ---: |
| tray P4 / lattice bracket P6 beside the tray | `app.relation-envelope` | clear, 1 mm exact | 2.8M |
| tray P4 / housing P5 upright beyond the tray | `app.relation-construction-bound` | clear, at least 8.99999 mm, marked | 19.3M |
| tray P4 / boss P3 turned beside the tray | `numbers.operation-budget` | clear, at least 3.53864 mm, marked | 21.7M |
| tray P4 / boss P3 turned into the tray corner | `numbers.operation-budget` | clash, marked | 10.5M |
| tray P4 / lattice bracket P6 tumbled beside the housing | `app.relation-envelope` | clear, 33.44942829 mm | 16.3M |
| collar P2 standing in the tray / lattice bracket P6 beside the tray | `app.relation-envelope` | clear, 9.023796041 mm | 1.3M |
| collar P2 standing in the tray / housing P5 upright beyond the tray | `app.relation-construction-bound` | clear, at least 11.9999 mm, marked | 18.9M |
| collar P2 standing in the tray / boss P3 turned beside the tray | `numbers.operation-budget` | clear, 14 mm exact | 3.5M |
| collar P2 standing in the tray / boss P3 turned into the tray corner | `numbers.operation-budget` | clash, marked | 1.3M |
| collar P2 standing in the tray / lattice bracket P6 tumbled beside the housing | `app.relation-envelope` | clear, 42.91812087 mm | 4.9M |
| lattice bracket P6 beside the tray / housing P5 upright beyond the tray | `app.relation-envelope` | clear, at least 19.9999 mm, marked | 37.7M |
| lattice bracket P6 beside the tray / pin of radius 7 in the housing bore | `app.relation-envelope` | clear, 39.95742752 mm | 0.6M |
| lattice bracket P6 beside the tray / boss P3 turned beside the tray | `app.relation-envelope` | clear, at least 27.6767 mm, marked | 4.9M |
| lattice bracket P6 beside the tray / boss P3 turned into the tray corner | `app.relation-envelope` | clear, at least 7.07106 mm, marked | 4.0M |
| lattice bracket P6 beside the tray / bracket P1 | `app.relation-envelope` | clear, 86 mm exact | 1.1M |
| lattice bracket P6 beside the tray / pin of radius 7/2 in the bracket bore | `app.relation-envelope` | clear, 99.66006979 mm | 0.5M |
| lattice bracket P6 beside the tray / bolt of radius 5/2 through a bracket hole | `app.relation-envelope` | clear, 118.6486689 mm | 0.7M |
| lattice bracket P6 beside the tray / block resting on the bracket plate | `app.relation-envelope` | clear, 98.04590761 mm | 0.3M |
| lattice bracket P6 beside the tray / lattice bracket P6 tumbled beside the housing | `app.relation-envelope` | clear, 41.24144933 mm | 0.5M |
| lattice bracket P6 beside the tray / ball in the lattice bracket's bore | `app.relation-envelope` | clear, at least 0.0464466 mm, marked | 0.2M |
| housing P5 upright beyond the tray / pin of radius 7 in the housing bore | `app.relation-construction-bound` | `app.relation-construction-bound` | 18.8M |
| housing P5 upright beyond the tray / boss P3 turned beside the tray | `app.relation-construction-bound` | clear, at least 33.9999 mm, marked | 19.1M |
| housing P5 upright beyond the tray / boss P3 turned into the tray corner | `app.relation-construction-bound` | clear, at least 23.9999 mm, marked | 19.1M |
| housing P5 upright beyond the tray / bracket P1 | `app.relation-construction-bound` | clear, at least 113.999 mm, marked | 19.0M |
| housing P5 upright beyond the tray / pin of radius 7/2 in the bracket bore | `app.relation-construction-bound` | clear, at least 125.499 mm, marked | 18.8M |
| housing P5 upright beyond the tray / bolt of radius 5/2 through a bracket hole | `app.relation-construction-bound` | clear, at least 139.499 mm, marked | 18.9M |
| housing P5 upright beyond the tray / block resting on the bracket plate | `app.relation-construction-bound` | clear, at least 125.999 mm, marked | 18.8M |
| housing P5 upright beyond the tray / lattice bracket P6 tumbled beside the housing | `app.relation-envelope` | clear, at least 5.71428 mm, marked | 37.8M |
| housing P5 upright beyond the tray / ball in the lattice bracket's bore | `app.relation-construction-bound` | clear, at least 23.1499 mm, marked | 18.8M |
| pin of radius 7 in the housing bore / lattice bracket P6 tumbled beside the housing | `app.relation-envelope` | clear, 20.92555701 mm | 0.4M |
| boss P3 turned beside the tray / lattice bracket P6 tumbled beside the housing | `app.relation-envelope` | clear, at least 64.6623 mm, marked | 39.6M |
| boss P3 turned into the tray corner / lattice bracket P6 tumbled beside the housing | `app.relation-envelope` | clear, at least 46.5503 mm, marked | 33.5M |
| bracket P1 / block resting on the bracket plate | `assembly.contact` | contact | 1.4M |
| bracket P1 / lattice bracket P6 tumbled beside the housing | `app.relation-envelope` | clear, 134.1550275 mm | 1.2M |
| pin of radius 7/2 in the bracket bore / lattice bracket P6 tumbled beside the housing | `app.relation-envelope` | clear, 149.7135364 mm | 1.3M |
| bolt of radius 5/2 through a bracket hole / lattice bracket P6 tumbled beside the housing | `app.relation-envelope` | clear, 168.9581245 mm | 2.4M |
| block resting on the bracket plate / lattice bracket P6 tumbled beside the housing | `app.relation-envelope` | clear, 146.9961126 mm | 0.3M |
| lattice bracket P6 tumbled beside the housing / ball in the lattice bracket's bore | `app.relation-envelope` | clear, 45.50010853 mm | 0.3M |

One pair stays unresolved: the pin of radius 7 in the P5 housing's bore. The pin sits 1 mm inside the fitted bore, so no box separates them, and no other proof here applies to a fitted body. It refuses `app.relation-construction-bound`, and the detail says that the solids are not proven apart by more than the bound.

Follow-up: `passage` checks an open cylinder or rectangular prism against every face, including both ends. The P5 pin has a 1 mm radial clearance before construction slack. The lower bound is 0.999995 mm at six significant digits (27,635,026 work at 1, 2 and 4 threads). A sliding tenon may touch a through window, but a blind pocket blocks the proof.

Second follow-up: [solids that touch](../interface-changes/2026-12-27-touching-solids.md) are decided before the Boolean, at the places where their boundaries meet. A pair these places leave open gives its work back. In this assembly two pairs are now told apart there with the same gaps: the collar standing in the tray, from 1,351,176 to 683,206 units, and the pin in the bracket's bore, from 558,830 to 521,236. Every other pair keeps its answer and work.

Third follow-up: [one search for the nearest place](../interface-changes/2026-12-27-gaps-in-any-position.md) is asked first. All 78 pairs answer. Fifteen gaps that were known in a wide range are now known to the accuracy asked for or exactly, and every clear pair without P5 costs a small part of its earlier work.

Work above the 20M target, on pairs that refused before: a P6 against P5 or a turned P3, from 33.5M to 39.6M, because both the envelope and the core are related; P5 against the other parts, about 19M each, mostly in outer boxes of its fitted faces; the tray against the turned P3 beside it, 21.7M.
