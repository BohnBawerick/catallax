# Step 7.9 evidence: hidden lines and edges of placed parts

`views::assembly_view` hides placed parts behind each other, and `views::assembly_edges` gives a viewer each part's edges once. The [interface note](../interface-changes/2026-12-23-assembly-views.md) says how to call them. This is the kernel half of the step; SolidDraft does not call them yet.

## Checks

`crates/catallax-app/tests/assembly_views.rs` holds nine tests. Its judge knows the parts only as boxes, cylinders and rings, and casts its own binary64 rays at five points along every stroke.

- **Touching stack.** A plate, three copies of a block, a pin and a mirrored pin, touching or overlapping in the view, from five directions. Every stroke is decided and agrees with the judge. From the front, a block 10 mm high hides exactly the lower 10 mm of the pin's right outline, with a rational cut.
- **Parts that run into each other.** Three scenes of 15 scattered blocks and pins that overlap in space, from three directions each. Every stroke is decided and agrees with the judge. A scratch scan of 280 such views, not in the repository, found two faults that are now fixed: strokes were not cut where they enter another part, and a stretch that passes a closed curve's start was read backwards. The third scene fails without the second fix.
- **Generated assembly.** 200 parts: a plate, 99 blocks of two sizes in four turns and 100 pins. Two views are decided in full inside one 20M allowance. With a quarter of the work, every stroke is still there, the undecided ones are marked, and the decided ones agree with the judge.
- **Undecided parts.** The P5 housing has faces without contour generators, so what they may cover is uncertain. With too little work for its own view, the housing is marked, its edges are all uncertain strokes, and nothing behind it is shown as visible.
- **Allowance.** With no allowance around the call, a third of the whole view's work for each part view and instance decides every stroke. Inside a shared allowance, 43 limits from nothing to the full work, on the stack turned 30 degrees, all answer with every edge of every instance. At half the work a block and the block behind it, listed last, are decided although the stack before them has run out.
- **Viewer edges.** 50 copies of the P1 bracket cost the same work as one.

Strokes, marks and work are the same at 1 and 4 threads.

The 31 records of the existing single-body views (`hidden_line_views` and `drawing_curves`) are byte for byte those of main, with the same work.

## Cost

Release build on the shared 16 OCPU build station, one thread, on 23 December 2026. Other jobs ran beside it, so read the times as rough.

| Assembly | View | Strokes | Time |
| --- | --- | ---: | ---: |
| Generated, 200 parts | (1, -2, 1) | 2,356 | 0.7 s |
| Generated, 200 parts | front | 1,725 | 0.5 s |
| 70 each of P1 bracket, P3 filleted boss and pin | (1, -2, 1) | 8,611 | 3.5 s |
| Same 210 parts | top | 5,185 | 0.4 s |
| Same 210 parts | front | 6,213 | 6.4 s |

The generated views spend 16.6M and 3.5M work units. The 210 real parts were run once with a scratch probe that is not in the repository, with 20M for each part and instance; every stroke was decided.

## Known limits

- Placements with irrational rotations cost much more. Fifteen of those real parts, turned by 30 degrees, left 17 of 542 strokes undecided in the angled view, 1 of 383 from the top and 50 of 509 from the front, at 20M for each part and instance.
- Where two parts overlap in space, no curve is drawn along their crossing. A stroke whose crossing with the other part's surface has no exact answer is uncertain.
- A line of sight that runs exactly between two touching faces hides nothing. The outline in front of it draws at the same place.
- With no allowance around the call, each part view and instance has its own, so the total for 200 instances can reach 8,000M units.
- Inside a shared allowance, which strokes are uncertain depends on the order of the instances.
- A part whose own view fails is drawn by its edges alone, without contour generators.
