# Nesting between boundaries of lines and finite arcs

Since 2 January 2027 the one check of bodies with tolerances decides this, on every surface and with no case of its own for arcs ([topology](../pieces/03-topology.md#when-a-solid-with-tolerances-is-valid)). The code described here is gone.

A planar face whose boundaries are lines and finite circular arcs gets a proof that each boundary is simple, that each hole lies inside the outer boundary and that the holes keep apart. The proof refines its arithmetic until every sign it needs is certain, or until the caller's precision cap. Main decided these faces with one 128-bit clearance filter and kept the sampled polygon's admission whenever the filter tied, so below the filter's resolution it admitted an overlapping hole as readily as a disjoint one.

## What decides nesting

The [polygon tests](../../crates/catallax-topology/src/numerical.rs) still run first and keep their refusals. The nesting proof then takes every boundary of a planar face made of lines and circular arcs, excluding complete rims. Pairs with a complete rim keep [their own clearance and winding check](numerical-circular-hole-nesting.md).

The proof reads each boundary as a closed curve. A trim contributes its edge between the edge's own ends, evaluated from the edge. A straight bridge joins each piece's own end to the next piece's own start. Declared UV ends are not points of this curve. The polygon tests use them and the proof does not, so no join needs an identity proof and a displaced declared end cannot move the curve.

Pieces of one boundary that share no end must be proved apart. Then, for each hole and each boundary before it in the face, the proof needs two things:

- Separation. Every pair of pieces of the two boundaries is proved apart, or one crossing is proved.
- Winding. One point of the hole is proved inside the outer boundary, or outside the earlier hole.

A point counts only where it lies outside the boxes of the other boundary, so once separation holds, one decided point settles the side of the whole hole. A point proved on the wrong side refuses the face before separation finishes.

| Outcome | Code | Detail |
| --- | --- | --- |
| Pieces of one boundary meet | `numerical.invalid-trim` | parameter loop crosses or touches itself |
| A hole meets another boundary | `numerical.invalid-trim` | hole crosses or touches another boundary |
| A hole outside the outer boundary | `numerical.invalid-trim` | hole is not strictly inside the outer loop |
| A hole inside another hole | `numerical.invalid-trim` | interior holes overlap or nest |
| A proof still open at the cap | `numerical.trim-unresolved` | face F: what stays undecided at N bits |
| Allowance spent | `numbers.operation-budget` | unchanged |
| Deadline passed | `numbers.deadline` | unchanged |

The check reads the caller's deadline once more before it returns any verdict, so an expired request never reports a geometric answer. An unresolved refusal names the open pair or point and the precision reached, and carries any exact bound the decider returned.

## How the proof refines

Every obligation climbs a ladder of working precisions. The first step is main's 128-bit filter, and it still charges nothing. It may bisect a top cell 8 times and test 64 cell pairs per obligation. Every later step belongs to a required proof and is charged: 128 bits again with deeper bisection, then 256, 512 and so on up to the decider's `max_precision_bits`. That cap is the last step even when it is not a power of two. A cap below 128 bits gets one charged step at the cap. Bisection depth grows with precision as half the working bits, and each obligation may test 2,048 cell pairs per step, so precision never stands in for depth.

`Decider::charge_counted` runs each charged step's ball arithmetic and moves the arithmetic it counted from uncharged to charged work. A proof that fails keeps its charges; nothing is refunded. Each step rebuilds what it needs from the exact edge and plane at its own precision: arc frames, points at rational parameters, and one sine and cosine per parameter.

An arc starts as four rational quadratic cells with weights `1, cos h, 1` for half span `h`. Lines and bridges are segments. Halving follows de Casteljau's rule. A cell pair is apart when their boxes miss, when either cell lies strictly on one side of the other part's whole carrier, or when an exact axis separates their control hulls. For a line carrier, every control must lie strictly on one side. For a projected circle with centre `C` and axes `X, Y`, the disk equation `E(P) = cross(v,Y)^2 + cross(X,v)^2 - cross(X,Y)^2` with `v = P - C` is negative inside. Along a weighted quadratic it is a quartic over a positive denominator. All five Bernstein coefficients of one strict sign keep the cell on one side; a segment gives three. A crossing is proved when, in a frame along one cell's chord, that cell runs across a band between two levels and the other cell runs from below the lower level to above the upper one inside the band. Two such curves must meet. Any other pair splits its larger cell.

Before bisecting, each pair of parts gets two whole-carrier tests. The first uses balls at the step's precision. The second runs once per pair through `Decider::sign` where both parts have exact forms: line pieces, arc points at parameter zero, and bridges between such points. Exact forms decide the disk equation along a segment, two level circles and two segments. These settle algebraic near-ties at any gap without raising the working precision.

A point's side comes from the other boundary's cells. The point must lie outside the hull of each cell's end boxes. Its winding is the parity of half-open ray crossings of the polygon of cell chords, flipped once for each arc cell whose lens between chord and arc holds the point. Cells far from the point count as their chords. The disk equation decides a lens without dividing by a small determinant, so a tilted circle that projects to an ellipse needs nothing special.

## Corrected admissions

The base revision `df0b39e15761589c65bc54fb2e9caf2059a990fe` admitted each face below. The corrected build refuses each with `numerical.invalid-trim`. Each has a witness that does not use the proof.

- **The strict gap.** `a_strict_gap_below_clearance_precision_is_proved_on_both_sides`, formerly `main_admission_of_a_strict_gap_that_ties_at_clearance_precision`, is a half-annular face with inner radius `R = 1.0002^(1/4)` and a half-disk hole whose near end lies on the unit direction `(9999,200)/10001` at distance `d`, 2^-160 inside or outside `R` per a 512-bit enclosure in the test. Both distances lie inside the 128-bit enclosure of `R`. The independent oracle is the sign of `5000 d^4 - 5001`, with no root evaluated. Inside, the hole's diameter crosses the inner arc and the face is refused as not strictly inside. Outside, the face is admitted. Under the default allowance the call needs more than main's charged work, and at main's allowance it runs out of work instead of answering. With the decider's own work at zero and its precision capped at 128 bits, `FiniteLoops::check` returns `numerical.trim-unresolved` at 128 bits.
- **Holes in a bay behind split arcs.** Four bay fixtures split the concave inner arc of a half-annulus, displace the declared joins inward, and put a small half-disk in the bay: a later split with disjoint end boxes, projected singleton ends at different heights, two separated bays on one boundary and an algebraically reparameterized circle frame. The witness for each is that the hole's far end lies closer to the origin than the arc's radius while every point of the half-disk lies no farther out than that end. Main kept its polygon admission because no join identity could be proved. The bridge model needs no identity, and each face is refused within main's allowance with no proof work beyond the filter.
- **A hole past a side between samples.** A prism over a rectangle with a hole whose unit arc runs from 9/16 to -7/16 of a half turn has its polygon samples at plus and minus a sixteenth of a turn, where `x = cos(pi/16) < 0.99`. With the right side at `x = 0.99` the arc reaches `x = 1` between them, so it crosses the side while every sample stays left of it. Main admits this solid at a recorded tolerance; measured admission refuses it on main under rule T5. The corrected build refuses it in measured and recorded admission, as a solid and as a face.

## Kept admissions

Valid fixtures that main admitted still admit. The ones that pin main's charged work admit at exactly that work: the declared UV end at radius 0.9999 of a half-disk at radius 1.0001, the disjoint tilted holes in either order, the witness disk touching a true arc, and the complete rims beside or inside finite arcs. The U-shaped face with a displaced line wall admits too. With the right side at `x = 1.01`, the prism above admits with charged work equal to main's. The disjoint side of the strict gap is the exception: its proof needs more charged work than main spent, as the work table shows.

## Near-zero decisions

`numerical/analytic/tests/near_zero.rs` covers the class of near-zero signs. Each fixture states its answer from an oracle: a polynomial sign, exact contact, an affine image of a decided fixture, or geometry placed by construction.

- Strict gaps of 2^-128, 2^-160, 2^-256, 2^-512, 2^-1024 and 2^-4096 on both sides, at the recorded tolerance of 2^-180. Measured admission refuses the overlap with the same proof and refuses the disjoint side earlier under rule T5, since its gap is far below the measured tolerances.
- A unit inner arc with the hole's near end exactly on it, refused as touching.
- Gaps just inside, at and just past twice a recorded tolerance of 2^-40, the radius of the disk main allowed a declared end. Each is decided by the side it is on.
- A small square across the complementary half of another hole's circle is admitted in both hole orders. Moved onto the arc itself, it is refused.
- A strict gap of 2^-160 between two holes, decided in both hole orders.
- A crossing between polygon samples, on a face whose sampled polygons pass the polygon tests.
- Arc parameters shifted by 2^40 turns, a face tilted by the angle with cosine 3/5, holes turned almost edge on so they project to 2000/1000001 of their height, arcs with reversed frames, arcs split next to the hole, and one half of the split lifted 2^-200 out of the plane so its end differs in space but not in projection.
- The strict gap scaled by 1,000 and by 2^-30 and moved by about a million.
- One unit short of the proof's work, the request runs out of work with nothing refunded.

The callers are measured and recorded admission of a solid and of a face in `crates/catallax-topology/tests/numerical_recorded.rs`, and STEP export and reopening, measured and at the recorded tolerance, in `crates/catallax-import/tests/numerical_analytic.rs`.

## Work

Each figure is the operation budget's record around one public call, or around the private loop check where stated, on the base revision and on this build. Charged work is `used`; the total adds `refunded` and `uncharged`. The bay fixtures and the strict gap ran inside main's exact allowance on main; on this build the strict gap ran under the default allowance and the refusals inside main's allowance. The prism rows ran with an unlimited allowance.

| Fixture | Main | Head | Charged, main | Charged, head | Total, main | Total, head | Change |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| Strict gap, overlapping side | admit | refuse | 23,094 | 146,838 | 494,705 | 1,045,432 | **+111.3%** |
| Strict gap, disjoint side | admit | admit | 22,604 | 64,819 | 493,586 | 963,637 | **+95.2%** |
| Later split with disjoint end boxes | admit | refuse | 74,102 | 73,227 | 713,754 | 897,061 | **+25.7%** |
| Reversed circle frame at the join | admit | refuse | 45,753 | 45,114 | 640,795 | 800,598 | **+24.9%** |
| Projected singleton ends at different heights | admit | refuse | 16,522 | 16,366 | 604,901 | 730,495 | **+20.8%** |
| Two separated bays on one boundary | admit | refuse | 104,669 | 103,332 | 1,383,059 | 1,614,261 | **+16.7%** |
| Witness disk touching a true arc | admit | admit | 17,987 | 17,987 | 645,387 | 727,952 | **+12.8%** |
| Declared UV end displaced to radius 0.9999 | admit | admit | 11,830 | 11,830 | 413,723 | 483,488 | **+16.9%** |
| Disjoint tilted holes, loop check, first order | admit | admit | 14,784 | 14,784 | 467,181 | 662,112 | **+41.7%** |
| Disjoint tilted holes, loop check, second order | admit | admit | 14,784 | 14,784 | 467,181 | 689,460 | **+47.6%** |
| Prism with its side at x = 1.01, recorded solid | admit | admit | 119,620 | 119,620 | 7,259,913 | 7,395,971 | +1.9% |
| Prism with its side at x = 0.99, recorded solid | admit | refuse | 119,620 | 59,558 | 7,260,218 | 7,180,710 | -1.1% |

Charged work is equal or lower on every fixture except the strict gap, whose two answers need the charged ladder. Its overlapping side charges about 6.4 times what main charged and its disjoint side 2.9 times. The complete-rim, short-arc and line-witness fixtures charge and total exactly what main did. Ten synthetic fixtures rise by more than 10% in total work, shown in bold. Apart from the strict gap, that rise is the 128-bit filter's uncharged cells, controls and witness tests; main's filter tested fewer points and refunded its optional join proofs, which this build does not need.

Run `cargo test -p catallax-topology --lib numerical::analytic` for the fixture answers.

## Census

The base revision and an observer of this branch ran side by side on one shared Linux build station, through the [P1 census profile](../../tools/capability/census/p1.py)'s collector, over the 3,000 frozen sources from the public ABC chunk 0000 archive: one process per file, one kernel thread, a 600-second deadline over opening, export and the raw builder check, and the 6,144 MiB resident guard. Each observer added the operation budget's refunded and uncharged counters to its responses, and the comparison drops them before comparing. The head observer was built before this branch's formatting and lint fixes. The final commit's observer returns identical responses and identical total work for all 822 controls at 20 million.

| Comparison | Files | Identical responses | Outcome changes | Charged work changes | Export digest changes | Total work changes | Largest total rise |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 822 controls, 20 million | 822 | 822 | 0 | 0 | 0 | 113 | 4.55% (`00000891`) |
| 822 controls, unlimited | 822 | 822 | 0 | 0 | 0 | 118 | 4.42% (`00005670`) |
| All 3,000 files, unlimited | 3,000 | 2,944 | 0 | 0 | 0 | 267 | 4.42% (`00005670`) |

The 56 files without a response timed out or hit the memory guard at the same stage on both sides. Both revisions open 2,730 files as complete-source solids, 192 partially and 27 as retained surfaces, refuse one, and time out or stop for memory on 50 while opening. On 1,078 files every exported solid passes the raw builder check, on both. No file changed its first refusal, tier, body counts, export validity or exported STEP digest, and charged work matched file for file. **No total work change exceeds 10%.** Total work rose on 172 files and fell on 95; the summed total moved from 44,672,029,031,976 to 44,672,130,068,443 units.

No census file needed a charged proof step: the free filter decided every eligible face, and no file is newly refused. The corrections are the fixtures above. The [census receipt](numerical-finite-arc-nesting-census.json) lists every total work change by model ID. The earlier finite-arc check's census is in [its own receipt](numerical-finite-arc-nesting-receipts.json).

## Limits

- Exact forms exist only for lines, arc points at parameter zero and bridges between them. A near-tie that depends on an arc point elsewhere climbs to the precision cap and then refuses as `numerical.trim-unresolved`. The default cap of 16,384 bits resolves gaps far below any manufacturing tolerance, but a true tangency at a transcendental point stays open.
- The STEP importer's source self-intersection check refuses the reopened prism above with `boolean.classify-ambiguous` before admission, on main and on this build alike. Reopening that solid therefore never reaches this proof; recorded admission of the same solid covers it.
- Adjacent pieces of a boundary are not tested against each other. Main's polygon test still refuses adjacent declared edges that overlap or reverse.
