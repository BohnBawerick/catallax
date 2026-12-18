# Numerical rolling ball: solved stations and support centres reused

The numerical rolling-ball spine solves a station by Newton's method on the two supports' offset centres. Two kinds of repeated work are removed. Neither changes an answer.

## Changes

- Each spine problem keeps the stations it has solved, keyed by the station and the seed. A solve is a function of both. The walk's refinement rounds check every span's quarter points again, and the carrier's fit asks for the same quarter points as the walk's last round; those solves are now answered from the map. The request thread and run-ahead workers keep separate maps, so a worker's solve never spares the request its own charges.
- Newton's finite differences change one support's parameters at a time. The other support's centre, evaluated at the same parameters a moment before, is reused bit for bit from a short list of recent centres.

## Answers

- The workspace test suites pass on this branch. One test moves: its pinned work, below.
- The stepped band ring of `crates/catallax-features/tests/g2_fillets.rs` (`a_ring_on_a_clear_stepped_band_keeps_its_walk_and_work`, first case) was built on main `3c5aeec` and on this branch and written to numerical STEP. The two files are byte for byte identical (SHA-256 `a1b0910d8b5266443b360fae4cac8abe00f1bc1c7b6015560e4de2501331f6ae`, 548,260 bytes, 6 faces, 10 edges, 6 vertices).

## Work

| Case | Before | After | Change |
|---|---:|---:|---:|
| stepped band ring, builds | 34,001,550 | 21,588,750 | -36.5% |
| stepped band ring rotated, refuses as before | 71,030,035 | 22,307,889 | -68.6% |

No other work pin in the workspace moves. Work only drops: a reused station or centre is one the request already paid for.

In the curved housing's fillet, which needs the cut of PR 923 and is not on main, refinement rounds after the strip settles cost about 0.25M each in solves instead of a full re-solve, and the carrier fit's 960 quarter-point solves are all answered from the map.
