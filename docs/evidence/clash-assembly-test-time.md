# Clash assembly test time

`catallax-app::clash_assembly` `every_pair_gets_one_of_three_answers_at_every_thread_count` relates the 78 pairs of the P11 test assembly ([p11-clash-assembly.md](p11-clash-assembly.md)) at 1, 2 and 4 threads. On hosted CI it took up to 596 s against a 600 s limit, and it timed out once.

## Where the time went

Timed on one 64-thread x86 build machine, release build, main at `a8b442777`:

| Threads | Build the assembly | Relate 78 pairs |
|---|---|---|
| 1 | 2.8 s | 91.8 s |
| 2 | 2.7 s | 91.1 s |
| 4 | 2.6 s | 92.3 s |

The whole test took 283.5 s. Relating the same 78 pairs took about 92 s at each thread count. Pairs with a turned P3 boss took 79 of those 92 s. The slowest were P3 against the tumbled P6 (15.0 s and 14.9 s), against the block (8.3 s and 7.9 s) and against the small pin (6.6 s and 6.3 s).

A sampled profile of those three pairs showed 71% of the time in `probed_region::locate`, which the gap search reaches through face classification. Only 18% of it went on the probes' geometry. Most of the rest went on `known`, which rebuilt the set of every probe plane and every section those planes cut from the whole fact book, on each point it located, to drop a few candidate curves and surfaces. The model holds all 13 parts' facts and every probe the search has made so far, so each call walked a long and growing list.

## What changed

- `known` tests each candidate instead: a surface is a probe plane when a probe construction fact about it names it as the plane, and a curve is a probe section when a fact about it puts it on a probe plane and no probe was constructed through it. These are the same sets as before.
- `FactBook` indexes the facts about each subject, so `facts_about` no longer walks the whole list. The handover writes the same fields as before and rebuilds the index on reading, so its bytes do not change.

Nothing here charges work, and no answer moves.

## After

| Threads | Build the assembly | Relate 78 pairs |
|---|---|---|
| 1 | 2.8 s | 49.3 s |
| 2 | 2.7 s | 47.8 s |
| 4 | 2.6 s | 48.1 s |

The whole test took 153.5 s, 0.54 times main. Every pair's answer and charged work at every thread count is the same as on main. The slowest pairs now take 6.4 s, 6.6 s, 3.4 s, 2.6 s, 2.4 s and 2.5 s.

The table shows user-space CPU instruction counts for the three slowest pairs, with two measurements per build.

| Build | Instructions |
|---|---|
| main | 325.5G, 325.9G |
| per-candidate tests, no index | 174.3G, 174.5G |
| per-candidate tests and the index | 128.2G, 128.4G |

At the same ratio the test's 596 s on hosted CI comes to about 320 s.

The numbers, shapes, intersect, topology and boolean suites and the other `clash_assembly` tests pass unchanged.
