# Crash capture in the CI tests job

Two release test processes died with SIGSEGV in the `tests (4)` shard on `boat-large` runners:

| Date | Commit | Test |
|---|---|---|
| 8 Dec 2026 | f02af8b7f (main) | catallax-shapes::patch_pair r13_pairs_and_the_tiny_loop_inside_the_allowance |
| 10 Dec 2026 | e92e388ba (PR #811 head) | catallax-shapes::spline_fillet m27_loft_edge_face_between_the_caps |

Both passed on rerun. Both crashed within 0.6 s, during a fit that runs on the default thread count, with empty stderr.
A guard-page stack overflow prints "has overflowed its stack" and aborts with SIGABRT, so neither crash was a stack overflow that Rust caught.
About 2 of 400 check runs between 20 Nov and 11 Dec hit one.

## Reproduction attempts, none of which crashed

- Release builds on rustc 1.99.1 and on CI's rustc 1.97.1, 64 CPUs and pinned to 4, 8 and 16 CPUs, single and 4 to 24 concurrent loops: about 1,900 runs of the two tests.
- RUST_MIN_STACK from 1 MiB down to 128 KiB; `ulimit -s` at 256 KiB, 1 MiB and unlimited; `ulimit -v` at 2, 4 and 8 GB.
- A debug build: 32 runs of each test.
- Every catallax-shapes test binary 12 times, 4 processes at once on 8 CPUs.
- CI's own binaries from the crashing run's test archive, on CI's glibc 2.43, on 8 pinned CPUs: 800 runs of the two tests, then shard 4 three times through nextest exactly as CI runs it (3,630 test runs).

That is about 5,000 runs of the two tests and 15 suite or shard passes.

## Reading

Recursion depth is ruled out: the writer passes on a 128 KiB stack, and run-ahead workers get 256 MiB.
The workspace forbids unsafe code, and the crate's normal dependencies hold no native library.
Zero crashes locally against about 2 in 400 on CI, including CI's exact binaries, points at the runner (its kernel, hypervisor or memory) or at a timing only it hits.
That is a hypothesis, not a finding.

## What changed

`ci/crash-capture` makes the next crash leave evidence.
Before the tests run it sends core files to `$RUNNER_TEMP/cores` and raises the core size limit.
When the test step fails it prints, for each core, the registers, the faulting instructions, the loaded libraries and a backtrace of every thread.
Cores up to 1 GiB in total on disk are kept as the `test-cores-<shard>` artifact for three days; the test archive with the matching binaries is kept for one.
A passing run pays one sysctl call. Nothing retries a crash.
