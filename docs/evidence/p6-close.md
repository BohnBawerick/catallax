# Phase 6 close: census controls and deep suite on final main

Phase 6 closed on final main `522948f6445024bb74070f368d19ea4a6e529a74`. This page compares it with base `a82cb6f2327174231aee21331b56c47a9991aa01`, main when the owner decided on 17 December 2026 to finish every phase 6 item. Both revisions ran in the same two jobs on one shared build host on 18 and 19 December 2026.

## Census controls

The 822 Phase 6 census controls come from the public ABC chunk 0000 archive and were checked against `docs/research/step-census/source-hashes.json`. Each ran through the P1 profile's collector (`tools/capability/census/p1.py`), with opening, export and the raw builder check under one 600-second deadline and one kernel thread per file, 12 files at a time. Each ran at the default allowance of 20,000,000 units and with no work limit.

| Allowance | Revision | Controls with a checked export | Checked solids | Opening work | Export work | Seconds |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 20M | base | 782 | 1,623 | 2,415,859,502 | 357,075,124 | 966.0 |
| 20M | final main | 784 | 1,627 | 2,324,165,356 | 367,098,999 | 957.3 |
| No limit | base | 822 | 2,156 | 2,926,277,800,499 | 531,787,472 | 2,409.7 |
| No limit | final main | 822 | 2,156 | 1,537,620,725,011 | 532,324,628 | 1,678.1 |

P1 recorded 772 checked controls at 20M and 822 with no limit.

- No control loses a checked export or a checked solid at either allowance. No file reaches the deadline, and no observer fails.
- At 20M, two controls gain checked exports. 00002286 builds one body and 00008794 three, all with numerical proofs; base kept their source surfaces. Their export work rises with the new exports. 00000891 and 00003535 still refuse, and their first refusal codes swap between `resource_limit` and `numbers.operation-budget`.
- With no work limit, five controls move bodies from numerical to certified proof: one body each in 00002421, 00003676 and 00007944, one of two in 00003906 and four of eight in 00008470. Export work rises on three of them, by up to 76% on 00007944 (71,051 to 125,067 units).
- No other control's opening or export work rises by more than 10% at either allowance. Opening work falls in 545 controls at 20M and in 579 with no limit.
- With no work limit, opening work falls by 47%. Most of the fall is in 00006779, 00004663, 00001484, 00004671 and 00006025, by 126G to 273G units each.
- Export bytes differ in 225 controls at 20M and in 248 with no limit. Every one of them still exports a checked solid.

## Deep capability suite

`tools/capability/run.py tools/capability/manifests/deep.json` ran on both revisions with 12 workers, against the SSI corpus at its pinned commit `b04c8a6093a8b3505d865d1dd874ec3879ccb1f9`. The manifest is the same on both (SHA-256 `58c4ec797db0dfcf295bdc5531a973584feabbaee2b9f9c6165c92f440e0f1d3`).

| Revision | Jobs | Pass | Wrong | Crash | Timeout | Limit | Refusal | Unjudged |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| base | 176 | 112 | 0 | 0 | 0 | 21 | 19 | 24 |
| final main | 176 | 116 | 0 | 0 | 0 | 18 | 18 | 24 |

The paired comparison gains 4 jobs and loses none; 172 are unchanged.

| Job | Line | Base | Final main |
| --- | --- | --- | --- |
| F5-negative | F5 | limit | pass |
| F5-positive | F5 | limit | pass |
| SSI-c3n_parab_parab_apex | I4 | refusal | pass |
| SSI-c9n_rational_deg5_cyl_arc | I2 | limit | pass |

Every complete edit workflow in the suite passes on final main: 4 of 4 build, edit, regenerate, display, export and reopen.

## Format and lint

`cargo fmt --all --check` and `cargo clippy --workspace --all-targets -- -D warnings` pass on final main.
