## 2026-12-24: changed answers are graded instead of rejected

Pieces: all
Change: the checks that compare answers grade each one as same, better, changed, worse or wrong ([the rule](../BUILDING.md#replacing-older-methods)). A worse answer needs an entry in `tools/checks/trade-offs.json`; a wrong one fails. That file replaces `tools/checks/replay-corrections.json`, `tools/checks/replay-upgrades.json`, the two files of the same names in `tools/release` and `tools/display-diff/exceptions.jsonl`, which [the display capture records](2026-11-26-display-capture-records.md) described. The rebuild record is now `catallax-rebuild-answers/3`, the release summary `catallax-release-replay/4` and the rebuild summary `catallax-release-rebuild/2`. `release.py rebuild-record` is replaced by `tools/checks/record.py`, and `replay-summary` and `rebuild-summary` need `--occt-python`.
Why: every older answer had to stay byte for byte, so a better method could only be added behind the one it should have replaced.
Migration: do not add approval rows or pins. A change that moves answers runs `tools/checks/record.py`, commits the records and explains each worse group in the trade-off file.
