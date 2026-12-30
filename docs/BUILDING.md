# Building and verification

Run these commands from the repository root with a Rust toolchain supporting edition 2024. Every workflow uses the one version pinned in [`action.yml`](../.github/actions/rust-toolchain/action.yml); take the same for `ci/run lint`, since each version's clippy judges other lines. Save the [complete legacy question example](JUDGE-INTERFACE.md#a-complete-example) as `question.json` before running `check` or `answer`. Recipe questions use the separate verification CLI.

```sh
cargo build --release -p catallax-cli --bins
target/release/catallax about
target/release/catallax check question.json
target/release/catallax answer question.json --out answer
```

`check` validates without evaluating geometry. `answer` writes `answer/manifest.json` and, for a nonempty solid when requested, `answer/answer.step`. Refused and invalid questions also write a manifest and exit 0. [JUDGE-INTERFACE.md](JUDGE-INTERFACE.md) defines the exact command and file contract, including its unchanged legacy names.

Local checks:

```sh
cargo fmt --all --check
cargo clippy --workspace --all-targets -- -D warnings
cargo test --workspace --release
python3 -B -m unittest discover -s tools/edge-hunt -v
```

[TESTING.md](TESTING.md) says what runs on a merge and at night. Crate `TESTS.md` files describe extra opt-in workloads. Timing benchmarks report measurements, never correctness gates.

## Verification

`catallax-verify` adds a persistent, deterministic exchange for questions, recipes and sampled two-kernel comparisons. Whole-request work budgets choose outcomes; wall time is reported separately. The legacy `catallax` and `exact-brep` commands retain their existing deadlines and file formats.

```sh
cargo build --release -p catallax-cli --bins
.claude/skills/verify-catallax/scripts/control-catallax.py doctor --binary target/release/catallax-verify --json
.claude/skills/verify-catallax/scripts/control-catallax.py --help
```

The [verification skill](../.claude/skills/verify-catallax/SKILL.md) covers corpus replay, caching, resume, strict STEP comparison and matched-pair timing. The [versioned contract](VERIFY-INTERFACE.md) defines work accounting and the expanded geometry kind tags. Pass private inputs as runtime paths and keep proof artifacts outside the repository.

## Contributing

Read the [architecture rules](ARCHITECTURE.md) first. A guessed topological decision, an unproven construction fact, an `unsafe` block or a silent fallback is a defect. Keep API and format changes explicit, update callers and document the migration in a new [interface-change fragment](interface-changes/README.md). Bring mathematical evidence for geometry changes and report refusals honestly.

Agent-written code is welcome. Say how it was produced and stay accountable for it.

## Replacing older methods

A general solution should replace the older methods, and results will change. A changed result is never a reason to reject it, to keep the old path alive beside it, or to stop.

- Group every change by its cause and explain it: better, neutral (digits, order, work, kind of proof) or worse. "It changed" is not an explanation; "the old answer was wrong because..." often is.
- For each group that is worse, find the root cause. First ask whether the general method can be completed so that it is not worse. If not, state the trade-off plainly: what is gained, on how many parts; what is lost, on which; why; what it would take to win it back.
- Judge the whole: a better method with an understood, stated loss is accepted. A loss nobody can explain is not accepted, however small.
- Hard limits stay: no wrong shape or false number shown as good, and a part saved by the present version reopens right in the present version.
- Update recorded answers, list the groups, delete the old method.
- Reviewers check the explanation and the judgement, not whether anything changed. Trade-offs a user would notice go to the owner with a recommendation.

### How the checks judge a change

A merge compares each answer on the [public parts](PART-CHECK.md) with the recorded one and with a volume from outside the code. It fails only on a worse or wrong answer. A branch that means to change a recorded answer changes its line in the list and says why. Nothing compares digests, bytes or work counts with an earlier version.

Nothing here loosens a limit. Work allowances and tolerances stay, every worker count must give the same answer, and repeated runs of one revision must match exactly.
