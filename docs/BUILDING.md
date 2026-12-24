# Building and verification

Run these commands from the repository root with a Rust toolchain supporting edition 2024. Save the [complete legacy question example](JUDGE-INTERFACE.md#a-complete-example) as `question.json` before running `check` or `answer`. Recipe questions use the separate verification CLI.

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

See [merge checks](RELEASING.md#merge-checks) for CI triggers and job selection. Crate `TESTS.md` files describe extra opt-in workloads. Timing benchmarks report measurements, never correctness gates.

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
- Hard limits stay: no wrong shape or false number shown as good, no saved part that stops opening without saying so.
- Update recorded answers, list the groups, delete the old method.
- Reviewers check the explanation and the judgement, not whether anything changed. Trade-offs a user would notice go to the owner with a recommendation.

### How the checks grade a change

The merge replay, the rebuild corpus, the release replay, display answers, edit speed and the capability comparison set each new answer against a recorded or base one with `tools/checks/grade.py`, and print a table grouped by cause.

| Grade | What it covers | Fails the check |
| --- | --- | --- |
| same | Identical | No |
| better | Now answered or exact, a tighter bound, another file written, more names kept, less work | No, listed |
| changed | Everything else: digits, order, another refusal code, other file bytes | No, listed |
| worse | Now refused or no longer exact, a file no longer written, a looser or missing bound, a new approximation mark, saved names lost, more work where work is compared | Only without a trade-off entry |
| wrong | Two proved values that cannot both hold, an internal error, an invalid STEP file or one with the wrong volume, a new empty answer nothing proves | Always |

An enclosure or stated error below 1e-12 relative or 1e-12 mm moving is digits. Display records are digests, so a changed mesh is listed as changed; the display tests judge whether it is correct.

A worse group is accepted by an entry in [`tools/checks/trade-offs.json`](../tools/checks/trade-offs.json). The failing check prints the entry with its cause and parts filled in:

```json
{"cause": "now refused (boolean.tolerant-contact)",
 "gained": "plates with leaning holes open", "gained_parts": 4,
 "lost": "one touching hole is refused", "lost_parts": ["replay/12"],
 "why": "No rule for contact yet. A shared-face step would win it back."}
```

`gained`, `lost` and `why` go into the release notes, so write them for a user of the part. An entry counts for the change that adds it: once on main it cannot cover a later loss. Entries stay until the next release, which grades everything again against the previous one, and are then removed.

### Updating recorded answers

Run this in the change that moves them, and commit what it writes:

```sh
python3 -B tools/checks/record.py --inputs baseline477-inputs.json
```

It builds the verifier, rewrites `tools/release/rebuild-answers.json` and `tools/checks/earlier-answers.json`, and prints the table. `--inputs` is the private corpus named in [releasing](RELEASING.md#merge-checks); without it only the rebuild corpus is updated. CI fails when a recorded answer is out of date.

Nothing here loosens a limit. Work allowances and tolerances stay, every worker count must give the same answer, and repeated runs of one revision must match exactly. A test that pins an older answer or work count moves in the change that improves it, which says how the answer is graded.
