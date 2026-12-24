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

The merge replay, the rebuild corpus, the release replay, edit speed, display answers and the capability comparison set each new answer against a recorded or base one, and print a table grouped by cause. [`tools/checks/grade.py`](../tools/checks/grade.py) holds the grades and decides what fails.

| Grade | What it covers | Fails the check |
| --- | --- | --- |
| same | Identical | No |
| better | Now answered or exact, a tighter bound, a mark gone, another file written, less work in edit speed | No, listed |
| changed | Digits, order, labels, another refusal code, other face or edge counts on the same shape, an old number the measured file proves false | No, listed |
| worse | Something the answer stated is refused, missing, looser or no longer true, a refusal is now for work, or an operation cost more work in edit speed | Without an entry |
| disputed | The two answers cannot both hold, and nothing measured says which one is right | Without an entry |
| wrong | An internal error, two kernels that disagree, an invalid STEP file, a STEP file that contradicts the numbers stated with it, one more than 1e-7 mm away in an answer called exact, a new number with no STEP file to check it, or a statement of an unknown kind | Always |

**Statements.** The two replays, the rebuild corpus and edit speed read everything an answer states, at any depth. `KINDS` in `grade.py` names the kind of each statement by its key: a status, a flag, a count, a bound, a quantity, or a note that claims nothing. The kind decides what better and worse mean. A changed statement with no kind fails and asks for one, so add the kind in the change that adds the field. An enclosure or stated error below 1e-12 relative or 1e-12 mm moving is digits. A number stated without an enclosure counts as rounded at 1e-9 of its value.

**STEP files.** When a STEP file or a stated volume, area, centroid or inertia moves, OpenCASCADE reads both files without healing. It compares validity, volume, area, centroid, inertia and bounding box between them, and checks the new file against the numbers stated with it. The margins come from the deviation each answer states.

- The file measures the same and a stated number changed: the file settles which number is right.
- The file measures as another shape: the entry has to say why the old one was wrong. The new number agreeing with the new file proves nothing here, because a dropped fillet does that too.

This is not a full comparison of two shapes: a change that keeps all of these measurements passes as the same shape. Mesh, STL and IGES files are not measured. A changed one is listed, and its stated bounds are graded.

**Display and capability.** Display records are digests, so a changed mesh is listed as changed; the display tests judge whether it is correct. In edit speed a changed live mesh is proved against its recipe, and a changed preview mesh is only listed. The capability comparison grades each job's verdict.

### Explaining a loss

Each cause on each part needs an entry in [`tools/checks/trade-offs.json`](../tools/checks/trade-offs.json). The failing check prints the entry with its cause and parts filled in. For a worse group, say what was gained and lost:

```json
{"cause": "now refused (boolean.tolerant-contact)",
 "gained": "plates with leaning holes open", "gained_parts": 4,
 "lost": "one touching hole is refused", "lost_parts": ["replay/12"],
 "why": "No rule for contact yet. A shared-face step would win it back."}
```

For a disputed one, say why the old answer was wrong:

```json
{"cause": "answer.step holds another shape: area, volume",
 "corrected_parts": ["replay/31"],
 "why": "The old part kept a sliver the cut should have removed."}
```

The checks cannot tell whether an explanation is true. The reviewer judges that.

These texts go into the release notes, so write them for a user of the part. An entry covers the parts and causes its change adds. One that is already on main covers nothing new, also after an edit, so a second loss on the same part and cause needs an entry of its own. Entries stay until the next release, which grades everything again against the previous one, and are then removed.

### Updating recorded answers

Run this in the change that moves them, and commit what it writes:

```sh
python3 -B tools/checks/record.py --inputs baseline477-inputs.json --occt-python /tmp/occt/bin/python
```

It builds the verifier, rewrites `tools/release/rebuild-answers.json` and `tools/checks/earlier-answers.json`, and prints the table. When an answer moved it also builds the base commit's verifier, to have the whole old answer to grade against. `--inputs` is the private corpus named in [releasing](RELEASING.md#merge-checks); without it only the rebuild corpus is updated. `--occt-python` is a Python with `cadquery-ocp==8.0.1.1.0`, needed when a STEP file moved. CI fails when a recorded answer is out of date.

Nothing here loosens a limit. Work allowances and tolerances stay, every worker count must give the same answer, and repeated runs of one revision must match exactly. A test that pins an older answer or work count moves in the change that improves it, which says how the answer is graded.
