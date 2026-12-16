# Capability suite

Measures Catallax by specified jobs completed correctly. The rules are in [docs/CAPABILITY-SCORECARD.md](../../docs/CAPABILITY-SCORECARD.md). Everything here is Python 3.11 standard library and reads JSON. It imports nothing from the kernel.

| File | Purpose |
| --- | --- |
| `contract/register.json` | The 61 COVERAGE.md lines as an index, with each line's bar mark and its pre-registered cells. |
| `scorecard.py` | Manifest checks, per-job verdicts, cell, line and view tables, paired comparison and Markdown output. |
| `historical.py` | Reads the published P1 census, edit-chain and SSI receipts as historical series. |
| `capability.py` | Command line. |
| `oracle/` | The independent checks: Part 21 parser, STEP B-rep integrator and classifier, closed-form truths and the SSI judge. |
| `generate.py`, `manifests/` | Writes the fast and deep manifests from closed-form truths and the vendored corpora. |
| `run.py`, `controls.py` | Runs a manifest against `catallax-verify` and the SSI runner, grades it with the oracle, and runs the defect and equivalence controls. |
| `data/` | Vendored step-conformance parts (CC0) and thinned SSI corpus cases (MIT). |
| `census/p1.json`, `census/p1.py`, `census/exchange.py` | The P1 STEP census as a versioned profile, run only on request, with its file-exchange check. |

## Commands

```sh
python3 -B tools/capability/capability.py historical --out "$OUT/historical"
python3 -B tools/capability/capability.py reduce MANIFEST RECORDS.jsonl --out "$OUT/card" --label "$(git rev-parse HEAD)"
python3 -B tools/capability/capability.py diff BEFORE/scorecard.json AFTER/scorecard.json --out "$OUT/diff"
python3 -B tools/capability/capability.py freeze MANIFEST
python3 -B -m unittest discover -s tools/capability -v
python3 -B tools/capability/generate.py
python3 -B tools/capability/run.py tools/capability/manifests/fast.json --binary target/release/catallax-verify --ssi-runner target/release/examples/ssi_case --out "$OUT/run" --workers 4 --controls
python3 -B tools/capability/run.py tools/capability/manifests/deep.json --binary target/release/catallax-verify --ssi-runner target/release/examples/ssi_case --ssi-corpus SSI_CORPUS_CHECKOUT --out "$OUT/deep" --workers 4 [--shard K/N]
python3 -B tools/capability/run.py MANIFEST --out "$OUT/run" --regrade
```

`run.py` exits 1 when a control fails: a defect its checks did not catch or an equivalent form they rejected.

`reduce` exits 1 when a job has no record or a job is wrong or crashed, and 2 when the manifest or a record breaks the contract (a duplicate, an unknown job, a stale digest or changed units). `diff` exits 1 when the comparison blocks promotion. `--partial` scores one shard of a split run without failing on the jobs other shards hold.

## Formats

A manifest (`catallax-capability-manifest/1`) names the register digest and lists jobs. Each job has an `id`, its `line` and `cell`, the `view`, an `intent`, one or more `variants` with their requests, the declared `checks` (each with `units` and the `stage` it belongs to), the `truth` and how it was derived, a `budget` and `provenance` with a licence. Optional `stages` order a workflow or exchange job's stages. A negative job lists `expected_refusals`. `freeze` writes each job's SHA-256, its replay key, and the manifest digest.

A record (`catallax-capability-record/1`) is one JSON line per job variant. It names the manifest and job digests and the variant, the `actor` (binary hash and version), the `kernel` outcome (`answered`, `refused`, `limit`, `timeout`, `crash` or `not-run`) with its code, work, wall time and stage, and one entry per declared check with its verdict (`pass`, `fail`, `refused` for a stage the kernel refused, or `indeterminate`), units, method, whether it is certified, and the expected and actual values with the measured error and witness.

The scorecard (`catallax-capability-scorecard/1`) holds per-job verdicts, per-cell counts, line summaries, the three views and the list of unmeasured lines. Historical series are kept in their own file and only rendered under a "Historical receipts" heading.
