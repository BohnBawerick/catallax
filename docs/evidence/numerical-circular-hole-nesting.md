# Numerical circular hole nesting

Numerical admission samples each arc of a planar boundary into eight chords. It decided whether a hole lies inside another boundary from one point of the hole against that chord polygon. A point between a chord and its arc gets the wrong answer. Base `fec6609e0675f531935dddd1c4d94acf46c86bb1` therefore admitted two kinds of invalid face:

- a complete circular hole inside another hole whose rim is two semicircles, placed between a chord and its arc
- a complete circular hole in the bay of a concave outer arc, which is off the face

Both now refuse with `numerical.invalid-trim`.

## The decision

A complete rim reaches the nesting check only after disk clearance. Clearance proves that the rim's disk, grown by the tolerance, misses every line of the other boundary. For each arc it proves that the disk lies outside the arc's carrier disk or inside it, again with the tolerance to spare. The disk therefore meets no part of the boundary, and all of it is on one side. [`ClearedCircles::inside`](../../crates/catallax-topology/src/numerical/analytic.rs) finds that side at the rim's centre.

The boundary winds round the centre as its chord polygon does, plus once for each region between an arc and one of its chords that holds the centre. Such a region lies in the arc's carrier disk, so an arc whose carrier is clear of the rim adds nothing. A carrier that holds the rim also holds the segment from its own centre to the rim's centre. That segment cannot meet the arc, so it ends in one of the arc's regions exactly when it crosses the arc's chords an odd number of times. The decision is the polygon's ray crossings plus those chord crossings, taken modulo two. Clearance leaves the tolerance between the rim's disk and each carrier on both sides, so a trim end that sits within the tolerance of its arc changes neither statement.

- **No refusal.** The check returns inside or outside for every input. An orientation of zero takes the sign it has after the centre moves by (e, e^2) for small positive e. The moved point is still in the disk and on no line through two sampled points, so its answer is the disk's answer.
- **No charge.** The polygon checks run first with their old charges, and the new check charges nothing. A request allowance that admitted a face on the base admits it here with the same charged work. The chords the check reads and its arithmetic go to the request's uncharged work. The polygon witness has already paid for a walk over the same chords.
- **No second evaluation of an arc.** The check reads the sampled points the polygon check already holds and the carrier centres that clearance enclosed. Whole turns added to an arc's parameters cannot change it.
- **Refusals only grow.** A hole is refused when the polygon or the arcs put it inside another hole, and when either puts it outside the outer loop. Every face the base refused still refuses.

The check runs for a pair of one complete rim and one other boundary that has an arc whose carrier holds the rim. Both hole orders, recorded admission and the analytic pass ahead of a native polygon reach it through the same call. Every other pair keeps the polygon decision. That includes two boundaries of lines and arcs with no complete rim, which have no clearance proof to build on.

## Tests

The tests are in [`analytic/tests.rs`](../../crates/catallax-topology/src/numerical/analytic/tests.rs). The base column was measured by adding the same fixtures to the base revision's copy of that file and calling the same entry point with `u64::MAX` as the allowance. Each valid fixture now runs inside an allowance equal to the base figure and must use exactly that much.

| Fixture | Entry point | Base | Head |
| --- | --- | --- | --- |
| Rim between a chord and the arc of a split circular hole, both hole orders | `analytic::check_loops` | admits | refuses, interior holes overlap or nest |
| The same rim beside the D-shaped hole left when one semicircle becomes its diameter, both hole orders | `analytic::check_loops` | admits, 7,724 work | admits, 7,724 work |
| Rim in the bay of a half-annulus that is the outer loop | `analytic::check_loops` | admits | refuses, hole is not strictly inside the outer loop |
| Rim between the two arcs of that outer loop | `analytic::check_loops` | admits, 9,728 work | admits, 9,728 work |
| Rim in the bay of a half-annular hole, between a chord and the arc of both arcs, both hole orders | `build_surface` | admits, 22,074 work | admits, 22,074 work |
| Recorded rim of radius 2^-80, eight radii inside the inner arc, tolerance 2^-80, both hole orders | `admit_recorded` | admits, 13,730 work | admits, 13,730 work |
| The same with 2^90 turns added to both arcs' parameters, both hole orders | `admit_recorded` | admits, 13,730 work | admits, 13,730 work |

`a_rim_centre_on_a_chord_or_level_with_a_vertex_is_still_decided` runs the decision on chords with exact rational ends. A centre that lies on a chord, or level with two vertices, or at the carrier's centre gets the answer of the points beside it. The same test runs the decision under an allowance of zero. It still answers, charges nothing and reports the chords it read as uncharged work.

At the head, `cargo clippy --workspace --all-targets -- -D warnings` is clean and the `catallax-numbers`, `catallax-topology`, `catallax-import` and `catallax-step` suites pass in a release build.

## Census controls

All 822 published Phase 6 passes ran on base `fec6609e0675f531935dddd1c4d94acf46c86bb1` and head `67665c917175095e8572cb3ff1504f985029c8ba`, at the default allowance of 20 million and at `u64::MAX`. The observer's response records each body's admission, tier and proof, every charged work counter and the SHA-256 of each exported STEP file. It does not record exact query answers, so the admissions and export hashes stand in for them.

| Work allowance | Identical responses | Controls with different total work | Controls with over 10% more total work |
| --- | ---: | ---: | ---: |
| Default (20 million) | 822 / 822 | 124 | 0 |
| Uncapped (`u64::MAX`) | 822 / 822 | 137 | 0 |

| Work allowance | Stage | Charged work, base | Charged work, head | Total work, base | Total work, head |
| --- | --- | ---: | ---: | ---: | ---: |
| Default | Open | 2,601,051,195 | 2,601,051,195 | 13,651,735,965 | 13,652,931,960 |
| Default | Export | 445,324,426 | 445,324,426 | 4,393,984,656 | 4,393,984,656 |
| Uncapped | Open | 2,926,612,703,482 | 2,926,612,703,482 | 4,566,434,449,160 | 4,566,437,298,185 |
| Uncapped | Export | 891,755,478 | 891,755,478 | 6,936,688,310 | 6,936,688,310 |

Total work adds refunded and uncharged work to charged work. The compared responses leave those two counters out, because the scratch observer adds them. Opening total work rose by 0.009% at the default allowance and by less than 0.0001% uncapped. Later commits on the branch change only tests and this page.

### Rerun procedure

Use [the pinned public archive and extraction procedure](../research/step-census-phase-6/README.md#rerun-procedure) and place the verified STEP files in `$steps` as `MODEL_ID.step`. `$lane` is an empty scratch folder. Run from a checkout of the head.

```sh
base=fec6609e0675f531935dddd1c4d94acf46c86bb1
head=$(git rev-parse HEAD)
for revision in "$base" "$head"; do
    mkdir "$lane/$revision"
    git archive "$revision" | tar -xf - -C "$lane/$revision"
    python3 - "$lane/$revision/crates/catallax-import/examples/opened_import.rs" <<'PYTHON'
from pathlib import Path
import sys

observer = Path(sys.argv[1])
source = observer.read_text()
for old, new, count in (
    ("with_operation_budget(DEFAULT_WORK", "with_operation_budget(work_limit()", 2),
    ('"work_limit":DEFAULT_WORK', '"work_limit":work_limit()', 3),
    ('"work_used":work.used', '"work_used":work.used,"work_refunded":work.refunded,"work_uncharged":work.uncharged', 2),
    ('"work_used":export_work.used', '"work_used":export_work.used,"work_refunded":export_work.refunded,"work_uncharged":export_work.uncharged', 1),
):
    assert source.count(old) == count, old
    source = source.replace(old, new)
observer.write_text(source + """
fn work_limit() -> u64 {
    std::env::var("CENSUS_WORK").map_or(DEFAULT_WORK, |limit| limit.parse().unwrap())
}
""")
PYTHON
    cargo +1.99.1 build --manifest-path "$lane/$revision/Cargo.toml" --locked --release \
        --target-dir "$lane/$revision/target" -p catallax-import --example opened_import
done
CENSUS_WORKERS=16 python3 - "$lane" "$steps" "$base" "$head" <<'PYTHON'
import concurrent.futures
import csv
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

lane, steps = map(Path, sys.argv[1:3])
revisions = sys.argv[3:5]
with open("docs/research/step-census-phase-6/results.csv", newline="") as source:
    controls = {row["model_id"]: row["source_sha256"] for row in csv.DictReader(source)
                if row["catallax_checked_solid"] == "True"}
assert len(controls) == 822

def observe(revision, allowance, model):
    capture = lane / revision / allowance / model
    response = capture / "response.json"
    if not response.exists():
        shutil.rmtree(capture, ignore_errors=True)
        capture.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run([lane / revision / "target/release/examples/opened_import",
                        steps / f"{model}.step", controls[model], capture],
                       check=True, timeout=600, stdout=subprocess.DEVNULL,
                       env={**os.environ, "CATALLAX_THREADS": "1", "CENSUS_WORK": allowance})
        for entry in json.loads(response.read_text()).get("files", []):
            (capture / entry["file"]).unlink(missing_ok=True)
    record = json.loads(response.read_text())
    assert record["source_sha256"] == controls[model]
    stages = [record["open"], record] if record["stage"] == "export" else [record]
    work = [[stage["work_used"], stage.pop("work_refunded") + stage.pop("work_uncharged")]
            for stage in stages] + [[0, 0]] * (2 - len(stages))
    return record, work

def compare(allowance, model):
    (base, base_work), (head, head_work) = (observe(revision, allowance, model) for revision in revisions)
    return model, base == head, base_work, head_work

for allowance in ("20000000", str(2**64 - 1)):
    with concurrent.futures.ThreadPoolExecutor(int(os.environ.get("CENSUS_WORKERS", "4"))) as pool:
        rows = list(pool.map(lambda model: compare(allowance, model), sorted(controls)))
    print(allowance, "identical responses:", sum(same for _, same, _, _ in rows), "of", len(rows))
    print(allowance, "changed responses:", [model for model, same, _, _ in rows if not same])
    totals = [[sum(used + other for used, other in work) for work in sides] for _, _, *sides in rows]
    print(allowance, "controls with different total work:", sum(base != head for base, head in totals))
    print(allowance, "over 10% more total work:",
          [(model, base, head) for (model, *_), (base, head) in zip(rows, totals) if head * 10 > base * 11])
    for stage, name in enumerate(("open", "export")):
        for side, label in enumerate(("base", "head")):
            charged = sum(row[2 + side][stage][0] for row in rows)
            print(allowance, name, label, "charged", charged,
                  "total", charged + sum(row[2 + side][stage][1] for row in rows))
PYTHON
```

A failed or timed-out observer stops the run. Clear that model's capture folder before a retry.
