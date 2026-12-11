# Numerical circular hole nesting

Numerical admission samples each arc of a planar boundary into eight chords. It decided whether a hole lies inside another boundary from one point of the hole against that chord polygon. A point between a chord and its arc gets the wrong answer. Base `fec6609e0675f531935dddd1c4d94acf46c86bb1` therefore admitted two kinds of invalid face:

- a complete circular hole inside another hole whose rim is two semicircles, placed between a chord and its arc
- a complete circular hole in the bay of a concave outer arc, which is off the face

A recorded arc with parameters near 2^126 can also put an interior sample at the carrier centre. The resulting polygon misses a complete rim inside the arc and its closing line.

The corrected check refuses these cases with `numerical.invalid-trim`.

## The decision

A complete rim reaches the nesting check only after disk clearance. Clearance proves that the rim's disk, grown by the tolerance, misses every line of the other boundary. For each arc it proves that the disk lies outside the arc's carrier disk or inside it, again with the tolerance to spare. The disk therefore meets no part of the boundary, and all of it is on one side. [`ClearedCircles::inside`](../../crates/catallax-topology/src/numerical/analytic.rs) finds that side at the rim's centre.

The check starts with the winding parity of the chords between the declared trim ends. An arc changes that parity when the rim's centre lies between the arc and its chord. Clearance excludes that region for any arc whose carrier excludes the rim. For a carrier that holds the rim, the check takes the ray from the rim centre away from the carrier centre. The parity changes when the ray crosses exactly one of the arc and the chord.

The two trim ends and the projected carrier centre give the angle of the arc in the face's parameters. The order of the parameters, the trim sense and the carrier's facing give the direction of travel. When the endpoints lie within a quarter turn of each other, the parameter span distinguishes an almost full turn from a short arc. The test uses the declared ends within the admitted tolerance, which the clearance margin covers.

- **Sampling.** The arc decision uses the declared ends and the parameter span. It evaluates no interior samples. The earlier polygon checks still use samples and can depend on the absolute parameters.
- **Ties.** An orientation of zero takes the sign it has after the centre moves by (e, e^2) for small positive e. The moved point stays in the cleared disk.
- **Work.** The polygon checks keep their charges. The analytic decision adds only uncharged work for the trims it reads and the arithmetic it performs.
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

The recorded-arc regression uses five radians from 2^126 + 39/4 and a rim of radius 0.001 at (0.95, 0). The polygon alone passes. The recorded admission test requires a nesting refusal in both hole orders.

The rational-endpoint test covers centres on chords, at the carrier centre and beside a chord that narrowly misses the carrier centre. It also checks that an allowance of zero leaves the decision available and that the work is counted.

## Census controls

All 822 published Phase 6 passes ran on base `fec6609e0675f531935dddd1c4d94acf46c86bb1` and snapshot `67665c917175095e8572cb3ff1504f985029c8ba`, at the default allowance of 20 million and at `u64::MAX`. The observer's response records each body's admission, tier and proof, every charged work counter and the SHA-256 of each exported STEP file. It does not record exact query answers, so the admissions and export hashes stand in for them.

| Work allowance | Identical responses | Controls with different total work | Controls with over 10% more total work |
| --- | ---: | ---: | ---: |
| Default (20 million) | 822 / 822 | 124 | 0 |
| Uncapped (`u64::MAX`) | 822 / 822 | 137 | 0 |

| Work allowance | Stage | Charged work, base | Charged work, snapshot | Total work, base | Total work, snapshot |
| --- | --- | ---: | ---: | ---: | ---: |
| Default | Open | 2,601,051,195 | 2,601,051,195 | 13,651,735,965 | 13,652,931,960 |
| Default | Export | 445,324,426 | 445,324,426 | 4,393,984,656 | 4,393,984,656 |
| Uncapped | Open | 2,926,612,703,482 | 2,926,612,703,482 | 4,566,434,449,160 | 4,566,437,298,185 |
| Uncapped | Export | 891,755,478 | 891,755,478 | 6,936,688,310 | 6,936,688,310 |

Total work adds refunded and uncharged work to charged work. The compared responses leave those two counters out, because the scratch observer adds them. Opening total work rose by 0.009% at the default allowance and by less than 0.0001% uncapped. These figures predate the correction for collapsed arc samples.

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
