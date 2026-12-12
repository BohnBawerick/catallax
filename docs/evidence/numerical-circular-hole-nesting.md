# Numerical circular hole nesting

Numerical admission samples each arc of a planar boundary into eight chords. It decided whether a hole lies inside another boundary from one point of the hole against that chord polygon. A point between a chord and its arc gets the wrong answer. Base `fec6609e0675f531935dddd1c4d94acf46c86bb1` therefore admitted two kinds of invalid face:

- a complete circular hole inside another hole whose rim is two semicircles, placed between a chord and its arc
- a complete circular hole in the bay of a concave outer arc, which is off the face

It admitted a third kind because the polygon itself can lose an arc. A sample is placed from a 128-bit copy of its parameter, and near 2^126 that copy no longer places the sample on the arc. The polygon then misses a rim that lies well inside the arc.

All three now refuse with `numerical.invalid-trim`.

## The decision

A complete rim reaches the nesting check only after disk clearance. For each arc of the other boundary, clearance proves that the rim's disk lies outside the arc's carrier disk or inside it, with the tolerance to spare. So all of the rim is on one side of every arc. For a line, clearance proves that the disk misses the chord between the trim's declared ends. It proves nothing about the line as the polygon check samples it: that polygon's first and last chords run to the declared ends and can pass through the rim.

[`ClearedCircles::inside`](../../crates/catallax-topology/src/numerical/analytic.rs) is therefore the polygon check with each arc's chords replaced by the arc, and nothing else. The polygon check tests one point of the hole, the first declared point of its rim, against the other boundary's chords. A line keeps that witness, those chords and that check's crossing rule, so a line is judged exactly as on the base. An arc is judged at the rim's centre.

An arc runs from one declared end of its trim to the other, as the chord between them does, and it winds round the centre once more than that chord when the region between the arc and the chord holds the centre. A carrier that is clear of the rim holds its arc and its chord, so that region cannot hold the centre. For a carrier that holds the rim, take the ray from the rim's centre straight away from the carrier's centre. It leaves the carrier once, and it meets the arc exactly when its direction lies in the angle the arc turns through. The region holds the centre when the ray meets exactly one of the arc and the chord. The chord itself is counted from the witness, like the lines. Where it lies between the witness and the centre, one exact test of whether two segments cross corrects that count.

An arc enters the decision through its trim's two declared ends, its carrier's centre, which clearance enclosed, the way it turns, from the order of its parameters and the side its circle's normal faces, and its parameter span. It turns from its first declared end by that span and then the short way to its second declared end.

**The decision is exact for declared ends within twice the recorded tolerance of the arc's own ends, on a carrier in the face's plane.** That holds down to the working precision stated below. The recorded tolerance is the one a file recorded at export, which recorded admission takes for every distance. Where admission measures the distances itself, the admission tolerance takes its place. A declared end may sit off the arc's own end by two gaps, each within that tolerance: from the curve to its parameter curve, and from there to the declared end. The join between the two ends is short and lies beyond the rim, so the ray crosses it exactly when its direction lies between the directions of those two ends. The short way to the second declared end makes up for both joins. Their turn at the centre stays under a half turn together while each declared end is nearer to the arc's own end than that end is to the centre. Clearance gives that. It holds the rim inside the carrier with its limit to spare on both sides, so twice that limit is under the carrier's radius, and the limit is never below the tolerance that bounds the ends. An arc shorter than those offsets, with its declared ends the other way round or a quarter turn apart, is still the short arc between them.

A carrier that leans out of the plane projects to an ellipse, and its image runs ahead of the circle or behind it by a bounded angle. A declared end sits round the centre from the arc's own end by another bounded angle, which twice the recorded tolerance gives. So the arc's turn is within twice both angles of its span. It also ends at the second declared end, and the turns that end there are whole turns apart. The rule takes the one nearest the span. The face refuses with `numerical.invalid-trim` only when the next nearest is within those bounds too. Then two windings fit the declared ends, the span and the bounds, and that is the ambiguity. It takes a lean, a recorded tolerance near half the carrier's radius and declared ends almost a half turn from where the span ends. The clearance limit plays no part in it: a caller's limit above the recorded tolerance widens the clearance and leaves these bounds alone. A circle in the plane is never read as leaning. Rational normals are compared exactly, and a normal that is not rational counts as along the plane's when its 128-bit enclosure reaches a cosine of one.

The refusal stops there. Its bounds hold for every arc of the carrier at that tolerance, so they are wider than one arc needs. A narrower refusal needs the arc's own ends evaluated. That is a follow-up in the [roadmap](../../ROADMAP.md) and not part of this change.

- **Working precision.** The decision works at the 128-bit precision of clearance and is not guaranteed where a comparison ties within that precision. It reads the carrier's centre and the rim's centre as clearance enclosed them. It compares the span with a half turn, and the first end turned by the span with the second end, at that precision. A tie takes lengths or angles that agree to about 38 digits. Settling such ties belongs to the follow-up in the roadmap.
- **No sampled point of an arc.** The decision reads no sampled point of an arc and evaluates no arc. It reads an arc's parameters only as their difference, so adding the same amount to both, whole turns or not, cannot change it. The chord polygon has no such guarantee, and its checks still run first as they did.
- **Ties.** For an arc, an orientation of zero takes the sign it has after the centre and the witness both move by (e, e^2) for small positive e. The moved centre is still in the disk and on no line through two distinct points, so its answer is the disk's answer. For a line, a tie falls as the polygon check's own rule lets it.
- **No charge.** The new checks charge nothing. A face that still admits is charged exactly the work the base charged it, so an allowance that covered it there covers it here. The refusal for a leaning arc runs during clearance, before the polygons are sampled. The winding check runs after the base's polygon witnesses. The chords it reads and its arithmetic go to the request's uncharged work.
- **One difference from the base.** The decision differs from the base's polygon check in one way: each arc's sampled chords are replaced by the arc. A line's polygon, with its chords to the declared ends, is judged as the base judges it and is not repaired here.
- **Refusals only grow.** A hole is refused when the polygon or the arcs put it inside another hole, and when either puts it outside the outer loop. Every face the base refused still refuses.

The check runs for a pair of one complete rim and one other boundary that has an arc whose carrier holds the rim. Both hole orders, recorded admission and the analytic pass ahead of a native polygon reach it through the same call. Every other pair keeps the polygon decision. That includes two boundaries of lines and arcs with no complete rim, which have no clearance proof to build on.

## Tests

The tests are in [`analytic/tests.rs`](../../crates/catallax-topology/src/numerical/analytic/tests.rs). The base column was measured by adding the same fixtures to the base revision's copy of that file and calling the same entry point with `u64::MAX` as the allowance. Each valid fixture now runs inside an allowance equal to the base figure and must use exactly that much.

| Fixture | Entry point | Base | Head |
| --- | --- | --- | --- |
| Rim between a chord and the arc of a split circular hole, both hole orders | `analytic::check_loops` | admits | refuses, interior holes overlap or nest |
| The same with both arcs' circles facing away from the face and their parameters negated, both hole orders | `analytic::check_loops` | admits | refuses, interior holes overlap or nest |
| The same rim beside the D-shaped hole left when one semicircle becomes its diameter, both hole orders | `analytic::check_loops` | admits, 7,724 work | admits, 7,724 work |
| Rim in the bay of a half-annulus that is the outer loop | `analytic::check_loops` | admits | refuses, hole is not strictly inside the outer loop |
| Rim between the two arcs of that outer loop | `analytic::check_loops` | admits, 9,728 work | admits, 9,728 work |
| Rim in the bay of a half-annular hole, between a chord and the arc of both arcs, both hole orders | `build_surface` | admits, 22,074 work | admits, 22,074 work |
| Recorded rim of radius 2^-80, eight radii inside the inner arc, tolerance 2^-80, both hole orders | `admit_recorded` | admits, 13,730 work | admits, 13,730 work |
| The same with 2^90 turns added to both arcs' parameters, both hole orders | `admit_recorded` | admits, 13,730 work | admits, 13,730 work |
| Recorded rim inside a hole of five radians of arc and its chord, with the arc's parameters starting at 2^126 + 39/4, both hole orders | `admit_recorded` | admits, 15,830 work | refuses, interior holes overlap or nest |
| Recorded rim beside a hole with an arc of 0.0002 radians whose declared ends sit the other way round, within a tolerance of 0.001, both hole orders | `admit_recorded` | admits, 16,828 work | admits, 16,828 work |
| Recorded rim at the carrier's centre of an arc of 0.0002 radians whose declared ends sit 0.75 and 0.85 from its own, 94 degrees apart and the other way round, tolerance 0.48, both hole orders | `admit_recorded` | admits, 7,836 work | admits, 7,836 work |
| Recorded rim at the carrier's centre of an arc of 0.0002 radians that leans 37 degrees out of the plane, declared ends at the ends of its image, recorded tolerance 0.001, caller's limit 0.399, both hole orders | `admit_recorded` | admits, 7,836 work | admits, 7,836 work |
| The same with a recorded tolerance of 0.399, both hole orders | `admit_recorded` | admits, 7,836 work | admits, 7,836 work |
| Recorded rim of radius 0.002 at (0.039, 0.79) beside a hole of the left unit arc and a line at x = 0.011, with both trims' joins declared at (0.191, 1) and (0.191, -1), tolerance 0.1. The line's upper end chord passes between the rim's centre and its first declared point, (0.041, 0.79). Both hole orders | `admit_recorded` | admits, 7,836 work | admits, 7,836 work |
| Rim at the centre of a split hole whose two half-turn arcs lean 37 degrees out of the plane, clearance 0.399, ends bounded by 0.001, 0.39 or 0.399 | `circle_clearance` | passes | passes |
| The same with one arc's second end declared two degrees from its first, ends bounded by 0.39 | `circle_clearance` | passes | passes |
| The same with ends bounded by 0.399 | `circle_clearance` | passes | refuses, a leaning circular arc cannot place a complete rim at this tolerance |

`a_rim_centre_on_a_chord_or_at_a_carrier_centre_is_still_decided` runs the decision on trims with exact rational ends: a circle in two halves, a half-annulus, an arc of more than a half turn closed by its chord, and the two short arcs with their declared ends off their own. A centre that lies on a chord or at the carrier's centre gets the answer of the points beside it. One case is a semicircle whose carrier's centre is rounded a hair off its chord, as at the end of a slot. Census controls 00002014 and 00005343 have that shape, and a draft that took the arc's angle from its parameter span alone changed both. The same test runs the decision under an allowance of zero. It still answers, charges nothing and reports the chords it read as uncharged work.

`a_line_is_judged_from_the_witness_of_the_polygon_check` also runs the decision on a half disk whose line polygon rises between the rim's centre and the witness, where the witness's side counts, and on a circle in two halves whose shared diameter parts the centre from the witness, where both are inside.

The base has one tolerance for clearance and no bound for the ends, so its rows for the split hole give clearance at 0.399. `a_leaning_arc_refuses_only_where_two_turns_fit_its_declared_ends` also gives the arcs of that hole the in-plane normals (0, 0, 1), (0, 0, -1/3) and (0, 0, 7). Each reads as a lean of exactly zero, and clearance passes with 0.499 for both tolerances wherever the second end is declared. A normal of (0, 2^-70, 1) still reads as a lean.

At the head, `cargo fmt --all --check` and `cargo clippy --workspace --all-targets -- -D warnings` are clean and the `catallax-numbers`, `catallax-topology`, `catallax-import` and `catallax-step` suites pass in a release build.

## Census controls

All 822 published Phase 6 passes ran on base `fec6609e0675f531935dddd1c4d94acf46c86bb1` and on the head, at the default allowance of 20 million and at `u64::MAX`. The head is the commit that last changed the decision, `git log -1 --format=%H -- crates/catallax-topology/src/numerical/analytic.rs`. The observer's response records each body's admission, tier and proof, every charged work counter and the SHA-256 of each exported STEP file. It does not record exact query answers, so the admissions and export hashes stand in for them. No control's response changed, so none newly refuses.

| Work allowance | Identical responses | Controls with different total work | Controls with over 10% more total work |
| --- | ---: | ---: | ---: |
| Default (20 million) | 822 / 822 | 124 | 0 |
| Uncapped (`u64::MAX`) | 822 / 822 | 137 | 0 |

| Work allowance | Stage | Charged work, base | Charged work, head | Total work, base | Total work, head |
| --- | --- | ---: | ---: | ---: | ---: |
| Default | Open | 2,601,051,195 | 2,601,051,195 | 13,651,735,965 | 13,662,552,231 |
| Default | Export | 445,324,426 | 445,324,426 | 4,393,984,656 | 4,393,984,656 |
| Uncapped | Open | 2,926,612,703,482 | 2,926,612,703,482 | 4,566,434,449,160 | 4,566,454,456,379 |
| Uncapped | Export | 891,755,478 | 891,755,478 | 6,936,688,310 | 6,936,688,310 |

Total work adds refunded and uncharged work to charged work. The compared responses leave those two counters out, because the scratch observer adds them. Opening total work rose by 0.079% at the default allowance and by 0.0004% uncapped. No control's total fell, and the largest rise is 1.76%, on model 00004869.

The [per-model work changes](numerical-circular-hole-nesting-work.csv) give the base and head totals across opening and export for every changed control at each allowance. The rerun writes the same report to `$lane/work-changes.csv`.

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

with (lane / "work-changes.csv").open("w", newline="") as report:
    writer = csv.writer(report, lineterminator="\n")
    writer.writerow(("allowance", "model_id", "base_total_work", "head_total_work"))
    for allowance, allowance_name in (("20000000", "default"), (str(2**64 - 1), "uncapped")):
        with concurrent.futures.ThreadPoolExecutor(int(os.environ.get("CENSUS_WORKERS", "4"))) as pool:
            rows = list(pool.map(lambda model: compare(allowance, model), sorted(controls)))
        print(allowance, "identical responses:", sum(same for _, same, _, _ in rows), "of", len(rows))
        print(allowance, "changed responses:", [model for model, same, _, _ in rows if not same])
        changes = []
        for model, _, base_work, head_work in rows:
            base = sum(used + other for used, other in base_work)
            head = sum(used + other for used, other in head_work)
            if base != head:
                changes.append((model, base, head))
        writer.writerows((allowance_name, *change) for change in changes)
        print(allowance, "controls with different total work:", len(changes))
        print(allowance, "over 10% more total work:",
              [(model, base, head) for model, base, head in changes if head * 10 > base * 11])
        for stage, name in enumerate(("open", "export")):
            for side, label in enumerate(("base", "head")):
                charged = sum(row[2 + side][stage][0] for row in rows)
                print(allowance, name, label, "charged", charged,
                      "total", charged + sum(row[2 + side][stage][1] for row in rows))
PYTHON
```

A failed or timed-out observer stops the run. Clear that model's capture folder before a retry.
