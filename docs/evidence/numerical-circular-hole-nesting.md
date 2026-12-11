# Numerical circular hole nesting

[Regression](../../crates/catallax-topology/src/numerical/analytic/tests.rs#L108): a small circular hole is strictly inside a hole bounded by two semicircles, but its witness is outside the inscribed chord polygon. The baseline polygon check returns `Ok(())`. The regression requires `numerical.invalid-trim` in both hole orders when the arc check confirms nesting, and a budget refusal when the check runs out of work. Replacing the right semicircle with its diameter leaves a disjoint D-shaped hole. That control must admit in both orders at the baseline polygon check's work allowance.

The full-admission half-annulus fixture used 22,074 charged work units in each hole order on main at `fec6609e0675f531935dddd1c4d94acf46c86bb1`. The measurement used the same fixture with the uncapped allowance and unchanged main production code. The regression uses those allowances directly and separately checks that the uncapped arc attempt returns work.

The recorded half-annulus fixture uses a circular hole of radius 2^-80 and puts its center eight radii inside the inner rim near angle π/24. Main admitted it at 13,730 charged work units in each hole order. A pair whose witness could lie in a chord-to-arc lens has a local allowance of one million work units, enough to resolve this close approach without spending the request's allowance. Subdivision stops at depth 128. The request reports the proof's accepted charges as refunded work and includes its uncharged arithmetic in the total. A proof that runs out of work refuses admission.

To measure the recorded baseline, copy `half_annulus` and `recorded_half_annulus_admits_a_circle_close_to_the_inner_arc` into the base revision's analytic tests on the offload runner. Run at `u64::MAX`, omit the refund assertion for the base, and record `work.used` after successful admission in each hole order. Use those allowances for the corresponding candidate test and retain its refund assertion.

## Full census controls

Compared all 822 published Phase 6 passes on base `fec6609e0675f531935dddd1c4d94acf46c86bb1` and review snapshot `874dedfd8a66f47af8eba73e598cc3cb389f9703`. Admission decisions, tiers, proofs, STEP export hashes, and charged work matched for all 822 controls at both allowances. The observer does not record exact query answers. Admission decisions and STEP export hashes serve as proxies. These results predate the local arc proof allowance. The comparison for the current implementation is pending.

| Work allowance | Matching observer responses | Controls with different total work | Controls with over 10% more total work |
| --- | ---: | ---: | ---: |
| Default (20 million) | 822 / 822 | 123 | 0 |
| Uncapped (`u64::MAX`) | 822 / 822 | 136 | 0 |

| Work allowance | Stage | Charged work, base and candidate | Total work, base | Total work, candidate |
| --- | --- | ---: | ---: | ---: |
| Default | Open | 2,601,051,195 | 13,651,735,965 | 13,652,239,278 |
| Default | Export | 445,324,426 | 4,393,984,656 | 4,393,984,656 |
| Uncapped | Open | 2,926,612,703,482 | 4,566,434,449,160 | 4,566,436,053,357 |
| Uncapped | Export | 891,755,478 | 6,936,688,310 | 6,936,688,310 |

Total work adds charged, refunded, and uncharged work. The observer response digests exclude the added refunded and uncharged counters. The base and candidate digest was `e87b74c6f66a4473ddd64dae3b21e65f1bb95bf3fb298bb95d7a75ec9c3d872e` at the default allowance and `c07c913648522368071fe4a9d7db7c35d4068b20146d5595f8f4d5e6982b7201` uncapped.

### Rerun procedure

On the offload machine, use [the pinned public archive and extraction procedure](../research/step-census-phase-6/README.md#rerun-procedure). Place the verified STEP files in one directory with names of the form `MODEL_ID.step`. Build both revisions with separate release targets. Use the same observer for each revision and apply the same allowance edit for each uncapped build.

```sh
base=fec6609e0675f531935dddd1c4d94acf46c86bb1
final=$(git rev-parse HEAD)
mkdir -p "$lane"
for revision in "$base" "$final"; do
    tree="$lane/$revision"
    mkdir "$tree"
    git archive "$revision" | tar -xf - -C "$tree"
    observer="$tree/crates/catallax-import/examples/opened_import.rs"
    python3 - "$observer" <<'PYTHON'
from pathlib import Path
import sys

observer = Path(sys.argv[1])
source = observer.read_text()
for name, count in (("work", 2), ("export_work", 1)):
    field = f'"work_used":{name}.used'
    assert source.count(field) == count
    source = source.replace(
        field, f'{field},"work_refunded":{name}.refunded,"work_uncharged":{name}.uncharged'
    )
observer.write_text(source)
PYTHON
    for allowance in default uncapped; do
        if [ "$allowance" = uncapped ]; then
            sed -i '/^use catallax_topology::{BodyKind, numerical::DEFAULT_WORK};$/c\use catallax_topology::BodyKind;' "$observer"
            sed -i 's/DEFAULT_WORK/u64::MAX/g' "$observer"
        fi
        cargo +1.99.1 build --manifest-path "$tree/Cargo.toml" --locked --release \
            --target-dir "$tree/$allowance" -p catallax-import --example opened_import
    done
done
CATALLAX_THREADS=1 python3 - "$lane" "$steps" "$base" "$final" <<'PYTHON'
import csv
import json
from pathlib import Path
import subprocess
import sys

lane, steps = map(Path, sys.argv[1:3])
revisions = sys.argv[3:]
with open("docs/research/step-census-phase-6/results.csv", newline="") as source:
    controls = {row["model_id"]: row["source_sha256"] for row in csv.DictReader(source)
                if row["catallax_checked_solid"] == "True"}
assert len(controls) == 822

def outcomes(value):
    if isinstance(value, dict):
        return {key: outcomes(item) for key, item in value.items()
                if not key.endswith(("_work_used", "_work_refunded", "_work_uncharged"))
                and key not in ("work_used", "work_refunded", "work_uncharged")}
    if isinstance(value, list):
        return [outcomes(item) for item in value]
    return value

def operation_work(response):
    operations = [response["open"], response] if response["stage"] == "export" else [response]
    charged = sum(op["work_used"] for op in operations)
    return charged, charged + sum(op["work_refunded"] + op["work_uncharged"] for op in operations)

for allowance in ("default", "uncapped"):
    matches = [0, 0, 0]
    for model, sha256 in sorted(controls.items()):
        responses = []
        for revision in revisions:
            build = lane / revision / allowance
            captures = build / "captures"
            captures.mkdir(exist_ok=True)
            capture = captures / model
            response_file = capture / "response.json"
            if not response_file.exists():
                subprocess.run([build / "release/examples/opened_import",
                                steps / f"{model}.step", sha256, capture],
                               check=True, timeout=600, stdout=subprocess.DEVNULL)
            response = json.loads(response_file.read_text())
            assert response["source_sha256"] == sha256
            responses.append(response)
            for entry in response.get("files", []):
                (capture / entry["file"]).unlink(missing_ok=True)
        base, final = responses
        same_outcome = outcomes(base) == outcomes(final)
        base_charged, base_total = operation_work(base)
        final_charged, final_total = operation_work(final)
        matches[0] += same_outcome
        matches[1] += base_charged == final_charged
        matches[2] += base_total == final_total
        if not same_outcome or (base_charged, base_total) != (final_charged, final_total):
            print(allowance, model, same_outcome, base_charged, final_charged, base_total, final_total)
        if same_outcome and final_total * 10 > base_total * 11:
            print(allowance, model, "unchanged result with >10% more total work")
    print(allowance, "matching outcomes, charged work, total work", matches, "of", len(controls))
PYTHON
```

Retain the comparison output with both revision IDs. Report any allowance or observer failure as a missing measurement. Clear an incomplete capture directory before retrying its model.
