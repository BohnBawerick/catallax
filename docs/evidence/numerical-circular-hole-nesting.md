# Numerical circular hole nesting

[Regression](../../crates/catallax-topology/src/numerical/analytic/tests.rs#L108): a small circular hole is strictly inside a hole bounded by two semicircles, but its witness is outside the inscribed chord polygon. The baseline polygon check returns `Ok(())`. The regression expects `numerical.invalid-trim` in both hole orders. Replacing the right semicircle with its diameter leaves a disjoint D-shaped hole. That control must admit in both orders at the baseline polygon check's work allowance.

## Full census controls

The full 822-control comparison is pending. The earlier sample below predates the lens check and does not measure this revision. The observer does not record exact query answers. Use the admission decisions and exported STEP bytes as proxies.

On the offload machine, use [the pinned public archive and extraction procedure](../research/step-census-phase-6/README.md#rerun-procedure). Place the verified STEP files in one directory with names of the form `MODEL_ID.step`. Build both revisions with separate release targets. Use the same observer for each revision and apply the same allowance edit for each uncapped build.

```sh
base=fec6609e0675f531935dddd1c4d94acf46c86bb1
final=$(git rev-parse HEAD)
mkdir -p "$lane"
for revision in "$base" "$final"; do
    tree="$lane/$revision"
    mkdir "$tree"
    git archive "$revision" | tar -xf - -C "$tree"
    for allowance in default uncapped; do
        observer="$tree/crates/catallax-import/examples/opened_import.rs"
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

def compare(base, final, path=""):
    if isinstance(base, dict) and isinstance(final, dict) and base.keys() == final.keys():
        for key in sorted(base):
            compare(base[key], final[key], f"{path}/{key}")
    elif isinstance(base, list) and isinstance(final, list) and len(base) == len(final):
        for index, (before, after) in enumerate(zip(base, final)):
            compare(before, after, f"{path}/{index}")
    elif base != final:
        growth = (path.rsplit("/", 1)[-1].endswith("work_used")
                  and type(base) is int and type(final) is int and final * 10 > base * 11)
        print(allowance, model, path, "work up >10%" if growth else "changed", base, final)

for allowance in ("default", "uncapped"):
    matches = 0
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
        matches += responses[0] == responses[1]
        compare(*responses)
    print(allowance, matches, "/", len(controls), "identical responses")
PYTHON
```

Retain the comparison output with both revision IDs. Report any allowance or observer failure as a missing measurement. Clear an incomplete capture directory before retrying its model.

## Earlier sample

Use the [Phase 6 observer and pinned STEP sources](../research/step-census-phase-6/README.md#rerun-procedure). Run the six spline, offset or sweep cases among the Phase 6 passes and 34 passes at even steps through the rest. Compare the complete observer JSON, including body tiers, proofs, work counters, and STEP export hashes. Separate release targets prevent one revision from reusing the other's local crate artifacts.

| Work allowance | Identical observer responses |
| --- | ---: |
| Default (20 million) | 40 / 40 |
| Uncapped (`u64::MAX`) | 40 / 40 |

Public model IDs:

```text
00000005 00000331 00000704 00000929 00001314 00001413 00001624 00001771
00001975 00002240 00002588 00002916 00003187 00003643 00004002 00004283
00004519 00004724 00004982 00005289 00005387 00005643 00005665 00005857
00006027 00006273 00006681 00006877 00007136 00007326 00007353 00007551
00007839 00008275 00008645 00008951 00009321 00009747 00009779 00009988
```
