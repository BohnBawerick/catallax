#!/bin/bash
# What the edit code refuses on some parts, and how main reads the same files.
set -x
mkdir -p /tmp/look
for tree in . .guard-base; do cp .github/scratch/dump_solid.rs .github/scratch/cost.rs $tree/crates/catallax-import/examples/; done
python3 .github/scratch/patch.py || exit 1
cargo build --release --locked -p catallax-features --example guard_probe || exit 1
cargo build --release --locked -p catallax-import --example dump_solid --example cost || exit 1
cargo build --release --locked --manifest-path .guard-base/Cargo.toml --target-dir target-base -p catallax-import --example dump_solid --example cost
for part in ${PARTS//,/ }; do
  LOOK_LOG=/tmp/look/$part.txt "$RUNNER_TEMP/occt/bin/python" -B tools/guard/guard.py run --probe target/release/examples/guard_probe --out /tmp/look/$part.jsonl --parts $part --cache /tmp/files
done
if [ -n "$PARTS" ]; then cp tools/guard/parts/{walls-bosses,pole-nball_t45_b-0.01_rest_p1_s7}.step /tmp/look/ ; cp /tmp/files/*.step /tmp/look/; fi
if [ -n "$FORM" ]; then LOOK_LOG=/tmp/look/form.txt cargo test --release --locked -p catallax-features --test forms a_form_of_many; fi
cd /tmp/look
for f in *.step; do
  timeout 300 $GITHUB_WORKSPACE/target/release/examples/dump_solid $f > new-$f.txt; timeout 300 $GITHUB_WORKSPACE/target-base/release/examples/dump_solid $f > old-$f.txt
  timeout 100 python3 $GITHUB_WORKSPACE/.github/scratch/diff_solids.py old-$f.txt new-$f.txt > diff-$f.txt 2>&1
done
if [ -n "$FORM" ]; then for t in target target-base; do LOOK_LOG=/tmp/look/cost.txt timeout 600 $GITHUB_WORKSPACE/$t/release/examples/cost many-hard-points.step; done; fi
tail -n 5 /tmp/look/*.txt | cut -c1-300 | head -100
rm -f old-many* new-many*
true
