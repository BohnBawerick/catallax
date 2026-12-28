set -u
root=$GITHUB_WORKSPACE
mkdir -p "$RUNNER_TEMP/parts"
while read -r name url sha; do
  curl -fsSL --retry 3 -o "$RUNNER_TEMP/parts/$name" "$url" || { echo "FETCH-FAIL $name"; continue; }
  echo "$sha  $RUNNER_TEMP/parts/$name" | sha256sum -c --quiet || { echo "HASH-FAIL $name"; rm "$RUNNER_TEMP/parts/$name"; }
done < "$root/.github/review/parts.txt"
ls "$RUNNER_TEMP/parts" | wc -l
for f in "$RUNNER_TEMP"/parts/*; do
  n=$(basename "$f")
  timeout 300 "$root/target/release/examples/review_probe" 16 "$f" || echo "R {\"file\":\"$n\",\"r\":{\"stage\":\"exit $?\"}}"
done
python3 -m venv "$RUNNER_TEMP/occ" && "$RUNNER_TEMP/occ/bin/pip" install -q cadquery-ocp && "$RUNNER_TEMP/occ/bin/python" -I "$root/.github/review/occ.py" "$RUNNER_TEMP"/parts/*
