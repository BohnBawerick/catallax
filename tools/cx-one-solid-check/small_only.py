"""Keep the small solids and the few-digit parts of the generator's set."""
import json, sys
from pathlib import Path

path = Path(sys.argv[1]) / "manifest.jsonl"
rows = [json.loads(line) for line in path.read_text().splitlines() if line.strip()]
kept = [r for r in rows if r["kind"].split("-")[0] in ("tiny", "own", "careless", "turned", "digits")
        or r["id"].startswith(("tiny", "own", "tur-", "sphere-d"))]
path.write_text("".join(json.dumps(r) + "\n" for r in kept))
print("kept", len(kept), "of", len(rows), sorted({r["kind"] for r in kept}))
