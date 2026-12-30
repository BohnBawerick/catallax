"""Run the ten slowest parts again, one at a time, alternating the two builds."""
import json, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import run

rows = {r["id"]: r for r in (json.loads(l) for l in Path(sys.argv[3]).read_text().splitlines())}
main_bin, head_bin = sys.argv[1], sys.argv[2]
parts = Path(sys.argv[4])
slow = sorted(rows.values(), key=lambda r: -r.get("seconds", [0, 0])[0])[:10]
out = []
for row in slow:
    path = row["path"]
    best = {"main": 1e9, "head": 1e9}
    for _ in range(2):
        for name, binary in (("main", main_bin), ("head", head_bin)):
            start = time.monotonic()
            run.run_probe(binary, {"file": path, "steps": row["steps"], "chord": row["chord"], "saves": "/tmp"}, 600)
            best[name] = min(best[name], time.monotonic() - start)
    out.append({"id": row["id"], **best})
    Path(sys.argv[5]).write_text(json.dumps(out, indent=1))
    print(row["id"], "main %.2f head %.2f" % (best["main"], best["head"]), flush=True)
Path(sys.argv[5]).write_text(json.dumps(out, indent=1))
