"""Refused flat face moves on main and on the head.

usage: refuse.py MAIN HEAD WORK OUT.json
"""
import json, random, subprocess, sys, urllib.request, hashlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
GRID = [50.0, 0.7, -50.0, -0.35]


def jobs(work):
    guard = Path("tools/guard")
    listed = {json.loads(l)["part"]: json.loads(l) for l in (guard / "public-parts.jsonl").read_text().splitlines() if l.strip()}
    recorded = {}
    for path in sorted((guard / "list").glob("*.jsonl")):
        for line in path.read_text().splitlines():
            if not line.strip():
                continue
            row = json.loads(line)
            if row.get("step") == "move" and row.get("answer", {}).get("is") == "refused":
                recorded.setdefault(row["part"], []).append(row["do"])
    out = []

    def fetch(part):
        local = guard / "parts" / f"{part}.step"
        if local.is_file():
            return str(local.resolve())
        row = listed.get(part)
        if not row:
            return None
        dest = work / "public" / f"{part}.step"
        dest.parent.mkdir(parents=True, exist_ok=True)
        try:
            urllib.request.urlretrieve(row["url"], dest)
        except Exception as error:
            print("download", part, type(error).__name__, flush=True)
            return None
        return str(dest) if hashlib.sha256(dest.read_bytes()).hexdigest() == row["sha256"] else None

    for part, cases in recorded.items():
        path = fetch(part)
        if path:
            out.append({"id": "rec-" + part, "file": path, "cases": cases})
    # Too far out and too far in, on repository parts, public parts and blocks of my own.
    rng = random.Random(1231)
    local = sorted(p.stem for p in (guard / "parts").glob("*.step") if "tool" not in p.name)
    for part in rng.sample([p for p in local if p.startswith("pole")], 5) + rng.sample([p for p in local if not p.startswith("pole")], 5):
        out.append({"id": "grid-" + part, "file": str((guard / "parts" / f"{part}.step").resolve()), "grid": GRID})
    for part in rng.sample(sorted(set(listed) - set(recorded)), 14):
        path = fetch(part)
        if path and Path(path).stat().st_size < 600_000:
            out.append({"id": "grid-" + part, "file": path, "grid": GRID})
    subprocess.run([sys.executable, str(HERE / "gen_thin.py"), str(work / "thin")], check=True, capture_output=True)
    for name in ("pocket-0", "step-0", "ledge-0", "slot-0", "chamfer-0", "kink-0", "wedge-0", "boss-0", "plate-1", "round-pocket-0"):
        out.append({"id": "grid-mine-" + name, "file": str(work / "thin" / f"{name}.step"), "grid": GRID})
    return out


def ask(binary, job, path):
    path.write_text(json.dumps(job))
    try:
        proc = subprocess.run([binary, str(path)], capture_output=True, text=True, timeout=420)
        text, stopped = proc.stdout, None if proc.returncode == 0 else "died"
    except subprocess.TimeoutExpired as error:
        text = error.stdout or b""
        text = text.decode() if isinstance(text, bytes) else text
        stopped = "timeout"
    rows = []
    for line in text.splitlines():
        try:
            rows.append(json.loads(line))
        except ValueError:
            pass
    return {"rows": rows, "stopped": stopped}


def main():
    main_bin, head_bin, work, out = sys.argv[1:5]
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    todo = jobs(work)
    print("files", len(todo), flush=True)

    def one(job):
        found = {"id": job["id"]}
        for side, binary in (("main", main_bin), ("head", head_bin)):
            found[side] = ask(binary, job, work / f"{job['id']}-{side}.json")
        print(job["id"], len(found["main"]["rows"]), len(found["head"]["rows"]), found["main"]["stopped"], found["head"]["stopped"], flush=True)
        return found

    done = []
    with ThreadPoolExecutor(3) as pool:
        for found in pool.map(one, todo):
            done.append(found)
            Path(out).write_text(json.dumps(done))


if __name__ == "__main__":
    main()
