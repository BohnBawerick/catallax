"""The refused moves whose offered distance had shrunk, on main and on the new head.

usage: refuse28.py MAIN HEAD WORK OUT.json
"""
import hashlib, json, re, subprocess, sys, urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent


def main():
    main_bin, head_bin, work, out = sys.argv[1:5]
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    guard = Path("tools/guard")
    listed = {json.loads(l)["part"]: json.loads(l) for l in (guard / "public-parts.jsonl").read_text().splitlines() if l.strip()}
    done = []
    for item in json.loads((HERE / "cases28.json").read_text()):
        part = item["part"]
        path = guard / "parts" / f"{part}.step"
        if not path.is_file():
            row = listed[part]
            path = work / f"{part}.step"
            urllib.request.urlretrieve(row["url"], path)
            assert hashlib.sha256(path.read_bytes()).hexdigest() == row["sha256"], part
        found = {"part": part, "cases": item["cases"]}
        for side, binary in (("main", main_bin), ("head", head_bin)):
            job = work / f"{part}-{side}.json"
            job.write_text(json.dumps({"file": str(path.resolve()), "cases": item["cases"]}))
            proc = subprocess.run([binary, str(job)], capture_output=True, text=True, timeout=600)
            found[side] = [json.loads(l) for l in proc.stdout.splitlines() if l.startswith("{")]
        for case, m, h in zip(item["cases"], found["main"], found["head"]):
            print(part, case["face"], case["by"], "main", m.get("offered"), "head", h.get("offered"), h.get("offer", {}).get("is"), flush=True)
        done.append(found)
    Path(out).write_text(json.dumps(done))


if __name__ == "__main__":
    main()
