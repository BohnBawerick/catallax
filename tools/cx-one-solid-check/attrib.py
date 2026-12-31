"""Run the earlier head on the files where the new one lost a step against main."""
import json, re, subprocess, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run
from check53 import entities, flipped


def main():
    earlier, new, work = sys.argv[1], sys.argv[2], Path(sys.argv[3])
    cases = json.loads((HERE / "lost-cases.json").read_text())
    for script, folder in (("wavy.py", "wavy"), ("weave.py", "weave")):
        subprocess.run([sys.executable, str(HERE / script), str(work / folder)], check=True, capture_output=True)
    for case in cases:
        folder, name = case["id"].split("-", 1)
        flip = re.search(r"-w(\d+)$", name)
        stem = name[: flip.start()] if flip else name
        path = work / folder / f"{stem}.step"
        if flip:
            text = path.read_text()
            path = work / folder / f"{name}.step"
            path.write_text(flipped(text, entities(text), int(flip.group(1))))
        row = {"id": case["id"], "path": str(path)}
        for tag, binary in (("earlier", earlier), ("new", new)):
            found, stopped = run.run_part(binary, row, case["steps"], case["chord"], 240)
            said = {k: (round(v["volume"], 6) if v.get("volume") is not None else v.get("code")) for k, v in found.items()}
            print(case["id"], tag, json.dumps(said), flush=True)
        print(case["id"], "main", json.dumps(case["main"]), flush=True)


if __name__ == "__main__":
    main()
