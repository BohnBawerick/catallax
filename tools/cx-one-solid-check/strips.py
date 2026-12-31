"""Thin C-shaped strips and closing rings, drawn as built and after save and reopen.

usage: strips.py MAIN_PROBE HEAD_PROBE OUT_DIR [PART OF_PARTS]
"""
import json, math, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from forms import block, cage, fmt, ring, signed_volume

CHORDS = ["0.01", "0.001"]


def cee(delta, wall, size):
    def bent(x, y, z):
        a = x * (2 * math.pi - delta)
        rad = 40 * size + wall * (y - 0.5)
        return [rad * math.cos(a), rad * math.sin(a), 10 * size * z + 1.7 * size * x]
    part = block((12, 1, 1), bent)
    if signed_volume(part["points"], part["faces"]) < 0:
        part["faces"] = [q[::-1] for q in part["faces"]]
    return part


def cases():
    out = []
    for size in (1.0, 0.1, 10.0):
        for wall in (0.001, 0.0001, 0.0003, 0.003, 0.01):
            for k, delta in enumerate((0.2, 1e-17, -0.05, -0.075, -0.0875, -0.089)):
                out.append((f"cee-s{size:g}-w{wall:g}-d{k}", cee(delta, wall, size),
                            {"kind": "cee", "size": size, "wall": wall, "delta": delta}))
    for k, ratio in enumerate((0.8333334350585937, 0.833333740234375, 0.8333349609374999, 0.833335, 0.8333337, 0.8333334,
                               0.83334, 0.8334, 0.834, 0.835, 0.84, 0.9)):
        out.append((f"ring-{k}", ring(8, 6, 10 * ratio, 10), {"kind": "ring", "ratio": ratio}))
    return out


def ask(binary, job, path, limit=900):
    path.write_text(json.dumps(job))
    try:
        p = subprocess.run([binary, str(path)], capture_output=True, text=True, timeout=limit)
    except subprocess.TimeoutExpired:
        return {"is": "refused", "code": "timeout"}
    for line in p.stdout.splitlines():
        try:
            return json.loads(line)["answer"]
        except (ValueError, KeyError):
            pass
    return {"is": "refused", "code": "died " + p.stderr[-200:]}


def main():
    builds = {"main": sys.argv[1], "head": sys.argv[2]}
    out = Path(sys.argv[3])
    (out / "files").mkdir(parents=True, exist_ok=True)

    def one(case):
        name, part, about = case
        row = {"id": name, **about}
        built = [{"id": "form", "op": "form", "cage": cage(part["points"], part["faces"])}]
        files = {}
        for side, binary in builds.items():
            saves = out / "files" / side
            saves.mkdir(parents=True, exist_ok=True)
            found = ask(binary, {"recipes": {name: built}, "chords": CHORDS, "saves": str(saves)}, out / f"{name}-{side}.json")
            file = found.pop("file", None)
            if file:
                files[side] = file
            row[side] = found
        # Each build also reads the file the other one saved.
        for side, binary in builds.items():
            other = "head" if side == "main" else "main"
            if other in files:
                row[f"{side}_reads_{other}"] = ask(binary, {"files": {name: files[other]}, "chords": CHORDS}, out / f"{name}-{side}-x.json")
        (out / f"{name}-main.json").unlink(missing_ok=True)
        for p in out.glob(f"{name}-*.json"):
            p.unlink()
        print(name, flush=True)
        return row

    chosen = cases()
    if len(sys.argv) > 4:
        chosen = chosen[int(sys.argv[4])::int(sys.argv[5])]
    rows = []
    with ThreadPoolExecutor(2) as pool:
        for row in pool.map(one, chosen):
            rows.append(row)
            (out / "strips.json").write_text(json.dumps(rows))


if __name__ == "__main__":
    main()
