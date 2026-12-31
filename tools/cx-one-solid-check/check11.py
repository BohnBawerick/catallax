"""The mirroring correction: the files flagged before, new weaving blocks and unused public files.

usage: check11.py MAIN HEAD DIAG WORK SHARD SHARDS OUT_DIR FIXTURES
"""
import hashlib, json, random, shutil, subprocess, sys, urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run
from check53 import diag, entities, faces_of, flipped


def mirrors(part_id="part"):
    """Mirrors in three planes, two in a row, and edits after a mirror."""
    def mirror(name, body, normal, keep=False):
        return {"id": name, "op": "mirror", "body": body, "keep_original": keep,
                "plane": {"point": ["1", "2", "3"], "normal": normal}}
    return {"mirror-x": [mirror("a", "part", ["1", "0", "0"])],
            "mirror-y": [mirror("a", "part", ["0", "1", "0"])],
            "mirror-slant": [mirror("a", "part", ["1", "2", "-1"])],
            "mirror-twice": [mirror("a", "part", ["0", "0", "1"]), mirror("b", "a", ["1", "0", "0"])]}


def compare_one(main, head, row):
    lines, stopped = run.run_probe(main, {"file": row["path"], "pick": True}, 90)
    picked = next((line for line in lines if "steps" in line), None)
    if not picked:
        steps, chord = {"open": None}, "0.01"
    else:
        steps = picked["steps"]
        chord = f"{float(picked['chord']):.12f}".rstrip("0").rstrip(".") or "0"
    steps = dict(steps)
    steps.update(mirrors())
    main_answers, main_stopped = run.run_part(main, row, steps, chord, 240)
    head_answers, head_stopped = run.run_part(head, row, steps, chord, 240)
    print(row["id"], "main", main_stopped or "ok", "head", head_stopped or "ok", flush=True)
    return {"id": row["id"], "kind": row["kind"], "source": {k: row.get(k) for k in ("volume", "valid", "faces", "formula")},
            "chord": chord, "steps": steps, "main_stopped": main_stopped, "head_stopped": head_stopped,
            "main": main_answers, "head": head_answers}


def main():
    main_bin, head_bin, diag_bin = sys.argv[1:4]
    work = Path(sys.argv[4])
    shard, shards = int(sys.argv[5]), int(sys.argv[6])
    out, fixtures = Path(sys.argv[7]), Path(sys.argv[8])
    out.mkdir(parents=True, exist_ok=True)
    base = []
    for script, folder in (("wavy.py", "wavy"), ("weave.py", "weave"), ("gen_thin.py", "thin")):
        subprocess.run([sys.executable, str(HERE / script), str(work / folder)], check=True, capture_output=True)
        found = run.load_manifest(work / folder)
        if folder == "thin":
            random.Random(1912).shuffle(found)
            found = found[:24]
        for r in found:
            r["id"] = f"{folder}-{r['id']}"
        base += found
    for path in sorted(fixtures.rglob("*.step")):
        if path.stat().st_size > 800_000:
            continue
        copy = work / "fixtures" / f"fix-{path.stem}.step"
        copy.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(path, copy)
        base.append({"id": copy.stem, "path": str(copy), "file": str(copy), "kind": "fixture",
                     "volume": None, "valid": None, "faces": None, "formula": None})
    listed = [json.loads(l) for l in (HERE / "public-parts.jsonl").read_text().splitlines() if l.strip()]
    used = {r["part"] for r in random.Random(31122026).sample(listed, 200)}
    unused = [r for r in listed if r["part"] not in used]
    picked = random.Random(19).sample(unused, min(100, len(unused)))
    base = base[shard::shards]
    folder = work / "public"
    folder.mkdir(parents=True, exist_ok=True)
    for row in picked[shard::shards]:
        dest = folder / f"{row['part']}.step"
        try:
            urllib.request.urlretrieve(row["url"], dest)
            if hashlib.sha256(dest.read_bytes()).hexdigest() != row["sha256"]:
                continue
        except Exception as error:
            print("download", row["part"], type(error).__name__, flush=True)
            continue
        base.append({"id": "public-" + row["part"], "path": str(dest), "file": str(dest), "kind": "public",
                     "volume": None, "valid": None, "faces": None, "formula": None})
    judged = run.judge_files([r["path"] for r in base if r.get("volume") is None])
    for row in base:
        if row["path"] in judged:
            read = judged[row["path"]]
            row.update(volume=read.get("volume"), valid=read.get("valid"), faces=read.get("faces"))
    copies = []
    flips = work / "flips"
    flips.mkdir(parents=True, exist_ok=True)
    for row in base:
        if Path(row["path"]).stat().st_size > 1_500_000:
            continue
        text = Path(row["path"]).read_text(errors="surrogateescape")
        items = entities(text)
        faces = faces_of(items)
        many = 60 if row["kind"] in ("wavy", "weave", "fixture") else 4
        for face in random.Random(row["id"]).sample(faces, min(many, len(faces))):
            wrong = flipped(text, items, face)
            if wrong is None:
                continue
            path = flips / f"{row['id']}-w{face}.step"
            path.write_text(wrong, errors="surrogateescape")
            copies.append({**row, "id": f"{row['id']}-w{face}", "path": str(path), "file": str(path),
                           "kind": row["kind"] + "-wrong"})
    print("base", len(base), "copies", len(copies), flush=True)
    with ThreadPoolExecutor(3) as pool:
        for row, (wide, thin) in zip(base + copies, pool.map(lambda r: diag(diag_bin, r["path"]), base + copies)):
            row["torn_wide"], row["torn_thin"] = wide, thin
    torn = [r for r in copies if r["torn_wide"] or r["torn_thin"]]
    wide = [r for r in torn if r["torn_wide"]]
    thin = [r for r in torn if not r["torn_wide"]]
    others = [r for r in copies if not (r["torn_wide"] or r["torn_thin"])]
    for rows in (wide, thin, others):
        random.Random(shard).shuffle(rows)
    chosen = base + wide[:30] + thin[:15] + others[:10]
    (out / f"torn-{shard}.json").write_text(json.dumps({"base": len(base), "copies": len(copies),
        "wide": {r["id"]: r["torn_wide"] for r in base + copies if r["torn_wide"]},
        "thin": {r["id"]: r["torn_thin"] for r in base + copies if r["torn_thin"]}}))
    print("torn wide", len(wide), "thin", len(thin), "compare", len(chosen), flush=True)

    def compare(row):
        try:
            done = compare_one(main_bin, head_bin, row)
        except Exception as error:
            print("failed", row["id"], type(error).__name__, str(error)[:200], flush=True)
            return None
        done["torn_wide"], done["torn_thin"] = row["torn_wide"], row["torn_thin"]
        return done

    with open(out / "answers.jsonl", "w") as handle, ThreadPoolExecutor(2) as pool:
        for done in pool.map(compare, chosen):
            if done:
                handle.write(json.dumps(done) + "\n")
                handle.flush()


if __name__ == "__main__":
    main()
