"""The lost-weights fix that asks the loops first, on main and on the head.

usage: check53.py MAIN HEAD DIAG WORK SHARD SHARDS OUT.jsonl

DIAG is the head with one line that says which faces take the new "torn" path.
"""
import hashlib, json, math, os, random, re, shutil, subprocess, sys, tempfile, urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run


def entities(text):
    items = {}
    for match in re.finditer(r"#(\d+)\s*=\s*((?:'(?:[^']|'')*'|[^;'])*);", text):
        items[int(match.group(1))] = (match.start(2), match.end(2), match.group(2))
    return items


def faces_of(items):
    out = []
    for _, _, body in items.values():
        if body.lstrip().startswith(("CLOSED_SHELL", "OPEN_SHELL")):
            out += [int(x) for x in re.findall(r"#(\d+)", body)]
    return [f for f in out if f in items and items[f][2].lstrip().startswith(("ADVANCED_FACE", "FACE_SURFACE"))]


def flipped(text, items, face):
    """The same file with every bound of one face written the wrong way round."""
    changes = []
    for ref in re.findall(r"#(\d+)", items[face][2]):
        entry = items.get(int(ref))
        if not entry or not entry[2].lstrip().startswith(("FACE_BOUND", "FACE_OUTER_BOUND")):
            continue
        start, end, body = entry
        new, count = re.subn(r"\.([TF])\.(\s*\)\s*)$", lambda m: (".F." if m.group(1) == "T" else ".T.") + m.group(2), body)
        if count != 1:
            return None
        changes.append((start, end, new))
    if not changes:
        return None
    for start, end, new in sorted(changes, reverse=True):
        text = text[:start] + new + text[end:]
    return text


def diag(binary, path):
    """Which faces take the torn path, and which of them are not thin, when the file is opened."""
    with tempfile.TemporaryDirectory() as folder:
        job = Path(folder) / "job.json"
        job.write_text(json.dumps({"file": str(path), "steps": {"open": None}, "chord": "0.05", "saves": folder}))
        try:
            proc = subprocess.run([binary, str(job)], capture_output=True, text=True, timeout=90)
            err = proc.stderr
        except subprocess.TimeoutExpired as error:
            err = error.stderr or b""
            err = err.decode(errors="replace") if isinstance(err, bytes) else err
    found = set(re.findall(r"TORNFLAT face=(\d+) thin=(true|false)", err))
    return sorted(int(f) for f, thin in found if thin == "false"), sorted(int(f) for f, thin in found if thin == "true")


def made_parts(work, shard):
    """My thin faces, the thin ones the author ran, and the careless and freeform parts."""
    rows = []
    for script, folder, keep in (
        ("gen_thin.py", "thin", lambda r, k: k < 30),
        ("gen_53.py", "new", lambda r, k: True),
        ("gen.py", "gen", lambda r, k: True),
    ):
        dest = work / folder
        proc = subprocess.run([sys.executable, str(HERE / script), str(dest)], capture_output=True, text=True)
        print(script, proc.returncode, proc.stdout.splitlines()[-1:] if proc.stdout else proc.stderr[-400:], flush=True)
        if not (dest / "manifest.jsonl").is_file():
            raise SystemExit(f"{script} made no parts: {proc.stderr[-600:]}")
        found = run.load_manifest(dest)
        if script == "gen.py":
            found = [r for r in found if r["kind"] != "public"]
        if script == "gen_thin.py":
            random.Random(30).shuffle(found)
        found = [r for k, r in enumerate(found) if keep(r, k)]
        for r in found:
            r["id"] = f"{folder}-{r['id']}"
        rows += found
    return rows


def public(work, shard, shards):
    listed = [json.loads(l) for l in (HERE / "public-parts.jsonl").read_text().splitlines() if l.strip()]
    picked = random.Random(31122026).sample(listed, 200)
    folder = work / "public"
    folder.mkdir(parents=True, exist_ok=True)
    rows = []
    for row in picked[shard::shards]:
        dest = folder / f"{row['part']}.step"
        try:
            urllib.request.urlretrieve(row["url"], dest)
            if hashlib.sha256(dest.read_bytes()).hexdigest() != row["sha256"]:
                print("hash", row["part"], flush=True)
                continue
        except Exception as error:
            print("download", row["part"], type(error).__name__, flush=True)
            continue
        rows.append({"id": "public-" + row["part"], "path": str(dest), "file": str(dest), "kind": "public",
                     "volume": None, "valid": None, "faces": None, "formula": None})
    return rows


def main():
    main_bin, head_bin, diag_bin = sys.argv[1:4]
    work = Path(sys.argv[4])
    shard, shards = int(sys.argv[5]), int(sys.argv[6])
    out = Path(sys.argv[7])
    base = made_parts(work, shard)[shard::shards] + public(work, shard, shards)
    judged = run.judge_files([r["path"] for r in base if r.get("volume") is None])
    for row in base:
        if row["path"] in judged:
            read = judged[row["path"]]
            row.update(volume=read.get("volume"), valid=read.get("valid"), faces=read.get("faces"))
    # Wrong-way copies: up to five faces of each file.
    copies = []
    folder = work / "flips"
    folder.mkdir(parents=True, exist_ok=True)
    for row in base:
        if "-flip" in row["id"] or Path(row["path"]).stat().st_size > 1_500_000:
            continue
        text = Path(row["path"]).read_text(errors="surrogateescape")
        items = entities(text)
        faces = faces_of(items)
        rng = random.Random(row["id"])
        for face in rng.sample(faces, min(5, len(faces))):
            wrong = flipped(text, items, face)
            if wrong is None:
                continue
            path = folder / f"{row['id']}-w{face}.step"
            path.write_text(wrong, errors="surrogateescape")
            copies.append({**row, "id": f"{row['id']}-w{face}", "path": str(path), "file": str(path),
                           "kind": row["kind"] + "-wrong"})
    print("base", len(base), "copies", len(copies), flush=True)
    with ThreadPoolExecutor(3) as pool:
        for row, (wide, thin) in zip(base + copies, pool.map(lambda r: diag(diag_bin, r["path"]), base + copies)):
            row["torn_wide"], row["torn_thin"] = wide, thin
    torn_base = [r for r in base if r["torn_wide"]]
    torn_copies = [r for r in copies if r["torn_wide"]]
    others = [r for r in copies if not r["torn_wide"]]
    random.Random(shard).shuffle(others)
    chosen = base + torn_copies[:60] + others[:12]
    print("torn wide: base", len(torn_base), "copies", len(torn_copies), "compare", len(chosen), flush=True)
    (out.parent / f"torn-{shard}.json").write_text(json.dumps(
        {"base": len(base), "copies": len(copies), "torn_base": {r["id"]: r["torn_wide"] for r in torn_base},
         "torn_copies": {r["id"]: r["torn_wide"] for r in torn_copies}}))

    def compare(row):
        try:
            done = run.one(main_bin, head_bin, row)
        except Exception as error:
            print("failed", row["id"], type(error).__name__, str(error)[:200], flush=True)
            return None
        done["torn_wide"], done["torn_thin"] = row["torn_wide"], row["torn_thin"]
        return done

    with open(out, "w") as handle, ThreadPoolExecutor(2) as pool:
        for done in pool.map(compare, chosen):
            if done:
                handle.write(json.dumps(done) + "\n")
                handle.flush()
    # Keep the files the torn path was taken on, for the report.
    keep = out.parent / "torn-files"
    keep.mkdir(exist_ok=True)
    for row in (torn_base + torn_copies)[:40]:
        if Path(row["path"]).stat().st_size < 400_000:
            shutil.copy(row["path"], keep / f"{row['id']}.step")


if __name__ == "__main__":
    main()
