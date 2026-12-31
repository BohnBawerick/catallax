"""The torn path on the repository's own careless files and the wavy blocks, every face turned.

usage: torn.py MAIN HEAD DIAG WORK OUT_DIR FIXTURES
"""
import json, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run
from check53 import diag, entities, faces_of, flipped


def main():
    main_bin, head_bin, diag_bin = sys.argv[1:4]
    work, out, fixtures = Path(sys.argv[4]), Path(sys.argv[5]), Path(sys.argv[6])
    out.mkdir(parents=True, exist_ok=True)
    subprocess.run([sys.executable, str(HERE / "wavy.py"), str(work / "wavy")], check=True)
    base = run.load_manifest(work / "wavy")
    for path in sorted(fixtures.rglob("*.step")):
        if path.stat().st_size > 800_000:
            continue
        name = "fix-" + path.stem
        copy = work / "fixtures" / f"{name}.step"
        copy.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(path, copy)
        base.append({"id": name, "path": str(copy), "file": str(copy), "kind": "fixture",
                     "volume": None, "valid": None, "faces": None, "formula": None})
    judged = run.judge_files([r["path"] for r in base if r.get("volume") is None])
    for row in base:
        if row["path"] in judged:
            read = judged[row["path"]]
            row.update(volume=read.get("volume"), valid=read.get("valid"), faces=read.get("faces"))
    copies = []
    folder = work / "flips"
    folder.mkdir(parents=True, exist_ok=True)
    for row in base:
        text = Path(row["path"]).read_text(errors="surrogateescape")
        items = entities(text)
        for face in faces_of(items)[:60]:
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
    torn = [r for r in base + copies if r["torn_wide"]]
    thin_torn = [r for r in base + copies if r["torn_thin"]]
    print("torn wide", len(torn), "torn thin", len(thin_torn), flush=True)
    (out / "torn.json").write_text(json.dumps({"base": len(base), "copies": len(copies),
        "wide": {r["id"]: r["torn_wide"] for r in torn}, "thin": {r["id"]: r["torn_thin"] for r in thin_torn}}))
    chosen = base + [r for r in torn if r not in base][:250]

    def compare(row):
        try:
            done = run.one(main_bin, head_bin, row)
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
    keep = out / "torn-files"
    keep.mkdir(exist_ok=True)
    for row in torn[:60]:
        if Path(row["path"]).stat().st_size < 400_000:
            shutil.copy(row["path"], keep / f"{row['id']}.step")


if __name__ == "__main__":
    main()
