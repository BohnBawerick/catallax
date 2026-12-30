"""Open, draw, weigh, hole, cut, round and hollow the same parts on two builds."""
import hashlib
import json
import os
import subprocess
import sys
import tempfile
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

HERE = Path(__file__).resolve().parent
JUDGE = HERE / "judge.py"


def load_manifest(parts):
    rows = []
    for line in (parts / "manifest.jsonl").read_text().splitlines():
        if line.strip():
            row = json.loads(line)
            row["path"] = str(parts / row["file"])
            rows.append(row)
    return rows


def public_parts(repo, count):
    listed = set()
    guard = repo / "tools" / "guard"
    for line in (guard / "list.jsonl").read_text().splitlines():
        if line.strip():
            listed.add(json.loads(line)["part"])
    groups = {}
    for line in (guard / "public-parts.jsonl").read_text().splitlines():
        if not line.strip():
            continue
        row = json.loads(line)
        if row["part"] not in listed:
            groups.setdefault(row["part"].split("-")[0], []).append(row)
    picked = []
    keys = sorted(groups)
    turn = 0
    while len(picked) < count and any(groups.values()):
        group = groups[keys[turn % len(keys)]]
        if group:
            picked.append(group.pop(0))
        turn += 1
    return picked


def download(rows, folder):
    folder.mkdir(parents=True, exist_ok=True)
    kept = []
    for row in rows:
        dest = folder / f"{row['part']}.step"
        try:
            urllib.request.urlretrieve(row["url"], dest)
            digest = hashlib.sha256(dest.read_bytes()).hexdigest()
            if digest != row["sha256"]:
                print("hash", row["part"], digest[:12], flush=True)
                dest.unlink(missing_ok=True)
                continue
        except Exception as error:
            print("download", row["part"], type(error).__name__, flush=True)
            continue
        kept.append({
            "id": row["part"],
            "file": str(dest),
            "path": str(dest),
            "kind": "public",
            "volume": None,
            "valid": None,
            "faces": None,
            "formula": None,
        })
        print("public", row["part"], flush=True)
    return kept


def judge_files(paths):
    """One process per file so a crash in OpenCASCADE costs that file only."""
    found = {}

    def one(path):
        try:
            proc = subprocess.run(
                [sys.executable, str(JUDGE), path],
                capture_output=True,
                text=True,
                timeout=90,
            )
        except subprocess.TimeoutExpired:
            return path, {"read": False, "error": "timeout"}
        for line in proc.stdout.splitlines():
            try:
                row = json.loads(line)
            except json.JSONDecodeError:
                continue
            if row.get("path") == path:
                row.pop("path")
                return path, row
        return path, {"read": False, "error": "no answer"}

    with ThreadPoolExecutor(2) as pool:
        for path, row in pool.map(one, [path for path in paths if path]):
            found[path] = row
    return found


def run_probe(binary, job, limit):
    handle = tempfile.NamedTemporaryFile("w", suffix=".json", delete=False)
    json.dump(job, handle)
    handle.close()
    try:
        proc = subprocess.run(
            [binary, handle.name],
            capture_output=True,
            text=True,
            timeout=limit,
        )
    except subprocess.TimeoutExpired:
        return [], "timeout"
    finally:
        os.unlink(handle.name)
    lines = []
    for line in proc.stdout.splitlines():
        try:
            lines.append(json.loads(line))
        except json.JSONDecodeError:
            return lines, "died"
    if proc.returncode:
        return lines, "died"
    return lines, None


def answers_of(lines):
    found = {}
    for line in lines:
        if "step" in line and "answer" in line:
            found[line["step"]] = line["answer"]
    return found


def clean_answer(answer, judged):
    if not isinstance(answer, dict):
        return answer
    answer = dict(answer)
    files = answer.pop("files", None) or []
    iges = answer.pop("iges", None)
    if files:
        answer["saved"] = [judged.get(path, {"read": False}) for path in files]
    if isinstance(iges, dict):
        kept = {"is": iges.get("is"), "code": iges.get("code"), "bytes": iges.get("bytes")}
        if iges.get("file"):
            kept["read"] = judged.get(iges["file"], {"read": False})
        answer["iges"] = {key: value for key, value in kept.items() if value is not None}
    return answer


def run_part(binary, row, steps, chord, limit):
    folder = tempfile.mkdtemp(prefix="saves-")
    job = {"file": row["path"], "steps": steps, "saves": folder, "chord": chord}
    lines, stopped = run_probe(binary, job, limit)
    found = answers_of(lines)
    paths = []
    for answer in found.values():
        if isinstance(answer, dict):
            paths.extend(answer.get("files") or [])
            iges = answer.get("iges")
            if isinstance(iges, dict) and iges.get("file"):
                paths.append(iges["file"])
    judged = judge_files(paths)
    for name in steps:
        if name not in found:
            found[name] = {"is": "refused", "code": stopped or "died"}
        else:
            found[name] = clean_answer(found[name], judged)
    for name in os.listdir(folder):
        os.unlink(os.path.join(folder, name))
    os.rmdir(folder)
    return found, stopped


def one(main, head, row):
    lines, stopped = run_probe(main, {"file": row["path"], "pick": True}, 90)
    picked = next((line for line in lines if "steps" in line), None)
    if not picked:
        steps = {"open": None}
        chord = "0.01"
        pick_stopped = stopped or "no-pick"
    else:
        steps = picked["steps"]
        chord = f"{float(picked['chord']):.12f}".rstrip("0").rstrip(".") or "0"
        pick_stopped = None
    started = time.monotonic()
    main_answers, main_stopped = run_part(main, row, steps, chord, 180)
    between = time.monotonic()
    head_answers, head_stopped = run_part(head, row, steps, chord, 180)
    seconds = [between - started, time.monotonic() - between]
    print(row["id"], "main", main_stopped or "ok", "head", head_stopped or "ok", flush=True)
    return {
        "id": row["id"],
        "kind": row["kind"],
        "path": row["path"],
        "seconds": seconds,
        "source": {"volume": row.get("volume"), "valid": row.get("valid"), "faces": row.get("faces"),
                   "formula": row.get("formula")},
        "chord": chord,
        "steps": steps,
        "pick": pick_stopped,
        "main_stopped": main_stopped,
        "head_stopped": head_stopped,
        "main": main_answers,
        "head": head_answers,
    }


def main():
    parts = Path(sys.argv[1])
    repo = Path(sys.argv[2])
    main_bin = sys.argv[3]
    head_bin = sys.argv[4]
    dest = Path(sys.argv[5])
    rows = load_manifest(parts)
    print("made", len(rows), flush=True)
    pin = HERE / "public-pin.jsonl"
    if os.environ.get("NO_PUBLIC"):
        pass
    elif pin.is_file():
        pinned = [json.loads(line) for line in pin.read_text().splitlines() if line.strip()]
        print("pinned", len(pinned), flush=True)
        rows.extend(download(pinned, parts / "public"))
    else:
        rows.extend(download(public_parts(repo, 40), parts / "public"))
    print("with public", len(rows), flush=True)
    # Source files the generator did not measure, and a check of the ones it did.
    missing = [row["path"] for row in rows if row.get("volume") is None]
    judged = judge_files(missing)
    for row in rows:
        if row["path"] in judged:
            read = judged[row["path"]]
            row["volume"] = read.get("volume")
            row["valid"] = read.get("valid")
            row["faces"] = read.get("faces")
    dest.parent.mkdir(parents=True, exist_ok=True)
    done = []
    with ThreadPoolExecutor(2) as pool:
        futures = [pool.submit(one, main_bin, head_bin, row) for row in rows]
        for future in as_completed(futures):
            done.append(future.result())
    dest.write_text("".join(json.dumps(row) + "\n" for row in sorted(done, key=lambda row: row["id"])))
    print("wrote", len(done), dest, flush=True)


if __name__ == "__main__":
    main()
