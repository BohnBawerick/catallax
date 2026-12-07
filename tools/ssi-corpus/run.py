#!/usr/bin/env python3
"""Score Catallax on the public SSI corpus, in four poses.

Fetches the pinned corpus, builds the runner example, runs the corpus's own
scorer once per pose, and writes per-pair outcomes: answered, refused, wrong
or crashed. See README.md in this folder.

    python3 -B tools/ssi-corpus/run.py --out /tmp/ssi-scores

The scorer needs Python 3 with numpy and scipy.
"""
import argparse
import json
import os
import pathlib
import subprocess
import sys

CORPUS_URL = "https://github.com/jyviko/ssi-corpus.git"
# A full SHA: a short prefix could later match a crafted commit.
CORPUS_COMMIT = "b04c8a6093a8b3505d865d1dd874ec3879ccb1f9"
POSES = ("as-given", "moved", "turned", "scaled")
MODE, TOL = "gsi", "1e-6"
ANSWERED, REFUSED = 1000, 2
ROOT = pathlib.Path(__file__).resolve().parents[2]


def git(*args, cwd=None):
    return subprocess.run(["git", *args], cwd=cwd, check=True, capture_output=True, text=True).stdout.strip()


def fetch(dest):
    """Check out the corpus at the pinned commit; data only, nothing in it runs
    except its scorer."""
    if (dest / ".git").is_dir():
        origin = git("remote", "get-url", "origin", cwd=dest)
        if origin != CORPUS_URL:
            sys.exit(f"{dest} has origin {origin}, expected {CORPUS_URL}; remove it and re-run")
        if git("status", "--porcelain", "--untracked-files=no", cwd=dest):
            sys.exit(f"{dest} has local changes; remove it and re-run")
    elif dest.exists():
        sys.exit(f"{dest} exists and is not a git checkout; remove it and re-run")
    else:
        dest.parent.mkdir(parents=True, exist_ok=True)
        git("clone", "--quiet", "--no-checkout", "--filter=blob:none", CORPUS_URL, str(dest))
    try:
        head = git("rev-parse", "HEAD", cwd=dest)
    except subprocess.CalledProcessError:
        head = ""
    if head != CORPUS_COMMIT:
        git("fetch", "--quiet", "origin", CORPUS_COMMIT, cwd=dest)
    # A fresh clone has no files yet, even at the pinned commit.
    git("-c", "advice.detachedHead=false", "checkout", "--quiet", "--detach", CORPUS_COMMIT, cwd=dest)
    if git("rev-parse", "HEAD", cwd=dest) != CORPUS_COMMIT:
        sys.exit("corpus pin mismatch")


def build():
    subprocess.run(
        ["cargo", "build", "--release", "-p", "catallax-intersect", "--example", "ssi_case"],
        cwd=ROOT,
        check=True,
    )
    target = pathlib.Path(os.environ.get("CARGO_TARGET_DIR", ROOT / "target"))
    return target / "release" / "examples" / "ssi_case"


def score(corpus, runner, pose, jobs, pattern):
    engine = f"catallax-{pose}"
    env = dict(os.environ, SSI_ENGINE=engine, SSI_RUNNER=str(runner), SSI_JOBS=str(jobs), CATALLAX_SSI_POSE=pose)
    env.pop("SSI_LABEL", None)
    args = [sys.executable, "-I", "scoring/score.py", MODE, TOL] + ([pattern] if pattern != "*" else [])
    subprocess.run(args, cwd=corpus, env=env, check=True)
    run = f"{engine}_{MODE}_{TOL}"
    suffix = "" if pattern == "*" else "_" + "".join(c for c in pattern if c.isalnum() or c == "_")
    rows = json.loads((corpus / "results" / f"score_{run}{suffix}.json").read_text())
    raw = corpus / "results" / "raw" / run
    return rows, raw


def outcome(row, raw):
    """One pair in one pose: answered, refused, wrong or crashed, with why."""
    if row["verdict"] == "CRASH":
        return "crashed", row.get("detail", ""), {}
    path = raw / f"{row['id']}.json"
    out = json.loads(path.read_text())
    extra = out.get("catallax", {})
    facts = {"work": extra.get("work"), "time_ms": out.get("time_ms")}
    status = out.get("status")
    if status == REFUSED:
        return "refused", out.get("status_name", ""), facts
    if status != ANSWERED:
        return "runner error", f"{out.get('status_name', '')}: {out.get('detail', '')}", facts
    if row["verdict"] == "PASS":
        return "answered", "", facts
    flags = row.get("flags") or [row["verdict"]]
    return "wrong", f"{row['verdict']}: {flags[0]}", facts


def table(cases):
    lines = [
        "| Pair | Class | " + " | ".join(POSES) + " | Work, as given |",
        "| --- | --- | " + " | ".join("---" for _ in POSES) + " | ---: |",
    ]
    for case in cases:
        cells = []
        for pose in POSES:
            o = case["poses"].get(pose)
            if o is None:
                cells.append("not run")
            else:
                cells.append(o["outcome"] + (f": {o['detail']}" if o["detail"] else "").replace("|", "/"))
        work = case["poses"].get("as-given", {}).get("work")
        lines.append(
            f"| {case['id']} | {case['class']} | " + " | ".join(cells) + f" | {'' if work is None else f'{work:,}'} |"
        )
    return "\n".join(lines)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", required=True, type=pathlib.Path, help="new folder for the summary")
    p.add_argument("--corpus", type=pathlib.Path, default=ROOT / "target" / "ssi-corpus")
    p.add_argument("--runner", type=pathlib.Path, help="a built ssi_case example; built when absent")
    p.add_argument("--pose", action="append", choices=POSES, help="repeat to pick poses; default all four")
    p.add_argument("--cases", default="*", help="case glob, as the corpus scorer takes it")
    p.add_argument("--jobs", type=int, default=4)
    a = p.parse_args()
    if a.out.exists():
        sys.exit(f"{a.out} exists; give a new folder")
    corpus = a.corpus.resolve()
    fetch(corpus)
    runner = (a.runner or build()).resolve()
    poses = a.pose or list(POSES)
    cases = {}
    for pose in poses:
        rows, raw = score(corpus, runner, pose, a.jobs, a.cases)
        for row in rows:
            meta = json.loads((corpus / "cases" / "data" / f"{row['id']}.json").read_text())
            case = cases.setdefault(row["id"], {"id": row["id"], "class": meta["class"], "title": meta["title"], "poses": {}})
            kind, detail, facts = outcome(row, raw)
            case["poses"][pose] = {"outcome": kind, "detail": detail, **facts}
    ordered = [cases[k] for k in sorted(cases)]
    counts = {
        pose: {
            kind: sum(1 for c in ordered if c["poses"].get(pose, {}).get("outcome") == kind)
            for kind in ("answered", "refused", "wrong", "crashed", "runner error")
        }
        for pose in poses
    }
    changed = [c["id"] for c in ordered if len({c["poses"][p]["outcome"] for p in poses if p in c["poses"]}) > 1]
    summary = {
        "corpus": {"url": CORPUS_URL, "commit": CORPUS_COMMIT, "mode": MODE, "approximation_tolerance": TOL},
        "catallax": git("rev-parse", "HEAD", cwd=ROOT),
        "counts": counts,
        "outcome_differs_by_pose": changed,
        "cases": ordered,
    }
    a.out.mkdir(parents=True)
    (a.out / "summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    lines = [f"Catallax {summary['catallax']} on the SSI corpus at {CORPUS_COMMIT[:12]}.", ""]
    lines += ["| Pose | Answered | Refused | Wrong | Crashed | Runner error |", "| --- | ---: | ---: | ---: | ---: | ---: |"]
    for pose in poses:
        c = counts[pose]
        lines.append(f"| {pose} | {c['answered']} | {c['refused']} | {c['wrong']} | {c['crashed']} | {c['runner error']} |")
    lines += ["", table(ordered), ""]
    (a.out / "summary.md").write_text("\n".join(lines))
    print("\n".join(lines[:3 + len(poses) + 1]))


if __name__ == "__main__":
    main()
