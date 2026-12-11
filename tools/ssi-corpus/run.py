#!/usr/bin/env python3
"""Score Catallax on the public SSI corpus, in four poses.

Fetches the pinned corpus, builds the runner example, runs the corpus's own
scorer once per pose, and writes per-pair outcomes: answered, refused, wrong,
crashed, or runner error. See README.md in this folder.

    python3 -B tools/ssi-corpus/run.py --out /tmp/ssi-scores

The scorer runs in isolated mode. Use a Python 3 interpreter with NumPy and
SciPy in its virtual environment or system site-packages.
"""
import argparse
import json
import os
import pathlib
import shutil
import subprocess
import sys
import uuid

CORPUS_URL = "https://github.com/jyviko/ssi-corpus.git"
# A full SHA: a short prefix could later match a crafted commit.
CORPUS_COMMIT = "b04c8a6093a8b3505d865d1dd874ec3879ccb1f9"
POSES = ("as-given", "moved", "turned", "scaled")
MODE, TOL = "gsi", "1e-6"
ANSWERED, REFUSED = 1000, 2
WORK_ALLOWANCE = 100_000_000
CASE_COUNT = 119
OUTCOMES = ("answered", "refused", "wrong", "crashed", "runner error")
INPUT_LIMITATIONS = {
    "c2n_quartic_contact_parabola": "the written control nets have a strictly positive height gap",
    "y23_t6_ex4_tangential_point": "the written decimals separate the surfaces by about 5.9e-17",
}
ROOT = pathlib.Path(__file__).resolve().parents[2]


def git(*args, cwd=None):
    return subprocess.run(["git", *args], cwd=cwd, check=True, capture_output=True, text=True).stdout.strip()


def fetch(dest):
    """Check out the corpus at the pinned commit into a new folder; data only,
    nothing in it runs except its scorer."""
    dest.mkdir(parents=True)
    git("init", "--quiet", cwd=dest)
    git("fetch", "--quiet", "--depth=1", "--no-tags", CORPUS_URL, CORPUS_COMMIT, cwd=dest)
    git("-c", "advice.detachedHead=false", "checkout", "--quiet", "--detach", CORPUS_COMMIT, cwd=dest)
    if git("rev-parse", "HEAD", cwd=dest) != CORPUS_COMMIT:
        sys.exit("corpus pin mismatch")


def clean_head():
    if git("status", "--porcelain", "--untracked-files=no", cwd=ROOT):
        sys.exit("Catallax has tracked changes; commit them before scoring")
    return git("rev-parse", "HEAD", cwd=ROOT)


def build(target, example="ssi_case"):
    args = [
        "cargo", "build", "--locked", "--release", "-p", "catallax-intersect",
        "--example", example, "--message-format=json-render-diagnostics",
        "--target-dir", str(target),
    ]
    result = subprocess.run(args, cwd=ROOT, stdout=subprocess.PIPE, text=True, check=True)
    executables = [
        artifact["executable"]
        for artifact in map(json.loads, result.stdout.splitlines())
        if artifact["reason"] == "compiler-artifact" and artifact.get("executable")
        and artifact["target"]["name"] == example
        and artifact["target"]["kind"] == ["example"]
    ]
    if len(executables) != 1:
        sys.exit(f"Cargo did not report one {example} example executable")
    return (ROOT / executables[0]).resolve()


def score(corpus, runner, pose, namespace):
    engine = f"catallax-{namespace}-{pose}"
    env = dict(os.environ, SSI_ENGINE=engine, SSI_RUNNER=str(runner), CATALLAX_SSI_POSE=pose)
    env.pop("SSI_LABEL", None)
    subprocess.run([sys.executable, "-I", "scoring/score.py", MODE, TOL], cwd=corpus, env=env, check=True)
    run = f"{engine}_{MODE}_{TOL}"
    rows = json.loads((corpus / "results" / f"score_{run}.json").read_text())
    return rows, corpus / "results" / "raw" / run


def outcome(row, raw):
    """Read the runner status and scorer verdict for one pair in one pose."""
    if row["verdict"] == "CRASH":
        return "crashed", row.get("detail", ""), {}
    path = raw / f"{row['id']}.json"
    out = json.loads(path.read_text())
    extra = out["catallax"]
    if extra["allowance"] != WORK_ALLOWANCE:
        sys.exit(f"{row['id']} reported an unexpected work allowance")
    facts = {"work": extra.get("work"), "time_ms": out.get("time_ms")}
    if "approximated_input" in extra:
        facts["approximated_input"] = extra["approximated_input"]
    status = out.get("status")
    if status == REFUSED:
        return "refused", out.get("status_name", ""), facts
    if status != ANSWERED:
        return "runner error", f"{out.get('status_name', '')}: {out.get('detail', '')}", facts
    if row["verdict"] == "PASS":
        return "answered", "", facts
    limitation = INPUT_LIMITATIONS.get(row["id"])
    if limitation and extra.get("exact") is True and extra.get("answer") == "disjoint":
        return "runner error", f"runner.input: {limitation}", facts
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
            o = case["poses"][pose]
            cells.append(o["outcome"] + (f": {o['detail']}" if o["detail"] else "").replace("|", "/"))
        work = case["poses"]["as-given"].get("work")
        label = " (approximated input)" if case["approximated_input"] else ""
        lines.append(
            f"| {case['id']}{label} | {case['class']} | " + " | ".join(cells) + f" | {'' if work is None else f'{work:,}'} |"
        )
    return "\n".join(lines)


def main():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter,
        allow_abbrev=False,
    )
    p.add_argument("--out", required=True, type=pathlib.Path, help="new folder for the summary")
    a = p.parse_args()
    if a.out.exists():
        sys.exit(f"{a.out} exists; give a new folder")
    head = clean_head()
    namespace = uuid.uuid4().hex
    scratch = ROOT / "target" / "ssi-corpus" / namespace
    try:
        report(a.out, head, namespace, scratch)
    finally:
        shutil.rmtree(scratch, ignore_errors=True)


def report(out, head, namespace, scratch):
    corpus = scratch / "corpus"
    fetch(corpus)
    expected_ids = {
        pathlib.Path(path).stem
        for path in git("ls-tree", "-r", "--name-only", CORPUS_COMMIT, "--", "cases/data", cwd=corpus).splitlines()
        if path.endswith(".json")
    }
    if len(expected_ids) != CASE_COUNT:
        sys.exit(f"expected {CASE_COUNT} pinned corpus pairs, found {len(expected_ids)}")
    runner = build(scratch / "build")
    cases = {}
    for pose in POSES:
        rows, raw = score(corpus, runner, pose, namespace)
        if len(rows) != CASE_COUNT or {row["id"] for row in rows} != expected_ids:
            sys.exit(f"{pose}: expected one score for each of the {CASE_COUNT} pinned corpus pairs")
        for row in rows:
            meta = json.loads((corpus / "cases" / "data" / f"{row['id']}.json").read_text())
            case = cases.setdefault(row["id"], {
                "id": row["id"], "class": meta["class"], "title": meta["title"],
                "poses": {}, "approximated_input": None,
            })
            kind, detail, facts = outcome(row, raw)
            approximation = facts.pop("approximated_input", None)
            if approximation is not None:
                case["approximated_input"] = bool(case["approximated_input"]) or approximation
            case["poses"][pose] = {"outcome": kind, "detail": detail, **facts}
    if clean_head() != head:
        sys.exit("Catallax HEAD changed during scoring")
    ordered = [cases[k] for k in sorted(cases)]
    approximated = sum(case["approximated_input"] is True for case in ordered)
    counts = {
        pose: {kind: sum(c["poses"][pose]["outcome"] == kind for c in ordered) for kind in OUTCOMES}
        for pose in POSES
    }
    changed = []
    work_increased = {}
    for case in ordered:
        poses = case["poses"]
        if len({o["outcome"] for o in poses.values()}) > 1:
            changed.append(case["id"])
        baseline = poses["as-given"].get("work")
        if baseline is None:
            continue
        increased = [
            pose for pose in POSES[1:]
            if (work := poses[pose].get("work")) is not None and 10 * work > 11 * baseline
        ]
        if increased:
            work_increased[case["id"]] = increased
    summary = {
        "corpus": {"url": CORPUS_URL, "commit": CORPUS_COMMIT, "mode": MODE, "approximation_tolerance": TOL},
        "catallax": head,
        "work_allowance": WORK_ALLOWANCE,
        "approximated_input_pairs": approximated,
        "counts": counts,
        "outcome_differs_by_pose": changed,
        "work_increase_over_10_percent": work_increased,
        "cases": ordered,
    }
    out.mkdir(parents=True)
    (out / "summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    lines = [
        f"Catallax {head} on the SSI corpus at {CORPUS_COMMIT[:12]}.",
        f"Work allowance per pair and pose is {WORK_ALLOWANCE:,} units.",
        f"Pairs with approximated input: {approximated}.",
        "",
    ]
    lines += ["| Pose | Answered | Refused | Wrong | Crashed | Runner error |", "| --- | ---: | ---: | ---: | ---: | ---: |"]
    for pose in POSES:
        c = counts[pose]
        lines.append(f"| {pose} | {c['answered']} | {c['refused']} | {c['wrong']} | {c['crashed']} | {c['runner error']} |")
    print("\n".join(lines))
    lines += ["", "## Outcome changes", "", ", ".join(changed) or "None.", "",
              "## Poses with over 10% more work than as given", ""]
    lines += [f"- {case_id} ({', '.join(poses)})" for case_id, poses in work_increased.items()] or ["None."]
    lines += ["", table(ordered), ""]
    (out / "summary.md").write_text("\n".join(lines))


if __name__ == "__main__":
    main()
