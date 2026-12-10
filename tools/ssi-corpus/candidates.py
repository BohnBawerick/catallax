#!/usr/bin/env python3
"""Score the unproved candidates of catallax-trace on the public SSI corpus.

This grades the ported tracer alone, the way the corpus grades SMLib. It is
not a Catallax score: run.py scores Catallax's answers. See README.md in
this folder.

    python3 -B tools/ssi-corpus/candidates.py --out /tmp/ssi-candidates

The scorer needs the same Python 3 with NumPy and SciPy as run.py.
"""
import argparse
import json
import os
import pathlib
import shutil
import subprocess
import sys
import uuid

import run as ssi

VERDICTS = ("PASS", "INACCURATE", "WRONG TOPOLOGY", "INCOMPLETE", "ERROR", "CRASH")
# The tracer takes NURBS nets and planes as written. Catallax answers the
# other pairs in closed form before any trace.
NOT_TRACED = "runner.analytic-pair"


def score(corpus, runner, namespace):
    engine = f"catallax-trace-{namespace}"
    env = dict(os.environ, SSI_ENGINE=engine, SSI_RUNNER=str(runner))
    env.pop("SSI_LABEL", None)
    subprocess.run([sys.executable, "-I", "scoring/score.py", ssi.MODE, ssi.TOL], cwd=corpus, env=env, check=True)
    run = f"{engine}_{ssi.MODE}_{ssi.TOL}"
    return json.loads((corpus / "results" / f"score_{run}.json").read_text())


def report(out, head, namespace, scratch):
    corpus = scratch / "corpus"
    ssi.fetch(corpus)
    runner = ssi.build(scratch / "build", "ssi_candidates")
    rows = score(corpus, runner, namespace)
    if len(rows) != ssi.CASE_COUNT:
        sys.exit(f"expected one score for each of the {ssi.CASE_COUNT} pinned corpus pairs")
    if ssi.clean_head() != head:
        sys.exit("Catallax HEAD changed during scoring")
    cases = []
    for row in sorted(rows, key=lambda r: r["id"]):
        traced = row.get("status_name") != NOT_TRACED
        flags = row.get("flags") or []
        cases.append({
            "id": row["id"], "class": row["class"], "traced": traced,
            "verdict": row["verdict"] if traced else None,
            "detail": (flags[0] if flags else row.get("detail", "")) if traced else "",
            "time_ms": row.get("time_ms") if traced else None,
        })
    traced = [c for c in cases if c["traced"]]
    counts = {v: sum(c["verdict"] == v for c in traced) for v in VERDICTS}
    summary = {
        "corpus": {"url": ssi.CORPUS_URL, "commit": ssi.CORPUS_COMMIT, "mode": ssi.MODE, "approximation_tolerance": ssi.TOL},
        "catallax": head,
        "traced_pairs": len(traced),
        "not_traced_pairs": len(cases) - len(traced),
        "counts": counts,
        "cases": cases,
    }
    out.mkdir(parents=True)
    (out / "summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    lines = [
        f"catallax-trace candidates at {head} on the SSI corpus at {ssi.CORPUS_COMMIT[:12]}.",
        f"Traced pairs: {len(traced)} of {len(cases)}. Unproved candidates, not Catallax answers.",
        "",
        "| " + " | ".join(VERDICTS) + " |",
        "| " + " | ".join("---:" for _ in VERDICTS) + " |",
        "| " + " | ".join(str(counts[v]) for v in VERDICTS) + " |",
    ]
    print("\n".join(lines))
    lines += ["", "| Pair | Class | Verdict | First flag |", "| --- | --- | --- | --- |"]
    lines += [
        f"| {c['id']} | {c['class']} | {c['verdict']} | {c['detail'].replace('|', '/')} |"
        for c in traced
    ]
    (out / "summary.md").write_text("\n".join(lines) + "\n")


def main():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter,
        allow_abbrev=False,
    )
    p.add_argument("--out", required=True, type=pathlib.Path, help="new folder for the summary")
    a = p.parse_args()
    if a.out.exists():
        sys.exit(f"{a.out} exists; give a new folder")
    head = ssi.clean_head()
    namespace = uuid.uuid4().hex
    scratch = ssi.ROOT / "target" / "ssi-corpus" / namespace
    try:
        report(a.out, head, namespace, scratch)
    finally:
        shutil.rmtree(scratch, ignore_errors=True)


if __name__ == "__main__":
    main()
