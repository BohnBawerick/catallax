#!/usr/bin/env python3
"""One command to rerun the kernel comparison on the release tag and publish.

Run this from a checkout of the release tag on a quiet measuring machine with
the pinned tools in place:

    python3 -B tools/kernel-site/run_release.py --out /tmp/cx-release \
      --catallax-verify PATH/catallax-verify \
      --site-probe PATH/examples/site_probe \
      --guard-probe PATH/examples/guard_probe \
      --occt-python PATH/python --occt-runner tools/kernel-site/occt_runner.py \
      --solidcraft-cli PATH/solidcraft-cli \
      --solidcraft-runner tools/kernel-site/solidcraft_runner.py \
      --open-dir PATH/census300 --open-files tools/kernel-site/open-files.json \
      --soliddraft-app PATH/soliddraft-app \
      --soliddraft-lib-dir PATH/lib-x86_64-linux-gnu \
      --label 0.9.0 --revision "$(git rev-parse HEAD)" \
      --measured-on "DATE" --machine "MACHINE DESCRIPTION"

It runs measure.py (capability, timing, opening), soliddraft_steps.py, then
site/render/compare.py --import-run, so the committed page, homepage summary,
public raw data and evidence note all come from the same run.
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent


def run(cmd):
    print("+", " ".join(str(part) for part in cmd), file=sys.stderr, flush=True)
    subprocess.run([str(part) for part in cmd], check=True, cwd=str(ROOT))


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--core", type=int, required=True)
    parser.add_argument("--catallax-verify", required=True)
    parser.add_argument("--site-probe", required=True)
    parser.add_argument("--guard-probe", required=True)
    parser.add_argument("--occt-python", required=True)
    parser.add_argument("--occt-runner", default=str(HERE / "occt_runner.py"))
    parser.add_argument("--solidcraft-cli", required=True)
    parser.add_argument("--solidcraft-runner", default=str(HERE / "solidcraft_runner.py"))
    parser.add_argument("--open-dir", required=True)
    parser.add_argument("--open-files", default=str(HERE / "open-files.json"))
    parser.add_argument("--soliddraft-app", required=True)
    parser.add_argument("--soliddraft-lib-dir", required=True)
    parser.add_argument("--soliddraft-work", type=Path)
    parser.add_argument("--label", required=True, help="Release version, e.g. 0.9.0")
    parser.add_argument("--revision", required=True)
    parser.add_argument("--measured-on", required=True)
    parser.add_argument("--machine", required=True)
    parser.add_argument("--occt-version", default="8.0.1.2.0")
    parser.add_argument("--solidcraft-version", default="v0.79.0")
    parser.add_argument("--soliddraft-version", default="v0.11.2")
    parser.add_argument("--repeat", type=int, default=3)
    parser.add_argument("--timeout", type=float, default=180.0)
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    sd_work = (args.soliddraft_work or (out / "soliddraft-work")).resolve()
    labels = {
        "catallax_label": args.label,
        "catallax_revision": args.revision,
        "catallax_note": "release tag measurement",
        "occt_version": args.occt_version,
        "solidcraft_version": args.solidcraft_version,
    }
    run([
        sys.executable, "-B", HERE / "measure.py", "--out", out,
        "--root", ROOT, "--modes", "capability,timing,opening",
        "--repeat", args.repeat, "--core", args.core, "--timeout", args.timeout,
        "--catallax-verify", args.catallax_verify,
        "--site-probe", args.site_probe,
        "--guard-probe", args.guard_probe,
        "--occt-python", args.occt_python,
        "--occt-runner", args.occt_runner,
        "--solidcraft-cli", args.solidcraft_cli,
        "--solidcraft-runner", args.solidcraft_runner,
        "--open-dir", args.open_dir,
        "--open-files", args.open_files,
        "--labels", json.dumps(labels),
    ])
    sd_out = out / "soliddraft-timing.json"
    run([
        sys.executable, "-B", HERE / "soliddraft_steps.py",
        "--app", args.soliddraft_app,
        "--lib-dir", args.soliddraft_lib_dir,
        "--work", sd_work,
        "--out", sd_out,
        "--repeats", args.repeat,
    ])
    run([
        sys.executable, "-B", ROOT / "site/render/compare.py",
        "--import-run", out,
        "--soliddraft", sd_out,
        "--measured-on", args.measured_on,
        "--machine", args.machine,
    ])
    run([sys.executable, "-B", ROOT / "site/render/compare.py", "--check"])
    print("wrote site/compare.html, site/compare-results.json and docs/evidence/v0.9.0-comparison.{md,json}")


if __name__ == "__main__":
    main()
