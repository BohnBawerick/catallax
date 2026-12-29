#!/usr/bin/env python3
"""Runs the STEP checks that OpenCASCADE judges, several files at a time.

    run_step_regressions.py --quick        # those of a merge: no build of their own, a minute at most
    run_step_regressions.py --shard 1/2    # one machine's share of all of them

They need target/release/catallax-verify and a Python with cadquery-ocp. Files that build test
programs share one machine, so that each program is built once.
"""
import argparse
import concurrent.futures
import os
from pathlib import Path
import re
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
TESTS = ROOT / 'tools' / 'step-regressions'
# A merge takes the files under this.
QUICK = 60
# Seconds of the files that take ten or more, on a GitHub machine on 28 Dec 2026.
SECONDS = {
    'slow_revolved_vase_shell': 60,
    'test_draft_oblique': 276,
    'test_ring_fillets': 112,
    'test_p5_flanged_housing': 95,
    'test_fillet_coverage': 54,
    'test_seam_contract': 35,
    'test_certified_spline_seams': 32,
    'test_fillet_over_fillet': 26,
    'test_circular_sphere_limits': 25,
    'test_polygon_limits': 19,
    'test_partial_periodic_trims': 18,
    'test_oblique_fillets': 12,
    'test_p3_round_charts': 12,
}


def builds(module):
    return re.search(r"""['"]cargo['"]""", (TESTS / f'{module}.py').read_text()) is not None


def chosen(modules, quick, shard, shards):
    """The files of this machine, the longest first."""
    cost = lambda module: SECONDS.get(module, 5)
    if quick:
        modules = [module for module in modules if not builds(module) and cost(module) < QUICK]
    loads, mine = [0] * shards, []
    for module in sorted(modules, key=lambda module: (not builds(module), -cost(module), module)):
        # All that build go to the first machine, which counts as full until the others are.
        target = 0 if builds(module) else loads.index(min(loads))
        loads[target] += 600 if builds(module) else cost(module)
        if target == shard - 1:
            mine.append(module)
    return mine


def run(module):
    start = time.monotonic()
    done = subprocess.run([sys.executable, '-B', '-m', 'unittest', '-v', module], cwd=ROOT, text=True,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          env={**os.environ, 'PYTHONPATH': os.pathsep.join([str(ROOT), str(TESTS)])})
    print(f'{done.stdout}{module}: {time.monotonic() - start:.0f} s', flush=True)
    return module, done.returncode


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--quick', action='store_true')
    parser.add_argument('--shard', default='1/1')
    args = parser.parse_args()
    shard, shards = map(int, args.shard.split('/'))
    modules = chosen(sorted(path.stem for path in TESTS.glob('*.py') if path.stem.startswith(('test_', 'slow_'))),
                     args.quick, shard, shards)
    with concurrent.futures.ThreadPoolExecutor(4) as pool, concurrent.futures.ThreadPoolExecutor(1) as one:
        tasks = [(one if builds(module) else pool).submit(run, module) for module in modules]
        failed = [module for module, code in (task.result() for task in tasks) if code]
    print(f"{len(modules)} files, {len(failed)} failed{': ' if failed else ''}{', '.join(failed)}")
    return 1 if failed or not modules else 0


if __name__ == '__main__':
    raise SystemExit(main())
