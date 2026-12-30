#!/usr/bin/env python3
"""Runs the merge test under each planted fault and says what saw it.

The archive and the programs come from a checkout that ci/plant-faults.py --write planted. A fault
is a run of the same programs with CATALLAX_FAULT set to its name. The quick tests run first. A
fault they miss goes on to the files OpenCASCADE reads, the capability jobs and the public parts,
until one of them sees it. What a step reports without a fault, it does not count as seen: a step
that is red by itself fails the run and catches nothing.

    python3 ci/run-faults.py ARCHIVE OUT.json --shard 1/8

It needs cadquery-ocp, and catallax-verify, ssi_case and guard_probe in target/release.
"""
import argparse
import importlib.util
import json
import os
import pathlib
import subprocess
import sys
import tempfile
import time

ROOT = pathlib.Path(__file__).resolve().parent.parent
JUNIT = ROOT / 'target/nextest/faults/junit.xml'


def merge_tests():
    spec = importlib.util.spec_from_file_location('merge_tests', ROOT / 'ci/merge-tests.py')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('archive')
    parser.add_argument('out', type=pathlib.Path)
    parser.add_argument('--shard', default='1/1')
    parser.add_argument('--only', default='', help='fault names, separated by spaces')
    args = parser.parse_args()
    faults = [fault['name'] for fault in json.loads((ROOT / 'ci/faults.json').read_text())['faults']]
    if args.only:
        faults = [name for name in faults if name in args.only.split()]
    index, count = map(int, args.shard.split('/'))
    tests = merge_tests()
    chosen = tests.quick(tests.items(), tests.slow_tests())
    subprocess.run(['cargo', 'nextest', 'list', '--archive-file', args.archive, '--workspace-remap', str(ROOT),
                    '--extract-to', str(ROOT), '--extract-overwrite', '--message-format', 'json'],
                   cwd=ROOT, stdout=subprocess.DEVNULL, check=True)
    nextest = ['cargo', 'nextest', 'run', '--profile', 'faults',
               '--cargo-metadata', str(ROOT / 'target/nextest/cargo-metadata.json'),
               '--binaries-metadata', str(ROOT / 'target/nextest/binaries-metadata.json'),
               '--target-dir-remap', str(ROOT / 'target'), '--workspace-remap', str(ROOT),
               '--no-fail-fast', '--status-level', 'none', '--final-status-level', 'none', '--failure-output', 'never',
               '-E', chosen]

    def quick_tests(environment):
        JUNIT.unlink(missing_ok=True)
        subprocess.run(nextest, cwd=ROOT, env=environment, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        return [name for name, _, passed in tests.cases(JUNIT) if not passed]

    def read_by(*commands):
        def seen(environment):
            for command in commands:
                done = subprocess.run([sys.executable, '-B', *command], cwd=ROOT, env=environment, text=True,
                                      stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
                if done.returncode:
                    return done.stdout.splitlines()[-40:] or [f'exit {done.returncode}']
            return []
        return seen

    kept = tempfile.mkdtemp(prefix='faults-')
    manifest = 'tools/capability/manifests/fast.json'

    steps = {'quick tests': quick_tests,
             'written files': read_by(['tools/checks/run_step_regressions.py', '--quick']),
             'capability jobs': read_by(
                 ['tools/capability/run.py', manifest, '--workers', '4', '--binary', 'target/release/catallax-verify',
                  '--ssi-runner', 'target/release/examples/ssi_case', '--out', f'{kept}/run'],
                 ['tools/capability/capability.py', 'reduce', manifest, f'{kept}/run/records.jsonl', '--out', f'{kept}/card']),
             'public parts': read_by(['tools/guard/guard.py', 'run', '--probe', 'target/release/examples/guard_probe',
                                      '--until-worse'])}
    clean = {key: value for key, value in os.environ.items() if key != 'CATALLAX_FAULT'}
    found = {'none': {}}

    def without_a_fault(step):
        """What the step reports without a fault, run the first time it reports anything."""
        if step not in found['none']:
            found['none'][step] = sorted(steps[step](clean))
        return found['none'][step]

    def seen_by(step, name):
        seen = steps[step]({**clean, 'CATALLAX_FAULT': name})
        if not seen:
            return []
        always = without_a_fault(step)
        if step == 'quick tests':
            return [test for test in seen if test not in always]
        return [] if always else seen

    missed = []
    for name in faults[index - 1::count]:
        found[name] = {}
        for step in steps:
            started = time.monotonic()
            seen = seen_by(step, name)
            found[name][step] = seen
            print(f'{name}: {step}: {f"{len(seen)} failed" if seen else "nothing seen"} '
                  f'in {time.monotonic() - started:.0f} s', flush=True)
            args.out.write_text(json.dumps(found, indent=1) + '\n')
            if seen:
                break
        else:
            missed.append(name)
    for name in missed:
        print(f'::error::The merge test does not see the planted fault {name}')
    red = [step for step, seen in found['none'].items() if seen]
    for step in red:
        print(f'::error::Without a fault, {step} already fail: {"; ".join(found["none"][step])[:400]}')
    return int(bool(missed or red))


if __name__ == '__main__':
    sys.exit(main())
