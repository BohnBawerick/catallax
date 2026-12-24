#!/usr/bin/env python3
"""Update the recorded answers and grade every one that moved.

    python3 -B tools/checks/record.py
    python3 -B tools/checks/record.py --inputs baseline477-inputs.json

Run it in a change that moves answers (docs/BUILDING.md, "Replacing older
methods"). It builds this checkout's verifier, rewrites
tools/release/rebuild-answers.json and, given the private corpus,
tools/checks/earlier-answers.json, then prints the graded table. A case that
moved in the private corpus is graded against the base commit's verifier,
which it builds under target/.
"""
import argparse
import io
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'release'))
import checks
import grade
import release

ROOT = checks.ROOT


def target_directory():
    return Path(os.environ.get('CARGO_TARGET_DIR', ROOT / 'target')).resolve()


def build(source, target):
    subprocess.run(['cargo', 'build', '--release', '--locked', '-p', 'catallax-cli', '--bin', 'catallax-verify',
                    '--target-dir', str(target)], cwd=source, check=True)
    return target / 'release' / 'catallax-verify'


def base_binary(base, work):
    """The verifier built from the base commit's own source."""
    source = work / 'base-source'
    source.mkdir(parents=True)
    with tarfile.open(fileobj=io.BytesIO(checks.git('archive', base))) as archive:
        archive.extractall(source, filter='data')
    return build(source, target_directory() / 'record-base')


def record_rebuild(driver, binary, work, base):
    rows = release.read_rebuild_corpus()
    report = checks.run_fresh(driver, binary, release.REBUILD_CORPUS, work / 'rebuild', 4)
    cases = [release.rebuild_case_row(driver, case, index, release.rebuild_expected_request(driver, row))
             for index, (row, case) in enumerate(zip(rows, report['cases']))]
    document = {'format': release.REBUILD_ANSWERS_FORMAT,
                'corpus_sha256': release.sha256(release.REBUILD_CORPUS), 'cases': cases}
    release.REBUILD_ANSWERS.write_text(json.dumps(document, indent=1, sort_keys=True) + '\n')
    graded = release.rebuild_grades(grade.at(base, release.REBUILD_ANSWERS.relative_to(ROOT).as_posix()), cases)
    changed = {int(row['part'].split('/')[1]) for row in graded}
    return graded, report, changed, len(cases)


def record_replay(args, driver, binary, work, base):
    """Record the private corpus; grade moved cases against the base verifier."""
    inventory = ROOT / checks.INVENTORY
    metadata = checks.read(inventory)
    recorded = json.loads(grade.at(base, checks.INVENTORY))
    inputs = checks.read(args.inputs)
    if len(inputs) != len(metadata):
        raise ValueError('the corpus does not match the recorded inventory')

    def requests(indices, name):
        path = work / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(''.join(driver.canonical({'max_work': 100_000_000, **inputs[index],
                                                  'format': driver.CONTRACT}) + '\n' for index in indices))
        return path

    every = list(range(len(metadata)))
    report = checks.run_fresh(driver, binary, requests(every, 'replay.jsonl'), work / 'replay', 4)
    moved = []
    for index, case in zip(every, report['cases']):
        directory = Path(case['path'])
        request = checks.read(directory / 'request.json')
        request.pop('out', None)
        row = metadata[index]
        if driver.digest(request) != row['request_sha256']:
            raise ValueError(f'index {index}: the corpus is not the recorded one')
        manifest = case['response']['manifest']
        row['accepted_answer_sha256'] = release.answer_digest(driver, directory)
        row['accepted_manifest_sha256'] = driver.digest(driver.comparable(manifest))
        row['accepted_files'] = release.output_digests(directory)
        if row['accepted_answer_sha256'] != recorded[index]['accepted_answer_sha256']:
            moved.append(index)
    if metadata != checks.read(inventory):
        inventory.write_text(json.dumps(metadata, indent=2) + '\n')
    graded = []
    if moved:
        older = Path(args.base_binary).resolve() if args.base_binary else base_binary(base, work)
        before = checks.run_fresh(driver, older, requests(moved, 'base.jsonl'), work / 'base', 1)
        for index, old, new in zip(moved, before['cases'], (report['cases'][i] for i in moved)):
            graded.append(checks.graded(
                driver, release, index, (old['response']['manifest'], Path(old['path'])),
                (new['response']['manifest'], Path(new['path'])), inputs[index].get('problem')))
    return graded, report, set(moved), len(metadata)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--inputs', help='the private 477-case corpus; without it only the rebuild corpus moves')
    parser.add_argument('--base', help='commit to grade against; default: where this branch left origin/main')
    parser.add_argument('--binary', help='this checkout\'s catallax-verify, built here when absent')
    parser.add_argument('--base-binary', help='the base commit\'s catallax-verify, built when needed')
    parser.add_argument('--occt-python', help='a Python with cadquery-ocp, to measure changed STEP files')
    args = parser.parse_args()
    base = args.base or checks.git('merge-base', 'HEAD', 'origin/main').decode().strip()
    binary = Path(args.binary).resolve() if args.binary else build(ROOT, target_directory())
    driver = checks.load_module('catallax_record_driver', ROOT / checks.DRIVER)
    target_directory().mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix='record-', dir=target_directory()))
    errors, rows = [], []
    try:
        corpora = [('rebuild', record_rebuild(driver, binary, work, base))]
        if args.inputs:
            corpora.append(('replay', record_replay(args, driver, binary, work, base)))
        for name, (graded, report, changed, count) in corpora:
            rows += graded
            print(f'{name}: {count} cases, {len(graded)} moved')
            if args.occt_python and changed:
                report['changed_indices'] = sorted(changed)
                checks.write(work / f'{name}-audit.json', report)
                audit = subprocess.run([args.occt_python, '-B', str(ROOT / 'tools/checks/raw_step.py'),
                                        '--changed', str(work / f'{name}-audit.json')], cwd=ROOT)
                if audit.returncode:
                    errors.append(f'{name}: a changed STEP file holds a wrong shape or volume')
        errors += grade.report(rows, grade.explained(base_ref=base), 'Recorded answers that moved')
    finally:
        shutil.rmtree(work)
    if not args.inputs:
        print('The 477-case record was not touched; pass --inputs to update it.')
    if errors:
        print('\n'.join(errors), file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
