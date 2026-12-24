#!/usr/bin/env python3
"""Update the recorded answers and grade every one that moved.

    python3 -B tools/checks/record.py
    python3 -B tools/checks/record.py --inputs baseline477-inputs.json

Run it in a change that moves answers (docs/BUILDING.md, "Replacing older
methods"). It builds this checkout's verifier, rewrites
tools/release/rebuild-answers.json and, given the private corpus,
tools/checks/earlier-answers.json, then prints the graded table. A case that
moved is graded against the answer of the base commit's verifier, which it
builds under target/.
"""
import argparse
import json
from pathlib import Path
import shutil
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'release'))
import checks
import grade
import release

ROOT = checks.ROOT


def record_rebuild(args, driver, binary, work, base):
    rows = release.read_rebuild_corpus()
    report = checks.run_fresh(driver, binary, release.REBUILD_CORPUS, work / 'rebuild', 4)
    cases = [release.rebuild_case_row(driver, case, index, release.rebuild_expected_request(driver, row))
             for index, (row, case) in enumerate(zip(rows, report['cases']))]
    release.write_json(release.REBUILD_ANSWERS, {
        'format': release.REBUILD_ANSWERS_FORMAT,
        'corpus_sha256': release.sha256(release.REBUILD_CORPUS), 'cases': cases})
    return release.grade_rebuild(driver, list(zip(cases, (case['path'] for case in report['cases']))),
                                 base, args.occt_python, args.base_binary), len(cases)


def record_replay(args, driver, binary, work, base):
    """Record the private corpus; grade moved cases against the base verifier."""
    inventory = ROOT / checks.INVENTORY
    metadata = checks.read(inventory)
    recorded = json.loads(grade.at(base, checks.INVENTORY))
    inputs = checks.read(args.inputs)
    if len(inputs) != len(metadata):
        raise ValueError('the corpus does not match the recorded inventory')
    report = checks.replay_requests(driver, binary, inputs, work / 'replay', 4)
    moved = []
    for index, case in enumerate(report['cases']):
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
    if not moved:
        return [], len(metadata)
    before = checks.replay_requests(driver, args.base_binary or checks.base_verifier(base, work),
                                    [inputs[index] for index in moved], work / 'base', 1)
    return checks.graded(driver, release, args.occt_python, [
        (f'replay/{index}', *((case['response']['manifest'], case['path'])
                              for case in (old, report['cases'][index])), inputs[index])
        for index, old in zip(moved, before['cases'])]), len(metadata)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--inputs', help='the private 477-case corpus; without it only the rebuild corpus moves')
    parser.add_argument('--base', help='commit to grade against; default: where this branch left origin/main')
    parser.add_argument('--binary', help='this checkout\'s catallax-verify, built here when absent')
    parser.add_argument('--base-binary', help='the base commit\'s catallax-verify, built when needed')
    parser.add_argument('--occt-python', help='a Python with cadquery-ocp; needed when a STEP file changed')
    args = parser.parse_args()
    base = args.base or checks.git('merge-base', 'HEAD', 'origin/main').decode().strip()
    target = checks.target_directory()
    binary = Path(args.binary).resolve() if args.binary else checks.build_verifier(ROOT, target)
    driver = checks.load_module('catallax_record_driver', ROOT / checks.DRIVER)
    target.mkdir(parents=True, exist_ok=True)
    work, rows = Path(tempfile.mkdtemp(prefix='record-', dir=target)), []
    try:
        for name, record in (('rebuild', record_rebuild), ('replay', record_replay)):
            if name == 'replay' and not args.inputs:
                print('The 477-case record was not touched; pass --inputs to update it.')
                continue
            graded, count = record(args, driver, binary, work, base)
            rows += graded
            print(f"{name}: {count} cases, {len({row['part'] for row in graded})} moved")
        errors = grade.report(rows, grade.explained(base_ref=base), 'Recorded answers that moved')
    finally:
        shutil.rmtree(work)
    if errors:
        print('\n'.join(errors), file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    try:
        sys.exit(main())
    except ValueError as error:
        sys.exit(str(error))
