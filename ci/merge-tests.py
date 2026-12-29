#!/usr/bin/env python3
"""The merge test's Rust part: every quick test, and the tests of ci/merge-tests.json whatever they take.

    python3 ci/merge-tests.py run            # build and run them; says which item a failure breaks
    python3 ci/merge-tests.py check          # does each listed test exist, and docs/TESTING.md agree?
    python3 ci/merge-tests.py write          # write the table in docs/TESTING.md
    python3 ci/merge-tests.py quick          # the whole merge test as a filter for nextest
    python3 ci/merge-tests.py listed         # the listed tests as a filter for nextest
    python3 ci/merge-tests.py times JUNIT... # record which tests are slow, from a full run's reports

The list names what must never break and the tests that guard it. Tests picked by hand see the faults
their author thought of; the quick ones see many others, and cost seconds. A test is quick unless
ci/slow-tests.json has it. A test is named "package file::the_test", or "package module::the_test"
for one inside the crate.
"""
import argparse
import json
import pathlib
import re
import subprocess
import sys
import xml.etree.ElementTree as ET

ROOT = pathlib.Path(__file__).resolve().parent.parent
LIST = ROOT / 'ci/merge-tests.json'
SLOW = ROOT / 'ci/slow-tests.json'
DOCS = ROOT / 'docs/TESTING.md'
QUICK = 2.0
JUNIT = ROOT / 'target/nextest/ci/junit.xml'
TABLE = re.compile(r'(?<=<!-- merge-tests -->\n).*?(?=<!-- /merge-tests -->)', re.DOTALL)


def items():
    return json.loads(LIST.read_text())['items']


def slow_tests():
    return json.loads(SLOW.read_text())['seconds']


def own_program(package, name):
    """The test program of the file a test is in, while each file still has one of its own."""
    tests, module = ROOT / 'crates' / package / 'tests', name.split('::')[0]
    return module if '::' in name and (tests / f'{module}.rs').exists() and not (tests / 'suite.rs').exists() else None


def matching(names):
    """These tests as nextest's filter."""
    groups = {}
    for name in names:
        package, test = name.split(' ', 1)
        program = own_program(package, test)
        if program:
            groups.setdefault(f'binary_id(={package}::{program})', []).append(test.split('::', 1)[1])
        else:
            groups.setdefault(f'package(={package})', []).append(test)
    return ' | '.join(f'({where} & (' + ' | '.join(f'test(={test})' for test in sorted(tests)) + '))'
                      for where, tests in sorted(groups.items())) or 'none()'


def chosen(listed):
    return matching(test for item in listed for test in item['tests'])


def quick(listed, slow):
    """The whole merge test."""
    return f'({chosen(listed)}) | not ({matching(slow)})'


def table(listed):
    rows = ['| What must never break | How it is proved | Expected value from | Tests |', '| --- | --- | --- | --- |']
    for item in listed:
        tests = '<br>'.join(f'`{test.split(" ", 1)[1]}`' for test in item['tests'])
        rows.append(f"| {item['item']} | {item['proof']} | {item['truth']} | {tests} |")
    return '\n'.join(rows) + '\n'


def source_of(package, name):
    """The text a named test must be in: its file of the tests folder, or the crate's own source."""
    tests = ROOT / 'crates' / package / 'tests' / f"{name.split('::')[0]}.rs"
    if tests.exists():
        return tests.read_text()
    return '\n'.join(path.read_text() for path in sorted((ROOT / 'crates' / package / 'src').rglob('*.rs')))


def problems(listed):
    """What is wrong with the list, without building anything."""
    found, seen = [], set()
    for item in listed:
        for test in item['tests']:
            if not re.fullmatch(r'catallax-[a-z-]+ [a-z0-9_]+(::[a-z0-9_]+)+', test):
                found.append(f'{test}: write "package file::the_test"')
            elif not re.search(rf"\bfn {test.split('::')[-1]}\(", source_of(*test.split(' '))):
                found.append(f'{test}: is not there. Renamed or gone? Its item needs a guard')
            if test in seen:
                found.append(f'{test}: listed twice')
            seen.add(test)
    match = TABLE.search(DOCS.read_text())
    if not match or match[0] != table(listed):
        found.append('docs/TESTING.md: the table differs from the list. Run python3 ci/merge-tests.py write')
    return found


def cases(junit):
    """Each test that ran, by its name here, its seconds and whether it passed."""
    for case in ET.parse(junit).getroot().iter('testcase'):
        package, _, program = case.attrib['classname'].partition('::')
        name = case.attrib['name']
        inside = program and program != 'suite' and not program.startswith(('bin/', 'example/'))
        yield (f'{package} {program}::{name}' if inside else f'{package} {name}', float(case.attrib['time']),
               case.find('failure') is None and case.find('error') is None)


def verdict(listed, passed):
    """The items whose guard failed, in words."""
    broken = []
    for item in listed:
        bad = [f'  {test} failed' for test in item['tests'] if passed.get(test) is False]
        if bad:
            broken += [f"{item['item']}:", *bad]
    return broken


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('action', choices=['run', 'check', 'write', 'listed', 'quick', 'times'])
    parser.add_argument('reports', nargs='*', help='for times')
    args = parser.parse_args()
    listed = items()
    if args.action == 'write':
        DOCS.write_text(TABLE.sub(lambda _: table(listed), DOCS.read_text()))
    elif args.action == 'listed':
        print(chosen(listed))
    elif args.action == 'quick':
        print(quick(listed, slow_tests()))
    elif args.action == 'times':
        seconds = {name: round(took, 1) for report in args.reports for name, took, _ in cases(report) if took > QUICK}
        SLOW.write_text(json.dumps({'seconds': dict(sorted(seconds.items()))}, indent=1) + '\n')
        print(f'{len(seconds)} tests take more than {QUICK:g} seconds')
    elif args.action == 'check':
        found = problems(listed)
        print('\n'.join(found) or f"{sum(len(i['tests']) for i in listed)} tests guard {len(listed)} items",
              file=sys.stderr if found else sys.stdout)
        return int(bool(found))
    else:
        JUNIT.unlink(missing_ok=True)
        code = subprocess.run(['cargo', 'nextest', 'run', '--locked', '--workspace', '--release', '--profile', 'ci',
                               '--no-fail-fast', '--status-level', 'fail', '--final-status-level', 'fail',
                               '-E', quick(listed, slow_tests())], cwd=ROOT).returncode
        if not JUNIT.exists():
            return code or 1
        passed = {name: ok for name, _, ok in cases(JUNIT)}
        failed = sorted(name for name, ok in passed.items() if not ok)
        print('\n'.join(['', f'{len(failed)} of {len(passed)} tests failed', *failed]))
        broken = verdict(listed, passed)
        if broken:
            print('\n'.join(['', 'What must never break, broken:', *broken]))
        return int(bool(failed) or code != 0)
    return 0


if __name__ == '__main__':
    sys.exit(main())
