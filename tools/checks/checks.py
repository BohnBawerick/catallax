#!/usr/bin/env python3
"""Conservative merge selection and exact-run evidence. Never prints replay inputs."""
import argparse
from collections import Counter
from fractions import Fraction
import fnmatch
import hashlib
import importlib.util
import io
import json
import os
import re
from pathlib import Path
import subprocess
import shutil
import sys
import tarfile
import tempfile
import time

sys.path.insert(0, str(Path(__file__).resolve().parent))
import grade

ROOT = Path(__file__).resolve().parents[2]
RULES = 'tools/checks/rules.json'
INVENTORY = 'tools/checks/earlier-answers.json'
DRIVER = '.claude/skills/verify-catallax/scripts/control-catallax.py'
RAW_POLICY = 'tools/checks/known-raw-invalid.json'
# Both OpenCASCADE STEP jobs run whenever the verifier is built. The slow one
# holds the long required checks so the main one keeps its old run time.
STEP_JOBS = ('step-regressions', 'step-regressions-slow')
# Jobs run whenever the verifier is built: they answer for what it does.
VERIFIER_JOBS = (*STEP_JOBS, 'guard')
BINARY_JOBS = frozenset({'build', *STEP_JOBS, 'replay', 'scoreboard'})
# Captain's 29 October 2026 option-A ruling. Data cannot grant itself authority.
RAW_STEP_RULING_DIGESTS = {
    '7755b0bd5ef52fd26b40197d73a8e9d767683b78644b24d496795dc0b4217e9e'}


def read(path):
    return json.loads(Path(path).read_text())


def write(path, value):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(value, sort_keys=True, indent=2) + '\n')


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def optional_sha(path):
    return sha(path) if Path(path).exists() else None


def git(*args):
    return subprocess.check_output(['git', '-C', str(ROOT), *args])


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def matches(path, patterns):
    return any(fnmatch.fnmatchcase(path, pattern) for pattern in patterns)


def cargo_graph(directory):
    # No target filter: metadata retains optional, build, dev and target-specific
    # dependencies. All features are requested; only workspace edges select jobs.
    metadata = json.loads(subprocess.check_output([
        'cargo', 'metadata', '--format-version', '1', '--no-deps', '--all-features'],
        cwd=directory))
    names = {package['name'] for package in metadata['packages']}
    all_edges, build_edges = {}, {}
    for package in metadata['packages']:
        deps = package['dependencies']
        all_edges[package['name']] = {dep['name'] for dep in deps if dep['name'] in names}
        build_edges[package['name']] = {dep['name'] for dep in deps
                                        if dep['name'] in names and dep['kind'] != 'dev'}
    return all_edges, build_edges


def closure(seeds, edges):
    result = set(seeds)
    pending = list(seeds)
    while pending:
        for target in edges.get(pending.pop(), ()):
            if target not in result:
                result.add(target)
                pending.append(target)
    return result


def replay_catalog(metadata):
    """Use only the committed public inventory, never infer ownership."""
    if (not metadata or any(type(row['index']) is not int for row in metadata)
            or [row['index'] for row in metadata] != list(range(len(metadata)))):
        raise ValueError('replay inventory must be nonempty, ordered and complete')
    families = {}
    for row in metadata:
        family = row.get('family')
        if not isinstance(family, str) or not family or not all(c.isalnum() or c == '-' for c in family):
            raise ValueError('invalid replay family')
        families.setdefault(family, []).append(row['index'])
    return [dict(family=family, partition=part, indices=families[family])
            for part, family in enumerate(sorted(families), 1)]


def replay_partition(plan, partition):
    rows = plan['selection']['replay_partitions']
    if type(partition) is not int or not 1 <= partition <= len(rows):
        raise ValueError('missing replay partition')
    row = rows[partition - 1]
    if row['partition'] != partition or not row['indices']:
        raise ValueError('empty or malformed replay partition')
    return row


def indexed_replay_cases(report):
    cases = report['cases']
    indices = report.get('replay_indices', list(range(len(cases))))
    if (not cases or len(indices) != len(cases) or len(set(indices)) != len(indices)
            or any(type(index) is not int or index < 0 for index in indices)):
        raise ValueError('empty or malformed replay case identities')
    return list(zip(indices, cases))


def selection_errors(selection, metadata=None):
    jobs = selection.get('jobs', {})
    errors = []
    if jobs.get('fmt') != 1 or any(type(n) is not int or n < 1 for n in jobs.values()):
        errors.append('missing mandatory fmt or invalid job partitions')
    if jobs.get('tests') and not jobs.get('test-build'):
        errors.append('tests require test-build')
    if any(name in jobs for name in ('replay', *VERIFIER_JOBS, 'scoreboard')) and not jobs.get('build'):
        errors.append('binary consumers require build')
    if set(jobs) & {'clippy', 'tests', 'test-build'} and not selection.get('packages'):
        errors.append('selected Cargo checks require nonempty packages')
    rows = selection.get('replay_partitions', [])
    indices = [index for row in rows for index in row.get('indices', [])]
    if 'replay' in jobs:
        if (len(rows) != jobs['replay'] or not indices
                or len(indices) != len(set(indices))
                or len(indices) != selection.get('selected_cases')
                or any(row.get('partition') != part or not row.get('indices')
                       for part, row in enumerate(rows, 1))):
            errors.append('replay requires nonempty, disjoint, complete partitions')
        if metadata is not None and rows != replay_catalog(metadata):
            errors.append('unknown replay owners require the full public catalog')
    elif rows or selection.get('selected_cases') != 0:
        errors.append('unselected replay has cases')
    return errors


def changed_check_jobs(before, after):
    """Compare effective job definitions and retain their runnable prerequisites."""
    old_jobs, new_jobs = before.get('jobs', {}), after.get('jobs', {})
    inherited = any(before.get(key) != after.get(key) for key in ('env', 'defaults', 'permissions'))
    changed = {name for name, job in new_jobs.items()
               if inherited or old_jobs.get(name) != job}
    runnable = set(new_jobs) - {'select', 'check', 'timings'}
    dependencies = {}
    for name, job in new_jobs.items():
        needs = job.get('needs', [])
        dependencies[name] = set([needs] if isinstance(needs, str) else needs) & runnable
    return closure(changed & runnable, dependencies)


def select(paths, rules, graph, build_graph, event='pull_request', ref='', changed_jobs=()):
    names = set(graph)
    reverse = {name: {consumer for consumer, deps in graph.items() if name in deps}
               for name in names}
    binary = closure({'catallax-cli'}, build_graph)
    packages, reasons = set(), []
    replay = scoreboard = build = False
    full_event = event in {'workflow_dispatch', 'schedule'} or ref.startswith('refs/heads/release/')
    substantive = [path for path in paths if not matches(path, rules['documentation_paths'])]
    ci_only = (not full_event and not (set(changed_jobs) & {'tests', 'replay'}) and bool(substantive)
               and all(matches(path, rules.get('ci_paths', [])) for path in substantive))
    if ci_only:
        selected = set(changed_jobs) & rules['jobs'].keys() - {'tests', 'replay'}
        selected.add('fmt')
        packages = names if selected & {'clippy', 'test-build'} else set()
        return {'packages': sorted(packages),
                'jobs': {name: rules['jobs'][name] for name in sorted(selected)},
                'selected_cases': 0, 'ci_only': True,
                'reasons': ['CI-only change: tooling checks and changed job definitions, without replay or test shards']}
    for path in paths:
        if full_event or matches(path, rules['full_paths']):
            packages |= names
            replay = scoreboard = build = True
            reasons.append(f'{path}: check policy or shared build input')
        elif path.startswith('crates/') and len(path.split('/')) > 2 and path.split('/')[1] in names:
            owner = path.split('/')[1]
            packages |= closure({owner}, reverse)
            build = build or owner in binary
            scoreboard = scoreboard or owner in binary
            replay = replay or (owner in binary and matches(path, rules['replay_paths']))
            reasons.append(f'{path}: crate and reverse consumers, unknown corpus owners')
        elif path.startswith('parts/'):
            packages |= closure({'catallax-app', 'catallax-cli', 'catallax-compare',
                                 'catallax-features', 'catallax-field', 'catallax-iges'}, reverse)
            scoreboard = build = True
            reasons.append(f'{path}: target-part fixtures and consumers')
        elif path.startswith('.claude/skills/verify-catallax/'):
            packages |= closure({'catallax-app', 'catallax-cli', 'catallax-measure'}, reverse)
            build = True
            replay = replay or matches(path, rules['replay_paths'])
            scoreboard = True
            reasons.append(f'{path}: verification driver or shared example')
        elif matches(path, rules['documentation_paths']):
            reasons.append(f'{path}: documentation only')
        else:
            packages |= names
            replay = scoreboard = build = True
            reasons.append(f'{path}: unknown mapping, full single-configuration checks')
    if full_event:
        packages = names
        replay = scoreboard = build = True
        reasons.append('nightly, release push or manual dispatch: every check')
    jobs = {'fmt': 1}
    if packages:
        jobs.update(clippy=1, tests=rules['jobs']['tests'])
        if 'test-build' in rules['jobs']:
            jobs['test-build'] = 1
    if build:
        jobs['build'] = 1
        for name in VERIFIER_JOBS:
            if name in rules['jobs']:
                jobs[name] = rules['jobs'][name]
    if replay:
        jobs['replay'] = rules['jobs']['replay']
    if scoreboard:
        jobs['scoreboard'] = 1
    # A newly declared job is mandatory until its own reviewed routing exists.
    for name, partitions in rules['jobs'].items():
        if name not in {'fmt', 'clippy', 'tests', 'test-build', 'build', *VERIFIER_JOBS,
                        'replay', 'scoreboard'}:
            jobs[name] = partitions
    return {'packages': sorted(packages), 'jobs': jobs,
            'selected_cases': len(read(ROOT / INVENTORY)) if replay else 0,
            'ci_only': False, 'reasons': reasons}


def union_selection(base, candidate):
    jobs = {name: max(base['jobs'].get(name, 0), candidate['jobs'].get(name, 0))
            for name in base['jobs'].keys() | candidate['jobs'].keys()}
    ci_only = base.get('ci_only', False) and candidate.get('ci_only', False)
    # Base rules can predate the split. Preserve their checks after unioning.
    if not ci_only:
        if 'tests' in jobs:
            jobs['test-build'] = 1
        if 'build' in jobs:
            for name in STEP_JOBS:
                jobs[name] = max(jobs.get(name, 0), 1)
    return {'packages': sorted(set(base['packages']) | set(candidate['packages'])),
            'jobs': jobs,
            'ci_only': ci_only,
            'selected_cases': max(base['selected_cases'], candidate['selected_cases']),
            'base_selected': base['selected_cases'], 'candidate_selected': candidate['selected_cases'],
            'reasons': sorted(set(base['reasons'] + candidate['reasons']))}


def metadata_errors(base, candidate):
    """Recorded answers may move; the questions, their order and owners may not.

    A moved answer is not trusted here: the replay job rebuilds the base's answer
    with the base verifier, requires the candidate to reproduce the new record,
    and grades one against the other.
    """
    failure = ['recorded-answer inventory changed outside its answer fields']
    if len(base) != len(candidate):
        return failure
    answers = ('accepted_answer_sha256', 'accepted_manifest_sha256', 'accepted_files')
    for before, after in zip(base, candidate):
        if ({k: v for k, v in before.items() if k not in answers}
                != {k: v for k, v in after.items() if k not in answers}):
            return failure
        if before == after:
            continue
        files = after.get('accepted_files')
        if (not isinstance(files, dict) or set(files) != set(before['accepted_files'])
                or not all(valid_digest(after.get(key)) for key in answers[:2])
                or any(value is not None and not valid_digest(value) for value in files.values())):
            return failure
    return []


def empty_proved(problem):
    """Whether the question alone proves its result empty, recomputed exactly.

    No file exists to measure an empty answer by. The result step must subtract
    a block operand from a step whose every piece lies in that block. A piece
    lies in it when it is a primitive sharing the block's exact rotation and
    contained in it, a union of such pieces, an intersection with one such
    piece, or a difference whose first argument is one. Closed containment
    suffices: what is left has no interior.
    """
    try:
        operands, steps = problem['operands'], {step['id']: step for step in problem['steps']}
        result = steps[problem['result']]
        name = result['args'][1]
        block = operands[name]
        if result['op'] != 'subtract' or block['shape'] != 'block':
            return False
        frame = pose(block)
        size = [Fraction(value) for value in block['size']]

        def inside(piece, depth=0):
            if depth > len(steps):
                return False
            if piece in operands:
                return contained(operands[piece], frame, size)
            step = steps[piece]
            first, second = step['args']
            if step['op'] == 'unite':
                return inside(first, depth + 1) and inside(second, depth + 1)
            if step['op'] == 'intersect':
                return inside(first, depth + 1) or inside(second, depth + 1)
            if step['op'] == 'subtract':
                return inside(first, depth + 1)
            return False
        return inside(result['args'][0])
    except (KeyError, TypeError, ValueError, ZeroDivisionError, IndexError):
        return False


def pose(operand):
    """The operand's exact rotation quaternion and translation."""
    placed = operand.get('pose') or {}
    rotation = tuple(Fraction(value) for value in placed.get('rotation', ['1', '0', '0', '0']))
    translation = [Fraction(value) for value in placed.get('translation', ['0', '0', '0'])]
    if len(rotation) != 4 or len(translation) != 3 or not any(rotation):
        raise ValueError('bad pose')
    return rotation, translation


def contained(operand, frame, size):
    """Whether a block, cylinder or sphere lies in the block at `frame` of `size`."""
    rotation, translation = pose(operand)
    if rotation != frame[0]:
        return False
    w, x, y, z = rotation
    norm = w * w + x * x + y * y + z * z
    matrix = ((w*w+x*x-y*y-z*z, 2*(x*y-w*z), 2*(x*z+w*y)),
              (2*(x*y+w*z), w*w-x*x+y*y-z*z, 2*(y*z-w*x)),
              (2*(x*z-w*y), 2*(y*z+w*x), w*w-x*x-y*y+z*z))
    offset = [a - b for a, b in zip(translation, frame[1])]
    # The block's own coordinates of the operand's origin: the transposed rotation.
    local = [sum(matrix[row][column] * offset[row] for row in range(3)) / norm
             for column in range(3)]
    if operand['shape'] == 'block':
        low, high = local, [a + Fraction(b) for a, b in zip(local, operand['size'])]
    elif operand['shape'] == 'sphere':
        radius = Fraction(operand['radius'])
        low, high = [a - radius for a in local], [a + radius for a in local]
    elif operand['shape'] == 'cylinder':
        radius, height = Fraction(operand['radius']), Fraction(operand['height'])
        low = [local[0] - radius, local[1] - radius, local[2]]
        high = [local[0] + radius, local[1] + radius, local[2] + height]
    else:
        return False
    return all(0 <= a and b <= c for a, b, c in zip(low, high, size))


def valid_digest(value):
    return isinstance(value, str) and len(value) == 64 and all(c in '0123456789abcdef' for c in value)


def graded(driver, release, python, cases):
    """Grade (part, before, after, request) cases, each side a manifest and its folder."""
    return grade.grade_answers([
        (part, *((release.rebuild_manifest(driver, manifest, request),
                  {name: Path(directory) / name for name in release.OUTPUTS})
                 for manifest, directory in sides), empty_proved(request.get('problem')))
        for part, *sides, request in cases], python)


def raw_step_errors(observations, policy):
    if policy.get('format') != 'catallax-known-raw-invalid/1':
        return ['unsupported known-raw-invalid policy']
    rulings = policy.get('rulings')
    ruling_digest = hashlib.sha256(json.dumps(
        rulings, sort_keys=True, separators=(',', ':'), ensure_ascii=False).encode()).hexdigest()
    if ruling_digest not in RAW_STEP_RULING_DIGESTS:
        return ['known-raw-invalid expansion requires an explicit trusted captain ruling']
    approved = {row['index']: row['step_sha256']
                for ruling in rulings for row in ruling['approved']}
    known = policy.get('known_raw_invalid')
    if (not isinstance(known, list) or any(type(index) is not int for index in known)
            or len(known) != len(set(known))):
        return ['invalid or duplicate known-raw-invalid indices']
    errors = [f'index {index}: no captain ruling for new raw-invalid entry'
              for index in set(known) - approved.keys()]
    for row in observations:
        index, fingerprint = row['index'], row['step_sha256']
        if fingerprint is None:
            if index in known:
                errors.append(f'index {index}: listed raw-invalid STEP is missing')
        elif row['valid']:
            if index in known:
                errors.append(f'index {index}: raw-valid upgrade must leave the known-raw-invalid list')
        elif index not in known:
            errors.append(f'index {index}: unlisted raw-invalid STEP')
        elif fingerprint != approved.get(index):
            errors.append(f'index {index}: STEP bytes changed while still raw-invalid')
    return errors


def earlier_attempt(recorded, latest):
    """Whether an attempt number is this run's own, this attempt or one before."""
    return (isinstance(recorded, str) and recorded.isdecimal() and str(latest).isdecimal()
            and 1 <= int(recorded) <= int(latest))


def decide(plan, reported, records, binary_sha256=None, actual_jobs=(), attempt=None):
    # A rerun of failed jobs keeps what passed before. A proof of an earlier
    # attempt of this run stands when everything else it names is the same.
    latest = attempt or plan['identity'].get('run_attempt')
    errors = selection_errors(plan['selection'])
    if errors:
        return errors
    required, declared = plan['selection']['jobs'], plan['declared']
    allowed_names = set(declared) | {'select', 'check'}
    # GitHub leaves the matrix expression unexpanded when replay is skipped.
    if ('replay' in declared and 'replay' not in required
            and reported.get('replay', {}).get('result') == 'skipped'):
        allowed_names.add('replay (${{ matrix.partition }})')
    for name, count in required.items():
        if count > 1:
            allowed_names.discard(name)
            allowed_names.update(f'{name} ({part})' for part in range(1, count + 1))
    for actual in actual_jobs:
        if actual.split(' / ', 1)[0] not in allowed_names:
            errors.append(f'{actual}: unexpected job')
    for name in reported.keys() - set(declared):
        errors.append(f'{name}: unexpected job')
    for name in set(declared) | set(required):
        result = reported.get(name, {}).get('result')
        if name not in required:
            if result not in (None, 'skipped'):
                errors.append(f'{name}: unexpected selected job ({result})')
            continue
        if result != 'success':
            errors.append(f'{name}: {result or "missing"}')
    seen = set()
    for record in records:
        name, part = record.get('job'), record.get('partition')
        key = (name, part)
        if name not in required:
            errors.append(f'{name}: unexpected evidence')
            continue
        if type(part) is not int or not 1 <= part <= required[name]:
            errors.append(f'{name}: unexpected partition {part}')
            continue
        if key in seen:
            errors.append(f'{name}: duplicate partition {part}')
        seen.add(key)
        expected = dict(plan['identity'])
        expected['result'] = 'success'
        if name in BINARY_JOBS:
            expected['binary_sha256'] = binary_sha256
        else:
            expected['binary_sha256'] = None
        if name == 'replay':
            selected = replay_partition(plan, part)
            expected.update(workers=4, fresh=True, cache_hits=0,
                            family=selected['family'], indices=selected['indices'],
                            selected_cases=len(selected['indices']),
                            graded_indices=[row['index'] for row in plan['changed_base_answers']
                                            if row['index'] in selected['indices']])
        for field, value in expected.items():
            if field == 'run_attempt' and earlier_attempt(record.get(field), latest):
                continue
            if type(record.get(field)) is not type(value) or record.get(field) != value:
                errors.append(f'{name}: stale {field}: evidence={record.get(field)!r}, candidate={value!r}')
        if name in BINARY_JOBS and not binary_sha256:
            errors.append(f'{name}: missing binary_sha256 from current build')
    for name, count in required.items():
        if name in {'release-evidence', 'release-dry-run'}:
            continue  # Reusable release workflows retain their own artifact gates.
        for part in range(1, count + 1):
            if (name, part) not in seen:
                errors.append(f'{name}: partition {part}/{count} missing')
    return errors


def prepare(args):
    base_rules = json.loads(git('show', f'{args.base}:{RULES}')) if git_has(args.base, RULES) else read(ROOT / RULES)
    base_metadata = json.loads(git('show', f'{args.base}:{INVENTORY}')) if git_has(args.base, INVENTORY) else read(ROOT / INVENTORY)
    candidate_rules, candidate_metadata = read(ROOT / RULES), read(ROOT / INVENTORY)
    base_policy = (json.loads(git('show', f'{args.base}:{RAW_POLICY}'))
                   if git_has(args.base, RAW_POLICY) else read(ROOT / RAW_POLICY))
    errors = metadata_errors(base_metadata, candidate_metadata)
    errors += raw_step_errors([], read(ROOT / RAW_POLICY))
    errors += raw_step_errors([], base_policy)
    if errors:
        raise ValueError('; '.join(errors))
    if base_rules['workers'] != 4 or candidate_rules['workers'] != 4:
        raise ValueError('fixed workers must be 4 under both rules')
    paths = [p.decode() for p in git('diff', '--name-only', '--no-renames', '-z', args.base, 'HEAD').split(b'\0') if p]
    with tempfile.TemporaryDirectory(prefix='catallax-base-metadata-') as temporary:
        with tarfile.open(fileobj=io.BytesIO(git('archive', args.base))) as archive:
            archive.extractall(temporary, filter='data')
        base_graph, base_build = cargo_graph(temporary)
    graph, build = cargo_graph(ROOT)
    import yaml
    workflow = '.github/workflows/check.yml'
    old_workflow = yaml.safe_load(git('show', f'{args.base}:{workflow}')) or {}
    new_workflow = yaml.safe_load((ROOT / workflow).read_text()) or {}
    changed_jobs = changed_check_jobs(old_workflow, new_workflow)
    before = select(paths, base_rules, base_graph, base_build, args.event, args.ref, changed_jobs)
    after = select(paths, candidate_rules, graph, build, args.event, args.ref, changed_jobs)
    selection = union_selection(before, after)
    # A removed crate contributes its old consumers, not an impossible -p flag.
    selection['packages'] = sorted(set(selection['packages']) & set(graph))
    catalog = replay_catalog(candidate_metadata)
    selection['replay_partitions'] = catalog if 'replay' in selection['jobs'] else []
    if 'replay' in selection['jobs']:
        # Historical policy had a single full replay. It still contributes every
        # case; only execution is partitioned, with no ownership assumed.
        selection['jobs']['replay'] = len(catalog)
        selection['selected_cases'] = len(candidate_metadata)
    errors = selection_errors(selection, candidate_metadata)
    if errors:
        raise ValueError('; '.join(errors))
    if args.release_evidence:
        selection['jobs']['release-evidence'] = 1
    if args.release_dry_run:
        selection['jobs']['release-dry-run'] = 1
    plan = {'format': 'catallax-check-plan/1', 'base': args.base, 'head': args.head,
            'changed_base_answers': [before for before, after in zip(base_metadata, candidate_metadata)
                                     if before != after],
            'accepted_trade_offs': grade.explained(ROOT / grade.TRADE_OFFS, args.base),
            'declared': sorted(set(base_rules['jobs']) | set(candidate_rules['jobs']) |
                               {'select', 'release-evidence', 'release-dry-run', 'timings'}),
            'identity': {'commit': git('rev-parse', 'HEAD').decode().strip(),
                         'head': args.head,
                         'run_id': str(args.run_id), 'run_attempt': str(args.run_attempt),
                         'base': args.base,
                         'plan_sha256': hashlib.sha256(
                             json.dumps(selection, sort_keys=True).encode()).hexdigest(),
                         'corpus_sha256': base_rules['corpus_sha256'],
                         'raw_policy_sha256': sha(ROOT / RAW_POLICY),
                         'trade_offs_sha256': sha(ROOT / grade.TRADE_OFFS),
                         'metadata_sha256': sha(ROOT / INVENTORY), 'driver_sha256': sha(ROOT / DRIVER)},
            'selection': selection}
    plan['decisions'] = {
        name: {'selected': name in selection['jobs'],
               'partitions': selection['jobs'].get(name, 0),
               'reasons': ['always: formatting and check policy'] if name == 'fmt'
               else selection['reasons'] if name in selection['jobs']
               else ['no affected owner or consumer under either rule set']}
        for name in plan['declared'] if name != 'select'}
    plan['decisions']['timings'] = {
        'selected': True, 'partitions': 1, 'required_by_gate': False,
        'reasons': ['observational timing artifact after the final gate']}
    write(args.out, plan)
    if args.github_output:
        with Path(args.github_output).open('a') as out:
            for name in candidate_rules['jobs']:
                out.write(f'{name}={str(name in selection["jobs"]).lower()}\n')
            out.write('packages=' + ' '.join('-p ' + name for name in selection['packages']) + '\n')
            out.write('changed_answers=' + str(bool(plan['changed_base_answers'])).lower() + '\n')
            out.write('base_commit=' + args.base + '\n')
            matrix = [{key: row[key] for key in ('family', 'partition')}
                      for row in selection['replay_partitions']]
            out.write('replay_matrix=' + json.dumps(matrix, separators=(',', ':')) + '\n')
    print(json.dumps(selection, sort_keys=True))


def git_has(commit, path):
    return subprocess.run(['git', '-C', str(ROOT), 'cat-file', '-e', f'{commit}:{path}'],
                          stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL).returncode == 0


def evidence(args):
    plan = read(args.plan)
    record = {**plan['identity'], 'job': args.job, 'partition': args.partition,
              'binary_sha256': sha(args.binary) if args.binary else None, 'result': args.result}
    if args.job == 'replay':
        summary = read(args.summary)
        record.update(summary)
    write(args.out, record)


def gate(args):
    plan = read(args.plan)
    errors = selection_errors(plan['selection'], read(ROOT / INVENTORY))
    if errors:
        raise ValueError('; '.join(errors))
    attempt = os.environ.get('GITHUB_RUN_ATTEMPT', '1')
    # The selection of an earlier attempt of this run stays the plan of a rerun.
    if not earlier_attempt(plan['identity'].get('run_attempt'), attempt):
        raise ValueError('select: stale run_attempt')
    current = {'commit': git('rev-parse', 'HEAD').decode().strip(),
               'run_id': os.environ.get('GITHUB_RUN_ID', 'local'),
               'raw_policy_sha256': sha(ROOT / RAW_POLICY),
               'trade_offs_sha256': sha(ROOT / grade.TRADE_OFFS),
               'metadata_sha256': sha(ROOT / INVENTORY), 'driver_sha256': sha(ROOT / DRIVER)}
    for field, value in current.items():
        if plan['identity'].get(field) != value:
            raise ValueError(f'select: stale {field}')
    # The selector is mandatory even if a candidate deletes its own dependency.
    reported = json.loads(os.environ['RESULTS'])
    if reported.get('select', {}).get('result') != 'success':
        raise ValueError('select: missing or failed')
    reported.pop('select', None)
    records = [read(path) for path in Path(args.evidence).glob('*.json')]
    builds = [record for record in records if record.get('job') == 'build']
    binary_hash = builds[0].get('binary_sha256') if len(builds) == 1 else None
    errors = decide(plan, reported, records, binary_hash, Path(args.jobs).read_text().splitlines(),
                    attempt)
    if errors:
        raise ValueError('\n'.join(errors))
    print('Every selected check and partition passed with exact-candidate evidence')


def build_verifier(source, target):
    subprocess.run(['cargo', 'build', '--release', '--locked', '-p', 'catallax-cli', '--bin', 'catallax-verify',
                    '--target-dir', str(target)], cwd=source, check=True)
    return Path(target) / 'release' / 'catallax-verify'


def target_directory():
    return Path(os.environ.get('CARGO_TARGET_DIR', ROOT / 'target')).resolve()


def base_verifier(commit, work):
    """The verifier built from the base commit's own source."""
    # The build names its commit from Git, so the source must be a repository.
    source = Path(work) / 'base-source'
    subprocess.run(['git', 'clone', '--quiet', '--no-checkout', str(ROOT), str(source)], check=True)
    subprocess.run(['git', '-C', str(source), 'checkout', '--quiet', '--detach', commit], check=True)
    return build_verifier(source, target_directory() / 'record-base')


def build_base(args):
    plan = read(args.plan)
    if not plan['changed_base_answers']:
        raise ValueError('no recorded answer moved, so no base verifier is needed')
    source = Path(args.source).resolve()
    head = subprocess.check_output(['git', '-C', str(source), 'rev-parse', 'HEAD']).decode().strip()
    if head != plan['base']:
        raise ValueError('base verifier checkout does not match the selected base')
    if subprocess.check_output(['git', '-C', str(source), 'status', '--porcelain']).strip():
        raise ValueError('base verifier checkout is not clean')
    destination = Path(args.out)
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(build_verifier(source, ROOT / 'target' / 'check-base'), destination)
    print(json.dumps({'base_commit': plan['base'], 'binary_sha256': sha(destination)}))


def run_fresh(driver, binary, requests, out, workers):
    run_args = argparse.Namespace(binary=binary, inputs=[str(requests)], source='auto',
                                 adapter=None, out=str(out), cache=None, cores=None,
                                 max_work=100_000_000, workers=workers, fresh=True, dry_run=False)
    try:
        driver.run(run_args)
    except Exception:
        raise ValueError('replay execution failed; private diagnostics retained on runner') from None
    return read(Path(out) / 'run.json')


def replay_requests(driver, binary, requests, out, workers):
    path = Path(out).with_suffix('.jsonl')
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(''.join(driver.canonical({'max_work': 100_000_000, **request, 'format': driver.CONTRACT}) + '\n'
                            for request in requests))
    return run_fresh(driver, binary, path, out, workers)


def base_answers(args, plan, driver, release, inputs, indices):
    """The base's own answers for every case whose record moved."""
    accepted = [row for row in plan['changed_base_answers'] if row['index'] in indices]
    if not accepted:
        return {}
    if not args.base_binary:
        raise ValueError('moved recorded answers require the base verifier')
    report = replay_requests(driver, args.base_binary, [inputs[row['index']] for row in accepted],
                             Path(args.out) / 'base', 1)
    if (len(report['cases']) != len(accepted)
            or report['execution']['worker_exits'] != {'0': 0}
            or report['config']['binary_sha256'] != sha(args.base_binary)):
        raise ValueError('incomplete base replay')
    answers = {}
    for row, case in zip(accepted, report['cases']):
        directory = Path(case['path'])
        request = read(directory / 'request.json')
        request.pop('out', None)
        manifest = case['response']['manifest']
        if (driver.digest(request) != row['request_sha256']
                or driver.digest(driver.comparable(manifest)) != row['accepted_manifest_sha256']
                or release.answer_digest(driver, directory) != row['accepted_answer_sha256']
                or optional_sha(directory / 'answer.step') != row['accepted_files']['answer.step']
                or case['cache_hit'] or case['response']['work']['used'] > 100_000_000):
            raise ValueError(f"index {row['index']}: base replay does not match the recorded answer")
        answers[row['index']] = (manifest, directory)
    return answers


def replay(args):
    started = time.monotonic()
    rules, metadata = read(ROOT / RULES), read(ROOT / INVENTORY)
    plan = read(args.plan)
    errors = selection_errors(plan['selection'], metadata)
    if errors:
        raise ValueError('; '.join(errors))
    selected = replay_partition(plan, args.partition)
    indices = selected['indices']
    if (plan['identity']['metadata_sha256'] != sha(ROOT / INVENTORY)
            or plan['identity'].get('trade_offs_sha256') != sha(ROOT / grade.TRADE_OFFS)
            or plan['identity']['commit'] != git('rev-parse', 'HEAD').decode().strip()):
        raise ValueError('stale replay plan')
    if sha(args.inputs) != rules['corpus_sha256']:
        raise ValueError('corpus_sha256 mismatch')
    if len(os.sched_getaffinity(0)) < 4:
        raise ValueError('fixed replay requires at least four available cores')
    driver = load_module('catallax_merge_driver', ROOT / DRIVER)
    release = load_module('catallax_merge_release', ROOT / 'tools/release/release.py')
    inputs = read(args.inputs)
    if len(inputs) != len(metadata):
        raise ValueError('replay inputs must match the complete public inventory')
    base = base_answers(args, plan, driver, release, inputs, indices)
    # Do not invoke the CLI: its ordinary JSON summary contains private ids.
    # The pinned file is an array; the public driver accepts request JSONL.
    report = replay_requests(driver, args.binary, [inputs[index] for index in indices], args.out, 4)
    execution = report['execution']
    if execution['workers'] != 4 or execution['fresh'] is not True:
        raise ValueError('replay requires four fresh workers')
    if execution['worker_exits'] != {str(i): 0 for i in range(4)}:
        raise ValueError('replay has missing or failed workers')
    if report['config']['binary_sha256'] != sha(args.binary):
        raise ValueError('binary_sha256 changed during replay')
    failures, outcomes, work, rows, moved = [], Counter(), 0, [], []
    work_cases = []
    cases = report['cases']
    if len(cases) != len(indices):
        raise ValueError('replay needs every selected case')
    # Preserve original corpus positions for the raw STEP audit.
    report['replay_indices'] = indices
    write(Path(args.out) / 'run.json', report)
    for index, case in zip(indices, cases):
        accepted = metadata[index]
        directory = Path(case['path'])
        request = read(directory / 'request.json')
        request.pop('out', None)
        fingerprint = driver.digest(request)
        response = case['response']
        manifest = response['manifest']
        cause = None
        if fingerprint != accepted['request_sha256']:
            cause = 'request identity'
        answer_sha256 = release.answer_digest(driver, directory)
        if cause is None and answer_sha256 != accepted['accepted_answer_sha256']:
            cause = 'recorded answer is out of date: run tools/checks/record.py'
        if index in base:
            moved.append((f'replay/{index}', base[index], (manifest, directory), inputs[index]))
        elif answer_sha256 == accepted['accepted_answer_sha256']:
            rows.append(grade.row(f'replay/{index}', 'same', ''))
        if response['work']['used'] > 100_000_000:
            cause = 'above 100M work'
        if case['cache_hit'] or manifest.get('status') == 'internal-error':
            cause = 'cache or internal error'
        if cause:
            failures.append({'index': index, 'request_sha256': fingerprint, 'cause': cause,
                             'answer_sha256': answer_sha256})
        refusal = manifest.get('refusal')
        outcomes[refusal['code'] if refusal else manifest['status']] += 1
        work += response['work']['used']
        work_cases.append({'index': index, 'used': response['work']['used']})
    rows += graded(driver, release, args.occt_python, moved)
    errors = grade.report(rows, plan['accepted_trade_offs'], f"Replay: {selected['family']}")
    summary = {'workers': execution['workers'], 'fresh': execution['fresh'],
               'commit': plan['identity']['commit'],
               'family': selected['family'], 'indices': indices,
               'cache_hits': sum(c['cache_hit'] for c in cases),
               'selected_cases': len(cases), 'elapsed_ms': (time.monotonic() - started) * 1000,
               'outcomes': dict(outcomes), 'work_total': work, 'work_cases': work_cases,
               'graded_indices': sorted(base),
               'grades': [row for row in rows if row['grade'] != 'same'],
               'equal_cases': len(cases) - len(failures), 'failures': failures}
    write(args.summary, summary)
    print(json.dumps(summary, sort_keys=True))
    if failures or errors:
        raise ValueError('\n'.join(
            errors + [f"index {row['index']}: {row['cause']}" for row in failures]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)
    p = commands.add_parser('select')
    p.add_argument('--base', required=True)
    p.add_argument('--head', default='')
    p.add_argument('--event', default='pull_request')
    p.add_argument('--ref', default='')
    p.add_argument('--run-id', default=os.environ.get('GITHUB_RUN_ID', 'local'))
    p.add_argument('--run-attempt', default=os.environ.get('GITHUB_RUN_ATTEMPT', '1'))
    p.add_argument('--release-evidence', action='store_true')
    p.add_argument('--release-dry-run', action='store_true')
    p.add_argument('--github-output')
    p.add_argument('--out', required=True)
    p.set_defaults(function=prepare)
    p = commands.add_parser('build-base')
    p.add_argument('--plan', required=True)
    p.add_argument('--source', required=True)
    p.add_argument('--out', required=True)
    p.set_defaults(function=build_base)
    p = commands.add_parser('evidence')
    p.add_argument('--plan', required=True)
    p.add_argument('--job', required=True)
    p.add_argument('--partition', type=int, default=1)
    p.add_argument('--result', default='success')
    p.add_argument('--binary')
    p.add_argument('--summary')
    p.add_argument('--out', required=True)
    p.set_defaults(function=evidence)
    p = commands.add_parser('gate')
    p.add_argument('--plan', required=True)
    p.add_argument('--evidence', required=True)
    p.add_argument('--jobs', required=True)
    p.set_defaults(function=gate)
    p = commands.add_parser('replay')
    p.add_argument('--plan', required=True)
    p.add_argument('--partition', type=int, required=True)
    p.add_argument('--base-binary')
    p.add_argument('--occt-python', help='a Python with cadquery-ocp, to measure the STEP files of moved answers')
    p.add_argument('--inputs', required=True)
    p.add_argument('--binary', required=True)
    p.add_argument('--out', required=True)
    p.add_argument('--summary', required=True)
    p.set_defaults(function=replay)
    args = parser.parse_args()
    try:
        args.function(args)
    except (ValueError, OSError, KeyError) as error:
        print(str(error), file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
