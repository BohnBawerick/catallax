"""Reduce capability job records to a scorecard.

The rules are written in docs/CAPABILITY-SCORECARD.md. This module holds the
manifest checks, the per-job verdict, the cell, line and view tables, and the
paired comparison of two scorecards. It reads JSON only and imports nothing
from the kernel.
"""
import hashlib
import json
from collections import Counter
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.append(str(HERE.parent / 'checks'))
import grade  # noqa: E402
REGISTER = HERE / 'contract' / 'register.json'

MANIFEST_FORMAT = 'catallax-capability-manifest/1'
RECORD_FORMAT = 'catallax-capability-record/1'
SCORECARD_FORMAT = 'catallax-capability-scorecard/1'
DIFF_FORMAT = 'catallax-capability-diff/1'

# One terminal verdict per job. The order is the precedence when variants
# disagree: a wrong answer outranks every other outcome.
VERDICTS = ('wrong', 'crash', 'timeout', 'limit', 'refusal', 'unjudged', 'not-run', 'pass')
UNJUDGED = ('unjudged', 'not-run')
BLOCKING = ('wrong', 'crash')
KERNEL_OUTCOMES = ('answered', 'refused', 'limit', 'timeout', 'crash', 'not-run')
# A check is refused when the kernel declined the stage it belongs to, for
# example a reread of the kernel's own export.
CHECK_VERDICTS = ('pass', 'fail', 'refused', 'indeterminate')
INTENTS = ('positive', 'negative')
BT = chr(96)


class ContractError(ValueError):
    """A manifest or record set that cannot be scored."""


def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(',', ':'), ensure_ascii=False)


def digest(value):
    return hashlib.sha256(canonical(value).encode()).hexdigest()


def read_json(path):
    return json.loads(Path(path).read_text())


def load_register(path=REGISTER):
    register = read_json(path)
    if register.get('format') != 'catallax-capability-register/1':
        raise ContractError(f'{path}: not a capability register')
    lines = register['lines']
    ids = [line['id'] for line in lines]
    if len(ids) != len(set(ids)):
        raise ContractError('register: duplicate line id')
    views = {view['id'] for view in register['views']}
    areas = {area['id'] for area in register['areas']}
    cells = set()
    for line in lines:
        if line['area'] not in areas or line['view'] not in views:
            raise ContractError(f"register: {line['id']} has an unknown area or view")
        if line['bar'] not in ('M', 'B', 'T'):
            raise ContractError(f"register: {line['id']} has bar status {line['bar']!r}")
        for cell in line['cells']:
            if not cell['id'].startswith(line['id'] + '/') or cell['id'] in cells:
                raise ContractError(f"register: bad or duplicate cell {cell['id']}")
            if cell['view'] not in views:
                raise ContractError(f"register: cell {cell['id']} has an unknown view")
            cells.add(cell['id'])
    return register


def job_digest(job):
    """The replay key: a job's hash covers everything except its own digest."""
    return digest({key: value for key, value in job.items() if key != 'sha256'})


def manifest_digest(manifest):
    return digest({key: value for key, value in manifest.items() if key != 'sha256'})


def validate_manifest(manifest, register):
    """Check a frozen manifest against the register. Returns the job table."""
    if manifest.get('format') != MANIFEST_FORMAT:
        raise ContractError('manifest: wrong format')
    if manifest.get('register_sha256') != digest(register):
        raise ContractError('manifest: register digest does not match the register')
    if manifest.get('sha256') != manifest_digest(manifest):
        raise ContractError('manifest: missing or stale digest; freeze it first')
    cells = {cell['id']: (line, cell) for line in register['lines'] for cell in line['cells']}
    jobs = {}
    for job in manifest['jobs']:
        name = job.get('id')
        if not name or name in jobs:
            raise ContractError(f'manifest: missing or duplicate job id {name!r}')
        for key in ('line', 'cell', 'view', 'intent', 'variants', 'checks', 'truth', 'budget', 'provenance'):
            if key not in job:
                raise ContractError(f'manifest: {name} has no {key}')
        if job['cell'] not in cells or cells[job['cell']][0]['id'] != job['line']:
            raise ContractError(f"manifest: {name} names cell {job['cell']} outside line {job['line']}")
        if job['view'] != cells[job['cell']][1]['view']:
            raise ContractError(f'manifest: {name} is scored in a view its cell does not declare')
        if job['intent'] not in INTENTS:
            raise ContractError(f"manifest: {name} has intent {job['intent']!r}")
        if job['intent'] == 'negative' and not job.get('expected_refusals'):
            raise ContractError(f'manifest: negative job {name} names no expected refusal')
        variants = [variant['name'] for variant in job['variants']]
        if not variants or len(variants) != len(set(variants)):
            raise ContractError(f'manifest: {name} has missing or duplicate variants')
        if job['intent'] == 'positive' and not job['checks']:
            raise ContractError(f'manifest: positive job {name} declares no checks')
        names = [check['name'] for check in job['checks']]
        if len(names) != len(set(names)):
            raise ContractError(f'manifest: {name} declares a check twice')
        stages = job.get('stages')
        for check in job['checks']:
            if 'units' not in check or 'stage' not in check:
                raise ContractError(f"manifest: {name}.{check['name']} needs units and stage")
            if stages and check['stage'] not in stages:
                raise ContractError(f"manifest: {name}.{check['name']} names an undeclared stage")
        if not job['provenance'].get('licence'):
            raise ContractError(f'manifest: {name} has no licence')
        if job.get('sha256') != job_digest(job):
            raise ContractError(f'manifest: {name} digest does not match its content')
        jobs[name] = job
    return jobs


def freeze(manifest):
    """Add every job digest and the manifest digest."""
    jobs = []
    for job in manifest['jobs']:
        job = {key: value for key, value in job.items() if key != 'sha256'}
        job['sha256'] = job_digest(job)
        jobs.append(job)
    frozen = {key: value for key, value in manifest.items() if key not in ('sha256', 'jobs')}
    frozen['jobs'] = jobs
    frozen['sha256'] = manifest_digest(frozen)
    return frozen


def read_records(path):
    rows = []
    with Path(path).open() as stream:
        for number, line in enumerate(stream, 1):
            if line.strip():
                try:
                    rows.append(json.loads(line))
                except json.JSONDecodeError as error:
                    raise ContractError(f'{path}:{number}: {error}') from None
    return rows


def variant_verdict(job, record):
    """One variant's verdict from its kernel outcome and its checks."""
    kernel = record['kernel']
    outcome = kernel['outcome']
    if outcome not in KERNEL_OUTCOMES:
        raise ContractError(f"{job['id']}: unknown kernel outcome {outcome!r}")
    if outcome in ('crash', 'timeout', 'limit', 'not-run'):
        return outcome
    if job['intent'] == 'negative':
        if outcome == 'answered':
            return 'wrong'
        return 'pass' if kernel.get('code') in job['expected_refusals'] else 'refusal'
    if outcome == 'refused':
        return 'refusal'
    declared = {check['name']: check for check in job['checks']}
    seen = {}
    for check in record.get('checks', []):
        name = check.get('name')
        if name not in declared:
            raise ContractError(f"{job['id']}: record has undeclared check {name!r}")
        if name in seen:
            raise ContractError(f"{job['id']}: check {name} recorded twice")
        if check.get('verdict') not in CHECK_VERDICTS:
            raise ContractError(f"{job['id']}.{name}: unknown check verdict {check.get('verdict')!r}")
        if check.get('units') != declared[name]['units']:
            raise ContractError(f"{job['id']}.{name}: units {check.get('units')!r}, manifest says {declared[name]['units']!r}")
        seen[name] = check
    if any(check['verdict'] == 'fail' for check in seen.values()):
        return 'wrong'
    if any(check['verdict'] == 'refused' for check in seen.values()):
        return 'refusal'
    # Missing evidence never passes: every declared check must have run.
    if set(seen) != set(declared) or any(check['verdict'] != 'pass' for check in seen.values()):
        return 'unjudged'
    return 'pass'


def stage_of_check(job):
    return {check['name']: check['stage'] for check in job['checks']}


def failing_stages(job, record):
    """Stages at which one variant stopped or failed a check."""
    kernel = record['kernel']
    stages = job.get('stages') or []
    if kernel['outcome'] != 'answered':
        return [kernel.get('stage') or (stages[0] if stages else 'kernel')]
    owner = stage_of_check(job)
    return [owner[check['name']] for check in record.get('checks', []) if check.get('verdict') != 'pass']


def first_failing_stage(job, records):
    order = {stage: index for index, stage in enumerate(job.get('stages') or [])}
    found = [stage for record in records for stage in failing_stages(job, record)]
    if not found:
        return None
    return min(found, key=lambda stage: (order.get(stage, len(order)), stage))


def stage_survival(job, records):
    """For each declared stage, whether every variant got through it."""
    stages = job['stages']
    order = {stage: index for index, stage in enumerate(stages)}
    first_bad = len(stages) if len(records) == len(job['variants']) else 0
    for record in records:
        for stage in failing_stages(job, record):
            first_bad = min(first_bad, order.get(stage, 0))
    return {stage: index < first_bad for index, stage in enumerate(stages)}


def job_result(job, records):
    by_variant = {record['variant']: record for record in records}
    verdicts = {}
    for variant in job['variants']:
        record = by_variant.get(variant['name'])
        verdicts[variant['name']] = 'not-run' if record is None else variant_verdict(job, record)
    verdict = min(verdicts.values(), key=VERDICTS.index)
    if verdict == 'pass' and 'not-run' in verdicts.values():
        verdict = 'unjudged'
    if verdict == 'not-run' and any(v != 'not-run' for v in verdicts.values()):
        # A partly run family is unjudged, not absent.
        verdict = 'unjudged'
    if all(v == 'not-run' for v in verdicts.values()):
        verdict = 'not-run'
    work = [record['kernel'].get('work') for record in records if record['kernel'].get('work') is not None]
    wall = [record['kernel'].get('wall_ms') for record in records if record['kernel'].get('wall_ms') is not None]
    methods = sorted({check.get('method', 'unstated') for record in records for check in record.get('checks', [])
                      if check.get('verdict') == 'pass'})
    certified = bool(records) and all(check.get('certified', False) for record in records
                                      for check in record.get('checks', []))
    result = {
        'job': job['id'], 'sha256': job['sha256'], 'line': job['line'],
        'cell': job['cell'], 'view': job['view'], 'intent': job['intent'], 'verdict': verdict,
        'variants': verdicts, 'certified': verdict == 'pass' and certified, 'methods': methods,
        'work': sum(work) if work else None, 'wall_ms': round(sum(wall), 3) if wall else None,
    }
    if verdict != 'pass':
        result['first_failing_stage'] = first_failing_stage(job, records)
        codes = sorted({record['kernel'].get('code') for record in records if record['kernel'].get('code')})
        if codes:
            result['codes'] = codes
    if job.get('stages'):
        result['stages'] = stage_survival(job, records)
    return result


def count(results):
    counter = Counter(result['verdict'] for result in results)
    row = {verdict: counter.get(verdict, 0) for verdict in VERDICTS}
    n = len(results)
    unjudged = row['unjudged'] + row['not-run']
    row.update(jobs=n, certified=sum(result['certified'] for result in results))
    if n:
        row['pass_fraction'] = row['pass'] / n
        row['bounds'] = [row['pass'] / n, (row['pass'] + unjudged) / n]
        row['evaluated'] = (n - unjudged) / n
    else:
        row['pass_fraction'] = row['bounds'] = row['evaluated'] = None
    return row


def reduce(manifest, records, register, label=None, partial=False):
    """Score one run. Returns (scorecard, errors)."""
    jobs = validate_manifest(manifest, register)
    errors = []
    grouped = {}
    for record in records:
        if record.get('format') != RECORD_FORMAT:
            raise ContractError('record: wrong format')
        if record.get('manifest_sha256') != manifest['sha256']:
            raise ContractError(f"record {record.get('job')}: stale manifest digest")
        job = jobs.get(record.get('job'))
        if job is None:
            raise ContractError(f"record: unknown job {record.get('job')!r}")
        if record.get('job_sha256') != job['sha256']:
            raise ContractError(f"record {job['id']}: job digest {record.get('job_sha256')!r} is not the manifest's")
        key = record.get('variant')
        if key not in {variant['name'] for variant in job['variants']}:
            raise ContractError(f"record {job['id']}: unknown variant {key!r}")
        bucket = grouped.setdefault(job['id'], {})
        if key in bucket:
            raise ContractError(f"record {job['id']}/{key}: duplicate")
        bucket[key] = record
    results = []
    for name, job in jobs.items():
        found = list(grouped.get(name, {}).values())
        if len(found) != len(job['variants']) and not partial:
            errors.append(f"{name}: {len(job['variants']) - len(found)} of {len(job['variants'])} variants have no record")
        results.append(job_result(job, found))
    by_cell = {}
    for result in results:
        by_cell.setdefault(result['cell'], []).append(result)
    lines = [line_summary(line, by_cell) for line in register['lines']]
    views = {}
    for view in register['views']:
        members = [result for result in results if result['view'] == view['id']]
        entry = {'title': view['title'], 'counts': count(members) if members else None}
        if view.get('stages') and members:
            entry['stages'] = stage_table(view['stages'], members)
        views[view['id']] = entry
    scorecard = {
        'format': SCORECARD_FORMAT,
        'label': label,
        'manifest': {'name': manifest.get('name'), 'version': manifest.get('version'), 'sha256': manifest['sha256']},
        'register_sha256': digest(register),
        'environment': sorted({canonical(record.get('actor', {})) for record in records}),
        'complete': not errors,
        'errors': errors,
        'blocking': sorted(result['job'] for result in results if result['verdict'] in BLOCKING),
        'totals': count(results),
        'views': views,
        'lines': lines,
        'unmeasured_lines': [line['id'] for line in lines if line['status'] == 'unmeasured'],
        'cells': {cell: count(members) for cell, members in sorted(by_cell.items())},
        'jobs': results,
    }
    scorecard['environment'] = [json.loads(item) for item in scorecard['environment']]
    return scorecard, errors


def line_summary(line, by_cell):
    declared = [cell['id'] for cell in line['cells']]
    measured = [cell for cell in declared if by_cell.get(cell)]
    missing = [cell for cell in declared if not by_cell.get(cell)]
    summary = {'id': line['id'], 'title': line['title'], 'area': line['area'], 'bar': line['bar'],
               'declared_cells': len(declared), 'measured_cells': len(measured), 'missing_cells': missing}
    if not measured:
        summary['status'] = 'unmeasured'
        return summary
    counts = {cell: count(by_cell[cell]) for cell in measured}
    summary['counts'] = count([result for cell in measured for result in by_cell[cell]])
    worst = min(measured, key=lambda cell: (counts[cell]['pass_fraction'], cell))
    summary['worst_cell'] = {'cell': worst, 'pass_fraction': counts[worst]['pass_fraction']}
    if missing:
        # A planned cell without cases is unmeasured, not 0 or 100: withhold the line number.
        summary['status'] = 'partial'
        summary['balanced'] = None
        return summary
    summary['status'] = 'measured'
    summary['balanced'] = sum(counts[cell]['pass_fraction'] for cell in measured) / len(measured)
    summary['balanced_bounds'] = [sum(counts[cell]['bounds'][0] for cell in measured) / len(measured),
                                  sum(counts[cell]['bounds'][1] for cell in measured) / len(measured)]
    summary['pooled'] = summary['counts']['pass_fraction']
    return summary


def stage_table(stages, results):
    """Cumulative survivors per stage and the pass rate among entrants."""
    staged = [result for result in results if result.get('stages')]
    rows = []
    entrants = len(staged)
    for stage in stages:
        if not any(stage in result['stages'] for result in staged):
            continue
        survivors = sum(1 for result in staged if result['stages'].get(stage))
        rows.append({'stage': stage, 'entrants': entrants, 'survivors': survivors,
                     'conditional': survivors / entrants if entrants else None})
        entrants = survivors
    return rows


def oracles(card):
    """The oracle versions named by the actors of a scorecard's records."""
    actors = [json.loads(a) if isinstance(a, str) else a for a in card.get('environment', [])]
    return {actor.get('oracle') for actor in actors} - {None}


def graded_row(row):
    """A paired job in the terms every answer check uses (docs/BUILDING.md)."""
    part = f"capability/{row['job']}"
    if row['after'] in BLOCKING and row['before'] not in BLOCKING:
        return grade.row(part, 'wrong', f"new {row['after']}")
    if row['before'] == 'pass' and row['after'] != 'pass':
        stage = row.get('first_failing_stage')
        return grade.row(part, 'worse', f"lost pass: now {row['after']}" + (f' at {stage}' if stage else ''))
    names = {'unchanged': 'same', 'gained': 'better', 'changed': 'changed'}
    cause = '' if row['kind'] == 'unchanged' else f"{row['before']} -> {row['after']}"
    return grade.row(part, names[row['kind']], cause)


def compare(before, after, accepted=()):
    """Pair two scorecards job by job. Both must have been graded by the same oracle.

    `accepted` holds the losses this change's trade-off entries accept: a lost
    pass among them does not block promotion.
    """
    if before.get('format') != SCORECARD_FORMAT or after.get('format') != SCORECARD_FORMAT:
        raise ContractError('compare: both inputs must be scorecards')
    if oracles(before) != oracles(after):
        raise ContractError(f'compare: graded by different oracles {sorted(oracles(before))} and '
                            f'{sorted(oracles(after))}; regrade both with one')
    old = {result['job']: result for result in before['jobs']}
    new = {result['job']: result for result in after['jobs']}
    rows, incomparable = [], []
    for name in sorted(old.keys() | new.keys()):
        a, b = old.get(name), new.get(name)
        if a is None or b is None or a['sha256'] != b['sha256']:
            incomparable.append(name)
            continue
        if a['verdict'] == b['verdict']:
            kind = 'unchanged'
        elif b['verdict'] == 'pass':
            kind = 'gained'
        elif a['verdict'] == 'pass':
            kind = 'lost'
        else:
            kind = 'changed'
        row = {'job': name, 'line': b['line'], 'cell': b['cell'], 'view': b['view'],
               'before': a['verdict'], 'after': b['verdict'], 'kind': kind}
        if b.get('first_failing_stage'):
            row['first_failing_stage'] = b['first_failing_stage']
        if a.get('work') is not None and b.get('work') is not None:
            row['work'] = [a['work'], b['work']]
        rows.append(row)
    kinds = Counter(row['kind'] for row in rows)
    new_blocking = [row['job'] for row in rows if row['after'] in BLOCKING and row['before'] not in BLOCKING]
    newly_unjudged = [row['job'] for row in rows if row['before'] == 'pass' and row['after'] in UNJUDGED]
    lost = [row['job'] for row in rows if row['kind'] == 'lost']
    errors = grade.judge([graded_row(row) for row in rows], accepted)
    return {
        'format': DIFF_FORMAT,
        'before': {'label': before.get('label'), 'manifest': before['manifest']},
        'after': {'label': after.get('label'), 'manifest': after['manifest']},
        'same_manifest': before['manifest']['sha256'] == after['manifest']['sha256'],
        'counts': {kind: kinds.get(kind, 0) for kind in ('gained', 'lost', 'changed', 'unchanged')},
        'incomparable': incomparable,
        'new_blocking': new_blocking,
        'lost': lost,
        'newly_unjudged': newly_unjudged,
        'work_rises_over_10_percent': [row['job'] for row in rows if row.get('work') and row['work'][0] > 0
                                       and 10 * row['work'][1] > 11 * row['work'][0]],
        # Promotion is blocked by a new wrong answer or crash, or by a lost or
        # newly unjudged pass that no trade-off entry explains.
        'blocks_promotion': bool(errors),
        'errors': errors,
        'rows': [row for row in rows if row['kind'] != 'unchanged'],
    }


def percent(value):
    return '-' if value is None else f'{100 * value:.1f}%'


def row_md(label, row):
    bounds = '-' if row['bounds'] is None else f"{percent(row['bounds'][0])} to {percent(row['bounds'][1])}"
    cells = [f"{row['pass']}/{row['jobs']}"] + [str(row[v]) for v in VERDICTS if v != 'pass']
    return f'| {label} | ' + ' | '.join(cells) + f" | {bounds} | {percent(row['evaluated'])} |"


def render(scorecard, historical=None):
    """Markdown tables for a scorecard. The three views stay separate and are never averaged."""
    head = '| Scope | Passed | ' + ' | '.join(v.capitalize() for v in VERDICTS if v != 'pass') + ' | Bounds | Evaluated |'
    rule = '| --- | ---: |' + ' ---: |' * (len(VERDICTS) - 1) + ' --- | ---: |'
    manifest = scorecard['manifest']
    out = [f"# Capability scorecard: {manifest['name']} v{manifest['version']}", '']
    if scorecard.get('label'):
        out += [f"Revision: {scorecard['label']}", '']
    out += [f"Manifest SHA-256 {BT}{manifest['sha256']}{BT}.",
            'Bounds run from P/N to (P+U)/N over this manifest, where U counts unjudged and not-run jobs. They are not confidence intervals.', '']
    if not scorecard['complete']:
        out += ['**Incomplete run:** some jobs have no record. Missing evidence never passes.', '']
    if scorecard['blocking']:
        out += ['**Blocking:** ' + ', '.join(scorecard['blocking']), '']
    for view_id, view in scorecard['views'].items():
        out += [f"## {view['title']}", '']
        if not view['counts']:
            out += ['No jobs in this view yet.', '']
            continue
        out += [head, rule, row_md('All jobs', view['counts'])]
        for line in scorecard['lines']:
            if line.get('counts') and any(r['view'] == view_id and r['line'] == line['id'] for r in scorecard['jobs']):
                if line['status'] == 'measured':
                    label = f"{line['id']} (balanced {percent(line['balanced'])}, worst {line['worst_cell']['cell']})"
                else:
                    label = f"{line['id']} (withheld: {len(line['missing_cells'])} of {line['declared_cells']} cells unmeasured)"
                out.append(row_md(label, line['counts']))
        out.append('')
        if view.get('stages'):
            out += ['| Stage | Entrants | Survivors | Conditional |', '| --- | ---: | ---: | ---: |']
            out += [f"| {s['stage']} | {s['entrants']} | {s['survivors']} | {percent(s['conditional'])} |" for s in view['stages']]
            out.append('')
    out += ['## Unmeasured lines', '', ', '.join(scorecard['unmeasured_lines']) or 'None.', '']
    if historical:
        out += render_historical(historical)
    return '\n'.join(out) + '\n'


def render_historical(historical):
    out = ['## Historical receipts', '',
           'These tables are ingested from published receipts. They are historical, not a fresh run of this suite.', '']
    for series in historical['series']:
        paths = ', '.join(f"{BT}{source['path']}{BT}" for source in series['sources'])
        out += [f"### {series['title']}", '', f"Source: {paths}. Revision {BT}{series['revision']}{BT}.", '']
        for table in series['tables']:
            out += [f"**{table['title']}**", '', '| ' + ' | '.join(table['columns']) + ' |',
                    '|' + ' --- |' * len(table['columns'])]
            out += ['| ' + ' | '.join(str(cell) for cell in row) + ' |' for row in table['rows']]
            out.append('')
    return out


def render_diff(diff):
    before, after = diff['before'], diff['after']
    out = ['# Paired comparison', '',
           f"Before: {before['label']} ({before['manifest']['sha256'][:12]}). After: {after['label']} ({after['manifest']['sha256'][:12]}).", '']
    if not diff['same_manifest']:
        out += ['The manifests differ. Only jobs with the same digest are paired.', '']
    c = diff['counts']
    out += [f"Gained {c['gained']}, lost {c['lost']}, changed {c['changed']}, unchanged {c['unchanged']}, incomparable {len(diff['incomparable'])}.", '']
    if diff['blocks_promotion']:
        out += ['**Blocks promotion:**', ''] + [f'- {error}' for error in diff['errors']] + ['']
    if diff['rows']:
        out += ['| Job | Line | Before | After | First failing stage |', '| --- | --- | --- | --- | --- |']
        out += [f"| {r['job']} | {r['line']} | {r['before']} | {r['after']} | {r.get('first_failing_stage') or ''} |" for r in diff['rows']]
    return '\n'.join(out) + '\n'
