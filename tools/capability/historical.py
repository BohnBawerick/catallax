"""Ingest published receipts as historical scorecard series.

Three receipts are read without running anything: the P1 STEP census (the
Phase 6 baseline and the v0.7.0 rerun on the same 3,000 inputs), the 26 edit
chains of the v0.7.0 comparison, and the SSI corpus scores. Every series is
labelled historical. Nothing here is a fresh run of the capability suite.
"""
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P1_BASELINE = 'docs/research/step-census-phase-6/results.csv'
P1_RELEASE = 'docs/evidence/v0.7.0-p1.csv'
P1_RELEASE_SHA256 = 'b7e6650211b5d12a7c99aaff70a0dfec9a88c04eda36c7970d6ccf3f9796be38'
P1_BASELINE_SHA256 = 'd2b30ad0cf3ca3bd97fb32ced950a2fdea89bb946fd7a1267b0ec407b781a20a'
P1_BASELINE_REVISION = '7a86b7ccac26b0c7a116451ec05747c9a5dd89cd'
CHAINS = 'docs/evidence/v0.7.0-scoreboard.json'
SSI = 'docs/evidence/p2-ssi-corpus.json'
RELEASE_REVISION = 'b24bbee1d2ae246b490920e523fd82c1fedf8e4b'
D1_TARGET = 2030
HISTORICAL_FORMAT = 'catallax-capability-historical/1'


def source(path, expected=None):
    data = (ROOT / path).read_bytes()
    sha = hashlib.sha256(data).hexdigest()
    if expected and sha != expected:
        raise ValueError(f'{path}: SHA-256 {sha} is not the published {expected}')
    return {'path': path, 'sha256': sha}, data


def read_census(path, expected):
    meta, data = source(path, expected)
    rows = {}
    for row in csv.DictReader(data.decode().splitlines()):
        key = (row['model_id'], row['source_sha256'])
        if key in rows:
            raise ValueError(f'{path}: duplicate model {key[0]}')
        rows[key] = row
    return meta, rows


def full(row):
    return row['catallax_open_outcome'] == 'full'


def checked(row):
    return row['catallax_checked_solid'] == 'True'


def p1_census():
    """Paired transitions between the P1 baseline and the v0.7.0 rerun."""
    base_meta, base = read_census(P1_BASELINE, P1_BASELINE_SHA256)
    rel_meta, rel = read_census(P1_RELEASE, P1_RELEASE_SHA256)
    return paired(base_meta, base, rel_meta, rel)


def paired_census(before, after):
    """The same tables for any two census CSVs over the same inputs, such as a fresh P1 profile run."""
    def load(path):
        path = Path(path).resolve()
        return read_census(str(path.relative_to(ROOT)) if path.is_relative_to(ROOT) else str(path),
                           hashlib.sha256(path.read_bytes()).hexdigest())
    return paired(*load(before), *load(after))


def paired(base_meta, base, rel_meta, rel):
    if base.keys() != rel.keys() or len(rel) != 3000:
        raise ValueError('the two P1 receipts do not cover the same 3,000 model IDs and source hashes')
    transitions = {}
    for key, row in rel.items():
        before, after = full(base[key]), full(row)
        name = {(True, True): 'Full in both', (False, True): 'Became full',
                (True, False): 'Lost full', (False, False): 'Neither full'}[(before, after)]
        bucket = transitions.setdefault(name, Counter())
        bucket['files'] += 1
        bucket[export_class(row)] += 1
    order = ['Full in both', 'Became full', 'Lost full', 'Neither full']
    classes = ['checked', 'invalid_after_builder', 'export_refused', 'rss_guard', 'timeout', 'other']
    transitions = {name: transitions.get(name, Counter()) for name in order}
    transition_rows = [[name, transitions[name]['files']] + [transitions[name][c] for c in classes] for name in order]
    checked_moves = Counter((checked(base[k]), checked(r)) for k, r in rel.items())
    gained = sorted(k[0] for k, r in rel.items() if checked(r) and not checked(base[k]))
    lost = sorted(k[0] for k, r in rel.items() if checked(base[k]) and not checked(r))
    gained_origin = Counter((full(base[(m, h)]), base[(m, h)]['catallax_export_outcome'])
                            for (m, h) in rel if m in gained)
    lost_full = sorted(k[0] for k, r in rel.items() if full(base[k]) and not full(r))
    lost_full_outcomes = Counter(rel[(m, h)]['catallax_open_outcome'] for (m, h) in rel if m in lost_full)
    population = []
    cohort = [r for r in rel.values() if r['occt_outcome'] == 'healed_valid_solid']
    rest = [r for r in rel.values() if r['occt_outcome'] != 'healed_valid_solid']
    for name, rows in (('All 3,000', list(rel.values())), ('OCCT healed-valid', cohort), ('Remaining', rest)):
        full_rows = [r for r in rows if full(r)]
        invalid = sum(1 for r in full_rows if r['catallax_export_outcome'] == 'invalid_after_builder')
        passed = sum(1 for r in rows if checked(r))
        population.append([name, len(rows), len(full_rows), passed, invalid,
                           len(full_rows) - passed - invalid, len(rows) - len(full_rows)])
    invalid_total = sum(1 for r in rel.values() if r['catallax_export_outcome'] == 'invalid_after_builder')
    invalid_not_full = sum(1 for r in rel.values() if r['catallax_export_outcome'] == 'invalid_after_builder' and not full(r))
    passes = sum(1 for r in rel.values() if checked(r))
    admitted = sum(1 for r in rel.values() if full(r))
    baseline_passes = sum(1 for r in base.values() if checked(r))
    cohort_passes = sum(1 for r in cohort if checked(r))
    summary = {
        'reach': [passes, len(rel)], 'conditional_conversion': [passes, admitted],
        'd1_cohort': [cohort_passes, len(cohort)], 'd1_target': D1_TARGET, 'd1_gap': D1_TARGET - cohort_passes,
        'baseline_passes': baseline_passes, 'baseline_passes_kept': baseline_passes - len(lost),
        'gained_passes': len(gained), 'lost_passes': len(lost),
        'gained_passes_from': {f'{"full" if f else "not full"}, {o}': n for (f, o), n in sorted(gained_origin.items())},
        'lost_full': lost_full, 'lost_full_outcomes': dict(lost_full_outcomes),
        'invalid_after_builder': invalid_total, 'invalid_after_builder_not_full': invalid_not_full,
        'admitted': [admitted, sum(1 for r in base.values() if full(r))],
    }
    return {
        'id': 'p1-census', 'title': 'P1 STEP census, paired baseline and v0.7.0', 'view': 'exchange',
        'historical': True, 'revision': RELEASE_REVISION, 'baseline_revision': P1_BASELINE_REVISION,
        'sources': [base_meta, rel_meta],
        'summary': summary,
        'tables': [
            {'title': 'Admission transitions, P1 baseline to v0.7.0',
             'columns': ['Transition', 'Files', 'Checked', 'Invalid after builder', 'Export refused', 'RSS guard', 'Timeout', 'Other'],
             'rows': transition_rows},
            {'title': 'Fixed populations at v0.7.0',
             'columns': ['Population', 'Files', 'Full', 'Checked', 'Full then invalid after builder', 'Other full failures', 'Not full'],
             'rows': population},
            {'title': 'Checked exports, P1 baseline to v0.7.0',
             'columns': ['Baseline', 'v0.7.0', 'Files'],
             'rows': [['checked' if a else 'not checked', 'checked' if b else 'not checked', n]
                      for (a, b), n in sorted(checked_moves.items(), reverse=True)]},
            {'title': 'Labelled ratios',
             'columns': ['Measure', 'Value'],
             'rows': [['Reach: checked of all inputs', f'{passes} / {len(rel)}'],
                      ['Conditional conversion: checked of admitted', f'{passes} / {admitted}'],
                      ['D1 comparison: checked of the OCCT cohort', f'{cohort_passes} / {len(cohort)}'],
                      ['D1 gap to the 2,030 target', D1_TARGET - cohort_passes]]},
        ],
    }


def export_class(row):
    if checked(row):
        return 'checked'
    outcome = row['catallax_export_outcome']
    if outcome == 'invalid_after_builder':
        return 'invalid_after_builder'
    if outcome in ('export_refused', 'refused'):
        return 'export_refused'
    if outcome.startswith('out_of_memory') or outcome == 'rss_guard':
        return 'rss_guard'
    if outcome.startswith('timeout'):
        return 'timeout'
    return 'other'


def chain_group(part):
    if part.startswith('phase2/'):
        return 'Phase 2 targets'
    if part.startswith('census/'):
        return 'Census parts'
    return 'P0-P5'


def chain_verdict(engine):
    """Map one engine's chain summary onto the scorecard vocabulary."""
    summary = engine.get('summary', '')
    if summary == 'done':
        return 'pass'
    if 'refused' in summary:
        return 'refusal'
    if 'timeout' in summary or 'deadline' in summary:
        return 'timeout'
    if 'command-failed' in summary:
        return 'crash'
    if 'wrong' in summary or 'invalid' in summary or 'raised the volume' in summary:
        return 'wrong'
    return 'unjudged'


def edit_chains():
    meta, data = source(CHAINS)
    receipt = json.loads(data)
    if receipt.get('source_revision') != RELEASE_REVISION or len(receipt['rows']) != 26:
        raise ValueError(f'{CHAINS}: expected the 26 v0.7.0 chains')
    groups = ['P0-P5', 'Phase 2 targets', 'Census parts']
    engines = ['catallax', 'cadquery', 'smlibpy']
    tally = {(g, e): Counter() for g in groups for e in engines}
    rows = []
    for row in receipt['rows']:
        group = chain_group(row['part'])
        verdicts = {}
        for engine in engines:
            verdict = chain_verdict(row['engines'][engine])
            tally[(group, engine)][verdict] += 1
            verdicts[engine] = verdict
        rows.append({'part': row['part'], 'group': group, 'verdicts': verdicts,
                     'names': row['engines']['catallax'].get('names'),
                     'summary': row['engines']['catallax'].get('summary')})
    table = []
    for group in groups:
        total = sum(tally[(group, 'catallax')].values())
        table.append([group] + [f"{tally[(group, e)]['pass']} / {total}" for e in engines])
    passes = sum(tally[(g, 'catallax')]['pass'] for g in groups)
    names = Counter(row['names'] for row in rows)
    return {
        'id': 'edit-chains', 'title': 'Edit chains, v0.7.0 comparison', 'view': 'workflow',
        'historical': True, 'revision': RELEASE_REVISION, 'sources': [meta],
        'summary': {'catallax': [passes, len(rows)], 'names': dict(sorted(names.items(), key=lambda kv: str(kv[0]))),
                    'verdicts': dict(Counter(row['verdicts']['catallax'] for row in rows))},
        'rows': rows,
        'tables': [
            {'title': 'Chains passed per engine', 'columns': ['Chains', 'Catallax', 'OpenCASCADE', 'SMLib'], 'rows': table},
            {'title': 'Catallax chains that did not pass', 'columns': ['Chain', 'Verdict', 'Receipt summary'],
             'rows': [[row['part'], row['verdicts']['catallax'], row['summary']] for row in rows if row['verdicts']['catallax'] != 'pass']},
        ],
    }


def ssi_corpus():
    meta, data = source(SSI)
    receipt = json.loads(data)
    cases = receipt['cases']
    if len(cases) != 119:
        raise ValueError(f'{SSI}: expected 119 pairs')
    poses = list(receipt['counts'])
    per_pose = []
    for pose in poses:
        tally = Counter(case['poses'][pose]['outcome'] for case in cases)
        if dict(tally) != {k: v for k, v in receipt['counts'][pose].items() if v}:
            raise ValueError(f'{SSI}: {pose} counts do not match the cases')
        per_pose.append([pose] + [tally[k] for k in ('answered', 'refused', 'wrong', 'crashed', 'runner error')])
    families = Counter(family_verdict(case, poses) for case in cases)
    as_given = Counter(case['poses']['as-given']['outcome'] for case in cases)
    evaluable = len(cases) - as_given['runner error']
    return {
        'id': 'ssi-corpus', 'title': 'SSI corpus, four poses', 'view': 'kernel',
        'historical': True, 'revision': receipt['catallax'], 'sources': [meta],
        'summary': {'as_given_answered': [as_given['answered'], len(cases)],
                    'as_given_evaluable': [as_given['answered'], evaluable],
                    'blocked_by_input_handling': [as_given['runner error'], len(cases)],
                    'families': dict(families), 'approximated_input_pairs': receipt['approximated_input_pairs']},
        'tables': [
            {'title': 'Outcomes per pose', 'columns': ['Pose', 'Answered', 'Refused', 'Wrong', 'Crashed', 'Runner error'], 'rows': per_pose},
            {'title': 'Families, all four poses required', 'columns': ['Verdict', 'Families'],
             'rows': [[k, families.get(k, 0)] for k in ('pass', 'wrong', 'crash', 'limit', 'refusal', 'unjudged')]},
        ],
    }


def family_verdict(case, poses):
    outcomes = [case['poses'][pose] for pose in poses]
    kinds = {o['outcome'] for o in outcomes}
    if 'wrong' in kinds:
        return 'wrong'
    if 'crashed' in kinds:
        return 'crash'
    if 'runner error' in kinds:
        return 'unjudged'
    if 'refused' in kinds:
        if any(o['outcome'] == 'refused' and o.get('detail', '').startswith('work-limit') for o in outcomes):
            return 'limit'
        return 'refusal'
    return 'pass'


def ingest():
    return {'format': HISTORICAL_FORMAT, 'historical': True,
            'note': 'Ingested from published receipts. Not a fresh run of the capability suite.',
            'series': [p1_census(), edit_chains(), ssi_corpus()]}
