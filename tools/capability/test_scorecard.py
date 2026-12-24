"""Reducer acceptance tests: the reducer must catch what the scorecard rules forbid."""
import copy
import re
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import scorecard  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]


def register():
    return {
        'format': 'catallax-capability-register/1', 'version': 'test',
        'areas': [{'id': 'solids', 'title': 'Solids'}],
        'views': [{'id': 'kernel', 'title': 'Kernel operations'},
                  {'id': 'workflow', 'title': 'Workflows', 'stages': ['build', 'edit', 'export']}],
        'lines': [
            {'id': 'S1', 'title': 'Primitives', 'area': 'solids', 'kernels': 'B', 'role': 'core', 'bar': 'M', 'view': 'kernel',
             'cells': [{'id': 'S1/box', 'view': 'kernel'}, {'id': 'S1/spline', 'view': 'kernel'}]},
            {'id': 'S2', 'title': 'Booleans', 'area': 'solids', 'kernels': 'B', 'role': 'core', 'bar': 'M', 'view': 'kernel',
             'cells': [{'id': 'S2/unite', 'view': 'kernel'}, {'id': 'S2/never', 'view': 'kernel'}]},
            {'id': 'S3', 'title': 'Chains', 'area': 'solids', 'kernels': 'B', 'role': 'core', 'bar': 'B', 'view': 'workflow',
             'cells': [{'id': 'S3/chain', 'view': 'workflow'}]},
            {'id': 'S4', 'title': 'Unmeasured', 'area': 'solids', 'kernels': 'B', 'role': 'core', 'bar': 'B', 'view': 'kernel', 'cells': []},
        ]}


def job(name, cell, intent='positive', variants=('base',), **extra):
    line = cell.split('/')[0]
    value = {
        'id': name, 'line': line, 'cell': cell, 'view': 'workflow' if line == 'S3' else 'kernel', 'intent': intent,
        'variants': [{'name': v, 'request': {}} for v in variants],
        'checks': [] if intent == 'negative' else [{'name': 'volume', 'units': 'mm3', 'stage': 'build'}],
        'truth': {'kind': 'closed-form'}, 'budget': {'max_work': 1000}, 'provenance': {'licence': 'MIT OR Apache-2.0'},
    }
    if intent == 'negative':
        value['expected_refusals'] = ['shapes.invalid-size']
    value.update(extra)
    return value


def manifest(reg, jobs):
    return scorecard.freeze({'format': scorecard.MANIFEST_FORMAT, 'name': 'test', 'version': '1',
                             'register_sha256': scorecard.digest(reg), 'jobs': jobs})


def record(m, name, variant='base', outcome='answered', checks=None, code=None, **kernel):
    j = next(j for j in m['jobs'] if j['id'] == name)
    if checks is None:
        checks = [{'name': c['name'], 'verdict': 'pass', 'units': c['units'], 'certified': True, 'method': 'closed-form'}
                  for c in j['checks']]
    return {'format': scorecard.RECORD_FORMAT, 'manifest_sha256': m['sha256'], 'job': name,
            'job_sha256': j['sha256'], 'variant': variant,
            'kernel': {'outcome': outcome, 'code': code, 'work': 10, **kernel}, 'checks': checks}


class Reducer(unittest.TestCase):
    def setUp(self):
        self.reg = register()
        self.m = manifest(self.reg, [job('a', 'S1/box', variants=('base', 'turned')), job('b', 'S1/spline'),
                                     job('n', 'S2/unite', intent='negative')])

    def reduce(self, records, **kwargs):
        return scorecard.reduce(self.m, records, self.reg, **kwargs)

    def all_pass(self):
        return [record(self.m, 'a'), record(self.m, 'a', 'turned'), record(self.m, 'b'),
                record(self.m, 'n', outcome='refused', code='shapes.invalid-size')]

    def test_complete_run(self):
        card, errors = self.reduce(self.all_pass())
        self.assertEqual(errors, [])
        self.assertEqual(card['totals']['pass'], 3)
        self.assertEqual(card['blocking'], [])

    def test_missing_row_is_not_run_and_fails_the_run(self):
        card, errors = self.reduce(self.all_pass()[1:])
        self.assertEqual(len(errors), 1)
        self.assertFalse(card['complete'])
        a = next(r for r in card['jobs'] if r['job'] == 'a')
        self.assertEqual(a['verdict'], 'unjudged')
        card, _ = self.reduce(self.all_pass()[2:])
        self.assertEqual(next(r for r in card['jobs'] if r['job'] == 'a')['verdict'], 'not-run')

    def test_duplicate_row(self):
        with self.assertRaisesRegex(scorecard.ContractError, 'duplicate'):
            self.reduce(self.all_pass() + [record(self.m, 'b')])

    def test_unknown_or_stale_hash(self):
        rows = self.all_pass()
        rows[2]['job_sha256'] = '0' * 64
        with self.assertRaisesRegex(scorecard.ContractError, 'job digest'):
            self.reduce(rows)
        rows = self.all_pass()
        rows[0]['manifest_sha256'] = '1' * 64
        with self.assertRaisesRegex(scorecard.ContractError, 'stale manifest'):
            self.reduce(rows)
        rows = self.all_pass()
        rows.append(record(self.m, 'b'))
        rows[-1]['job'] = 'ghost'
        with self.assertRaisesRegex(scorecard.ContractError, 'unknown job'):
            self.reduce(rows)

    def test_changed_units(self):
        rows = self.all_pass()
        rows[2]['checks'][0]['units'] = 'in3'
        with self.assertRaisesRegex(scorecard.ContractError, 'units'):
            self.reduce(rows)

    def test_wrong_but_valid_answer(self):
        rows = self.all_pass()
        rows[1]['checks'][0]['verdict'] = 'fail'
        card, _ = self.reduce(rows)
        self.assertEqual(card['blocking'], ['a'])
        a = next(r for r in card['jobs'] if r['job'] == 'a')
        self.assertEqual(a['verdict'], 'wrong')
        self.assertEqual(a['variants'], {'base': 'pass', 'turned': 'wrong'})

    def test_refused_stage_is_a_refusal(self):
        rows = self.all_pass()
        rows[2]['checks'][0]['verdict'] = 'refused'
        card, _ = self.reduce(rows)
        self.assertEqual(next(r for r in card['jobs'] if r['job'] == 'b')['verdict'], 'refusal')
        self.assertEqual(card['blocking'], [])

    def test_missing_check_never_passes(self):
        rows = self.all_pass()
        rows[2]['checks'] = []
        card, _ = self.reduce(rows)
        self.assertEqual(next(r for r in card['jobs'] if r['job'] == 'b')['verdict'], 'unjudged')

    def test_refusal_limit_timeout_crash(self):
        for outcome, verdict in (('refused', 'refusal'), ('limit', 'limit'), ('timeout', 'timeout'), ('crash', 'crash')):
            rows = self.all_pass()
            rows[2] = record(self.m, 'b', outcome=outcome, checks=[], code='x.y')
            card, _ = self.reduce(rows)
            self.assertEqual(next(r for r in card['jobs'] if r['job'] == 'b')['verdict'], verdict)

    def test_negative_job(self):
        rows = self.all_pass()
        rows[3] = record(self.m, 'n', outcome='answered', checks=[])
        card, _ = self.reduce(rows)
        self.assertEqual(card['blocking'], ['n'])
        rows[3] = record(self.m, 'n', outcome='refused', checks=[], code='other.code')
        card, _ = self.reduce(rows)
        self.assertEqual(next(r for r in card['jobs'] if r['job'] == 'n')['verdict'], 'refusal')

    def test_line_withheld_with_unpopulated_cell(self):
        card, _ = self.reduce(self.all_pass())
        s2 = next(line for line in card['lines'] if line['id'] == 'S2')
        self.assertEqual(s2['status'], 'partial')
        self.assertIsNone(s2['balanced'])
        self.assertEqual(s2['missing_cells'], ['S2/never'])
        self.assertIn('S4', card['unmeasured_lines'])

    def test_balanced_and_pooled(self):
        jobs = [job(f'box{i}', 'S1/box') for i in range(100)] + [job(f'spl{i}', 'S1/spline') for i in range(10)]
        m = manifest(self.reg, jobs)
        rows = []
        for i in range(100):
            rows.append(record(m, f'box{i}') if i < 90 else record(m, f'box{i}', outcome='refused', checks=[]))
        for i in range(10):
            rows.append(record(m, f'spl{i}') if i < 1 else record(m, f'spl{i}', outcome='refused', checks=[]))
        card, _ = scorecard.reduce(m, rows, self.reg)
        s1 = next(line for line in card['lines'] if line['id'] == 'S1')
        self.assertAlmostEqual(s1['balanced'], 0.5)
        self.assertAlmostEqual(s1['pooled'], 91 / 110)
        self.assertEqual(s1['worst_cell'], {'cell': 'S1/spline', 'pass_fraction': 0.1})

    def test_stages_and_first_failing_stage(self):
        m = manifest(self.reg, [job('w', 'S3/chain', stages=['build', 'edit', 'export'],
                                    checks=[{'name': 'built', 'units': 'none', 'stage': 'build'},
                                            {'name': 'edited', 'units': 'none', 'stage': 'edit'},
                                            {'name': 'file', 'units': 'none', 'stage': 'export'}])])
        rows = [record(m, 'w')]
        rows[0]['checks'][1]['verdict'] = 'indeterminate'
        card, _ = scorecard.reduce(m, rows, self.reg)
        w = card['jobs'][0]
        self.assertEqual(w['verdict'], 'unjudged')
        self.assertEqual(w['first_failing_stage'], 'edit')
        self.assertEqual(w['stages'], {'build': True, 'edit': False, 'export': False})
        stages = card['views']['workflow']['stages']
        self.assertEqual([(s['stage'], s['survivors']) for s in stages], [('build', 1), ('edit', 0), ('export', 0)])

    def test_manifest_tamper(self):
        m = copy.deepcopy(self.m)
        m['jobs'][0]['budget']['max_work'] = 1
        with self.assertRaisesRegex(scorecard.ContractError, 'digest'):
            scorecard.validate_manifest(m, self.reg)
        m = copy.deepcopy(self.m)
        m['jobs'][0]['cell'] = 'S2/unite'
        with self.assertRaisesRegex(scorecard.ContractError, 'outside line'):
            scorecard.validate_manifest(scorecard.freeze(m), self.reg)


class Compare(unittest.TestCase):
    def test_paired_diff(self):
        reg = register()
        m = manifest(reg, [job('a', 'S1/box'), job('b', 'S1/spline'), job('c', 'S2/unite')])
        before, _ = scorecard.reduce(m, [record(m, 'a'), record(m, 'b', outcome='refused', checks=[]), record(m, 'c')], reg, label='base')
        rows = [record(m, 'a', checks=[{'name': 'volume', 'verdict': 'fail', 'units': 'mm3'}]), record(m, 'b'), record(m, 'c')]
        after, _ = scorecard.reduce(m, rows, reg, label='head')
        diff = scorecard.compare(before, after)
        self.assertEqual(diff['counts'], {'gained': 1, 'lost': 1, 'changed': 0, 'unchanged': 1})
        self.assertEqual(diff['new_blocking'], ['a'])
        self.assertTrue(diff['blocks_promotion'])
        self.assertIn('Gained 1, lost 1', scorecard.render_diff(diff))
        # An entry can accept a lost pass. It can never accept a wrong answer.
        accepted = [{'cause': row['cause'], 'lost_parts': [row['part']]} for row in
                    (scorecard.graded_row(job) for job in diff['rows']) if row['grade'] != 'better']
        self.assertTrue(scorecard.compare(before, after, accepted)['blocks_promotion'])

    def test_diff_needs_one_oracle(self):
        reg = register()
        m = manifest(reg, [job('a', 'S1/box')])
        cards = []
        for version in ('capability-oracle/1', 'capability-oracle/2'):
            row = record(m, 'a')
            row['actor'] = {'name': 'catallax-verify', 'oracle': version}
            cards.append(scorecard.reduce(m, [row], reg, label=version, partial=True)[0])
        with self.assertRaises(scorecard.ContractError):
            scorecard.compare(*cards)
        self.assertEqual(scorecard.compare(cards[0], cards[0])['counts']['unchanged'], 1)

    def test_newly_unjudged_blocks(self):
        reg = register()
        m = manifest(reg, [job('a', 'S1/box')])
        before, _ = scorecard.reduce(m, [record(m, 'a')], reg)
        after, _ = scorecard.reduce(m, [], reg)
        diff = scorecard.compare(before, after)
        self.assertEqual(diff['newly_unjudged'], ['a'])
        self.assertTrue(diff['blocks_promotion'])
        lost = scorecard.graded_row(diff['rows'][0])
        accepted = [{'cause': lost['cause'], 'lost_parts': [lost['part']]}]
        self.assertFalse(scorecard.compare(before, after, accepted)['blocks_promotion'])


class Register(unittest.TestCase):
    def test_register_indexes_the_coverage_lines(self):
        reg = scorecard.load_register()
        coverage = (ROOT / 'docs' / 'COVERAGE.md').read_text()
        rows = re.findall(r'^\| ([A-Z]\d+) \| (.*?) \| [BOS] \|', coverage, re.M)
        self.assertEqual(len(rows), 61)
        self.assertEqual([(line['id'], line['title']) for line in reg['lines']], rows)
        missing = [line['id'] for line in reg['lines'] if line['bar'] == 'M']
        self.assertEqual(len(missing), 24)
        self.assertEqual(missing, ['C1', 'C2', 'C3', 'C4', 'C10', 'C11', 'I2', 'I5', 'I6', 'S1', 'S2', 'S4',
                                   'F1', 'F2', 'F3', 'F11', 'X1', 'X2', 'X3', 'X4', 'X5', 'X6', 'Q2', 'Q3'])

    def test_every_missing_bar_is_written(self):
        reg = scorecard.load_register()
        doc = (ROOT / 'docs' / 'CAPABILITY-SCORECARD.md').read_text()
        for line in reg['lines']:
            if line['bar'] == 'M':
                self.assertRegex(doc, re.compile(rf'^\| {line["id"]} \| ', re.M), f'{line["id"]} has no written full bar')


if __name__ == '__main__':
    unittest.main()
