"""The P1 census profile pins its inputs and writes rows the published census can be compared with."""
import csv
import hashlib
import json
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / 'census'))
sys.path.insert(0, str(HERE))
import p1  # noqa: E402

ROOT = HERE.parents[1]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


class ProfileTests(unittest.TestCase):
    def setUp(self):
        self.profile = p1.profile()

    def test_pinned_inputs_match_the_repository(self):
        inputs = self.profile['inputs']
        self.assertEqual(sha(ROOT / inputs['source_hashes']), inputs['source_hashes_sha256'])
        for run in self.profile['published'].values():
            self.assertEqual(sha(ROOT / run['csv']), run['sha256'])
        self.assertEqual(len(p1.manifest(self.profile)), 3000)
        self.assertTrue((ROOT / self.profile['catallax']['observer']).is_file())

    def test_profile_matches_the_published_phase_6_parameters(self):
        c = self.profile['catallax']
        self.assertEqual(int(c['work_limit']), (1 << 64) - 1)
        self.assertEqual(c['deadline_seconds'], 600)
        self.assertEqual(c['max_rss_mib'], 6144)
        self.assertEqual(c['kernel_threads'], 1)
        self.assertEqual(self.profile['reference']['deadline_seconds'], 600)
        with (ROOT / self.profile['published']['phase-6 baseline']['csv']).open() as stream:
            self.assertEqual(next(csv.reader(stream)), self.profile['columns'])

    def test_first_blockers_follow_the_phase_6_rules(self):
        cases = [
            (dict(outcome='full', export_validity='all_solids_valid_after_builder'), ''),
            (dict(outcome='full', export_validity='invalid_after_builder'), 'invalid_after_builder'),
            (dict(outcome='timeout', timeout_stage='open'), 'timeout:open'),
            (dict(outcome='out_of_memory', timeout_stage='open'), 'out_of_memory:open'),
            (dict(outcome='full', export_validity='timeout', timeout_stage='raw_reader'), 'timeout:raw_reader'),
            (dict(outcome='full', export_validity='out_of_memory', timeout_stage='export'), 'out_of_memory:export'),
            (dict(outcome='partial', first_refusal='incidence_gap', export_validity='valid_exported_subset'), 'incidence_gap'),
        ]
        for row, blocker in cases:
            self.assertEqual(p1.first_blocker(row), blocker, row)
        self.assertEqual(p1.occt_blocker(dict(outcome='timeout', stage='check_healed')), 'timeout:check_healed')
        self.assertEqual(p1.occt_blocker(dict(outcome='healed_valid_solid')), '')

    def test_merge_refuses_an_incomplete_run(self):
        with tempfile.TemporaryDirectory() as directory:
            rows = Path(directory) / 'rows'
            rows.mkdir()
            key, digest = next(iter(sorted(p1.manifest(self.profile).items())))
            record = {'profile_sha256': sha(p1.PROFILE),
                      'csv': p1.csv_row(key, digest, dict(outcome='full', export_validity='all_solids_valid_after_builder'),
                                        dict(outcome='healed_valid_solid'), 1.0, 2.0),
                      'exchange': p1.exchange_row(self.profile, key, digest, dict(outcome='full'), None)}
            p1.atomic_write(rows / f'{key}.json', record)
            with self.assertRaises(SystemExit):
                p1.main(['merge', '--rows', str(rows), '--out', str(Path(directory) / 'out.csv')])

    def test_comparing_a_census_with_itself_reports_no_moves(self):
        import historical
        published = ROOT / self.profile['published']['v0.7.0']['csv']
        summary = historical.paired_census(published, published)['summary']
        self.assertEqual((summary['gained_passes'], summary['lost_passes'], summary['lost_full']), (0, 0, []))

    def test_paired_comparison_reproduces_the_published_table(self):
        import historical
        published = self.profile['published']
        result = historical.paired_census(ROOT / published['phase-6 baseline']['csv'], ROOT / published['v0.7.0']['csv'])
        self.assertEqual(result, historical.p1_census())


class CollectorAndExchange(unittest.TestCase):
    def setUp(self):
        self.profile = p1.profile()

    def test_collector_runs_with_the_profile_parameters_without_editing_the_file(self):
        before = sha(p1.COLLECTOR)
        census = p1.collector(self.profile)
        self.assertEqual(sha(p1.COLLECTOR), before)
        self.assertEqual(census.WORK, (1 << 64) - 1)
        self.assertEqual(census.DEADLINE, 600)
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            source = directory / 'source.step'
            source.write_bytes(b'immutable source')
            expected = hashlib.sha256(source.read_bytes()).hexdigest()
            seen = directory / 'argv.json'
            producer = directory / 'producer'
            producer.write_text(f'#!{sys.executable}\nimport json, sys\n'
                                f'open({str(seen)!r}, "w").write(json.dumps(sys.argv[1:]))\nsys.exit(3)\n')
            producer.chmod(0o700)
            baseline = dict(model_id='source', source_sha256=expected, baseline_outcome='full', baseline_first_refusal='',
                            outcome='full', after_fix_cause='', coverage_complete='True')
            census.observe(producer, source, baseline, directory / 'capture', False)
            self.assertIn(f'--work-limit={(1 << 64) - 1}', json.loads(seen.read_text()))

    def test_exchange_verdicts(self):
        sys.path.insert(0, str(HERE / 'census'))
        import exchange
        rule = self.profile['exchange']['budget']
        side = dict(transferred=True, whole_valid=True, solid_count=1, valid_solid_count=1, free_topology=0,
                    max_tolerance_mm=1e-5, bbox_diagonal_mm=50.0, area_mm2=2000.0)
        fidelity = dict(solids=[1, 1], cavities=[0, 0], volume=[3000.0, 3000.0], area=[2000.0, 2000.0],
                        deviation_mm=1e-9, witness_disagreements=0)
        record = dict(source=side, export=side, self_export=side, fidelity=fidelity)
        row = dict(outcome='full', source_document_exported=True)
        self.assertEqual(exchange.exchange_verdict(row, record, rule), ('pass', ''))
        cases = [
            (dict(row, outcome='partial'), record, ('fail', 'incomplete_source_admission')),
            (dict(row, source_document_exported=False), record, ('fail', 'occurrences_not_preserved')),
            (row, dict(record, export=dict(side, free_topology=2)), ('fail', 'export_default_transfer')),
            (row, dict(record, source=dict(side, whole_valid=False)), ('not_applicable', 'source_default_transfer')),
            (row, dict(record, self_export=dict(side, transferred=False)), ('unjudged', 'self_export_default_transfer')),
            (row, dict(record, fidelity=dict(fidelity, cavities=[1, 0])), ('fail', 'cavities')),
            (row, dict(record, fidelity=dict(fidelity, volume=[3000.0, 3001.0])), ('fail', 'volume')),
            (row, dict(record, fidelity=dict(fidelity, deviation_mm=1e-3)), ('fail', 'boundary_deviation')),
            (row, dict(record, fidelity=dict(fidelity, witness_disagreements=1)), ('fail', 'witnesses')),
            (row, dict(record, fidelity={'error': 'boom'}), ('unjudged', 'fidelity_not_measured')),
            (row, {'error': 'timeout'}, ('unjudged', 'exchange_timeout')),
        ]
        for r, rec, want in cases:
            self.assertEqual(exchange.exchange_verdict(r, rec, rule), want)
        # The budget comes from the source alone: 10 times its largest tolerance here.
        self.assertAlmostEqual(exchange.budget(side, rule)['length_mm'], 1e-4)


if __name__ == '__main__':
    unittest.main()
