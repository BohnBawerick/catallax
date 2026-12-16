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
                                        dict(outcome='healed_valid_solid'), 1.0, 2.0)}
            p1.atomic_write(rows / f'{key}.json', record)
            with self.assertRaises(SystemExit):
                p1.main(['merge', '--rows', str(rows), '--out', str(Path(directory) / 'out.csv')])

    def test_paired_comparison_reproduces_the_published_table(self):
        import historical
        published = self.profile['published']
        result = historical.paired_census(ROOT / published['phase-6 baseline']['csv'], ROOT / published['v0.7.0']['csv'])
        self.assertEqual(result, historical.p1_census())


if __name__ == '__main__':
    unittest.main()
