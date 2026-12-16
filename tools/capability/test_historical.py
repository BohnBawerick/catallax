"""The reducer's first acceptance test: reproduce the published receipts."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import historical  # noqa: E402


class Historical(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result = historical.ingest()
        cls.series = {series['id']: series for series in cls.result['series']}

    def test_everything_is_labelled_historical(self):
        self.assertTrue(self.result['historical'])
        self.assertTrue(all(series['historical'] for series in self.result['series']))

    def test_p1_transitions(self):
        p1 = self.series['p1-census']
        table = {row[0]: row[1:] for row in p1['tables'][0]['rows']}
        # files, checked, invalid after builder, export refused, RSS guard, timeout, other
        self.assertEqual(table['Full in both'], [2469, 841, 1616, 8, 4, 0, 0])
        self.assertEqual(table['Became full'], [261, 0, 255, 3, 1, 2, 0])
        self.assertEqual(table['Lost full'], [6, 0, 0, 0, 0, 6, 0])
        self.assertEqual(table['Neither full'][0], 264)

    def test_p1_populations(self):
        rows = {row[0]: row[1:] for row in self.series['p1-census']['tables'][1]['rows']}
        self.assertEqual(rows['All 3,000'], [3000, 2730, 841, 1871, 18, 270])
        self.assertEqual(rows['OCCT healed-valid'], [2706, 2671, 841, 1815, 15, 35])
        self.assertEqual(rows['Remaining'], [294, 59, 0, 56, 3, 235])

    def test_p1_paired_passes(self):
        s = self.series['p1-census']['summary']
        self.assertEqual(s['baseline_passes'], 822)
        self.assertEqual(s['baseline_passes_kept'], 822)
        self.assertEqual(s['gained_passes'], 19)
        self.assertEqual(s['gained_passes_from'], {'full, invalid_after_builder': 19})
        self.assertEqual(s['lost_full_outcomes'], {'timeout': 6})
        self.assertEqual((s['invalid_after_builder'], s['invalid_after_builder_not_full']), (2043, 172))
        self.assertEqual((s['reach'], s['conditional_conversion'], s['d1_cohort']), ([841, 3000], [841, 2730], [841, 2706]))
        self.assertEqual(s['d1_gap'], 1189)

    def test_edit_chains(self):
        chains = self.series['edit-chains']
        self.assertEqual(chains['summary']['catallax'], [20, 26])
        rows = {row[0]: row[1] for row in chains['tables'][0]['rows']}
        self.assertEqual(rows, {'P0-P5': '11 / 13', 'Phase 2 targets': '0 / 3', 'Census parts': '9 / 10'})
        # P5 passed the chain without passing the separate name check.
        p5 = next(row for row in chains['rows'] if row['part'] == 'P5-flanged-housing.json')
        self.assertEqual((p5['verdicts']['catallax'], p5['names']), ('pass', 'failed'))

    def test_ssi_split(self):
        s = self.series['ssi-corpus']['summary']
        self.assertEqual(s['as_given_answered'], [63, 119])
        self.assertEqual(s['as_given_evaluable'], [63, 95])
        self.assertEqual(s['blocked_by_input_handling'], [24, 119])
        self.assertEqual(s['families'].get('wrong', 0), 0)
        self.assertEqual(sum(s['families'].values()), 119)


if __name__ == '__main__':
    unittest.main()
