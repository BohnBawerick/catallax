#!/usr/bin/env python3
"""Spline cap shells are written with every wall."""

import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

from OCP.BRepCheck import BRepCheck_Analyzer

from test_loopless_faces import raw_solid, raw_solids
from test_partial_periodic_trims import converged_volume

ROOT = Path(__file__).resolve().parents[2]
BINARY = Path(os.environ.get('CATALLAX_VERIFY_BINARY', ROOT / 'target/release/catallax-verify')).resolve()
DRIVER = ROOT / '.claude/skills/verify-catallax/scripts/control-catallax.py'
FIXTURES = ROOT / 'crates/catallax-features/tests/fixtures'


class SplineCapShellStepTests(unittest.TestCase):
    def run_case(self, name, temporary):
        out = Path(temporary) / 'run'
        result = subprocess.run([
            str(DRIVER), 'run', str(FIXTURES / (name + '.json')),
            '--source', 'recipe', '--binary', str(BINARY), '--out', str(out),
            '--fresh', '--workers', '1', '--json',
        ], capture_output=True, text=True, check=True)
        case = json.loads((out / 'run.json').read_text())['cases'][0]
        return json.loads(result.stdout)['outcomes'], case

    def test_an_extruded_spline_wall_is_written_with_its_shell(self):
        # The arch turns through half a circle and its area is 48/5. One slab a
        # millimetre thick is left of the arch, and of the 8 by 8 box round it.
        for name, volume in [('spline-cap-shell', 9.6), ('spline-cut-cap-shell', 54.4)]:
            with self.subTest(name=name), tempfile.TemporaryDirectory(prefix='catallax-spline-cap-shell-') as temporary:
                outcomes, case = self.run_case(name, temporary)
                self.assertEqual(outcomes, {'answered': 1})
                solid = raw_solid(Path(case['path']) / 'answer.step')
                self.assertTrue(BRepCheck_Analyzer(solid).IsValid())
                found, spread = converged_volume(solid)
                self.assertLessEqual(abs(found - volume), 1e-6 + spread)

    def test_a_shell_open_on_every_wall_is_two_solids(self):
        # Only the two caps are left, each a slab of the arch a millimetre thick.
        with tempfile.TemporaryDirectory(prefix='catallax-spline-cap-shell-') as temporary:
            outcomes, case = self.run_case('spline-two-cap-shell', temporary)
            self.assertEqual(outcomes, {'answered': 1})
            solids = raw_solids(Path(case['path']) / 'answer.step')
            self.assertEqual(len(solids), 2)
            for solid in solids:
                self.assertTrue(BRepCheck_Analyzer(solid).IsValid())
                found, spread = converged_volume(solid)
                self.assertLessEqual(abs(found - 9.6), 1e-6 + spread)


if __name__ == '__main__':
    unittest.main()
