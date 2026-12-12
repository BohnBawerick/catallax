"""Read the selected elliptic solid with the raw OpenCASCADE builder."""
from math import pi
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

from OCP.BRepCheck import BRepCheck_Analyzer

from check_numerical_step import raw_solid, topology, volume

ROOT = Path(__file__).resolve().parents[2]


class EllipticalExtrusion(unittest.TestCase):
    def test_selected_export_rebuilds_a_valid_solid(self):
        with tempfile.TemporaryDirectory(dir=ROOT) as output:
            package = ROOT / 'crates' / 'catallax-import'
            evidence = os.path.relpath(output, package)
            subprocess.run(
                ['cargo', 'test', '--release', '--locked', '-p', 'catallax-import',
                 '--test', 'native_tolerant', 'selected_elliptical_extrusion_export'],
                cwd=ROOT, env={**os.environ, 'CATALLAX_HEALING_EVIDENCE': evidence},
                check=True,
            )
            for allowance in (20_000_000, 2**64 - 1):
                with self.subTest(allowance=allowance):
                    shape = raw_solid(Path(output) / f'ellipse-{allowance}.step')
                    self.assertTrue(BRepCheck_Analyzer(shape).IsValid(), 'raw solid is invalid')
                    counts = topology(shape)
                    self.assertEqual((counts['solids'], counts['faces']), (1, 3))
                    # Authored ellipse semiaxes are 1 and 0.5 mm, and the height is 3 mm.
                    self.assertAlmostEqual(volume(shape), 1.5 * pi, delta=1e-7)
