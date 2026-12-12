"""Read both 16-digit winding rims through their actual STEP trim selectors."""
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPControl import STEPControl_Reader
from OCP.StepGeom import (StepGeom_BSplineSurface, StepGeom_Circle,
                          StepGeom_SurfaceCurve, StepGeom_TrimmedCurve)
from OCP.StepToGeom import StepToGeom

ROOT = Path(__file__).resolve().parents[2]


class WindingRims(unittest.TestCase):
    def check_bore(self, path, axis):
        reader = STEPControl_Reader()
        self.assertEqual(reader.ReadFile(str(path)), IFSelect_RetDone)
        model = reader.StepModel()
        heights = []
        for i in range(1, model.NbEntities() + 1):
            edge = model.Value(i)
            if not isinstance(edge, StepGeom_SurfaceCurve) or not isinstance(edge.Curve3d(), StepGeom_Circle):
                continue
            for j in range(1, edge.NbAssociatedGeometry() + 1):
                pc = edge.AssociatedGeometryValue(j).Pcurve()
                if pc is None or not isinstance(pc.BasisSurface(), StepGeom_BSplineSurface):
                    continue
                trimmed = pc.ReferenceToCurve().ItemsValue(1)
                self.assertIsInstance(trimmed, StepGeom_TrimmedCurve)
                basis = trimmed.BasisCurve()
                lo = trimmed.Trim1Value(1).ParameterValue()
                hi = trimmed.Trim2Value(1).ParameterValue()
                self.assertEqual((lo, hi), (basis.KnotsValue(1), basis.KnotsValue(basis.NbKnots())))
                curve = StepToGeom.MakeCurve2d_s(basis)
                surface = StepToGeom.MakeSurface_s(pc.BasisSurface())
                first, middle, last = (curve.Value(t).Coord() for t in (lo, (lo + hi) / 2, hi))
                self.assertEqual(sorted([first[axis], last[axis]]), [0., 4.])
                self.assertEqual(first[1 - axis], last[1 - axis])
                a, m, b = (surface.Value(*uv) for uv in (first, middle, last))
                self.assertLessEqual(a.Distance(b), 1e-12)
                self.assertGreater(a.Distance(m), 1.9)
                heights.append(a.Z())
        self.assertEqual(sorted(heights), [0., 1.])

    def test_both_winding_axes_after_handover(self):
        with tempfile.TemporaryDirectory() as output:
            subprocess.run(['cargo', 'test', '--release', '--locked', '-p', 'catallax-step',
                            '--test', 'numerical_periodic', 'p22_proved_winding_exports_after_handover'],
                           cwd=ROOT, env={**os.environ, 'CATALLAX_ANALYTIC_EVIDENCE': output}, check=True)
            for axis in range(2):
                with self.subTest(axis=axis):
                    self.check_bore(Path(output) / f'winding-bore-16-axis-{axis}.step', axis)


if __name__ == '__main__':
    unittest.main()
