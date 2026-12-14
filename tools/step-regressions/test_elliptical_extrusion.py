"""Read the selected elliptic solid with the raw OpenCASCADE builder."""
from math import pi, tau
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPControl import STEPControl_Reader
from OCP.StepGeom import (StepGeom_Ellipse, StepGeom_Line, StepGeom_SurfaceCurve,
                          StepGeom_SurfaceOfLinearExtrusion, StepGeom_TrimmedCurve)
from OCP.StepRepr import StepRepr_MappedItem
from OCP.StepShape import StepShape_ManifoldSolidBrep

from check_numerical_step import raw_solid, topology, volume

ROOT = Path(__file__).resolve().parents[2]


class EllipticalExtrusion(unittest.TestCase):
    def check_selected_rims(self, path):
        reader = STEPControl_Reader()
        self.assertEqual(reader.ReadFile(str(path)), IFSelect_RetDone)
        model = reader.StepModel()
        entities = [model.Value(i) for i in range(1, model.NbEntities() + 1)]
        occurrence, = [entity for entity in entities if model.IdentLabel(entity) == 41]
        self.assertIsInstance(occurrence, StepRepr_MappedItem)
        prototype = occurrence.MappingSource().MappedRepresentation()
        solid, = [item for i in range(1, prototype.NbItems() + 1)
                  if isinstance(item := prototype.ItemsValue(i), StepShape_ManifoldSolidBrep)]
        self.assertEqual(
            [model.IdentLabel(entity) for entity in entities
             if isinstance(entity, StepShape_ManifoldSolidBrep)],
            [model.IdentLabel(solid)])
        shell = solid.Outer()
        wall, = [face for i in range(1, shell.NbCfsFaces() + 1)
                 if isinstance((face := shell.CfsFacesValue(i)).FaceGeometry(),
                               StepGeom_SurfaceOfLinearExtrusion)]
        self.assertEqual(wall.NbBounds(), 1)
        boundary = wall.BoundsValue(1).Bound()
        spans = []
        for i in range(1, boundary.NbEdgeList() + 1):
            edge = boundary.EdgeListValue(i).EdgeElement().EdgeGeometry()
            if not isinstance(edge, StepGeom_SurfaceCurve) or not isinstance(edge.Curve3d(), StepGeom_Ellipse):
                continue
            pcurve, = [
                pc for j in range(1, edge.NbAssociatedGeometry() + 1)
                if (pc := edge.AssociatedGeometryValue(j).Pcurve()) is not None
                and model.IdentLabel(pc.BasisSurface()) == model.IdentLabel(wall.FaceGeometry())]
            definition = pcurve.ReferenceToCurve()
            self.assertEqual(definition.NbItems(), 1)
            trimmed = definition.ItemsValue(1)
            self.assertIsInstance(trimmed, StepGeom_TrimmedCurve)
            self.assertIsInstance(trimmed.BasisCurve(), StepGeom_Line)
            self.assertEqual((trimmed.NbTrim1(), trimmed.NbTrim2()), (1, 1))
            lo, hi = trimmed.Trim1Value(1), trimmed.Trim2Value(1)
            self.assertEqual((lo.CaseMember(), hi.CaseMember()), (1, 1))
            spans.append(hi.ParameterValue() - lo.ParameterValue())
        self.assertEqual(len(spans), 2)
        for span in spans:
            self.assertAlmostEqual(span, tau, delta=1e-12)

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
                    path = Path(output) / f'ellipse-{allowance}.step'
                    self.check_selected_rims(path)
                    shape = raw_solid(path)
                    self.assertTrue(BRepCheck_Analyzer(shape).IsValid(), 'raw solid is invalid')
                    counts = topology(shape)
                    self.assertEqual((counts['solids'], counts['faces']), (1, 3))
                    # Authored ellipse semiaxes are 1 and 0.5 mm, and the height is 3 mm.
                    self.assertAlmostEqual(volume(shape), 1.5 * pi, delta=1e-7)
