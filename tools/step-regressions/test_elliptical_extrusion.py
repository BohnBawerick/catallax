"""Read the selected elliptic solid with the raw OpenCASCADE builder."""
from math import dist, pi, tau
import os
import re
from pathlib import Path
import subprocess
import tempfile
import unittest

from OCP.BRep import BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Curve2d
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepTools import BRepTools_WireExplorer
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPControl import STEPControl_Reader
from OCP.StepGeom import (StepGeom_Ellipse, StepGeom_Line, StepGeom_SeamCurve, StepGeom_SurfaceCurve,
                          StepGeom_SurfaceOfLinearExtrusion, StepGeom_TrimmedCurve)
from OCP.StepRepr import StepRepr_MappedItem
from OCP.StepShape import StepShape_ManifoldSolidBrep

from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_FORWARD, TopAbs_REVERSED, TopAbs_WIRE
from OCP.TopoDS import TopoDS

from check_numerical_step import raw_solid, topology, unique, volume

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

    def seam_joins(self, path):
        solid = raw_solid(path)
        wall, = [face for face in unique(solid, TopAbs_FACE)
                 if len(unique(face, TopAbs_EDGE)) == 3]
        wall = TopoDS.Face_s(wall.Oriented(TopAbs_FORWARD))
        wire, = unique(wall, TopAbs_WIRE)
        walk = BRepTools_WireExplorer(TopoDS.Wire_s(wire))
        segments = []
        while walk.More():
            edge = walk.Current()
            # This constructor asks the built face for this oriented edge's
            # own pcurve. Do not choose a branch by proximity to either rim.
            curve = BRepAdaptor_Curve2d(edge, wall)
            ends = [curve.Value(t).Coord() for t in (curve.FirstParameter(), curve.LastParameter())]
            if edge.Orientation() == TopAbs_REVERSED:
                ends.reverse()
            segments.append((BRep_Tool.IsClosed_s(edge, wall), ends))
            walk.Next()
        self.assertEqual(len(segments), 4)
        joins = []
        for i, (seam, (start, end)) in enumerate(segments):
            if seam:
                prev_seam, (_, previous) = segments[i - 1]
                next_seam, (following, _) = segments[(i + 1) % 4]
                self.assertFalse(prev_seam or next_seam)
                joins.append((previous[0], dist(start, previous), dist(end, following)))
        self.assertEqual(len(joins), 2)
        joins.sort()
        for (rim_u, _, _), sheet in zip(joins, (0, tau)):
            self.assertAlmostEqual(rim_u, sheet, delta=1e-10)
        return [(before, after) for _, before, after in joins]

    def test_shifted_wall_seam_attachments(self):
        with tempfile.TemporaryDirectory(dir=ROOT) as output:
            output = Path(output)
            subprocess.run(
                ['cargo', 'test', '--release', '--locked', '-p', 'catallax-import',
                 '--test', 'native_tolerant', 'shifted_elliptic_wall_writes_an_elementary_seam'],
                cwd=ROOT, env={**os.environ, 'CATALLAX_HEALING_EVIDENCE': str(output)}, check=True)
            path = output / 'shifted-ellipse.step'
            joins = self.seam_joins(path)
            self.assertLess(max(max(pair) for pair in joins), 1e-10)

            reader = STEPControl_Reader()
            self.assertEqual(reader.ReadFile(str(path)), IFSelect_RetDone)
            model = reader.StepModel()
            seam, = [entity for i in range(1, model.NbEntities() + 1)
                     if isinstance(entity := model.Value(i), StepGeom_SeamCurve)]
            branches = [seam.AssociatedGeometryValue(i).Pcurve() for i in (1, 2)]
            first, second = map(model.IdentLabel, branches)
            text = path.read_text()
            refs = f'(#{first},#{second})'
            self.assertEqual(text.count(refs), 1)
            swapped = output / 'swapped.step'
            swapped.write_text(text.replace(refs, f'(#{second},#{first})'))
            # A permutation of associated references alone does not change the
            # reader's assignment on this bore. Move one actual seam branch
            # instead: its two joins must open while the opposite sheet closes.
            self.assertEqual(self.seam_joins(swapped), joins)
            line = branches[0].ReferenceToCurve().ItemsValue(1)
            self.assertIsInstance(line, StepGeom_Line)
            point = line.Pnt()
            displaced, count = re.subn(
                rf"(#{model.IdentLabel(point)}\s*=\s*CARTESIAN_POINT\('[^']*',\s*\()([^,]+),",
                lambda match: f'{match[1]}{point.CoordinatesValue(1) + 0.125},', text)
            self.assertEqual(count, 1)
            moved = output / 'displaced.step'
            moved.write_text(displaced)
            residuals = sorted(self.seam_joins(moved), key=max)
            self.assertLess(max(residuals[0]), 1e-10)
            self.assertGreater(min(residuals[1]), 0.12)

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
