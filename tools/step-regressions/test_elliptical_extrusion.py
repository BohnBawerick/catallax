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
from OCP.BRepGProp import BRepGProp
from OCP.BRepTools import BRepTools_WireExplorer
from OCP.GProp import GProp_GProps
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPControl import STEPControl_Reader
from OCP.StepGeom import StepGeom_BSplineSurface, StepGeom_Ellipse, StepGeom_SurfaceCurve
from OCP.StepRepr import StepRepr_MappedItem
from OCP.StepShape import StepShape_ManifoldSolidBrep

from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_FORWARD, TopAbs_REVERSED, TopAbs_WIRE
from OCP.TopoDS import TopoDS

from check_numerical_step import raw_solid, topology, unique

ROOT = Path(__file__).resolve().parents[2]


class EllipticalExtrusion(unittest.TestCase):
    def check_selected_rims(self, path):
        reader = STEPControl_Reader()
        self.assertEqual(reader.ReadFile(str(path)), IFSelect_RetDone)
        model = reader.StepModel()
        entities = [model.Value(i) for i in range(1, model.NbEntities() + 1)]
        self.assertRegex(path.read_text(), r'(?m)^#41=MAPPED_ITEM\(')
        occurrence, = [entity for entity in entities if isinstance(entity, StepRepr_MappedItem)]
        prototype = occurrence.MappingSource().MappedRepresentation()
        solid, = [item for i in range(1, prototype.NbItems() + 1)
                  if isinstance(item := prototype.ItemsValue(i), StepShape_ManifoldSolidBrep)]
        self.assertEqual(sum(isinstance(entity, StepShape_ManifoldSolidBrep)
                             for entity in entities), 1)
        shell = solid.Outer()
        # The wall is written as the exact rational spline surface, by the ellipse's angle.
        wall, = [face for i in range(1, shell.NbCfsFaces() + 1)
                 if isinstance((face := shell.CfsFacesValue(i)).FaceGeometry(),
                               StepGeom_BSplineSurface)]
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
                and isinstance(pc.BasisSurface(), StepGeom_BSplineSurface)]
            definition = pcurve.ReferenceToCurve()
            self.assertEqual(definition.NbItems(), 1)
            curve = definition.ItemsValue(1)
            ends = [curve.ControlPointsListValue(i).CoordinatesValue(1)
                    for i in (1, curve.NbControlPointsList())]
            spans.append(abs(ends[1] - ends[0]))
        self.assertEqual(len(spans), 2)
        for span in spans:
            self.assertAlmostEqual(span, tau, delta=1e-12)

    def seam_joins(self, path):
        solid = raw_solid(path)
        wall, = [face for face in unique(solid, TopAbs_FACE)
                 if len(unique(face, TopAbs_EDGE)) == 3]
        wall = TopoDS.Face(wall.Oriented(TopAbs_FORWARD))
        wire, = unique(wall, TopAbs_WIRE)
        walk = BRepTools_WireExplorer(TopoDS.Wire(wire))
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
                 '--test', 'native_tolerant', 'an_elliptic_wall_is_written_wherever_its_turn_starts'],
                cwd=ROOT, env={**os.environ, 'CATALLAX_HEALING_EVIDENCE': str(output)}, check=True)
            path = output / 'shifted-ellipse.step'
            joins = self.seam_joins(path)
            self.assertLess(max(max(pair) for pair in joins), 1e-10)

            text = path.read_text()
            (first, second), = re.findall(r"=SEAM_CURVE\('',#\d+,\((#\d+),(#\d+)\),", text)
            refs = f'({first},{second})'
            self.assertEqual(text.count(refs), 1)
            swapped = output / 'swapped.step'
            swapped.write_text(text.replace(refs, f'({second},{first})'))
            # Swapping the associated references does not change the reader's
            # attachment. Rotate the same closed walk by two uses instead: the
            # last seam occurrence now has the opposite orientation, so both
            # reader-attached branches miss both adjacent rims by one turn.
            self.assertEqual(self.seam_joins(swapped), joins)
            loop, = re.findall(r"EDGE_LOOP\('',\((#\d+,#\d+,#\d+,#\d+)\)\)", text)
            uses = loop.split(',')
            rotated = output / 'rotated.step'
            rotated.write_text(text.replace(loop, ','.join(uses[2:] + uses[:2])))
            for before, after in self.seam_joins(rotated):
                self.assertAlmostEqual(before, tau, delta=1e-10)
                self.assertAlmostEqual(after, tau, delta=1e-10)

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
                    # Integrated until it settles: with its fixed number of places OpenCASCADE
                    # reads the rational wall 0.8 % off.
                    found = GProp_GProps()
                    BRepGProp.VolumeProperties_s(shape, found, 1e-9)
                    self.assertAlmostEqual(found.Mass(), 1.5 * pi, delta=1e-7)
