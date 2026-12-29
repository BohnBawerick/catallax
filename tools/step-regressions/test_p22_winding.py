"""Check the written winding selectors and both rims on the built spline wall."""
from math import hypot
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

from OCP.BRep import BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Curve2d, BRepAdaptor_Surface
from OCP.GeomAbs import GeomAbs_BSplineSurface, GeomAbs_Circle
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPControl import STEPControl_Reader
from OCP.StepGeom import (StepGeom_BSplineSurface, StepGeom_Circle,
                          StepGeom_SurfaceCurve, StepGeom_TrimmedCurve)
from OCP.StepShape import StepShape_AdvancedFace, StepShape_EdgeLoop
from OCP.StepToGeom import StepToGeom
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_SOLID
from OCP.TopoDS import TopoDS

from test_loopless_faces import raw_solid, unique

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

        solid = raw_solid(path)
        self.assertEqual(solid.ShapeType(), TopAbs_SOLID)
        walls = [TopoDS.Face(face) for face in unique(solid, TopAbs_FACE)
                 if BRepAdaptor_Surface(TopoDS.Face(face)).GetType() == GeomAbs_BSplineSurface]
        self.assertEqual(len(walls), 1)
        wall = walls[0]
        surface = BRepAdaptor_Surface(wall)
        heights = []
        for shape in unique(wall, TopAbs_EDGE):
            edge = TopoDS.Edge(shape)
            curve = BRepAdaptor_Curve(edge)
            if curve.GetType() != GeomAbs_Circle:
                continue
            self.assertTrue(BRep_Tool.IsClosed_s(edge))
            circle = curve.Circle()
            center = circle.Location()
            self.assertLessEqual(hypot(center.X(), center.Y()), 1e-12)
            self.assertAlmostEqual(circle.Radius(), 1., delta=1e-12)
            heights.append(center.Z())

            pcurve = BRepAdaptor_Curve2d(edge, wall)
            lo, hi = pcurve.FirstParameter(), pcurve.LastParameter()
            points = []
            for i in range(33):
                uv = pcurve.Value(lo + (hi - lo) * i / 32)
                point = surface.Value(uv.X(), uv.Y())
                self.assertAlmostEqual(point.Z(), center.Z(), delta=1e-12)
                self.assertAlmostEqual(hypot(point.X(), point.Y()), 1., delta=0.02)
                points.append(point)
            self.assertLessEqual(points[0].Distance(points[-1]), 1e-12)
            self.assertGreater(points[0].Distance(points[16]), 1.9)
        self.assertEqual(sorted(heights), [0., 1.])

    def check_split_bore_order(self, path):
        reader = STEPControl_Reader()
        self.assertEqual(reader.ReadFile(str(path)), IFSelect_RetDone)
        model = reader.StepModel()
        walls = [face for i in range(1, model.NbEntities() + 1)
                 if isinstance(face := model.Value(i), StepShape_AdvancedFace)
                 and face.Name().ToCString() == 'bore-wall']
        self.assertEqual(len(walls), 1)
        self.assertEqual(walls[0].NbBounds(), 1)
        boundary = walls[0].BoundsValue(1).Bound()
        self.assertIsInstance(boundary, StepShape_EdgeLoop)
        uses = [boundary.EdgeListValue(i) for i in range(1, boundary.NbEdgeList() + 1)]
        self.assertEqual(
            [(use.EdgeElement().Name().ToCString(), use.Orientation()) for use in uses],
            [('rim-0-second', False), ('rim-0', False), ('cylinder-u-seam', True),
             ('rim-1', True), ('rim-1-second', True), ('cylinder-u-seam', False)])

    @unittest.skipUnless(os.environ.get("CATALLAX_P22_00004060"), "requires census file 00004060")
    def test_named_winding_face_and_descending_selectors(self):
        with tempfile.TemporaryDirectory() as output:
            subprocess.run(
                ["cargo", "test", "--locked", "--release", "-p", "catallax-import", "--lib",
                 "export_census_winding_face_on_its_written_atlas", "--", "--ignored"],
                cwd=ROOT, check=True, env={**os.environ, "CATALLAX_ANALYTIC_EVIDENCE": output})
            for name in ("original.step", "descending.step"):
                reader = STEPControl_Reader()
                self.assertEqual(reader.ReadFile(str(Path(output) / name)), IFSelect_RetDone)
                model = reader.StepModel()
                rim_indices = []
                for i in range(1, model.NbEntities() + 1):
                    edge = model.Value(i)
                    if not isinstance(edge, StepGeom_SurfaceCurve) or not isinstance(edge.Curve3d(), StepGeom_Circle):
                        continue
                    circle = StepToGeom.MakeCurve_s(edge.Curve3d())
                    for j in range(1, edge.NbAssociatedGeometry() + 1):
                        pc = edge.AssociatedGeometryValue(j).Pcurve()
                        if pc is None or not isinstance(pc.BasisSurface(), StepGeom_BSplineSurface):
                            continue
                        trim = pc.ReferenceToCurve().ItemsValue(1)
                        self.assertIsInstance(trim, StepGeom_TrimmedCurve)
                        basis = trim.BasisCurve()
                        lo, hi = trim.Trim1Value(1).ParameterValue(), trim.Trim2Value(1).ParameterValue()
                        self.assertEqual((lo, hi), (basis.KnotsValue(1), basis.KnotsValue(basis.NbKnots())))
                        uv = StepToGeom.MakeCurve2d_s(basis)
                        wall = StepToGeom.MakeSurface_s(pc.BasisSurface())
                        points = []
                        for k in range(33):
                            t = lo + (hi - lo) * k / 32
                            p = wall.Value(*uv.Value(t).Coord())
                            self.assertLessEqual(p.Distance(circle.Value(t)), 0.000625)
                            points.append(p)
                        radius = edge.Curve3d().Radius()
                        self.assertLess(points[0].Distance(points[-1]), 1e-7)
                        self.assertGreater(points[0].Distance(points[16]), 1.99 * radius)
                        rim_indices.append(i)
                self.assertEqual(len(set(rim_indices)), 2)
                self.assertEqual(len(rim_indices), 2)

    def test_both_winding_axes_after_handover(self):
        with tempfile.TemporaryDirectory(dir=ROOT) as output:
            step_package = ROOT / 'crates' / 'catallax-step'
            evidence = os.path.relpath(output, step_package)
            subprocess.run(['cargo', 'test', '--release', '--locked', '-p', 'catallax-step',
                            '--test', 'suite', 'numerical_periodic::p22_proved_winding_exports_after_handover'],
                           cwd=ROOT, env={**os.environ, 'CATALLAX_ANALYTIC_EVIDENCE': evidence},
                           check=True)
            for axis in range(2):
                with self.subTest(axis=axis):
                    self.check_bore(Path(output) / f'winding-bore-16-axis-{axis}.step', axis)
            self.check_split_bore_order(Path(output) / 'split-winding-bore.step')


if __name__ == '__main__':
    unittest.main()
