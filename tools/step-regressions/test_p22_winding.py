"""Check both rims and the seam of a spline wall that goes round, in the file written of it."""
from math import hypot
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

from OCP.BRep import BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Curve2d, BRepAdaptor_Surface
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.GeomAbs import GeomAbs_BSplineSurface, GeomAbs_Circle
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_REVERSED, TopAbs_SOLID, TopAbs_WIRE
from OCP.TopoDS import TopoDS, TopoDS_Iterator

from test_loopless_faces import raw_solid, unique

ROOT = Path(__file__).resolve().parents[2]
TURN = 4.


class WindingRims(unittest.TestCase):
    def wall(self, path):
        solid = raw_solid(path)
        self.assertEqual(solid.ShapeType(), TopAbs_SOLID)
        self.assertTrue(BRepCheck_Analyzer(solid).IsValid())
        walls = [TopoDS.Face(face) for face in unique(solid, TopAbs_FACE)
                 if BRepAdaptor_Surface(TopoDS.Face(face)).GetType() == GeomAbs_BSplineSurface]
        self.assertEqual(len(walls), 1)
        return walls[0]

    def check_rims(self, wall, axis, parts):
        surface = BRepAdaptor_Surface(wall)
        turns = {0.: 0., 1.: 0.}
        rims = 0
        for shape in unique(wall, TopAbs_EDGE):
            edge = TopoDS.Edge(shape)
            curve = BRepAdaptor_Curve(edge)
            if curve.GetType() != GeomAbs_Circle:
                continue
            rims += 1
            self.assertEqual(BRep_Tool.IsClosed_s(edge), parts == 1)
            circle = curve.Circle()
            center = circle.Location()
            self.assertLessEqual(hypot(center.X(), center.Y()), 1e-12)
            self.assertAlmostEqual(circle.Radius(), 1., delta=1e-12)

            pcurve = BRepAdaptor_Curve2d(edge, wall)
            lo, hi = pcurve.FirstParameter(), pcurve.LastParameter()
            places = [pcurve.Value(lo + (hi - lo) * i / 32).Coord() for i in range(33)]
            points = [surface.Value(*uv) for uv in places]
            for uv, point in zip(places, points):
                self.assertAlmostEqual(uv[1 - axis], places[0][1 - axis], delta=1e-12)
                self.assertAlmostEqual(point.Z(), center.Z(), delta=1e-12)
                self.assertAlmostEqual(hypot(point.X(), point.Y()), 1., delta=0.02)
            turns[center.Z()] += abs(places[-1][axis] - places[0][axis])
            # A whole turn comes back to its start by way of the far side.
            across = points[16] if parts == 1 else points[-1]
            self.assertGreater(points[0].Distance(across), 1.9)
            if parts == 1:
                self.assertLessEqual(points[0].Distance(points[-1]), 1e-12)
        self.assertEqual(rims, 2 * parts)
        self.assertEqual(turns, {0.: TURN, 1.: TURN})

    def check_boundary(self, wall, parts):
        """The one boundary closes in the wall's own parameters, use by use."""
        wires = unique(wall, TopAbs_WIRE)
        self.assertEqual(len(wires), 1)
        ends = []
        uses = TopoDS_Iterator(wires[0])
        while uses.More():
            edge = TopoDS.Edge(uses.Value())
            pcurve = BRepAdaptor_Curve2d(edge, wall)
            use = [pcurve.Value(t).Coord() for t in (pcurve.FirstParameter(), pcurve.LastParameter())]
            ends.append(use[::-1] if edge.Orientation() == TopAbs_REVERSED else use)
            uses.Next()
        self.assertEqual(len(ends), 2 * parts + 2)
        for before, after in zip(ends, ends[1:] + ends[:1]):
            for a, b in zip(before[1], after[0]):
                self.assertAlmostEqual(a, b, delta=1e-12)

    def test_a_wall_that_goes_round_keeps_its_rims_and_seam(self):
        with tempfile.TemporaryDirectory(prefix='catallax-winding-') as output:
            subprocess.run(['cargo', 'test', '--release', '--locked', '-p', 'catallax-import',
                            '--test', 'one_writer', 'a_spline_wall_that_goes_round_is_read_again'],
                           cwd=ROOT, env={**os.environ, 'CATALLAX_WINDING_STEP_DIR': output},
                           check=True)
            for axis, parts in ((0, 1), (1, 1), (0, 2)):
                with self.subTest(axis=axis, parts=parts):
                    split = 'true' if parts == 2 else 'false'
                    wall = self.wall(Path(output) / f'winding-{axis}-{split}.step')
                    self.check_rims(wall, axis, parts)
                    self.check_boundary(wall, parts)


if __name__ == '__main__':
    unittest.main()
