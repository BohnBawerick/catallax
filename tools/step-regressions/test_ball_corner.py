"""Three equal rounds at a block corner close with one exact ball patch.

The corner face is one face on the exact sphere of the ball that touches the
three block faces. Its three edges are the quarter circles it shares with the
three cylindrical strips. These checks read the recipe answer's STEP file with
OpenCASCADE's raw translator, without healing, and compare its volume with the
closed form.
"""
from fractions import Fraction
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.GeomAbs import GeomAbs_Circle, GeomAbs_Cylinder, GeomAbs_Plane, GeomAbs_Sphere
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_IN, TopAbs_OUT
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Pnt

from test_loopless_faces import BINARY, DRIVER, ROOT, unique
from test_partial_periodic_trims import converged_volume

sys.path.insert(0, str(ROOT / 'tools/checks'))
from raw_step import raw_shapes  # noqa: E402

FIXTURE = ROOT / 'crates/catallax-features/tests/fixtures/trihedral-corner.json'
APPLICATION = 20_000_000
# The quaternion (1,2,3,4) as an exact rotation matrix, and its translation.
RQ = ((Fraction(-2, 3), Fraction(2, 15), Fraction(11, 15)),
      (Fraction(2, 3), Fraction(-1, 3), Fraction(2, 3)),
      (Fraction(1, 3), Fraction(14, 15), Fraction(2, 15)))
SHIFT = (7, 11, -13)


def corner(radius):
    recipe = json.loads(FIXTURE.read_text())
    recipe['steps'][1]['radius'] = radius
    return recipe


def placed(radius):
    recipe = corner(radius)
    recipe['steps'][0]['pose'] = {'rotation': ['1', '2', '3', '4'],
                                  'translation': [str(value) for value in SHIFT]}
    return recipe


def rounded_block(radius):
    recipe = corner(radius)
    recipe['name'] = 'Block with every edge rounded'
    recipe['steps'][1]['edges'] = 'all'
    return recipe


def identity(point):
    return tuple(Fraction(value) for value in point)


def moved(point):
    return tuple(sum(entry * Fraction(value) for entry, value in zip(row, point)) + offset
                 for row, offset in zip(RQ, SHIFT))


def closed_volume(radius, edges, length, corners):
    """The block less each strip's corner square outside its quarter disc,
    less each corner cube outside its ball octant."""
    r = float(Fraction(radius))
    return (1000 - edges * length * r * r * (1 - math.pi / 4)
            - corners * r ** 3 * (1 - math.pi / 6))


def diagonal(t):
    return (t, t, t)


def ball_points(radius):
    """Points on the block diagonal just inside and outside the ball at the
    10,10,10 corner, and either side of the strip between two rounds."""
    r = Fraction(radius)
    centre = 10 - r
    # The diagonal leaves the ball at centre + r / sqrt(3).
    reach = centre + r / Fraction(1732051, 1000000)
    return [(diagonal(reach - Fraction(1, 20)), TopAbs_IN),
            (diagonal(reach + Fraction(1, 20)), TopAbs_OUT),
            ((centre + r * Fraction(3, 5), centre + r * Fraction(3, 5), 5), TopAbs_IN),
            ((centre + r * Fraction(3, 4), centre + r * Fraction(3, 4), 5), TopAbs_OUT),
            (diagonal(5), TopAbs_IN),
            (diagonal(Fraction(-1, 10)), TopAbs_OUT)]


CASES = [
    # name, recipe, radius, rounded edges, rounded corners, map, faces
    ('radius-2', corner('2'), '2', 3, 1, identity, {GeomAbs_Plane: 6, GeomAbs_Cylinder: 3,
                                                    GeomAbs_Sphere: 1}),
    ('radius-3/2', corner('3/2'), '3/2', 3, 1, identity,
     {GeomAbs_Plane: 6, GeomAbs_Cylinder: 3, GeomAbs_Sphere: 1}),
    ('placed-radius-2', placed('2'), '2', 3, 1, moved,
     {GeomAbs_Plane: 6, GeomAbs_Cylinder: 3, GeomAbs_Sphere: 1}),
    ('every-edge-radius-1', rounded_block('1'), '1', 12, 8, identity,
     {GeomAbs_Plane: 6, GeomAbs_Cylinder: 12, GeomAbs_Sphere: 8}),
]


def kinds(shape):
    found = {}
    for face in unique(shape, TopAbs_FACE):
        kind = BRepAdaptor_Surface(TopoDS.Face(face)).GetType()
        found[kind] = found.get(kind, 0) + 1
    return found


class BallCorner(unittest.TestCase):
    def run_case(self, proof, name, recipe):
        path = proof / (name.replace('/', '-') + '.json')
        path.write_text(json.dumps(recipe, indent=2) + '\n')
        output = proof / name.replace('/', '-')
        subprocess.run([sys.executable, str(DRIVER), 'run', str(path), '--source', 'recipe',
                        '--binary', str(BINARY), '--out', str(output), '--workers', '1',
                        '--max-work', str(APPLICATION), '--fresh', '--json'],
                       check=True, capture_output=True, text=True)
        case = json.loads((output / 'run.json').read_text())['cases'][0]
        return Path(case['path']), case['response']

    def assert_ball_patches(self, shape, radius, corners, at):
        """Each sphere face is the whole sector of one ball: one loop of three
        quarter circles of the ball radius, each shared with a cylinder."""
        r = float(Fraction(radius))
        spheres = [TopoDS.Face(face) for face in unique(shape, TopAbs_FACE)
                   if BRepAdaptor_Surface(TopoDS.Face(face)).GetType() == GeomAbs_Sphere]
        self.assertEqual(len(spheres), corners)
        for face in spheres:
            self.assertTrue(BRepCheck_Analyzer(face).IsValid())
            sphere = BRepAdaptor_Surface(face).Sphere()
            self.assertAlmostEqual(sphere.Radius(), r, delta=1e-12)
            edges = unique(face, TopAbs_EDGE)
            self.assertEqual(len(edges), 3)
            for edge in edges:
                curve = BRepAdaptor_Curve(TopoDS.Edge(edge))
                self.assertEqual(curve.GetType(), GeomAbs_Circle)
                self.assertAlmostEqual(curve.Circle().Radius(), r, delta=1e-12)
                self.assertAlmostEqual(curve.LastParameter() - curve.FirstParameter(),
                                       math.pi / 2, delta=1e-12)
        if corners == 1:
            centre = sphere.Location()
            expected = at((10 - Fraction(radius),) * 3)
            for found, want in zip((centre.X(), centre.Y(), centre.Z()), expected):
                self.assertAlmostEqual(found, float(want), delta=1e-12)

    def test_block_corner_rounds_import_raw_with_one_ball_patch(self):
        with tempfile.TemporaryDirectory(prefix='catallax-ball-corner-') as temporary:
            proof = Path(os.environ.get('CATALLAX_BALL_CORNER_PROOF', temporary))
            proof.mkdir(parents=True, exist_ok=True)
            rows = []
            for name, recipe, radius, edges, corners, at, faces in CASES:
                with self.subTest(name=name):
                    directory, response = self.run_case(proof, name, recipe)
                    manifest = response['manifest']
                    self.assertEqual(manifest['status'], 'answered', manifest)
                    self.assertTrue(manifest['exact'])
                    self.assertEqual(manifest['marks'], [])
                    self.assertEqual(manifest['step']['approximated_curves'], 0)
                    self.assertLessEqual(response['work']['used'], APPLICATION)
                    shapes = raw_shapes(directory / 'answer.step')
                    self.assertEqual(len(shapes), 1)
                    shape = shapes[0]
                    self.assertTrue(BRepCheck_Analyzer(shape).IsValid())
                    for face in unique(shape, TopAbs_FACE):
                        self.assertTrue(BRepCheck_Analyzer(face).IsValid())
                    self.assertEqual(kinds(shape), faces)
                    self.assert_ball_patches(shape, radius, corners, at)
                    volume, spread = converged_volume(shape)
                    expected = closed_volume(radius, edges, 10 - 2 * float(Fraction(radius))
                                             if corners == 8 else 10 - float(Fraction(radius)),
                                             corners)
                    self.assertAlmostEqual(volume, expected, delta=1e-7)
                    points = ball_points(radius) if corners == 1 else [
                        (diagonal(Fraction(1, 2)), TopAbs_IN),
                        (diagonal(Fraction(2, 5)), TopAbs_OUT),
                        (diagonal(Fraction(19, 2)), TopAbs_IN),
                        (diagonal(Fraction(48, 5)), TopAbs_OUT)]
                    for point, state in points:
                        probe = gp_Pnt(*(float(value) for value in at(point)))
                        self.assertEqual(
                            BRepClass3d_SolidClassifier(shape, probe, 1e-7).State(), state,
                            (name, point))
                    rows.append({'case': name, 'raw_valid': True,
                                 'faces': {'plane': faces[GeomAbs_Plane],
                                           'cylinder': faces[GeomAbs_Cylinder],
                                           'sphere': faces[GeomAbs_Sphere]},
                                 'volume_mm3': volume, 'integration_spread': spread,
                                 'closed_form_mm3': expected,
                                 'work_used': response['work']['used']})
            (proof / 'ball-corner.json').write_text(json.dumps(rows, indent=2) + '\n')


if __name__ == '__main__':
    unittest.main()
