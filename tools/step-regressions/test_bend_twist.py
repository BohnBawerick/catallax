"""Bend and twist STEP read raw by OpenCASCADE, healing off.

The Rust test `bend_twist` writes the files. A twist keeps volume exactly
(its Jacobian determinant is one), and so does each bend here, because the
body's mid-plane is the neutral plane: the determinant u / radius averages to
one across a thickness centred on it. The probes sit where only the warped
shape has material, or where only the unwarped one has it.
"""
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.TopAbs import TopAbs_FACE, TopAbs_IN, TopAbs_OUT, TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.gp import gp_Pnt

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'tools/checks'))
from raw_step import raw_shapes


def count(shape, kind):
    walk = TopExp_Explorer(shape, kind)
    total = 0
    while walk.More():
        total += 1
        walk.Next()
    return total


def twisted(x, y, z, degrees):
    turn = math.radians(degrees) * z / 100
    return [x * math.cos(turn) - y * math.sin(turn), x * math.sin(turn) + y * math.cos(turn), z]


def bent(x, y, z):
    """The test's bend: axis z through the origin, toward +y, radius 20."""
    turn = -x / 20
    return [-y * math.sin(turn), y * math.cos(turn), z]


def bent_about_x(x, y, z, radius):
    """A bend about the x axis through the origin, toward +z."""
    turn = -y / radius
    return [x, -z * math.sin(turn), z * math.cos(turn)]


def bent_bar(x, y, z):
    """The bend of the twisted bar about an x axis 60 below its own."""
    return [x, (y + 60) * math.cos(z / 60) - 60, (y + 60) * math.sin(z / 60)]


# File name: volume, face count, probes.
CASES = {
    'twisted.step': (10 * 10 * 100, 6, [
        ([0, 0, 50], TopAbs_IN),
        # Half way along, the 90 degree twist has turned the square by 45
        # degrees: its corner diagonal lies on the x axis.
        ([6.5, 0, 50], TopAbs_IN),
        (twisted(4.5, 4.5, 50, 90), TopAbs_IN),
        ([4.5, 4.5, 50], TopAbs_OUT),
        ([8, 0, 50], TopAbs_OUT),
    ]),
    'twisted-edited.step': (10 * 10 * 100, 6, [
        ([0, 0, 50], TopAbs_IN),
        (twisted(4.5, 4.5, 50, 120), TopAbs_IN),
        (twisted(4.5, 4.5, 50, 90), TopAbs_OUT),
    ]),
    'bent.step': (30 * 2 * 20, 6, [
        ([0, 20, 10], TopAbs_IN),
        (bent(-10, 20, 10), TopAbs_IN),
        (bent(14, 20.9, 1), TopAbs_IN),
        # The unbent plate's end lies outside the bend's 21 mm outer radius.
        ([-10, 20, 10], TopAbs_OUT),
        ([0, 22, 10], TopAbs_OUT),
    ]),
    # A rod of radius 3 and height 40, 8 from the axis, twisted 15 degrees
    # over its height: at the top its centre has turned to 15 degrees.
    'twisted-rod.step': (math.pi * 9 * 40, 3, [
        ([8, 0, 1], TopAbs_IN),
        ([8 * math.cos(math.radians(15)), 8 * math.sin(math.radians(15)), 39], TopAbs_IN),
        ([8 * math.cos(math.radians(15)) + 2, 8 * math.sin(math.radians(15)) + 2, 39], TopAbs_IN),
        # The untwisted rod's top holds this point; the twisted one does not.
        ([10.5, -1.5, 39], TopAbs_OUT),
        ([0, 0, 20], TopAbs_OUT),
    ]),
    # A plate 30 by 20 by 2 with a hole of radius 3 through it at (0, 10),
    # bent about the x axis with its mid-plane z = 20 as the neutral plane.
    'bent-drilled.step': (30 * 20 * 2 - math.pi * 9 * 2, 7, [
        (bent_about_x(10, 2, 20, 20), TopAbs_IN),
        (bent_about_x(-14, 19, 20.9, 20), TopAbs_IN),
        (bent_about_x(4, 10, 20, 20), TopAbs_IN),
        # Inside the hole.
        (bent_about_x(0, 10, 20, 20), TopAbs_OUT),
        (bent_about_x(2, 11, 19.5, 20), TopAbs_OUT),
        # The unbent plate's far end.
        ([0, 19, 20], TopAbs_OUT),
    ]),
    # The twisted bar, bent about an x axis 60 below its own.
    'twisted-bent.step': (10 * 10 * 100, 6, [
        ([0, 0, 1], TopAbs_IN),
        # The bar's axis lands on the circle of radius 60 about (y, z) = (-60, 0).
        ([0, -60 + 60 * math.cos(50 / 60), 60 * math.sin(50 / 60)], TopAbs_IN),
        ([0, -60 + 60 * math.cos(99 / 60), 60 * math.sin(99 / 60)], TopAbs_IN),
        ([0, 0, 50], TopAbs_OUT),
    ]),
    # The same bar with all of it over y = 1 taken off its top 20 before the bend. A cut
    # bar is not centred on the neutral plane, so the volume is the integral of
    # (y + 60) / 60 over it.
    'twisted-cut-bent.step': (9163.621966, 8, [
        (bent_bar(0, 0, 50), TopAbs_IN),
        (bent_bar(0, 0.8, 90), TopAbs_IN),
        (bent_bar(0, 1.2, 90), TopAbs_OUT),
        (bent_bar(0, 1.2, 79), TopAbs_IN),
        ([0, 0, 90], TopAbs_OUT),
    ]),
    # The bar with a blind hole of radius 1.5 into its top, from (0, 1, 92) and leaning
    # by 20.8 degrees toward -y.
    'twisted-drilled-bent.step': (9940.064833, 8, [
        (bent_bar(0, 0, 50), TopAbs_IN),
        (bent_bar(0, 0, 90), TopAbs_IN),
        (bent_bar(0, 0, 95), TopAbs_OUT),
        (bent_bar(0, -2, 99.5), TopAbs_OUT),
        (bent_bar(0, 1.5, 99.5), TopAbs_IN),
    ]),
    # A prism 4 deep under the cubic Bezier arch from (0, 0) over (0, 4) and
    # (4, 4) to (4, 0). The arch is x = 12 t^2 - 8 t^3, y = 12 t (1 - t), so
    # the area under it is 288 times the integral of t^2 (1 - t)^2, 9.6.
    'twisted-arch.step': (9.6 * 4, 4, [
        ([2, 1, 0.1], TopAbs_IN),
        ([5, 5, 2], TopAbs_OUT),
    ]),
}


class BendTwistOracles(unittest.TestCase):
    def test_bent_and_twisted_solids_read_raw_as_valid_with_their_volume(self):
        with tempfile.TemporaryDirectory(prefix='catallax-bend-twist-') as directory:
            proof = Path(directory)
            environment = dict(os.environ)
            environment['CATALLAX_DEFORM_PROOF'] = str(proof)
            subprocess.run([
                'cargo', 'test', '--release', '-p', 'catallax-features', '--test', 'bend_twist',
                '--', '--nocapture',
            ], cwd=ROOT, env=environment, check=True, timeout=1200)
            for name, (volume, faces, probes) in CASES.items():
                with self.subTest(file=name):
                    shapes = raw_shapes(proof / name)
                    self.assertEqual(len(shapes), 1)
                    shape = shapes[0]
                    self.assertTrue(BRepCheck_Analyzer(shape).IsValid())
                    self.assertEqual(count(shape, TopAbs_SOLID), 1)
                    self.assertEqual(count(shape, TopAbs_FACE), faces)
                    properties = GProp_GProps()
                    error = BRepGProp.VolumePropertiesGK_s(
                        shape, properties, Eps=1e-10, OnlyClosed=True,
                    )
                    self.assertTrue(math.isfinite(error))
                    # Fitted faces lie within 1e-6 mm of the warp: under 1e-3
                    # mm^3 over these areas.
                    print(f'{name}: volume {properties.Mass()!r} mm^3, expected {volume}')
                    self.assertAlmostEqual(properties.Mass(), volume, delta=1e-3)
                    for point, expected in probes:
                        actual = BRepClass3d_SolidClassifier(shape, gp_Pnt(*point), 1e-7).State()
                        self.assertEqual(actual, expected, (name, point))


if __name__ == '__main__':
    unittest.main()
