"""A cut, a boss and patterns of a cut on a body with tolerant entities, read raw.

The Rust integration test builds each case as the application does: the owner's pocket with
its rim rolled at 1 mm, then the edit. It writes the body as numerical STEP,
and OpenCASCADE reads the file without TransferRoots, ShapeFix, sewing or
SameParameter. Each body has to be one valid solid. Its volume has to be its
source's, less or plus what OpenCASCADE finds the source and the tool have in
common.

The cases are those that build in
crates/catallax-features/tests/boolean_after_numerical_fillet.rs.
"""
import math
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

from OCP.BRepAlgoAPI import BRepAlgoAPI_Common
from OCP.BRepBuilderAPI import BRepBuilderAPI_Transform
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder
from OCP.STEPControl import STEPControl_Reader
from OCP.TopAbs import TopAbs_IN, TopAbs_OUT
from OCP.gp import gp_Ax1, gp_Ax2, gp_Dir, gp_Pnt, gp_Quaternion, gp_Trsf, gp_Vec

from check_numerical_step import raw_solid, volume

ROOT = Path(__file__).resolve().parents[2]
STEP_DIR = 'CATALLAX_TOLERANT_BOOLEAN_STEP_DIR'
LEVEL = ('1', '0', '0', '0')
# How far a volume may be from its reference, in cubic millimetres. The
# bodies' own tolerances are under 1e-5 mm on faces of a few hundred square
# millimetres, and OpenCASCADE's common part is built to its own 1e-7 mm.
VOLUME_MM3 = 1e-3
# Bodies whose edges lie farther off a face than the 1e-7 mm OpenCASCADE takes without a
# repair: the rod's rim here is 1.1e-7 mm over the flat. The file states 2e-7 mm, and the
# ordinary reader, which reads that, makes a valid solid of it.
LOOSE = {'a-circular-rim-just-clear-of-the-top-cuts'}


def numbers(values):
    return [float(value) for value in values]


def block(corner, size, rotation=LEVEL):
    w, x, y, z = numbers(rotation)
    length = math.sqrt(w * w + x * x + y * y + z * z)
    move = gp_Trsf()
    move.SetRotation(gp_Quaternion(x / length, y / length, z / length, w / length))
    move.SetTranslationPart(gp_Vec(*numbers(corner)))
    box = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), *numbers(size)).Shape()
    return BRepBuilderAPI_Transform(box, move, True).Shape()


def cylinder(radius, height, base, direction=(0, 0, 1)):
    axis = gp_Ax2(gp_Pnt(*numbers(base)), gp_Dir(*direction))
    return BRepPrimAPI_MakeCylinder(axis, float(radius), float(height)).Shape()


def moved(shape, vector, times):
    move = gp_Trsf()
    move.SetTranslation(gp_Vec(*[times * value for value in numbers(vector)]))
    return BRepBuilderAPI_Transform(shape, move, True).Shape()


def turned(shape, point, direction, degrees):
    move = gp_Trsf()
    move.SetRotation(gp_Ax1(gp_Pnt(*numbers(point)), gp_Dir(*numbers(direction))),
                     math.radians(degrees))
    return BRepBuilderAPI_Transform(shape, move, True).Shape()


def linear(tool, vector, count):
    return tuple(moved(tool, vector, k) for k in range(count))


def circular(tool, point, direction, angle, count):
    return tuple(turned(tool, point, direction, k * angle) for k in range(count))


def case(name, kind, *shapes, source='rounded', points=()):
    return name, source, kind, shapes, points


SLOT = block((20, -53, 40), (6, 7, 30))
PARALLEL = cylinder(2, 1, (-12, -63, 62))
PARALLEL_POINTS = (((-11.5, -63.5, 62.5), False), ((-9.0, -65.0, 62.5), True))
CASES = [
    case('cut', 'subtract', SLOT),
    case('far-subtraction', 'subtract', block((100, 0, 0), (2, 2, 2))),
    case('shallow-cutter-miss', 'subtract',
         points=(((-10, -20.01, 59.9999), True), ((-10, -20.01, 60.0002), False))),
    case('contained-union', 'union', block((-8, -69, 57), (1, 59, 2))),
    case('long-narrow-cylinder', 'subtract', cylinder(0.0005, 60, (-40, -10, 15), (0, -1, 0)),
         points=tuple(((-39.99975, y, z), inside)
                      for y in (-10.01, -69.99)
                      for z, inside in ((15, False), (15.001, True)))),
    case('boss', 'union', block((-8, -45, 55), (12, 5, 8))),
    case('standing-boss', 'union', block((-12, -70, 60), (6, 10, 6))),
    case('level-with-the-floor', 'subtract', block((2, -55, 25), (6, 10, 45))),
    case('flush-cut', 'subtract', block((-12, -70, 54), (6, 10, 6))),
    case('offset-round-boss', 'union', cylinder(3.0001, 5, (-9.001, -65.002, 60))),
    case('round-boss', 'union', cylinder(3, 5, (-9, -65, 60))),
    case('flush-cut-clears-round-boss-rim', 'subtract', cylinder(1, 2, (-4.99995, -65, 58)),
         source='round-boss', points=(((-4.99995, -65, 59), False), ((-9, -65, 62), True))),
    case('tall-round-boss', 'union', cylinder(3, 8000, (-9, -65, 60))),
    case('long-parallel-cylinder', 'subtract', cylinder(0.0005, 7998, (-7.2, -62.6, 61)),
         source='tall-round-boss', points=tuple(((x, y, z), inside)
                                             for z in (61.01, 8058.99)
                                             for x, y, inside in ((-7.20015, -62.6002, False),
                                                                  (-7.2006, -62.6008, True)))),
    case('long-parallel-miss', 'subtract', cylinder(0.0005, 7998, (-7.1996994, -62.5995992, 61)),
         source='tall-round-boss'),
    case('linear-pattern', 'subtract', *linear(SLOT, (-10, 0, 0), 2)),
    case('circular-pattern', 'subtract',
         *circular(block((18, -53, 55), (3, 7, 8)), (15, 0, 35), (0, 1, 0), 15, 2)),
    case('sliver', 'subtract',
         block((18.035857804, -51.915919192, 62.396912170), (12, 8, 3),
               (0.912267237, -0.387554629, 0.132551490, 0))),
    case('close-flush-pattern', 'subtract',
         *linear(block((-12, -70, 54), (2, 10, 6)), (2.005, 0, 0), 3)),
    case('narrow-cut', 'subtract', block((-12, -70, 54), (0.0002, 10, 12))),
    case('boss-after-slot', 'union', block((-12, -70, 60), (6, 10, 6)), source='cut'),
    case('hole-after-slot', 'subtract', cylinder(3, 78, (-25, 1, 15), (0, -1, 0)), source='cut'),
    case('a-second-cut-crosses-fitted-slot-edges', 'subtract',
         block((19, -52, 59), (2, 4, 5)), source='cut'),
    case('a-flush-tool-clears-a-near-parallel-boundary', 'subtract',
         block((-14.9999, -70, 54), (6, 10, 6))),
    case('small-closed-circular-section', 'subtract', cylinder(0.0001, 2, (-9, -65, 58.01)),
         points=(((-9, -65, 59), False), ((-8.9998, -65, 59), True),
                 ((-9, -65, 58.02), False), ((-9, -65, 58.00), True))),
    case('a-circular-rim-just-clear-of-the-top-cuts', 'subtract',
         cylinder(3, 2, (-9, -65, 58.00000011))),
    case('a-cut-along-a-cylinder-chart-ruling-builds', 'subtract',
         block((-13, -65, 62), (2, 1, 1)), source='round-boss'),
    case('cutter-crosses-the-boss-rim-at-a-chart-vertex', 'subtract',
         block((-13, -65, 64), (2, 1, 2)), source='round-boss'),
    case('cutter-clears-finite-boss-rim', 'subtract', source='cutter-crosses-the-boss-rim-at-a-chart-vertex'),
    case('block-clears-finite-boss-rim', 'subtract', source='cutter-crosses-the-boss-rim-at-a-chart-vertex'),
    case('radial-notches-cross-fixed-cylinder-charts', 'subtract',
         *circular(block((-11.05, -62.951923789, 62), (1.1, 1.1, 1)),
                   (-9, -65, 60), (0, 0, 1), 30, 5), source='round-boss'),
    case('parallel-cutter', 'subtract', PARALLEL, source='round-boss', points=PARALLEL_POINTS),
    case('parallel-cutter-coincident-rulings', 'subtract', PARALLEL,
         source='round-boss', points=PARALLEL_POINTS),
    case('coaxial-disk', 'union', cylinder(4, 1, (-9, -65, 62)), source='round-boss'),
    case('disjoint-coaxial-cylinders-stay-clear', 'subtract', cylinder(3, 5, (-9, -65, 65.01)),
         source='round-boss'),
    case('concentric-boss', 'union', cylinder(2.999, 2, (-9, -65, 65)), source='round-boss'),
    case('concentric-cut', 'subtract', cylinder(2.999, 4, (-9, -65, 62)), source='round-boss'),
    case('pin-by-the-rim', 'subtract', block((-6.243, -63.859, 64), (0.002, 0.002, 1)),
         source='round-boss', points=(((-6.242, -63.858, 64.5), False),
                                     ((-6.25, -63.858, 64.5), True))),
]


def read(path):
    reader = STEPControl_Reader()
    reader.ReadFile(str(path))
    reader.TransferRoots()
    return reader.OneShape()


def reference(source, kind, shapes):
    total = volume(source)
    for shape in shapes:
        common = BRepAlgoAPI_Common(source, shape)
        assert common.IsDone(), 'OpenCASCADE built no common part'
        shared = volume(common.Shape())
        total += volume(shape) - shared if kind == 'union' else -shared
    return total


class TolerantBooleanTests(unittest.TestCase):
    def test_every_edit_of_the_rounded_pocket_reads_raw_as_the_expected_solid(self):
        with tempfile.TemporaryDirectory(prefix='catallax-tolerant-boolean-') as temporary:
            subprocess.run(
                ['cargo', 'test', '--locked', '--release', '-p', 'catallax-features',
                 '--test', 'boolean_after_numerical_fillet'],
                cwd=ROOT, env={**os.environ, STEP_DIR: temporary}, check=True,
            )
            self.check_solids(Path(temporary))

    def check_solids(self, directory):
        solids = {}
        for name, source, kind, shapes, points in [case('rounded', None, source=None), *CASES]:
            with self.subTest(case=name):
                solid = raw_solid(directory / f'{name}.step')
                solids[name] = solid
                judged = read(directory / f'{name}.step') if name in LOOSE else solid
                self.assertTrue(BRepCheck_Analyzer(judged).IsValid())
                if source is not None:
                    expected = reference(solids[source], kind, shapes)
                    self.assertAlmostEqual(volume(solid), expected, delta=VOLUME_MM3)
                for point, inside in points:
                    found = BRepClass3d_SolidClassifier(solid, gp_Pnt(*point), 1e-7).State()
                    self.assertEqual(found, TopAbs_IN if inside else TopAbs_OUT, point)


if __name__ == '__main__':
    unittest.main()
