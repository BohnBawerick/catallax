"""Shells and an inward offset of a Bezier arch prism, read raw.

The prism is the arch of crates/catallax-features/tests/fixtures/spline-cap-shell.json:
a cubic Bezier from (0, 0) over (0, 4) and (4, 4) to (4, 0), closed by its base
and extruded 4 along z. Its section is convex, so the material farther than t
from its sides is the section eroded by t: bounded by the arch's inward
offset, trimmed where it meets the base's offset y = t. Catallax fits that
offset and builds the result as a numerical body.

The verifier builds each recipe through its fitted route and writes numerical
STEP. OpenCASCADE reads it without healing. The reference volumes integrate
the exact offset curve in binary64 here, sharing nothing with Catallax. Points
on each fitted wall must lie t from the arch face, by OpenCASCADE's own
distance.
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

from OCP.BRepAdaptor import BRepAdaptor_Surface
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.GeomAbs import GeomAbs_BSplineSurface, GeomAbs_Plane
from OCP.TopAbs import TopAbs_FACE, TopAbs_IN, TopAbs_OUT, TopAbs_SHELL
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Pnt

from check_numerical_step import raw_solid
from test_loopless_faces import BINARY, DRIVER, ROOT, unique
from test_partial_periodic_trims import converged_volume

APPLICATION = 20_000_000
HEIGHT = 4.0
THICKNESS = 0.5
ARCH = ((0.0, 0.0), (0.0, 4.0), (4.0, 4.0), (4.0, 0.0))
# The fitted walls are within 1e-6 mm of the exact offset over about 30
# square millimetres of wall, which moves the volume by at most 3e-5 mm3.
VOLUME_MM3 = 1e-4
TARGET_MM = Fraction(1, 1_000_000)


def arch(s):
    t = 1.0 - s
    weights = (t * t * t, 3 * t * t * s, 3 * t * s * s, s * s * s)
    return tuple(sum(w * p[i] for w, p in zip(weights, ARCH)) for i in range(2))


def arch_tangent(s):
    t = 1.0 - s
    weights = (t * t, 2 * t * s, s * s)
    steps = [(ARCH[i + 1][0] - ARCH[i][0], ARCH[i + 1][1] - ARCH[i][1]) for i in range(3)]
    return tuple(3 * sum(w * d[i] for w, d in zip(weights, steps)) for i in range(2))


def arch_second(s):
    a, b = [tuple(ARCH[i + 2][k] - 2 * ARCH[i + 1][k] + ARCH[i][k] for k in range(2))
            for i in range(2)]
    return tuple(6 * ((1 - s) * a[k] + s * b[k]) for k in range(2))


def offset(s):
    """The arch moved THICKNESS along its inward normal: right of its travel."""
    x, y = arch(s)
    dx, dy = arch_tangent(s)
    length = math.hypot(dx, dy)
    return x + THICKNESS * dy / length, y - THICKNESS * dx / length


def offset_tangent(s):
    dx, dy = arch_tangent(s)
    ex, ey = arch_second(s)
    length = math.hypot(dx, dy)
    along = (dx * ex + dy * ey) / length ** 3
    # The normal is (dy, -dx) / length; differentiate it.
    nx = ey / length - dy * along
    ny = -ex / length + dx * along
    return dx + THICKNESS * nx, dy + THICKNESS * ny


def root(f, lo, hi):
    for _ in range(200):
        middle = (lo + hi) / 2
        if (f(lo) < 0) == (f(middle) < 0):
            lo = middle
        else:
            hi = middle
    return (lo + hi) / 2


GAUSS = [(-0.9061798459386640, 0.2369268850561891), (-0.5384693101056831, 0.4786286704993665),
         (0.0, 0.5688888888888889), (0.5384693101056831, 0.4786286704993665),
         (0.9061798459386640, 0.2369268850561891)]


def green(curve, tangent, lo, hi, pieces=2000):
    """Half the integral of x dy - y dx along a curve, by composite Gauss."""
    total = 0.0
    width = (hi - lo) / pieces
    for k in range(pieces):
        a = lo + k * width
        for x, w in GAUSS:
            s = a + width * (x + 1) / 2
            (px, py), (dx, dy) = curve(s), tangent(s)
            total += w * width / 2 * (px * dy - py * dx)
    return total / 2


def areas():
    # The arch runs clockwise round the section; its base closes it on y = 0.
    section = -green(arch, arch_tangent, 0.0, 1.0)
    start = root(lambda s: offset(s)[1] - THICKNESS, 0.0, 0.5)
    end = root(lambda s: offset(s)[1] - THICKNESS, 0.5, 1.0)
    a, b = offset(start), offset(end)
    # The offset runs clockwise too, and the line y = THICKNESS from its end
    # back to its start closes it.
    eroded = -(green(offset, offset_tangent, start, end) - THICKNESS * (a[0] - b[0]) / 2)
    return section, eroded


def arch_distance(x, y):
    """The distance from a section point to the arch: dense samples, then a
    ternary search round the nearest."""
    def far(s):
        p = arch(s)
        return math.hypot(p[0] - x, p[1] - y)
    count = 2000
    best = min(range(count + 1), key=lambda i: far(i / count)) / count
    lo, hi = max(best - 1 / count, 0.0), min(best + 1 / count, 1.0)
    for _ in range(100):
        a, b = lo + (hi - lo) / 3, hi - (hi - lo) / 3
        if far(a) < far(b):
            hi = b
        else:
            lo = a
    return far((lo + hi) / 2)


def recipe(last):
    source = ROOT / 'crates/catallax-features/tests/fixtures/spline-cap-shell.json'
    document = json.loads(source.read_text())
    document['steps'][2] = last
    return document


def shell(open_roles):
    return recipe({'id': 'shell', 'op': 'shell', 'body': 'stock',
                   'open': [{'face': {'step': 'stock', 'role': role}} for role in open_roles],
                   'thickness': '1/2'})


SECTION, ERODED = areas()

# name, recipe, volume, plane and spline faces, fitted walls, material
CASES = [
    ('open-end', shell(['end']), SECTION * HEIGHT - ERODED * (HEIGHT - THICKNESS), 5, 2,
     [((2, 1.5, 2), TopAbs_OUT), ((2, 2.8, 2), TopAbs_IN), ((2, 0.25, 2), TopAbs_IN),
      ((2, 1.5, 0.25), TopAbs_IN), ((2, 1.5, 3.9), TopAbs_OUT), ((2, 3.2, 2), TopAbs_OUT)]),
    ('open-caps', shell(['start', 'end']), (SECTION - ERODED) * HEIGHT, 4, 2,
     [((2, 1.5, 2), TopAbs_OUT), ((2, 2.8, 2), TopAbs_IN), ((2, 1.5, 0.25), TopAbs_OUT)]),
    ('inset', recipe({'id': 'shell', 'op': 'offset', 'body': 'stock', 'distance': '-1/2'}),
     ERODED * (HEIGHT - 2 * THICKNESS), 3, 1,
     [((2, 1.5, 2), TopAbs_IN), ((2, 2.8, 2), TopAbs_OUT), ((2, 1.5, 0.25), TopAbs_OUT),
      ((2, 1.5, 3.6), TopAbs_OUT)]),
]


def kinds(shape):
    found = {}
    for face in unique(shape, TopAbs_FACE):
        kind = BRepAdaptor_Surface(TopoDS.Face(face)).GetType()
        found[kind] = found.get(kind, 0) + 1
    return found


def grid(face):
    surface = BRepAdaptor_Surface(face)
    u0, u1 = surface.FirstUParameter(), surface.LastUParameter()
    v0, v1 = surface.FirstVParameter(), surface.LastVParameter()
    for i in range(25):
        for j in range(5):
            yield surface.Value(u0 + (u1 - u0) * i / 24, v0 + (v1 - v0) * j / 4)


def distance(a, b):
    measure = BRepExtrema_DistShapeShape(a, b)
    assert measure.IsDone()
    return measure.Value()


class SplinePrismShells(unittest.TestCase):
    def test_fitted_shells_and_inset_read_raw_with_the_eroded_section(self):
        with tempfile.TemporaryDirectory(prefix='catallax-spline-shell-') as temporary:
            proof = Path(os.environ.get('CATALLAX_SPLINE_SHELL_PROOF', temporary))
            proof.mkdir(parents=True, exist_ok=True)
            rows = []
            for name, request, expected, planes, splines, material in CASES:
                with self.subTest(name=name):
                    path = proof / (name + '.json')
                    path.write_text(json.dumps(request, indent=2) + '\n')
                    output = proof / name
                    subprocess.run([sys.executable, str(DRIVER), 'run', str(path),
                                    '--source', 'recipe', '--binary', str(BINARY),
                                    '--out', str(output), '--workers', '1',
                                    '--max-work', str(APPLICATION), '--fresh', '--json'],
                                   check=True, capture_output=True, text=True)
                    case = json.loads((output / 'run.json').read_text())['cases'][0]
                    response = case['response']
                    manifest = response['manifest']
                    self.assertEqual(manifest['status'], 'answered', manifest)
                    self.assertFalse(manifest['exact'])
                    bounds = manifest['numerical']['offset']['face_upper_mm']
                    # The fitted arch wall and the base's offset wall.
                    self.assertEqual(len(bounds), 2)
                    self.assertTrue(all(Fraction(b) <= TARGET_MM for b in bounds.values()), bounds)
                    shape = raw_solid(Path(case['path']) / 'answer.step')
                    self.assertTrue(BRepCheck_Analyzer(shape).IsValid())
                    self.assertEqual(len(unique(shape, TopAbs_SHELL)), 1)
                    found = kinds(shape)
                    self.assertEqual(found.get(GeomAbs_Plane, 0), planes, found)
                    self.assertEqual(found.get(GeomAbs_BSplineSurface, 0), splines, found)
                    volume, spread = converged_volume(shape)
                    self.assertAlmostEqual(volume, expected, delta=VOLUME_MM3)
                    for point, state in material:
                        self.assertEqual(
                            BRepClass3d_SolidClassifier(shape, gp_Pnt(*point), 1e-7).State(),
                            state, (name, point))
                    # Each spline face is the kept arch or a fitted wall: a
                    # grid of its points lies 0 or THICKNESS from the arch.
                    faces = [TopoDS.Face(f) for f in unique(shape, TopAbs_FACE)
                             if BRepAdaptor_Surface(TopoDS.Face(f)).GetType()
                             == GeomAbs_BSplineSurface]
                    kept = [all(arch_distance(p.X(), p.Y()) < 1e-9 for p in grid(f))
                            for f in faces]
                    self.assertEqual(kept.count(True), splines - 1)
                    outer = next((f for f, k in zip(faces, kept) if k), None)
                    largest = 0.0
                    for face, k in zip(faces, kept):
                        if not k:
                            largest = max(largest, self.off_arch(face, outer))
                    rows.append({'case': name, 'raw_valid': True, 'volume_mm3': volume,
                                 'reference_mm3': expected, 'integration_spread': spread,
                                 'largest_wall_error_mm': largest,
                                 'stated_bounds_mm': {k: float(Fraction(b)) for k, b in bounds.items()},
                                 'work_used': response['work']['used']})
            (proof / 'spline-shells.json').write_text(json.dumps(rows, indent=2) + '\n')

    def off_arch(self, face, outer):
        """The largest gap between THICKNESS and the distance from the arch,
        measured by OpenCASCADE to the kept arch face where the body has one."""
        largest = 0.0
        for p in grid(face):
            if outer is not None:
                d = distance(BRepBuilderAPI_MakeVertex(p).Vertex(), outer)
            else:
                d = arch_distance(p.X(), p.Y())
            largest = max(largest, abs(d - THICKNESS))
            self.assertLess(abs(d - THICKNESS), 1e-5, (p.X(), p.Y(), p.Z()))
        return largest


if __name__ == '__main__':
    unittest.main()
