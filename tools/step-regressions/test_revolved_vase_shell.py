"""The 2 mm shell of a vase turned from a Bezier profile, read by OpenCASCADE.

The vase is crates/catallax-features/tests/fixtures/bezier-revolution/vase-shell.json:
six cubic spans from the axis at (0, 0) to (6, 46), closed by a flat top, turned
about the y axis and shelled 2 mm with the top opened. The nearest point of a
surface of revolution lies in the point's own half plane, so the cavity is the
turn of the region 2 mm inside the profile's spans, cut by the axis and by the
top plane. Catallax fits that offset and builds the result as a numerical body.

The verifier builds the recipe through its fitted route and writes numerical
STEP. Both the vase's bottom and the cavity's bottom are cone points on the
axis. STEP has no degenerate edge, and OpenCASCADE's raw translator makes none,
so a face that closes at a pole comes back with an open parameter loop.
BRepCheck refuses such a face where the gap falls at the loop's wrap, as it
refuses OpenCASCADE's own export of a cone read raw, and the raw volume of these
spline faces is wrong. So the checks read the file with OpenCASCADE's normal
translator, which adds the degenerate edges, and record what the raw
translator gives beside them. The reference volume integrates the
exact profile and its exact offset in binary64 here, sharing nothing with
Catallax.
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
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPControl import STEPControl_Reader
from OCP.TopAbs import TopAbs_FACE, TopAbs_IN, TopAbs_OUT, TopAbs_SHELL, TopAbs_SOLID
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Pnt

from check_numerical_step import raw_solid
from test_loopless_faces import BINARY, DRIVER, ROOT, unique
from test_partial_periodic_trims import converged_volume

APPLICATION = 100_000_000
THICKNESS = 2.0
TOP = 46.0
FIXTURE = ROOT / 'crates/catallax-features/tests/fixtures/bezier-revolution/vase-shell.json'
# The fitted cavity is within 1e-6 mm of the exact offset over about 5,000
# square millimetres, which moves the volume by at most 5e-3 mm3.
VOLUME_MM3 = 5e-3
TARGET_MM = Fraction(1, 1_000_000)


def spans():
    document = json.loads(FIXTURE.read_text())
    out, start = [], (0.0, 0.0)
    for segment in document['steps'][0]['loops'][0]:
        if segment['kind'] != 'bezier':
            continue
        controls = [tuple(float(v) for v in p) for p in segment['controls']]
        end = tuple(float(v) for v in segment['to'])
        out.append((start, controls[0], controls[1], end))
        start = end
    return out


WALL = spans()


def at(span, s):
    t = 1.0 - s
    weights = (t * t * t, 3 * t * t * s, 3 * t * s * s, s * s * s)
    return tuple(sum(w * p[i] for w, p in zip(weights, span)) for i in range(2))


def tangent(span, s):
    t = 1.0 - s
    weights = (t * t, 2 * t * s, s * s)
    steps = [(span[i + 1][0] - span[i][0], span[i + 1][1] - span[i][1]) for i in range(3)]
    return tuple(3 * sum(w * d[i] for w, d in zip(weights, steps)) for i in range(2))


def second(span, s):
    a, b = [tuple(span[i + 2][k] - 2 * span[i + 1][k] + span[i][k] for k in range(2))
            for i in range(2)]
    return tuple(6 * ((1 - s) * a[k] + s * b[k]) for k in range(2))


def offset(span, s):
    """The profile moved THICKNESS to the left of its travel, into the material."""
    x, y = at(span, s)
    dx, dy = tangent(span, s)
    length = math.hypot(dx, dy)
    return x - THICKNESS * dy / length, y + THICKNESS * dx / length


def offset_tangent(span, s):
    dx, dy = tangent(span, s)
    ex, ey = second(span, s)
    length = math.hypot(dx, dy)
    along = (dx * ex + dy * ey) / length ** 3
    # The normal is (-dy, dx) / length; differentiate it.
    nx = -ey / length + dy * along
    ny = ex / length - dx * along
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


def turned(curve, derivative, lo, hi, pieces=2000):
    """pi times the integral of x^2 dy along a curve, by composite Gauss."""
    total = 0.0
    width = (hi - lo) / pieces
    for k in range(pieces):
        a = lo + k * width
        for x, w in GAUSS:
            s = a + width * (x + 1) / 2
            total += w * width / 2 * curve(s)[0] ** 2 * derivative(s)[1]
    return math.pi * total


def reference():
    body = sum(turned(lambda s, c=c: at(c, s), lambda s, c=c: tangent(c, s), 0.0, 1.0)
               for c in WALL)
    first, last = WALL[0], WALL[-1]
    # The cavity leaves the axis on the first span's offset and reaches the
    # top plane on the last span's.
    start = root(lambda s: offset(first, s)[0], 0.0, 0.5)
    end = root(lambda s: offset(last, s)[1] - TOP, 0.0, 1.0)
    cavity = 0.0
    for k, c in enumerate(WALL):
        lo = start if k == 0 else 0.0
        hi = end if k == len(WALL) - 1 else 1.0
        cavity += turned(lambda s, c=c: offset(c, s), lambda s, c=c: offset_tangent(c, s), lo, hi)
    return body - cavity, offset(first, start), offset(last, end)


VOLUME, BOTTOM, RIM = reference()


def wall_distance(x, y):
    """The distance from a meridian point to the profile's spans: dense
    samples, then a ternary search round the nearest."""
    best = math.inf
    for c in WALL:
        def far(s, c=c):
            p = at(c, s)
            return math.hypot(p[0] - x, p[1] - y)
        count = 2000
        start = min(range(count + 1), key=lambda i: far(i / count)) / count
        lo, hi = max(start - 1 / count, 0.0), min(start + 1 / count, 1.0)
        for _ in range(100):
            a, b = lo + (hi - lo) / 3, hi - (hi - lo) / 3
            if far(a) < far(b):
                hi = b
            else:
                lo = a
        best = min(best, far((lo + hi) / 2))
    return best


def healed(path):
    reader = STEPControl_Reader()
    assert reader.ReadFile(str(path)) == IFSelect_RetDone
    reader.TransferRoots()
    return reader.OneShape()


def grid(face):
    surface = BRepAdaptor_Surface(face)
    u0, u1 = surface.FirstUParameter(), surface.LastUParameter()
    v0, v1 = surface.FirstVParameter(), surface.LastVParameter()
    for i in range(1, 24):
        for j in range(4):
            yield surface.Value(u0 + (u1 - u0) * i / 24, v0 + (v1 - v0) * j / 4)


# Points in the meridian plane z = 0, the axis along y.
MATERIAL = [((21.9, 20.0, 0.0), TopAbs_IN), ((19.0, 20.0, 0.0), TopAbs_OUT),
            ((23.5, 20.0, 0.0), TopAbs_OUT), ((0.0, 1.0, 0.0), TopAbs_IN),
            ((0.0, 3.0, 0.0), TopAbs_OUT), ((0.0, -0.5, 0.0), TopAbs_OUT),
            ((5.0, 45.5, 0.0), TopAbs_IN), ((3.0, 45.5, 0.0), TopAbs_OUT),
            ((5.0, 46.5, 0.0), TopAbs_OUT), ((0.0, 20.0, 21.9), TopAbs_IN)]


class RevolvedVaseShell(unittest.TestCase):
    def test_fitted_cavity_reads_as_one_solid_with_the_reference_volume(self):
        with tempfile.TemporaryDirectory(prefix='catallax-vase-shell-') as temporary:
            proof = Path(os.environ.get('CATALLAX_REVOLVED_SHELL_PROOF', temporary))
            proof.mkdir(parents=True, exist_ok=True)
            output = proof / 'vase-shell'
            subprocess.run([sys.executable, str(DRIVER), 'run', str(FIXTURE),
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
            # One fitted cavity wall for each of the six kept spans.
            self.assertEqual(len(bounds), 6)
            self.assertTrue(all(Fraction(b) <= TARGET_MM for b in bounds.values()), bounds)
            path = Path(case['path']) / 'answer.step'
            shape = healed(path)
            self.assertTrue(BRepCheck_Analyzer(shape).IsValid())
            self.assertEqual(len(unique(shape, TopAbs_SOLID)), 1)
            self.assertEqual(len(unique(shape, TopAbs_SHELL)), 1)
            self.assertEqual(len(unique(shape, TopAbs_FACE)), 13)
            volume, spread = converged_volume(shape)
            self.assertAlmostEqual(volume, VOLUME, delta=VOLUME_MM3)
            for point, state in MATERIAL:
                self.assertEqual(
                    BRepClass3d_SolidClassifier(shape, gp_Pnt(*point), 1e-7).State(), state, point)
            # Every face is a kept span, the rim or a cavity wall: on its
            # grid the distance to the profile is 0, or THICKNESS within the
            # stated bound.
            kept = cavity = 0
            largest = 0.0
            for face in unique(shape, TopAbs_FACE):
                points = [(math.hypot(p.X(), p.Z()), p.Y()) for p in grid(TopoDS.Face(face))]
                if all(abs(y - TOP) < 1e-9 for _, y in points):
                    continue
                gaps = [wall_distance(r, y) for r, y in points]
                if max(gaps) < 1e-9:
                    kept += 1
                    continue
                cavity += 1
                error = max(abs(g - THICKNESS) for g in gaps)
                largest = max(largest, error)
                self.assertLess(error, 1e-5)
            self.assertEqual((kept, cavity), (6, 6))
            raw = raw_solid(path)
            raw_faces = [BRepCheck_Analyzer(f).IsValid() for f in unique(raw, TopAbs_FACE)]
            raw_volume, _ = converged_volume(raw)
            (proof / 'revolved-vase-shell.json').write_text(json.dumps({
                'healed_valid': True, 'volume_mm3': volume, 'reference_mm3': VOLUME,
                'integration_spread': spread, 'cavity_pole': BOTTOM, 'cavity_rim': RIM,
                'largest_wall_error_mm': largest,
                'stated_bounds_mm': {k: float(Fraction(b)) for k, b in bounds.items()},
                'raw_valid': BRepCheck_Analyzer(raw).IsValid(),
                'raw_invalid_faces': [i for i, ok in enumerate(raw_faces) if not ok],
                'raw_volume_mm3': raw_volume,
                'work_used': response['work']['used']}, indent=2) + '\n')


if __name__ == '__main__':
    unittest.main()
