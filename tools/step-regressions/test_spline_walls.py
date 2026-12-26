"""Independent STEP and IGES validity, faces and volume for a toothed part.

The outline mixes splines, arcs and lines. The part has a keyed bore, round web
holes and a plane that is not a coordinate plane.
"""
from fractions import Fraction
import json
import math
import os
from pathlib import Path
import runpy
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
BINARY = Path(os.environ.get('CATALLAX_VERIFY_BINARY', ROOT / 'target/release/catallax-verify')).resolve()
DRIVER = ROOT / '.claude/skills/verify-catallax/scripts/control-catallax.py'
CHECK = runpy.run_path(str(DRIVER.with_name('check-step.py')))['check']
TEETH = 9
HEIGHT = 6


def around(radius, angle):
    """A rational point exactly on a circle, near an angle."""
    angle = math.remainder(angle, 2 * math.pi)
    t = Fraction(math.tan(angle / 2)).limit_denominator(1000)
    return [radius * (1 - t * t) / (1 + t * t), radius * 2 * t / (1 + t * t)]


def number(value):
    return str(Fraction(value))


class Loop:
    """Native recipe segments, and the area they close by Green's theorem."""

    def __init__(self, name, start):
        self.name = name
        self.first = self.at = start
        self.segments = []
        self.twice = 0.0

    def add(self, kind, to, **fields):
        segment = {'kind': kind, 'id': f'{self.name}{len(self.segments)}', 'to': [number(v) for v in to]}
        segment.update(fields)
        self.segments.append(segment)
        self.at = to

    def line(self, to):
        self.twice += float(self.at[0] * to[1] - self.at[1] * to[0])
        self.add('line', to)

    def arc(self, to, radius):
        """Counterclockwise about the origin."""
        turn = (math.atan2(to[1], to[0]) - math.atan2(self.at[1], self.at[0])) % (2 * math.pi)
        self.twice += radius * radius * turn
        self.add('arc', to, centre=['0', '0'], turn='ccw')

    def spline(self, controls, to):
        points = [[float(v) for v in p] for p in (self.at, *controls, to)]
        steps = 64
        for i in range(steps + 1):
            t, s = i / steps, 1 - i / steps
            p = [s ** 3 * a + 3 * s * s * t * b + 3 * s * t * t * c + t ** 3 * d
                 for a, b, c, d in zip(*points)]
            v = [3 * (s * s * (b - a) + 2 * s * t * (c - b) + t * t * (d - c))
                 for a, b, c, d in zip(*points)]
            weight = 1 if i in (0, steps) else 4 if i % 2 else 2
            self.twice += weight * (p[0] * v[1] - p[1] * v[0]) / (3 * steps)
        self.add('bezier', to, controls=[[number(v) for v in p] for p in controls])


def toothed():
    """Teeth with one spline on each flank, an arc on each tip and root."""
    pitch = 2 * math.pi / TEETH
    root, tip = 20, 26

    def at(radius, share, tooth):
        return around(radius, pitch * (tooth + share))
    outer = Loop('outer', at(root, 0.0, 0))
    for tooth in range(TEETH):
        outer.arc(at(root, 0.3, tooth), root)
        outer.spline([at(22, 0.31, tooth), at(24, 0.36, tooth)], at(tip, 0.45, tooth))
        outer.arc(at(tip, 0.75, tooth), tip)
        end = outer.first if tooth + 1 == TEETH else at(root, 1.0, tooth)
        outer.spline([at(24, 0.84, tooth), at(22, 0.89, tooth)], end)
    # A 2.8 wide keyway meets the 5 radius bore at (1.4, 4.8).
    half, edge, top = Fraction(7, 5), Fraction(24, 5), Fraction(13, 2)
    bore = Loop('bore', [-half, edge])
    bore.arc([half, edge], 5)
    bore.line([half, top])
    bore.line([-half, top])
    bore.line([-half, edge])
    holes = [[{'kind': 'circle', 'id': f'web{i}', 'centre': [str(v) for v in centre],
               'radius': '5/2'}]
             for i, centre in enumerate(([13, 0], [0, 13], [-13, 0], [0, -13]))]
    area = (outer.twice - bore.twice) / 2 - 4 * math.pi * 2.5 ** 2
    faces = 4 * TEETH + 4 + 4 + 2
    return {'format': 'catallax-recipe/3', 'name': 'toothed', 'steps': [
        {'id': 'profile', 'op': 'sketch',
         'plane': {'rotation': ['3', '1', '2', '-1'], 'translation': ['7', '-2', '1/3']},
         'loops': [outer.segments, bore.segments, *holes]},
        {'id': 'body', 'op': 'extrude', 'profile': 'profile', 'distance': str(HEIGHT)}],
        'result': 'body'}, area * HEIGHT, faces


class SplineWallImports(unittest.TestCase):
    def run_problem(self, directory, name, problem, source):
        path = directory / f'{name}.json'
        path.write_text(json.dumps(problem))
        out = directory / name
        completed = subprocess.run([str(DRIVER), 'run', str(path), '--source', source,
                                    '--binary', str(BINARY), '--out', str(out), '--fresh',
                                    '--workers', '1', '--json'], capture_output=True, text=True)
        self.assertEqual(completed.returncode, 0, completed.stdout + completed.stderr)
        case = json.loads((out / 'run.json').read_text())['cases'][0]
        manifest = case['response']['manifest']
        self.assertEqual(manifest['status'], 'answered', manifest['refusal'])
        return Path(case['path']), manifest

    def test_a_toothed_part_opens_from_both_formats(self):
        recipe, volume, faces = toothed()
        with tempfile.TemporaryDirectory(prefix='catallax-spline-walls-') as temporary:
            directory = Path(temporary)
            path, manifest = self.run_problem(directory, 'step', recipe, 'recipe')
            self.assertTrue(manifest['exact'])
            self.assertEqual(manifest['marks'], [])
            self.assertLess(float(manifest['step']['max_deviation']), 1e-7)
            # A round face across its cylinder's own seam is written in two.
            checked = CHECK(str(path / 'answer.step'), faces)
            self.assertTrue(checked['valid'], checked)
            self.assertGreaterEqual(checked['faces'], faces)
            self.assertAlmostEqual(checked['volume_mm3'], volume, delta=1e-6)
            path, manifest = self.run_problem(
                directory, 'iges', {'format': 'catallax-iges/1', 'recipe': recipe}, 'iges')
            self.assertEqual(manifest['marks'], [])
            self.check_iges(path / 'answer.igs', faces, volume)

    def check_iges(self, path, faces, volume):
        from OCP.BRepCheck import BRepCheck_Analyzer
        from OCP.BRepGProp import BRepGProp
        from OCP.GProp import GProp_GProps
        from OCP.IFSelect import IFSelect_RetDone
        from OCP.IGESControl import IGESControl_Reader
        from OCP.TopAbs import TopAbs_FACE
        from OCP.TopExp import TopExp_Explorer
        reader = IGESControl_Reader()
        self.assertEqual(reader.ReadFile(str(path)), IFSelect_RetDone)
        reader.TransferRoots()
        shape = reader.OneShape()
        self.assertTrue(BRepCheck_Analyzer(shape).IsValid())
        count, explorer = 0, TopExp_Explorer(shape, TopAbs_FACE)
        while explorer.More():
            count += 1
            explorer.Next()
        self.assertEqual(count, faces)
        properties = GProp_GProps()
        BRepGProp.VolumeProperties_s(shape, properties)
        self.assertAlmostEqual(properties.Mass(), volume, delta=1e-6)


if __name__ == '__main__':
    unittest.main()
