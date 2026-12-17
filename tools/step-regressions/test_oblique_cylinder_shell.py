"""Shells and an inward offset of a cylinder cut by an oblique plane.

The closed shell leaves a capped-cylinder void, and the shell open at the
flat base keeps a rim. Both caps of each cavity are exact planes and its wall
an exact cylinder, so the volumes have closed forms: pi r^2 times the axial
height between the caps. These checks read the answers' STEP files with
OpenCASCADE's raw translator, without healing.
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
from OCP.GeomAbs import GeomAbs_Circle, GeomAbs_Cylinder, GeomAbs_Ellipse, GeomAbs_Plane
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_IN, TopAbs_OUT, TopAbs_SHELL
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Pnt

from test_loopless_faces import BINARY, DRIVER, ROOT, unique
from test_partial_periodic_trims import converged_volume

sys.path.insert(0, str(ROOT / 'tools/checks'))
from raw_step import raw_shapes  # noqa: E402

APPLICATION = 20_000_000


def kinds(shape):
    found = {}
    for face in unique(shape, TopAbs_FACE):
        kind = BRepAdaptor_Surface(TopoDS.Face(face)).GetType()
        found[kind] = found.get(kind, 0) + 1
    return found


def recipe(last):
    """The stock of the oblique-cylinder fillet case: radius 5, height 16, cut
    by the plane through (0, 0, 8) with unit normal (336/625, 0, 527/625)."""
    return {
        'format': 'catallax-recipe/4', 'name': 'oblique cylinder distance',
        'steps': [
            {'id': 'c', 'op': 'cylinder', 'radius': '5', 'height': '16',
             'pose': {'rotation': ['1', '0', '0', '0'], 'translation': ['0', '0', '0']}},
            {'id': 'section', 'op': 'sketch',
             'plane': {'rotation': ['24/25', '0', '7/25', '0'], 'translation': ['0', '0', '8']},
             'loops': [[{'kind': 'line', 'id': '0', 'to': ['30', '-30']},
                        {'kind': 'line', 'id': '1', 'to': ['30', '30']},
                        {'kind': 'line', 'id': '2', 'to': ['-30', '30']},
                        {'kind': 'line', 'id': '3', 'to': ['-30', '-30']}]]},
            {'id': 'cut', 'op': 'extrude', 'profile': 'section', 'distance': '30'},
            {'id': 'j', 'op': 'boolean', 'kind': 'subtract', 'target': 'c', 'tool': 'cut'},
            last,
        ],
        'result': 'out',
    }


def shell(open_faces):
    return recipe({'id': 'out', 'op': 'shell', 'body': 'j', 'open': open_faces,
                   'thickness': '1'})


BASE = {'face': {'step': 'c', 'role': 'start'}}

# name, recipe, pi coefficient of the volume, faces, shells, ellipses, material
CASES = [
    ('closed', shell([]), Fraction(56376, 527),
     {GeomAbs_Plane: 4, GeomAbs_Cylinder: 2}, 2, 2,
     [((0, 0, 4), TopAbs_OUT), ((4.5, 0, 4), TopAbs_IN), ((0, 0, 0.5), TopAbs_IN),
      ((0, 0, 7.5), TopAbs_IN), ((0, 0, -0.5), TopAbs_OUT), ((0, 0, 8.5), TopAbs_OUT)]),
    ('open-base', shell([BASE]), Fraction(47944, 527),
     {GeomAbs_Plane: 3, GeomAbs_Cylinder: 2}, 1, 2,
     [((0, 0, 0.5), TopAbs_OUT), ((4.5, 0, 0.5), TopAbs_IN), ((0, 0, 7.5), TopAbs_IN),
      ((0, 0, 4), TopAbs_OUT)]),
    ('inset', recipe({'id': 'out', 'op': 'offset', 'body': 'j', 'distance': '-1'}),
     Fraction(49024, 527), {GeomAbs_Plane: 2, GeomAbs_Cylinder: 1}, 1, 1,
     [((0, 0, 4), TopAbs_IN), ((4.5, 0, 4), TopAbs_OUT), ((0, 0, 0.5), TopAbs_OUT)]),
]


class ObliqueCylinderShells(unittest.TestCase):
    def test_shells_and_inset_import_raw_with_their_closed_form_volumes(self):
        with tempfile.TemporaryDirectory(prefix='catallax-oblique-shell-') as temporary:
            proof = Path(os.environ.get('CATALLAX_OBLIQUE_SHELL_PROOF', temporary))
            proof.mkdir(parents=True, exist_ok=True)
            rows = []
            for name, request, coefficient, faces, shells, ellipses, material in CASES:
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
                    self.assertTrue(manifest['exact'])
                    self.assertEqual(manifest['marks'], [])
                    found = raw_shapes(Path(case['path']) / 'answer.step')
                    self.assertEqual(len(found), 1)
                    shape = found[0]
                    self.assertTrue(BRepCheck_Analyzer(shape).IsValid())
                    for face in unique(shape, TopAbs_FACE):
                        self.assertTrue(BRepCheck_Analyzer(face).IsValid())
                    self.assertEqual(kinds(shape), faces)
                    self.assertEqual(len(unique(shape, TopAbs_SHELL)), shells)
                    curves = {}
                    for edge in unique(shape, TopAbs_EDGE):
                        kind = BRepAdaptor_Curve(TopoDS.Edge(edge)).GetType()
                        curves[kind] = curves.get(kind, 0) + 1
                    self.assertEqual(curves.get(GeomAbs_Ellipse, 0), ellipses)
                    self.assertGreaterEqual(curves.get(GeomAbs_Circle, 0), 1)
                    volume, spread = converged_volume(shape)
                    expected = float(coefficient) * math.pi
                    self.assertAlmostEqual(volume, expected, delta=1e-7)
                    for point, state in material:
                        self.assertEqual(
                            BRepClass3d_SolidClassifier(shape, gp_Pnt(*point), 1e-7).State(),
                            state, (name, point))
                    rows.append({'case': name, 'raw_valid': True, 'volume_mm3': volume,
                                 'closed_form_mm3': expected, 'integration_spread': spread,
                                 'work_used': response['work']['used']})
            (proof / 'oblique-shells.json').write_text(json.dumps(rows, indent=2) + '\n')


if __name__ == '__main__':
    unittest.main()
