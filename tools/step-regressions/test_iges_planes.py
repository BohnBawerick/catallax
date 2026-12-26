"""IGES arcs, cylinder pieces and spheres on planes with no simple direction.

A number longer than a reader's buffer loses its exponent, and the part then
reads as another shape that is still valid. Only the volume shows it.
"""
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.IFSelect import IFSelect_RetDone
from OCP.IGESControl import IGESControl_Reader

ROOT = Path(__file__).resolve().parents[2]
BINARY = Path(os.environ.get('CATALLAX_VERIFY_BINARY', ROOT / 'target/release/catallax-verify')).resolve()
DRIVER = ROOT / '.claude/skills/verify-catallax/scripts/control-catallax.py'
PLANES = [('1000000', '1', '2', '3'), ('1234567', '7654321', '1111111', '3'),
          ('8', '0.438086', '6', '-6.729280038210703'), ('3', '1', '2', '-1')]


def line(name, x, y):
    return {'kind': 'line', 'id': name, 'to': [str(x), str(y)]}


def arc(name, centre, x, y):
    return {'kind': 'arc', 'id': name, 'centre': [str(v) for v in centre], 'to': [str(x), str(y)], 'turn': 'ccw'}


OUTLINES = {
    'slot': ([line('a', 20, -2), arc('b', (20, 0), 20, 2), line('c', 0, 2), arc('d', (0, 0), 0, -2)],
             80 + 4 * math.pi),
    'rounded-rectangle': ([line('a', 8, 0), arc('b', (8, 2), 10, 2), line('c', 10, 4), arc('d', (8, 4), 8, 6),
                           line('e', 2, 6), arc('f', (2, 4), 0, 4), line('g', 0, 2), arc('h', (2, 2), 2, 0)],
                          60 - 16 + 4 * math.pi),
    'quarter': ([line('a', 5, 0), arc('b', (0, 0), 0, 5), line('c', 0, 0)], 25 * math.pi / 4),
    'half': ([line('a', 29, 0), arc('b', (0, 0), -29, 0)], 841 * math.pi / 2),
}


def parts(pose):
    for name, (loop, area) in OUTLINES.items():
        yield name, [{'id': 'outline', 'op': 'sketch', 'plane': pose, 'loops': [loop]},
                     {'id': 'body', 'op': 'extrude', 'profile': 'outline', 'distance': '5'}], 5 * area
    yield 'sphere', [{'id': 'body', 'op': 'sphere', 'radius': '7/2', 'pose': pose}], 4 / 3 * math.pi * 3.5 ** 3


class IgesPlanes(unittest.TestCase):
    def test_parts_keep_their_volume_on_any_plane(self):
        with tempfile.TemporaryDirectory(prefix='catallax-iges-planes-') as temporary:
            for number, rotation in enumerate(PLANES):
                pose = {'rotation': list(rotation), 'translation': ['-170.25236280464333', '0', '-2315/7']}
                for name, steps, volume in parts(pose):
                    with self.subTest(part=name, plane=rotation):
                        path = Path(temporary) / f'{name}-{number}.json'
                        path.write_text(json.dumps({'format': 'catallax-iges/1', 'recipe': {
                            'format': 'catallax-recipe/3', 'name': name, 'steps': steps, 'result': 'body'}}))
                        out = path.with_suffix('')
                        subprocess.run([str(DRIVER), 'run', str(path), '--source', 'iges', '--binary', str(BINARY),
                                        '--out', str(out), '--fresh', '--workers', '1', '--json'],
                                       check=True, capture_output=True, text=True)
                        case = json.loads((out / 'run.json').read_text())['cases'][0]
                        manifest = case['response']['manifest']
                        self.assertEqual(manifest['status'], 'answered', manifest['refusal'])
                        self.check(Path(case['path']) / 'answer.igs', volume)

    def check(self, path, volume):
        reader = IGESControl_Reader()
        self.assertEqual(reader.ReadFile(str(path)), IFSelect_RetDone)
        reader.TransferRoots()
        shape = reader.OneShape()
        self.assertTrue(BRepCheck_Analyzer(shape).IsValid())
        properties = GProp_GProps()
        BRepGProp.VolumeProperties_s(shape, properties)
        self.assertAlmostEqual(properties.Mass() / volume, 1, delta=1e-9)


if __name__ == '__main__':
    unittest.main()
