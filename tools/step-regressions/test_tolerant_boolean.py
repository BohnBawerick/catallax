"""A cut, a boss and patterns of a cut on a body with tolerant entities, read raw.

The verifier builds each case as the application does: the owner's pocket with
its rim rolled at 1 mm, then the edit. It writes the body as numerical STEP,
and OpenCASCADE reads the file without TransferRoots, ShapeFix, sewing or
SameParameter. Each body has to be one valid solid. Its volume has to be its
source's, less or plus what OpenCASCADE finds the source and the tool have in
common.

The reference is built from the common part, not from OpenCASCADE's own cut or
fuse of the two: on the sliver its cut removes 0.4956 mm3 where its common part
is 0.4094 mm3, and Catallax removes 0.4096 mm3.

The cases are those that build in
crates/catallax-features/tests/boolean_after_numerical_fillet.rs.
"""
import json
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
from OCP.TopAbs import TopAbs_IN, TopAbs_OUT
from OCP.gp import gp_Ax1, gp_Ax2, gp_Dir, gp_Pnt, gp_Quaternion, gp_Trsf, gp_Vec

from check_numerical_step import raw_solid, volume

ROOT = Path(__file__).resolve().parents[2]
BINARY = Path(os.environ.get('CATALLAX_VERIFY_BINARY', ROOT / 'target/release/catallax-verify')).resolve()
DRIVER = ROOT / '.claude/skills/verify-catallax/scripts/control-catallax.py'
POCKET = ROOT / 'crates/catallax-features/tests/fixtures/owner-curved-pocket.json'
LEVEL = ('1', '0', '0', '0')
RIM = [('top', 'near'), ('top', 'left'), ('top', 'far'),
       ('right-round', 'near'), ('right-round', 'right'), ('right-round', 'far')]
# How far a volume may be from its reference, in cubic millimetres. The
# bodies' own tolerances are under 1e-5 mm on faces of a few hundred square
# millimetres, and OpenCASCADE's common part is built to its own 1e-7 mm.
VOLUME_MM3 = 1e-3


def numbers(values):
    return [float(value) for value in values]


def block(name, corner, size, rotation=LEVEL):
    """A block as a recipe step and as the same shape in OpenCASCADE."""
    step = {'id': name, 'op': 'block', 'size': list(size),
            'pose': {'rotation': list(rotation), 'translation': list(corner)}}
    w, x, y, z = numbers(rotation)
    length = math.sqrt(w * w + x * x + y * y + z * z)
    move = gp_Trsf()
    move.SetRotation(gp_Quaternion(x / length, y / length, z / length, w / length))
    move.SetTranslationPart(gp_Vec(*numbers(corner)))
    box = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), *numbers(size)).Shape()
    return step, BRepBuilderAPI_Transform(box, move, True).Shape()


def cylinder(name, radius, height, base):
    """An upright cylinder as a recipe step and as the same shape."""
    step = {'id': name, 'op': 'cylinder', 'radius': radius, 'height': height,
            'pose': {'rotation': list(LEVEL), 'translation': list(base)}}
    axis = gp_Ax2(gp_Pnt(*numbers(base)), gp_Dir(0, 0, 1))
    return step, BRepPrimAPI_MakeCylinder(axis, float(radius), float(height)).Shape()


def moved(shape, vector, times):
    move = gp_Trsf()
    move.SetTranslation(gp_Vec(*[times * value for value in numbers(vector)]))
    return BRepBuilderAPI_Transform(shape, move, True).Shape()


def turned(shape, point, direction, degrees):
    move = gp_Trsf()
    move.SetRotation(gp_Ax1(gp_Pnt(*numbers(point)), gp_Dir(*numbers(direction))),
                     math.radians(degrees))
    return BRepBuilderAPI_Transform(shape, move, True).Shape()


def linear(name, tool, vector, count):
    step, shape = tool
    pattern = {'id': name, 'op': 'pattern', 'body': step['id'],
               'layout': {'linear': {'vector': list(vector), 'count': count}}}
    return [step, pattern], [moved(shape, vector, k) for k in range(count)]


def circular(name, tool, point, direction, angle, count):
    step, shape = tool
    pattern = {'id': name, 'op': 'pattern', 'body': step['id'],
               'layout': {'circular': {'axis': {'point': list(point), 'direction': list(direction)},
                                       'angle': angle, 'count': count}}}
    return [step, pattern], [turned(shape, point, direction, k * float(angle)) for k in range(count)]


def single(tool):
    step, shape = tool
    return [step], [shape]


def edit(name, kind, target, tool):
    return {'id': name, 'op': 'boolean', 'kind': kind, 'target': target, 'tool': tool}


def case(name, kind, tool, source='rounded', points=()):
    """One edit of `source`: the steps that make that body, then the tool
    and the Boolean."""
    before, target = {'rounded': ([], 'round'), 'round-boss': (BOSS, 'boss'),
                      'cut': (SLOT, 'slot')}[source]
    steps, shapes = tool
    return {'name': name, 'kind': kind, 'source': source, 'shapes': shapes, 'points': points,
            'steps': before + steps + [edit('edit', kind, target, steps[-1]['id'])]}


SLOT_TOOL = ('20', '-53', '40'), ('6', '7', '30')
BOSS_TOOL = cylinder('boss-tool', '3', '5', ('-9', '-65', '60'))
BOSS = [BOSS_TOOL[0], edit('boss', 'union', 'round', 'boss-tool')]
SLOT = [block('slot-tool', *SLOT_TOOL)[0], edit('slot', 'subtract', 'round', 'slot-tool')]
CASES = [
    {'name': 'rounded', 'kind': None, 'source': None, 'shapes': [], 'points': (), 'steps': []},
    {'name': 'cut', 'kind': 'subtract', 'source': 'rounded', 'points': (),
     'shapes': [block('slot-tool', *SLOT_TOOL)[1]], 'steps': SLOT},
    case('boss', 'union', single(block('tool', ('-8', '-45', '55'), ('12', '5', '8')))),
    case('standing-boss', 'union', single(block('tool', ('-12', '-70', '60'), ('6', '10', '6')))),
    case('flush-cut', 'subtract', single(block('tool', ('-12', '-70', '54'), ('6', '10', '6')))),
    {'name': 'round-boss', 'kind': 'union', 'source': 'rounded', 'points': (),
     'shapes': [BOSS_TOOL[1]], 'steps': BOSS},
    case('linear-pattern', 'subtract',
         linear('tools', block('tool', *SLOT_TOOL), ('-10', '0', '0'), 2)),
    case('circular-pattern', 'subtract',
         circular('tools', block('tool', ('18', '-53', '55'), ('3', '7', '8')),
                  ('15', '0', '35'), ('0', '1', '0'), '15', 2)),
    case('sliver', 'subtract',
         single(block('tool', ('18.035857804', '-51.915919192', '62.396912170'), ('12', '8', '3'),
                      ('0.912267237', '-0.387554629', '0.132551490', '0')))),
    case('close-flush-pattern', 'subtract',
         linear('tools', block('tool', ('-12', '-70', '54'), ('2', '10', '6')),
                ('2.005', '0', '0'), 3)),
    case('narrow-cut', 'subtract',
         single(block('tool', ('-12', '-70', '54'), ('0.0002', '10', '12')))),
    case('second-cut', 'subtract', single(block('tool', ('19', '-52', '59'), ('2', '4', '5'))),
         source='cut'),
    # On the round boss. Its wall goes all the way round, in two charts.
    case('cut-along-a-ruling', 'subtract',
         single(block('tool', ('-13', '-65', '62'), ('2', '1', '1'))), source='round-boss'),
    case('notch-at-a-chart-vertex', 'subtract',
         single(block('tool', ('-13', '-65', '64'), ('2', '1', '2'))), source='round-boss'),
    case('radial-notches', 'subtract',
         circular('tools', block('tool', ('-11.05', '-62.951923789', '62'), ('1.1', '1.1', '1')),
                  ('-9', '-65', '60'), ('0', '0', '1'), '30', 5), source='round-boss'),
    # The cutter's wall holds a ruling of the boss. The cutter takes the
    # first point away and leaves the second, on the boss's axis.
    case('parallel-cutter', 'subtract', single(cylinder('tool', '2', '1', ('-12', '-63', '62'))),
         source='round-boss',
         points=(((-11.5, -63.5, 62.5), False), ((-9.0, -65.0, 62.5), True))),
    case('coaxial-disk', 'union', single(cylinder('tool', '4', '1', ('-9', '-65', '62'))),
         source='round-boss'),
    case('concentric-boss', 'union', single(cylinder('tool', '2.9999', '2', ('-9', '-65', '65'))),
         source='round-boss'),
    case('concentric-cut', 'subtract', single(cylinder('tool', '2.9999', '4', ('-9', '-65', '62'))),
         source='round-boss'),
    case('pin-by-the-rim', 'subtract',
         single(block('tool', ('-6.243', '-63.859', '64'), ('0.002', '0.002', '1'))),
         source='round-boss'),
]


def recipe(steps):
    side = lambda step, segment: {'step': step, 'role': {'side': {'segment': segment}}}
    value = json.loads(POCKET.read_text())
    rim = [{'between': [side('blank', blank), side('pocket-tool', tool)]} for blank, tool in RIM]
    value['steps'] += [{'id': 'round', 'op': 'fillet', 'body': 'pocket', 'radius': '1',
                        'edges': rim}] + steps
    value['result'] = value['steps'][-1]['id']
    return value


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
            root = Path(temporary)
            questions = root / 'questions.jsonl'
            questions.write_text(''.join(json.dumps({
                'format': 'catallax-numerical-step/1', 'recipe': recipe(item['steps']),
                'tolerance_mm': '1/100000', 'build': 'application'}) + '\n' for item in CASES))
            out = root / 'out'
            subprocess.run(['python3', str(DRIVER), 'run', str(questions), '--binary', str(BINARY),
                            '--out', str(out), '--workers', '4', '--max-work', '100000000',
                            '--fresh', '--json'], check=True, capture_output=True, text=True)
            run = json.loads((out / 'run.json').read_text())
            self.assertEqual(len(run['cases']), len(CASES))
            solids = {}
            for item, built in zip(CASES, run['cases']):
                with self.subTest(case=item['name']):
                    manifest = built['response']['manifest']
                    self.assertEqual(manifest['status'], 'answered', manifest['refusal'])
                    self.assertEqual(manifest['proof'], 'numerical')
                    solid = raw_solid(Path(built['path']) / 'answer.step')
                    solids[item['name']] = solid
                    self.assertTrue(BRepCheck_Analyzer(solid).IsValid())
                    if item['source'] is not None:
                        expected = reference(solids[item['source']], item['kind'], item['shapes'])
                        self.assertAlmostEqual(volume(solid), expected, delta=VOLUME_MM3)
                    for point, inside in item['points']:
                        found = BRepClass3d_SolidClassifier(solid, gp_Pnt(*point), 1e-7).State()
                        self.assertEqual(found, TopAbs_IN if inside else TopAbs_OUT, point)


if __name__ == '__main__':
    unittest.main()
