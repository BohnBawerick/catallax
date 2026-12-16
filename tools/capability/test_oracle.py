"""The independent oracle against published truths and planted defects.

Every expected value here comes from the step-conformance parts' own truth
records or from closed forms, never from Catallax.
"""
import copy
import json
import math
import random
import sys
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from oracle import brep, checks, part21, solids, ssi  # noqa: E402

PARTS = HERE / 'data' / 'step-conformance'
CASES = HERE / 'data' / 'ssi'
# Parts whose geometry the integrator reads; the others use entities it reports as unsupported.
READABLE = ['cylinder', 'cylinder_inch', 'cylinder_seam', 'washer', 'dome', 'torus_ring', 'cone_point_vertex',
            'far_cylinder', 'tiny_pin']


def part(name):
    text = (PARTS / f'{name}.step').read_text()
    truth = json.loads((PARTS / f'{name}.truth.json').read_text())
    shape = solids.shape_from_json(solids.revolved_profile(truth['solids'][0]))
    return text, shape


def load(text):
    model, problem = checks.load(text)
    if problem:
        raise AssertionError(problem)
    return model


def budgets(moments):
    numbers = moments.properties()
    L = abs(numbers['volume']) ** (1 / 3)
    return numbers, checks.budgets(numbers, L, numbers['area'], 1e-7)


class SolidTruths(unittest.TestCase):
    def test_closed_forms(self):
        cases = [
            (solids.block([2, 3, 4]).moments(), 24.0, 52.0),
            (solids.cylinder(2, 5).moments(), 20 * math.pi, 28 * math.pi),
            (solids.sphere(3).moments(), 36 * math.pi, 36 * math.pi),
            (solids.torus(5, 1).moments(), 10 * math.pi ** 2, 20 * math.pi ** 2),
        ]
        for moments, volume, area in cases:
            numbers = moments.properties()
            self.assertAlmostEqual(numbers['volume'], volume, delta=1e-9 * volume)
            self.assertAlmostEqual(numbers['area'], area, delta=1e-9 * area)

    def test_rigid_motion_keeps_volume_and_moves_the_centroid(self):
        motion = solids.Motion.pose({'rotation': ['4', '1', '2', '2'], 'translation': ['25/2', '-7', '3']})
        moved = solids.block([2, 3, 4]).moments().moved(motion).properties()
        self.assertAlmostEqual(moved['volume'], 24.0, delta=1e-12)
        centre = motion.apply((1.0, 1.5, 2.0))
        for a, b in zip(moved['centroid'], centre):
            self.assertAlmostEqual(a, b, delta=1e-12)


class StepIntegrator(unittest.TestCase):
    def test_parts_match_their_published_truths(self):
        for name in READABLE:
            with self.subTest(part=name):
                text, shape = part(name)
                numbers, budget = budgets(shape.moments())
                model = load(text)
                result = checks.step_mass(model, numbers, budget)
                self.assertEqual(result['verdict'], 'pass', result)
                self.assertEqual(checks.step_closure(model, numbers['volume'] ** (1 / 3))['verdict'], 'pass')

    def test_inch_units_are_converted(self):
        model = load((PARTS / 'cylinder_inch.step').read_text())
        self.assertAlmostEqual(model.length_scale, 25.4)

    def test_a_relabelled_unit_is_caught(self):
        text, shape = part('cylinder_inch')
        numbers, budget = budgets(shape.moments())
        # Point the context at the plain millimetre unit the inch is defined from.
        wrong = text.replace('GLOBAL_UNIT_ASSIGNED_CONTEXT((#4,', 'GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,')
        self.assertNotEqual(wrong, text)
        self.assertEqual(checks.step_mass(load(wrong), numbers, budget)['verdict'], 'fail')

    def test_a_missing_face_opens_the_shell(self):
        text, _ = part('washer')
        doc = part21.parse(text)
        shell = next(e for e in doc['entities'].values() if e.name == 'CLOSED_SHELL')
        shell.args[1] = shell.args[1][:-1]
        shell.parts[shell.name] = shell.args
        model, problem = checks.load(part21.write(part21.header_of(text), doc['entities']))
        verdict = problem[0] if problem else checks.step_closure(model, 20.0)['verdict']
        self.assertEqual(verdict, 'fail')

    def test_reversed_faces_fail_orientation(self):
        text, shape = part('washer')
        self.assertEqual(checks.step_orientation(load(text), shape, 20.0)['verdict'], 'pass')
        doc = part21.parse(text)
        for e in doc['entities'].values():
            if e.name == 'ADVANCED_FACE':
                e.args[-1] = part21.Enum('F' if e.args[-1].name == 'T' else 'T')
                e.parts[e.name] = e.args
        flipped = load(part21.write(part21.header_of(text), doc['entities']))
        self.assertEqual(checks.step_orientation(flipped, shape, 20.0)['verdict'], 'fail')

    def test_containment_agrees_with_the_truth(self):
        text, shape = part('washer')
        model = load(text)
        rng = random.Random(7)
        points = [[rng.uniform(-22, 22), rng.uniform(-22, 22), rng.uniform(-1, 4)] for _ in range(40)]
        points = [p for p in points if abs(math.hypot(p[0], p[1]) - 5) > 0.05 and abs(math.hypot(p[0], p[1]) - 20) > 0.05
                  and abs(p[2]) > 0.05 and abs(p[2] - 3) > 0.05]
        result = checks.step_containment(model, points, shape, 20.0, 11)
        self.assertEqual(result['verdict'], 'pass', result)


class SsiJudge(unittest.TestCase):
    def answer(self, case):
        exp = case['expected']
        curves = [{'type': 'CURVE', 'xyz': b['points']} for b in exp['branches']]
        curves += [{'type': 'CURVE', 'xyz': r['boundary']} for r in exp['coincident_regions']]
        return {'curves': curves, 'points': [list(p) for p in exp['isolated_points']]}

    def test_the_truth_passes_and_damage_fails(self):
        for path in sorted(CASES.glob('*.json')):
            case = json.loads(path.read_text())
            if not case['expected']['branches']:
                continue
            with self.subTest(case=path.stem):
                verdicts = {c['name']: c['verdict'] for c in ssi.judge(case, self.answer(case))}
                self.assertEqual(verdicts['ssi-coverage'], 'pass')
                self.assertEqual(verdicts['ssi-spurious'], 'pass')
                self.assertEqual(verdicts['ssi-topology'], 'pass')
                self.assertIn(verdicts['ssi-accuracy'], ('pass', 'indeterminate'))
                missing = self.answer(case)
                missing['curves'] = missing['curves'][1:]
                if not missing['curves'] and not missing['points']:
                    missing['points'] = [[1e3, 1e3, 1e3]]
                self.assertEqual({c['name']: c['verdict'] for c in ssi.judge(case, missing)}['ssi-coverage'], 'fail')
                shifted = self.answer(case)
                shifted['curves'] = [{'type': 'CURVE', 'xyz': [[x + 0.01, y, z] for x, y, z in c['xyz']]} for c in shifted['curves']]
                verdicts = {c['name']: c['verdict'] for c in ssi.judge(case, shifted)}
                self.assertTrue('fail' in (verdicts['ssi-spurious'], verdicts['ssi-accuracy']), verdicts)


class ExactGap(unittest.TestCase):
    def test_quartic_contact_sheets_are_disjoint_as_written(self):
        # The c2n_quartic_contact_parabola sheets: z1 - z2 = w^4 nominally touches along w = 0, but the written
        # control nets differ by a positive amount everywhere.
        def sheet(extra):
            points = []
            for i in range(3):
                for j in range(5):
                    points.append([i - 1.0, j / 2 - 1.0, extra[j]])
            return {'type': 'nurbs', 'degree': [2, 4], 'nu': 3, 'nv': 5, 'points': points, 'weights': [1.0] * 15}
        touching = {'surfaces': [sheet([1, -1, 1, -1, 1]), sheet([0, 0, 0, 0, 0])],
                    'expected': {'branches': [], 'isolated_points': []}}
        # (2v - 1)^4 has Bernstein coefficients 1, -1, 1, -1, 1 and a zero at v = 1/2, so no proof.
        self.assertIsNone(ssi.proven_disjoint(touching))
        lifted = copy.deepcopy(touching)
        for p in lifted['surfaces'][0]['points']:
            p[2] += 1e-3
        self.assertIsNotNone(ssi.proven_disjoint(lifted))
        out = {'curves': [], 'points': []}
        lifted['expected']['branches'] = [{'points': [[0, 0, 0], [1, 0, 0]]}]
        lifted['expected']['coincident_regions'] = []
        lifted['truth'] = []
        self.assertTrue(all(c['verdict'] == 'pass' for c in ssi.judge(lifted, out)))
        out['curves'] = [{'type': 'CURVE', 'xyz': [[0, 0, 0], [1, 0, 0]]}]
        self.assertTrue(all(c['verdict'] == 'fail' for c in ssi.judge(lifted, out)))

    def test_disputed_cases_stay_undecided(self):
        case = json.loads(next(CASES.glob('*.json')).read_text())
        verdicts = {c['verdict'] for c in ssi.judge(case, {'curves': [], 'points': []}, dispute='written input differs')}
        self.assertEqual(verdicts, {'indeterminate'})


if __name__ == '__main__':
    unittest.main()
