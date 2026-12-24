"""Two answers' STEP files, measured by OpenCASCADE and graded as every check does."""
import contextlib
import json
import os
from pathlib import Path
import re
import sys
import tempfile
import unittest

from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder
from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt
from OCP.STEPControl import STEPControl_AsIs, STEPControl_Writer
from OCP.TopAbs import TopAbs_EDGE
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / 'tools/checks'), str(ROOT / 'tools/release')]
import checks
import grade
import raw_step
import release


def block(size=(10, 10, 10), origin=(0, 0, 0)):
    return BRepPrimAPI_MakeBox(gp_Pnt(*origin), *size).Shape()


def rounded(shape):
    fillet = BRepFilletAPI_MakeFillet(shape)
    fillet.Add(2.0, TopoDS.Edge(TopExp_Explorer(shape, TopAbs_EDGE).Current()))
    return fillet.Shape()


def drilled(shape):
    axis = gp_Ax2(gp_Pnt(5, 5, -1), gp_Dir(0, 0, 1))
    return BRepAlgoAPI_Cut(shape, BRepPrimAPI_MakeCylinder(axis, 2, 12).Shape()).Shape()


def around(value):
    return {'lo': str(value - 1e-6), 'hi': str(value + 1e-6)}


class StepCompareTests(unittest.TestCase):
    """Real files: a right one passes however it was written, a wrong one does not."""

    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.count = 0

    def write(self, shape, edit=lambda text: text):
        """A case folder with this shape's STEP file, never twice the same bytes."""
        self.count += 1
        folder = self.root / str(self.count)
        folder.mkdir()
        writer = STEPControl_Writer()
        with raw_step.quiet():
            writer.Transfer(shape, STEPControl_AsIs)
            writer.Write(str(folder / 'answer.step'))
        text = (folder / 'answer.step').read_text()
        (folder / 'answer.step').write_text(edit(text).replace(
            'ISO-10303-21;', f'ISO-10303-21;\n/* {self.count} */', 1))
        return folder

    def grades(self, before, after, old={}, new={}):
        """Through the function the replay, rebuild and release checks all call."""
        def manifest(stated):
            return {'format': 'catallax-manifest/3', 'status': 'answered', 'exact': True, 'marks': [],
                    'refusal': None, 'step': {'file': 'answer.step', 'max_deviation': '1/1000000000'}, **stated}

        rows = checks.graded(None, STAND_IN, sys.executable, [
            ('p/0', (manifest(old), before), (manifest(new), after), {'problem': {}})])
        return {(row['grade'], row['cause']) for row in rows}, bool(grade.judge(rows, [])), grade.judge(
            rows, [[row['grade'], row['cause'], row['part']] for row in rows])

    def test_a_right_file_passes_whatever_its_manifest_states(self):
        base = self.write(block())
        volume = {'volume': around(1000)}
        for name, stated in (('recipe', {}), ('question', {'properties': volume}),
                             ('certified', {'properties': {'status': 'answered', 'values': volume}})):
            with self.subTest(manifest=name):
                found, fails, _ = self.grades(base, self.write(block()), stated, stated)
                self.assertEqual({name for name, _ in found}, {'changed'})
                self.assertFalse(fails)

    def test_the_same_part_cut_into_other_faces_passes(self):
        # Two halves joined without merging their faces, and a drilled block.
        halves = BRepAlgoAPI_Fuse(block((5, 10, 10)), block((5, 10, 10), (5, 0, 0))).Shape()
        for name, before, after in (('split walls', block(), halves),
                                    ('split walls around a hole', drilled(block()), drilled(halves))):
            with self.subTest(part=name):
                found, fails, _ = self.grades(self.write(before), self.write(after),
                                              {'result': {'faces': 6}}, {'result': {'faces': 10}})
                self.assertEqual(found, {('changed', 'other result.faces on the same shape')})
                self.assertFalse(fails)

    def test_another_shape_needs_a_reason_even_with_the_right_volume(self):
        base = self.write(block())
        volume = {'properties': {'volume': around(1000)}}
        for name, shape in (('moved', block(origin=(1000, 0, 0))), ('slab', block((1, 10, 100)))):
            with self.subTest(shape=name):
                found, fails, _ = self.grades(base, self.write(shape), volume, volume)
                [(verdict, cause)] = found
                self.assertEqual(verdict, 'disputed')
                self.assertIn('answer.step holds another shape: ', cause)
                self.assertTrue(fails)

    def test_a_dropped_fillet_needs_a_reason_though_its_number_agrees(self):
        base = self.write(rounded(block()))
        whole, cut = 1000, 1000 - 10 * (4 - 3.141592653589793)
        found, fails, still = self.grades(base, self.write(block()), {'properties': {'volume': around(cut)}},
                                          {'properties': {'volume': around(whole)}})
        self.assertEqual({name for name, _ in found}, {'disputed'})
        self.assertTrue(fails)
        self.assertEqual(still, [])

    def test_a_false_number_or_a_broken_solid_fails_whatever_an_entry_says(self):
        base = self.write(block())
        volume = {'properties': {'volume': around(1000)}}
        for name, after, stated in (
                ('wrong volume', self.write(block((10, 10, 9))), volume),
                ('false number', self.write(block()), {'properties': {'volume': around(900)}}),
                ('a face missing', self.write(block(), lambda text: re.sub(
                    r"(CLOSED_SHELL\('',\()#\d+,", r'\1', text)), volume)):
            with self.subTest(case=name):
                found, _, still = self.grades(base, after, volume, stated)
                self.assertIn('wrong', {name for name, _ in found})
                self.assertTrue(still)

    def test_a_false_old_number_is_corrected_without_an_entry(self):
        found, fails, _ = self.grades(self.write(block()), self.write(block()),
                                      {'properties': {'volume': around(900), 'area': around(500)}},
                                      {'properties': {'volume': around(1000), 'area': around(600)}})
        self.assertEqual({name for name, _ in found}, {'changed'})
        self.assertIn(('changed', 'corrected properties.area: answer.step holds the new value'), found)
        self.assertFalse(fails)

    def test_the_direct_audit_reads_every_replayed_file(self):
        folder = self.write(block())
        report = self.root / 'run.json'
        checks.write(report, {'cases': [{'path': str(folder)}], 'replay_indices': [0]})
        with open(os.devnull, 'w') as sink, contextlib.redirect_stdout(sink):
            self.assertFalse(raw_step.main(report))
            (folder / 'answer.step').write_text('not a STEP file')
            self.assertTrue(raw_step.main(report))


class STAND_IN:
    """The two things grading asks of the release module, without a driver."""
    OUTPUTS = release.OUTPUTS

    @staticmethod
    def rebuild_manifest(_driver, manifest, _request):
        return json.loads(json.dumps(manifest))


if __name__ == '__main__':
    unittest.main()
