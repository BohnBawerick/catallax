"""What counts as a worse answer, and what a branch may not quietly change."""
from pathlib import Path
import tempfile
import unittest
from unittest import mock

import guard
import truth

SOLID = {'is': 'exact', 'solids': 1, 'volume': 1000.0, 'within': 0.5, 'closed': 'closed', 'reopen': 'exact',
         'read': True}


def changed(**fields):
    return {**SOLID, **fields}


class Worse(unittest.TestCase):
    def test_every_way_an_answer_gets_worse(self):
        for new in (
            {'is': 'refused', 'code': 'numbers.work-limit'},
            {'is': 'refused', 'code': 'crash'},
            changed(**{'is': 'approx'}),
            changed(solids=2),
            changed(read=False),
            changed(closed='open'),
            changed(closed='refused'),
            changed(volume=1001.5),
            changed(volume=None),
            changed(reopen='approx'),
            changed(reopen='request'),
            changed(**{'is': 'approx'}, request='exact'),
            changed(reopen='refused:step.open'),
            changed(reopen='volume:900.0'),
        ):
            with self.subTest(new=new):
                self.assertTrue(guard.worse(SOLID, new))

    def test_exact_on_request_stands_between(self):
        asked = changed(**{'is': 'approx'}, request='exact', reopen='request')
        self.assertEqual(guard.worse(asked, SOLID), [])
        self.assertEqual(guard.worse(asked, asked), [])
        self.assertTrue(guard.worse(asked, changed(**{'is': 'approx'}, reopen='request')))
        self.assertTrue(guard.worse(asked, {**asked, 'reopen': 'approx'}))

    def test_what_is_not_worse(self):
        self.assertEqual(guard.worse(SOLID, changed(volume=1000.9)), [])
        refused = {'is': 'refused', 'code': 'tolerant.hole'}
        for new in (SOLID, {'is': 'refused', 'code': 'another'}):
            self.assertEqual(guard.worse(refused, new), [])
        self.assertEqual(guard.worse(changed(**{'is': 'approx'}, closed='open'), SOLID), [])
        self.assertTrue(guard.worse(refused, {'is': 'refused', 'code': 'crash'}))


class Better(unittest.TestCase):
    def test_a_gain_is_to_be_recorded(self):
        refused = {'is': 'refused', 'code': 'tolerant.hole'}
        self.assertTrue(guard.better_than(refused, SOLID))
        self.assertTrue(guard.better_than(changed(reopen='approx'), SOLID))
        self.assertTrue(guard.better_than(changed(file=900.0), changed(file=1000.0), 1000.0))
        self.assertTrue(guard.better_than(changed(volume=1500.0), SOLID, 1000.0))

    def test_the_same_answer_is_no_gain(self):
        refused = {'is': 'refused', 'code': 'tolerant.hole'}
        for answer in (SOLID, refused, changed(file=900.0), changed(volume=1500.0)):
            for truth_known in (None, 1000.0):
                with self.subTest(answer=answer, truth=truth_known):
                    self.assertFalse(guard.better_than(answer, dict(answer), truth_known))


class Against(unittest.TestCase):
    """The full run compares two engines, and neither is known to be right."""
    def test_what_both_have_wrong_is_named_and_does_not_fail(self):
        wrong = changed(volume=1500.0)
        before = [{'part': 'p', 'step': step, 'answer': answer, 'truth': 1000.0} for step, answer in (
            ('same', wrong), ('moved', wrong), ('broken', SOLID), ('mended', wrong), ('new', {'is': 'refused', 'code': 'x'}))]
        after = {'same': wrong, 'moved': changed(volume=1600.0), 'broken': wrong, 'mended': SOLID, 'new': wrong}
        failures, shared = guard.against(before, after)
        self.assertEqual([line.split(':')[0] for line in failures], ['p moved', 'p broken', 'p new'])
        self.assertEqual(shared, ['p same'])


class Stuck(unittest.TestCase):
    def test_a_part_is_measured_against_its_neighbours(self):
        parts = {name: [{'step': 'open', 'cpu': 30}] for name in 'abcde'}
        slow_machine = {name: 75.0 for name in parts}
        self.assertEqual(guard.stuck(parts, slow_machine), [])
        self.assertEqual(len(guard.stuck(parts, {**slow_machine, 'c': 400.0})), 1)
        self.assertEqual(guard.stuck({'a': [{'step': 'open', 'cpu': 1}]}, {'a': 5.0}), [])


class Speed(unittest.TestCase):
    """Two engines, each with its own probe, are timed on the work that both do."""
    REFUSED = {'is': 'refused', 'code': 'direct.neighbourhood'}

    def least(self, old, new):
        """`old` and `new` give each step's answer and its processor seconds."""
        def probe(binary, job):
            did = {step: binary[step] for step in job['steps'] if step in binary}
            return ([{'step': step, 'answer': answer} for step, (answer, _) in did.items()], None,
                    sum(seconds for _, seconds in did.values()))
        with mock.patch.object(guard, 'probe', probe):
            return guard.least((old, new), {'steps': {'open': None, 'cut': [], 'move': []}})

    def test_slower_work_shows_and_more_work_does_not(self):
        old = {'open': (SOLID, 1.0), 'cut': (SOLID, 2.0), 'move': (self.REFUSED, 0.0)}
        self.assertEqual(self.least(old, {**old, 'cut': (SOLID, 6.0)}), ([3.0, 7.0], []))
        self.assertEqual(self.least(old, {**old, 'move': (SOLID, 9.0)}), ([3.0, 3.0], ['move']))
        self.assertEqual(self.least(old, {**old, 'move': (SOLID, 9.0), 'cut': (SOLID, 6.0)}), ([3.0, 7.0], ['move']))

    def test_a_known_fault_is_like_itself(self):
        fault = changed(file=900.0)
        self.assertTrue(guard.worse(fault, fault))
        self.assertTrue(guard.alike(fault, fault))
        self.assertFalse(guard.alike(fault, changed(file=950.0)))

    def test_a_step_that_one_probe_does_not_know_or_answers_otherwise_is_left_out(self):
        old = {'open': (SOLID, 1.0), 'cut': (SOLID, 2.0)}
        new = {'open': (SOLID, 1.0), 'cut': (changed(volume=900.0), 5.0), 'move': (SOLID, 9.0)}
        self.assertEqual(self.least(old, new), ([1.0, 1.0], ['cut', 'move']))
        self.assertIsNone(self.least({'open': (self.REFUSED, 0.0)}, new)[0])


class SavedFiles(unittest.TestCase):
    def test_a_file_that_stops_the_judge_costs_no_other_its_reading(self):
        with tempfile.TemporaryDirectory() as folder:
            judge = Path(folder) / 'judge.py'
            judge.write_text('import json, os, signal, sys\n'
                             'for path in json.loads(sys.argv[2]):\n'
                             '    if path in ("ABRT", "XCPU"):\n'
                             '        os.kill(os.getpid(), getattr(signal, "SIG" + path))\n'
                             '    print("@" + json.dumps([path, 5.0]), flush=True)\n')
            with mock.patch.object(truth, '__file__', str(judge)):
                read = truth.file_volumes(['a', 'ABRT', 'b', 'XCPU', 'c'])
        self.assertEqual(read, {'a': 5.0, 'ABRT': 0.0, 'b': 5.0, 'XCPU': None, 'c': 5.0})
        self.assertIn('does not finish', guard.worse(SOLID, changed(file=None))[0])
        self.assertIn('reads 0', guard.worse(SOLID, changed(file=0.0))[0])


class Anew(unittest.TestCase):
    def test_a_changed_judge_moves_only_what_it_reads_otherwise(self):
        rows = {(step, 'open'): {'part': step, 'step': 'open', 'answer': SOLID, 'truth': 990.0, 'truth_by': by}
                for step, by in (('moved', 'occt'), ('same', 'occt'), ('lost', 'occt'), ('ours', 'formula'))}
        given = {'moved': 1000.0, 'same': 990.001}

        def judge(rows):
            for (part, _), row in rows.items():
                if 'truth' not in row and part in given:
                    row['truth'] = given[part]
            return []
        with mock.patch.object(truth, 'add_truths', judge):
            moved, _ = truth.anew(rows)
        self.assertEqual(moved, ['moved open: 990.0 -> 1000.0'])
        self.assertEqual(list(rows['same', 'open']), ['part', 'step', 'answer', 'truth', 'truth_by'])
        self.assertEqual({part: row['truth'] for (part, _), row in rows.items()},
                         {'moved': 1000.0, 'same': 990.0, 'lost': 990.0, 'ours': 990.0})


class Truth(unittest.TestCase):
    """A volume from outside the code judges, whatever was recorded."""

    def test_a_wrong_volume_fails_and_a_right_one_passes(self):
        refused = {'is': 'refused', 'code': 'tolerant.trace'}
        wrong = changed(volume=1300.0)
        # Built where the record refused, but the wrong body.
        self.assertTrue(guard.worse(refused, wrong, truth=1000.0))
        self.assertEqual(guard.worse(refused, SOLID, truth=1000.0), [])
        # A recorded wrong volume is news unless it is marked a fault, and a
        # change to the right one is never worse.
        self.assertTrue(guard.worse(wrong, wrong, truth=1000.0))
        self.assertEqual(guard.worse(wrong, wrong, truth=1000.0, fault=True), [])
        self.assertTrue(guard.worse(wrong, changed(volume=1600.0), truth=1000.0, fault=True))
        self.assertEqual(guard.worse(wrong, SOLID, truth=1000.0, fault=True), [])

    def test_the_saved_file_is_read_outside(self):
        good, bad = changed(file=1000.0), changed(file=1400.0)
        self.assertEqual(guard.worse(good, good), [])
        # The screen's volume is right and the written file is not.
        self.assertTrue(guard.worse(good, bad))
        self.assertTrue(guard.worse({'is': 'refused', 'code': 'x'}, bad, truth=1000.0))
        self.assertEqual(guard.worse(bad, bad, fault=True), [])
        self.assertEqual(guard.worse(bad, good, fault=True), [])


class Records(unittest.TestCase):
    def lines(self, hole, **more):
        rows = [{'part': 'a', 'step': 'open', 'answer': SOLID},
                {'part': 'a', 'step': 'hole', 'do': [{'op': 'hole'}], 'answer': hole, **more}]
        return {(r['part'], r['step']): r for r in rows}

    def test_a_weaker_record_needs_a_new_reason(self):
        base = self.lines(SOLID, why='as first recorded')
        refused = {'is': 'refused', 'code': 'x'}
        self.assertTrue(guard.weakened(base, self.lines(refused)))
        self.assertTrue(guard.weakened(base, self.lines(refused, why='as first recorded')))
        self.assertEqual(guard.weakened(base, self.lines(refused, why='the old hole was wrong')), [])
        self.assertTrue(guard.weakened(base, self.lines(SOLID, fault='now a fault')))
        self.assertTrue(guard.weakened(base, {('a', 'open'): base['a', 'open']}))

    def test_a_wrong_answer_left_as_it_was_is_not_weakened(self):
        base = self.lines(changed(file=1400.0))
        self.assertEqual(guard.weakened(base, base), [])
        self.assertTrue(guard.weakened(base, self.lines(changed(file=1800.0))))

    def test_a_retired_part_may_go_and_a_fault_may_be_recorded_anew(self):
        base = self.lines({'is': 'refused', 'code': 'x'}, fault='out of work')
        self.assertEqual(guard.weakened(base, self.lines(SOLID)), [])
        gone = {('a', 'open'): {**base['a', 'open'], 'retired': 'covered by part b'}}
        self.assertEqual(guard.weakened(base, gone), [])
        self.assertEqual(guard.by_part(gone), {})


if __name__ == '__main__':
    unittest.main()
