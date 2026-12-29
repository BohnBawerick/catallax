"""What counts as a worse answer, and what a branch may not quietly change."""
from pathlib import Path
import tempfile
import unittest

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
            changed(reopen='refused:step.open'),
            changed(reopen='volume:900.0'),
        ):
            with self.subTest(new=new):
                self.assertTrue(guard.worse(SOLID, new))

    def test_what_is_not_worse(self):
        self.assertEqual(guard.worse(SOLID, changed(volume=1000.9)), [])
        refused = {'is': 'refused', 'code': 'tolerant.hole'}
        for new in (SOLID, {'is': 'refused', 'code': 'another'}):
            self.assertEqual(guard.worse(refused, new), [])
        self.assertEqual(guard.worse(changed(**{'is': 'approx'}, closed='open'), SOLID), [])
        self.assertTrue(guard.worse(refused, {'is': 'refused', 'code': 'crash'}))


class Census(unittest.TestCase):
    """A census file is judged on its solids and its first reading's work."""

    def test_a_lost_solid_or_a_third_more_work_fails(self):
        old = {'is': 'approx', 'solids': 3, 'surfaces': 0, 'read_work': 900_000}
        self.assertEqual(guard.worse(old, {**old, 'read_work': 1_200_000}), [])
        self.assertTrue(guard.worse(old, {**old, 'read_work': 1_200_001}))
        self.assertTrue(guard.worse(old, {**old, 'solids': 2, 'surfaces': 1}))
        # More solids may cost more work: a body that is read again takes its share.
        self.assertEqual(guard.worse(old, {**old, 'solids': 4, 'read_work': 3_000_000}), [])
        # Work is watched also where no body was a solid before.
        none = {**old, 'is': 'refused', 'solids': 0, 'surfaces': 3}
        self.assertTrue(guard.worse(none, {**none, 'read_work': 2_000_000}))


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


class Measures(unittest.TestCase):
    """OpenCASCADE's measures, as they have gone wrong on real saved files."""

    def test_the_volume_is_what_two_measures_agree_on(self):
        for (integral, gauss, mesh, kronrod), held in (
            ((1393.66, 1393.70, 1393.6, None), (1393.66, None)),
            # The mesh alone is wrong: the file is right, and meshes wrong.
            ((1059.74, 1059.62, 517.98, 1059.74), (1059.74, 517.98)),
            # One integral alone is wrong.
            ((819.18, 822.96, 822.93, 822.95), (822.95, None)),
            ((233210.6, 235017.6, 233161.5, None), (233210.6, None)),
            # Both of the first two integrals are wrong.
            ((118813.6, 106026.5, 105809.2, 105818.3), (105818.3, None)),
            # A face that could not be meshed, and a file that holds nothing.
            ((839867.3, 839865.5, None, 839866.0), (839866.0, 0.0)),
            ((-1006.6, 5368.8, None, 2100.0), (0.0, 0.0)),
        ):
            with self.subTest(integral=integral):
                self.assertEqual(truth.consensus(integral, gauss, mesh, lambda: kronrod), held)

    def test_a_wrong_mesh_is_a_fault_of_its_own(self):
        good = changed(file=1000.0)
        meshed = changed(file=1000.0, mesh=480.0)
        self.assertTrue(guard.worse(good, meshed))
        self.assertTrue(guard.worse({'is': 'refused', 'code': 'x'}, meshed, truth=1000.0))
        self.assertEqual(guard.worse(meshed, meshed, fault=True), [])
        self.assertEqual(guard.worse(meshed, good, fault=True), [])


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

    def test_the_list_keeps_each_part_apart_and_each_step_on_its_own_lines(self):
        rows = self.lines(SOLID)
        rows['b', 'open'] = {'part': 'b', 'step': 'open', 'answer': SOLID}
        with tempfile.TemporaryDirectory() as folder:
            guard.write_list(folder, list(rows.values()))
            self.assertEqual(guard.read_list(guard.list_text(folder)), rows)
            # Writing one part leaves the others, and git can merge two steps.
            guard.write_list(folder, [rows['b', 'open']])
            self.assertEqual(guard.read_list(guard.list_text(folder)), rows)
            self.assertIn('}\n\n{', (Path(folder) / 'a.jsonl').read_text())

    def test_a_retired_part_may_go_and_a_fault_may_be_recorded_anew(self):
        base = self.lines({'is': 'refused', 'code': 'x'}, fault='out of work')
        self.assertEqual(guard.weakened(base, self.lines(SOLID)), [])
        gone = {('a', 'open'): {**base['a', 'open'], 'retired': 'covered by part b'}}
        self.assertEqual(guard.weakened(base, gone), [])
        self.assertEqual(guard.by_part(gone), {})


class Convert(unittest.TestCase):
    """A branch's edits of the old one-file list, put into main's newer lines."""

    def test_both_sides_of_a_line_survive(self):
        key, gone, new = ('a', 'hole'), ('a', 'cut'), ('b', 'open')
        refused = {'is': 'refused', 'code': 'x'}
        line = lambda answer, **more: {'part': key[0], 'step': key[1], 'answer': answer, **more}
        base = {key: line(changed(file=1.0)), gone: {'part': 'a', 'step': 'cut', 'answer': refused}}
        # The branch changed the volume and added a part; main read the file again.
        theirs = {key: line(changed(file=1.0, volume=900.0)), gone: base[gone],
                  new: {'part': 'b', 'step': 'open', 'answer': SOLID}}
        ours = {key: line(changed(file=2.0), fault='meshed wrong'), gone: base[gone]}
        rows, touched, look = guard.converted(base, theirs, ours)
        self.assertEqual((rows[key]['answer']['volume'], rows[key]['answer']['file'], rows[key]['fault']),
                         (900.0, 2.0, 'meshed wrong'))
        self.assertEqual((rows[new], touched, look), (theirs[new], {'a', 'b'}, []))

        # Built turned to refused is taken whole; a clash keeps the branch's and says so.
        rows, _, look = guard.converted(base, {key: line(refused), gone: base[gone]}, ours)
        self.assertEqual(rows[key]['answer'], refused)
        rows, _, look = guard.converted(base, {key: line(changed(file=3.0)), gone: base[gone]}, ours)
        self.assertEqual(rows[key]['answer']['file'], 3.0)
        self.assertEqual(len(look), 1)


if __name__ == '__main__':
    unittest.main()
