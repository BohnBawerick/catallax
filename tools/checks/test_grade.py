"""Planted answers: what a change may do to one, and what it may not."""
import copy
import json
import unittest

import grade


def interval(value, width=0):
    return {'lo': str(value - width), 'hi': str(value + width)}


def answer(**fields):
    return {'format': 'catallax-manifest/3', 'status': 'answered', 'exact': True, 'marks': [], 'refusal': None,
            **fields}


def refused(code):
    return answer(status='refused', exact=False, refusal={'code': code})


def measured(size, origin=(0, 0, 0), valid=True):
    """What raw_step.py finds in the STEP file of a block."""
    x, y, z = size
    volume, near = x * y * z, 1e-6
    return {'valid': valid, 'solids': 1, 'faces': 6,
            'volume': {'lo': volume - near, 'hi': volume + near},
            'area': {'lo': 2 * (x * y + y * z + z * x) - near, 'hi': 2 * (x * y + y * z + z * x) + near},
            'centroid': [{'lo': a + b / 2 - near, 'hi': a + b / 2 + near} for a, b in zip(origin, size)],
            'bounding_box': [{'lo': value - near, 'hi': value + near}
                             for value in (*origin, *(a + b for a, b in zip(origin, size)))]}


BLOCK = measured((1, 2, 3))


class Planted(unittest.TestCase):
    def graded(self, before, after, shapes=None, empty=False):
        """The rows of one part; with shapes, both sides write a different STEP file."""
        files = [{'answer.step': 'ab'[side] * 64} if shapes and shapes[side] else {} for side in (0, 1)]
        return [grade.row('p/0', *row) for row in grade.grade(before, after, files, shapes or (None, None), empty)]

    def expect(self, rows, name, cause=''):
        """The worst grade, one of its causes, and whether it needs an entry."""
        self.assertEqual(rows[0]['grade'], name, rows)
        self.assertTrue(any(cause in row['cause'] for row in rows if row['grade'] == name), rows)
        self.assertEqual(bool(grade.judge(rows, [])), name in ('wrong', 'disputed', 'worse'))

    def accept(self, rows):
        return [[row['grade'], row['cause'], row['part']] for row in rows]


class StepFileTests(Planted):
    def test_a_recipe_that_states_no_properties_can_change_its_file(self):
        recipe = answer(step={'max_deviation': '0'})
        self.expect(self.graded(recipe, recipe, (BLOCK, BLOCK)), 'changed', 'answer.step')

    def test_a_shape_that_moves_or_turns_into_another_does_not_pass(self):
        recipe = answer(step={'max_deviation': '0'})
        stated = answer(properties={'volume': interval(6), 'area': interval(22),
                                    'centroid': [interval(0.5), interval(1), interval(1.5)]})
        for name, shape in (('moved', measured((1, 2, 3), (0, 0, 1000))), ('slab', measured((1, 1, 6)))):
            with self.subTest(shape=name):
                self.expect(self.graded(recipe, recipe, (BLOCK, shape)), 'disputed', 'another shape')
                rows = self.graded(stated, stated, (BLOCK, shape))
                self.expect(rows, 'wrong', 'contradicts the stated')
                self.assertTrue(grade.judge(rows, self.accept(rows)))

    def test_an_invalid_file_and_a_loose_exact_one_are_wrong(self):
        recipe = answer(step={'max_deviation': '0'})
        self.expect(self.graded(recipe, recipe, (BLOCK, {'valid': False})), 'wrong', 'not a valid solid')
        self.expect(self.graded(recipe, answer(step={'max_deviation': '1/1000'}), (BLOCK, BLOCK)), 'wrong', 'exact')

    def test_a_corrected_number_passes_when_the_file_settles_it(self):
        old = answer(properties={'volume': interval(7), 'area': interval(23)}, result={'faces': 7})
        new = answer(properties={'volume': interval(6), 'area': interval(22)}, result={'faces': 6})
        self.expect(self.graded(old, new, (BLOCK, BLOCK)), 'changed', 'corrected properties.area')

    def test_a_corrected_shape_needs_a_person_to_say_the_old_one_was_wrong(self):
        # A dropped fillet looks just like this: file and number agree.
        old = answer(properties={'volume': interval(6), 'area': interval(22)})
        new = answer(properties={'volume': interval(7), 'area': interval(30)})
        rows = self.graded(old, new, (BLOCK, measured((1, 1, 7))))
        self.expect(rows, 'disputed', 'another shape')
        [row] = rows
        entry = {'cause': row['cause'], 'corrected_parts': ['p/0'], 'why': 'the old shape kept a cut-off corner'}
        allowed = grade.accepted(json.dumps({'format': grade.FORMAT, 'entries': [entry]}))
        self.assertEqual(grade.judge(rows, allowed), [])
        # Without a file nothing settles the number either.
        self.expect(self.graded(old, new), 'disputed', 'properties.area contradicts the old answer')

    def test_a_new_number_nothing_can_check_is_wrong(self):
        new = answer(properties={'status': 'answered', 'values': {'volume': interval(5)}})
        self.expect(self.graded(refused('x'), new), 'wrong', 'nothing to check it by')
        self.expect(self.graded(refused('x'), new, empty=True), 'wrong', 'nothing to check it by')
        self.expect(self.graded(refused('x'), new, (None, measured((1, 1, 5)))), 'better', 'now answered (was x)')
        self.expect(self.graded(refused('x'), answer(properties={'volume': interval(0)}), empty=True), 'better')


class StatementTests(Planted):
    """A loss inside an answer is a loss, wherever it stands."""

    NAMES = {'status': 'passed', 'gate': 'brep', 'waiting': [],
             'brep': {'status': 'passed', 'summary': {'faces': {'survived': 6, 'renamed': 0, 'lost': 0}},
                      'unnamed_after': {'faces': 0, 'edges': 0}},
             'field': {'status': 'passed', 'summary': {'survived': 6, 'renamed': 0, 'lost': 0}}}

    def changed(self, base, *path, to):
        result = copy.deepcopy(base)
        target = result
        for key in path[:-1]:
            target = target[key]
        target[path[-1]] = to
        return result

    def test_every_planted_loss_needs_an_entry(self):
        base = answer(
            field={'status': 'answered', 'points': [{'point': ['1'], 'location': 'inside'}]},
            edit={'status': 'answered', 'resolved': [{'reference': 'top', 'status': 'resolved'}]},
            comparison={'verdict': 'agree', 'sampled_distance_upper_mm': '1/1000',
                        'import_agreement': {'volume_agrees': True}},
            marks=[{'code': 'x', 'bound': '1/1000'}], properties={'volume': interval(6, 0.001)},
            names={'faces': [{'face': 1, 'origins': ['a']}]}, name_edit=self.NAMES)
        budget = {'status': 'refused', 'refusal': {'code': 'numbers.operation-budget'}}
        for grade_name, cause, path, to in (
                ('worse', 'field now refused (numbers.operation-budget)', ('field',), budget),
                ('worse', 'edit now refused', ('edit',), budget),
                ('worse', 'edit.resolved[] now missing', ('edit', 'resolved', 0, 'status'), 'missing'),
                ('worse', 'no longer states edit.resolved', ('edit', 'resolved'), []),
                ('disputed', 'field.points[].location', ('field', 'points', 0, 'location'), 'outside'),
                ('worse', 'no longer comparison.import_agreement.volume_agrees',
                 ('comparison', 'import_agreement', 'volume_agrees'), False),
                ('worse', 'larger comparison.sampled_distance_upper_mm',
                 ('comparison', 'sampled_distance_upper_mm'), '50'),
                ('worse', 'comparison.verdict now unresolved', ('comparison', 'verdict'), 'unresolved'),
                ('wrong', 'comparison.verdict now disagree', ('comparison', 'verdict'), 'disagree'),
                ('worse', 'no longer states marks[].bound', ('marks',), [{'code': 'x'}]),
                ('worse', 'new mark y', ('marks',), [{'code': 'x', 'bound': '1/1000'}, {'code': 'y'}]),
                ('worse', 'looser properties.volume', ('properties', 'volume'), interval(6, 0.1)),
                ('worse', 'no longer states properties', ('properties',), None),
                ('worse', 'no longer states names.faces[]', ('names', 'faces', 0, 'origins'), ['b']),
                ('worse', 'name_edit.brep now waiting', ('name_edit', 'brep'), {'status': 'waiting'}),
                ('worse', 'more name_edit.field.summary.lost', ('name_edit', 'field', 'summary', 'lost'), 6),
                ('worse', 'more name_edit.brep.unnamed_after.faces',
                 ('name_edit', 'brep', 'unnamed_after', 'faces'), 8),
                ('worse', 'no longer exact', ('exact',), False)):
            with self.subTest(cause=cause):
                rows = self.graded(base, self.changed(base, *path, to=to))
                self.expect(rows, grade_name, cause)
                self.assertEqual(len(rows), 1, rows)
        # A status that falls for its own reason is not a repeat of another loss.
        rows = self.graded(base, answer(**{**base, 'status': 'bounded', 'name_edit': None}))
        self.assertEqual({row['cause'] for row in rows}, {'now bounded', 'no longer states name_edit'})
        for grade_name, cause, path, to in (
                ('better', 'mark x gone', ('marks',), []),
                ('better', 'tighter properties.volume', ('properties', 'volume'), interval(6)),
                ('changed', 'differs in marks', ('marks', 0, 'detail'), 'other words')):
            with self.subTest(cause=cause):
                self.expect(self.graded(base, self.changed(base, *path, to=to)), grade_name, cause)

    def test_a_number_outside_the_properties_is_a_number_too(self):
        face = answer(face_measurements={'faces': [{'area': '100'}]})
        self.expect(self.graded(face, answer(face_measurements={'faces': [{'area': '-7'}]})), 'disputed')
        self.expect(self.graded(answer(result={'faces': 6}), answer(result={'faces': 5})), 'disputed')
        # With its quantities unmoved, a body may be cut into other faces.
        self.expect(self.graded(*(answer(result={'faces': faces}, properties={'volume': interval(6)})
                                  for faces in (6, 5))), 'changed', 'on the same shape')

    def test_fewer_labels_are_no_loss(self):
        # A row without a name has no place of its own, so its labels pool.
        before = answer(names={'edges': [{'edge': 1, 'name': None}, {'edge': 2, 'name': None}]})
        self.expect(self.graded(before, answer(names={'edges': [{'edge': 7, 'name': None}]})), 'changed')

    def test_a_field_answer_that_starts_to_answer_has_no_file_to_check(self):
        new = answer(field={'status': 'answered', 'points': [{'point': ['1'], 'value': {'mm': interval(2)}}]})
        self.expect(self.graded(refused('x'), new), 'better', 'now answered (was x)')

    def test_a_refusal_for_work_is_a_slower_method(self):
        rows = self.graded(refused('features.unsupported'), refused('numbers.operation-budget'))
        self.expect(rows, 'worse', 'refusal features.unsupported -> numbers.operation-budget')
        self.expect(self.graded(refused('a.b'), refused('a.c')), 'changed', 'refusal a.b -> a.c')

    def test_a_statement_without_a_kind_asks_for_one(self):
        before, after = answer(step={'wobble': 1}), answer(step={'wobble': 2})
        for pair in ((before, after), (answer(step={}), after)):
            rows = self.graded(*pair)
            self.expect(rows, 'wrong', 'unknown kind of claim step.wobble: name its kind in KINDS')
            self.assertTrue(grade.judge(rows, self.accept(rows)))
        self.expect(self.graded(answer(), answer(status='pondering')), 'wrong', 'rank it in WORDS')
        self.expect(self.graded(face := answer(faces=[{'area': '1'}]), answer(faces=[{'area': 'large'}])),
                    'wrong', 'unknown kind of claim faces[].area')
        self.assertEqual(self.graded(face, copy.deepcopy(face))[0]['grade'], 'same')


class EntryTests(Planted):
    ENTRY = {'cause': 'looser properties.volume', 'gained': 'g', 'gained_parts': 1, 'lost': 'l',
             'lost_parts': ['replay/5'], 'why': 'w'}

    def covers(self, part, current, base=()):
        text = [json.dumps({'format': grade.FORMAT, 'entries': list(entries)}) for entries in (current, base)]
        row = grade.row(part, 'worse', self.ENTRY['cause'])
        return grade.judge([row], grade.accepted(*text)) == []

    def test_only_a_part_this_change_adds_is_covered(self):
        entry, reworded = self.ENTRY, dict(self.ENTRY, why='w.')
        grown = dict(entry, lost_parts=['replay/5', 'replay/9'])
        self.assertTrue(self.covers('replay/5', [entry]))
        self.assertFalse(self.covers('replay/5', [entry], [entry]))
        self.assertFalse(self.covers('replay/5', [reworded], [entry]))
        self.assertFalse(self.covers('replay/5', [grown], [entry]))
        self.assertTrue(self.covers('replay/9', [grown], [entry]))
        # A second loss on the same part is explained by its own entry.
        self.assertTrue(self.covers('replay/5', [entry, reworded], [entry]))

    def test_two_losses_accepted_apart_are_accepted_together(self):
        before = answer(properties={'volume': interval(10)}, step={'max_deviation': '0'})
        after = answer(properties={'volume': interval(10, 1)}, step={'max_deviation': '1/100000000'})
        rows = self.graded(before, after)
        self.assertEqual([row['cause'] for row in rows],
                         ['larger step.max_deviation', 'looser properties.volume'])
        entries = [dict(self.ENTRY, cause=row['cause'], lost_parts=['p/0']) for row in rows]
        for count, expected in ((0, 2), (1, 1), (2, 0)):
            allowed = grade.accepted(json.dumps({'format': grade.FORMAT, 'entries': entries[:count]}))
            self.assertEqual(len(grade.judge(rows, allowed)), expected)

    def test_an_entry_accepts_only_its_own_grade_and_is_filled_in(self):
        rows = [grade.row('replay/5', 'disputed', self.ENTRY['cause'])]
        allowed = grade.accepted(json.dumps({'format': grade.FORMAT, 'entries': [self.ENTRY]}))
        [error] = grade.judge(rows, allowed)
        skeleton = json.loads(error.splitlines()[-1])
        self.assertEqual(skeleton['corrected_parts'], ['replay/5'])
        for entry in (skeleton, dict(self.ENTRY, why=' '), dict(self.ENTRY, extra=1)):
            with self.assertRaisesRegex(ValueError, 'all filled in'):
                grade.entries(json.dumps({'format': grade.FORMAT, 'entries': [entry]}))


if __name__ == '__main__':
    unittest.main()
