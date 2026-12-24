#!/usr/bin/env python3
"""Grade changed answers and require every loss to be explained.

The rule is in docs/BUILDING.md, "Replacing older methods". Every check that
compares an answer with a recorded or base one grades it here: one walk over
all the answer states, each statement judged by its kind, and one measurement
of the STEP files. Nothing is passed over because no one listed it: a changed
statement of an undeclared kind fails until KINDS names its kind.
"""
from collections import Counter
from fractions import Fraction
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[2]
TRADE_OFFS = 'tools/checks/trade-offs.json'
FORMAT = 'catallax-trade-offs/1'
# What an entry says, by the grade it accepts.
ENTRIES = {
    'worse': dict(cause=str, gained=str, gained_parts=int, lost=str, lost_parts=list, why=str),
    'disputed': dict(cause=str, corrected_parts=list, why=str)}
GRADES = ('wrong', 'disputed', 'worse', 'better', 'changed', 'same')
# Below these an enclosure's width or a stated error is digits, not accuracy.
# The relative figure is the verification exchange's volume accuracy
# (docs/VERIFY-INTERFACE.md); the absolute one is a distance in mm.
RELATIVE_WIDTH = Fraction(1, 10 ** 12)
SMALL_BOUND = Fraction(1, 10 ** 12)
# A number stated without an enclosure is a rounded one.
ROUNDED = Fraction(1, 10 ** 9)
# The most a STEP file may leave an answer that is called exact, in mm.
EXACT_STEP = Fraction(1, 10 ** 7)

# The kind of each statement, by its key; 'parent.key' wins over 'key'.
KINDS = {key: kind for kind, keys in {
    # A word from WORDS.
    'verdict': 'status verdict completeness topology orientation location direction.kind',
    # A refusal code. A refusal for work is a slower method, not another limit.
    'reason': 'refusal.code',
    # True is what a user wants, or false is.
    'good': 'exact watertight converged within_field_enclosures volume_agrees resolved matches_origin '
            'display_ready selectable',
    'bad': 'approximate exhausted over_target is_error edit_state.failed',
    # A complaint, or a list of them: stating one is worse than none.
    'flaw': 'error repair marks findings not_comparable waiting',
    # Counts where fewer is better.
    'fewer': 'lost renamed unnamed_before unnamed_after',
    # An error or tolerance: smaller is better, below zero is nonsense.
    'bound': 'max_deviation definition_deviation max_deviation_mm trim_deviation_mm deviation_bound_mm bound '
             'model_bound_mm tessellation_bound_mm encoding_rounding_bound_mm model_chord_bound_mm '
             'definition_bound_mm file_to_model_bound_mm file_to_definition_bound_mm '
             'uniform_signed_distance_bound fit_bound exception.enclosure local_tolerance_mm '
             'sampled_distance_upper_mm sampled_max_mm distance_upper_mm upper_mm source_upper_mm '
             'display_upper_mm composed_upper_mm inertia_residual fitted_trim_bound_mm '
             'chord_tolerance_mm requested_chord_tolerance_mm requested_tolerance_mm tolerance_mm '
             'requested_file_to_model_mm modelling_tolerance_mm comparison_accuracy_mm measured_bound '
             'scalar_rounding_limit_mm max_scalar_rounding_error_mm max_direction_ratio_rounding_error '
             'spline_rounding recorded_tolerance_mm rounding_error_mm largest_errors '
             'largest_entity_tolerance_mm face_upper_mm edge_upper_mm',
    # Accepted work, compared operation by operation.
    'work': 'used',
    # A measured or proved quantity: two of them about one part must agree.
    'number': 'volume area centroid inertia deviation_mm mm unsigned_distance_mm components '
              'volume_mm3 area_mm2 centre_of_mass bounding_box',
    # How a shape is cut into pieces: free to change while the shape does not.
    'count': 'lumps shells solids faces edges ring_edges vertices faces_by_kind edges_by_kind',
    # Any other statement about the part.
    'fact': 'result.kind empty proven_empty representation mass_bodies seams checks complete_body_bound',
    # A block to read into, where its key alone would name a label.
    'block': 'numerical.source',
    # Digits, costs, labels, inputs and repeats of the above: no claim of their own.
    'note': 'format detail file sha256 bytes unit units scope coverage proof kernel version backend question_id '
            'identity certificate.evidence evidence evidence_records decide_once bounded_decisions settings '
            'retained_target spline domain hard_limit source shortest_neighbouring_edge file_region model_region '
            'narrowest_neighbouring_face role decisions display_diagnostics cells sequence replay '
            'id face edge vertex origins name names.name reference point code kind phase gate operation log_scope '
            'nested question refusal.step refusal.stage marks.step edit.step before survived published_after '
            'faces_checked edges_checked missing missing_faces missing_edges renamed_edges '
            'absolute relative decimal_places approximated_curves added_vertices added_edges surface_envelopes '
            'display.vertices printing.vertices triangles triangle_range group forward_vertices reverse_samples '
            'not_comparable.step reason brep_faces field_faces gap pass witness witnesses scale scale_digits '
            'coordinate_bound_mm coordinate_encoding component_preservation cell_cap_applicable max_cells '
            'max_vertices metadata density_metadata material_metadata field_accuracy route category rule case_kind '
            'definition target deviation_scope parameters parameter_range before_mm after_mm levers native_trims '
            'work_stages',
}.items() for key in keys.split()}
WHOLE = ('note', 'fewer', 'bound', 'number')  # These hold for everything below their key.
WORDS = {word: rank for rank, words in {
    3: 'answered passed agree resolved survived proven ok unique inside outside boundary admitted '
       'proven-two-sided closed-opposite-edges-and-cyclic-vertex-links material-outward-including-cavities',
    2: 'bounded renamed',
    1: 'unresolved unproven ambiguous undefined indeterminate',
    0: 'refused failed lost missing waiting invalid invalid-question interrupted',
    -1: 'disagree internal-error'}.items() for word in words.split()}
NO_ANSWER = {None, 'refused', 'waiting', 'invalid', 'invalid-question', 'interrupted', 'internal-error'}
# What tells one row of a list from the next, wherever it stands.
NAMING = ('phase', 'kernel', 'step', 'operation', 'log_scope', 'question', 'id', 'name', 'reference',
          'feature', 'slot', 'point')
WORK_REFUSALS = {'numbers.operation-budget', 'numbers.budget-exhausted', 'numbers.deadline'}


def digest(value):
    text = json.dumps(value, sort_keys=True, separators=(',', ':'), ensure_ascii=False)
    return hashlib.sha256(text.encode()).hexdigest()


def number(value):
    try:
        return None if value is None or isinstance(value, bool) else Fraction(value)
    except (ValueError, TypeError, ZeroDivisionError, OverflowError):
        return {'infinity': math.inf, '-infinity': -math.inf}.get(value) if isinstance(value, str) else None


def meets(a, b):
    return a[0] <= b[1] and b[0] <= a[1]


def rows(items, ordered):
    """(identity, row) of a list: by name where a row has one, else by place."""
    for index, row in enumerate(items):
        if ordered or not isinstance(row, dict):
            yield (str(index),), row
        elif row.get('origins'):
            # A merged face still answers to each name it holds.
            for origin in row['origins']:
                yield ('', json.dumps(origin, sort_keys=True)), row
        elif row.get('code'):
            yield ('', row['code']), row
        else:
            names = [row[key] if isinstance(row[key], str) else json.dumps(row[key], sort_keys=True)
                     for key in NAMING if row.get(key) is not None]
            yield ('', *names), row


def claims(value, path=(), held=None):
    """Every statement below `value`: (path, kind, value)."""
    names = [part for part in path if isinstance(part, str)]
    kind = KINDS.get('.'.join(names[-2:])) or held or KINDS.get(names[-1] if names else '')
    below = kind if kind in WHOLE else None
    if value is None:
        return
    if isinstance(value, dict) and names and names[-1].endswith('_by_kind'):
        yield path, 'count', value
    elif isinstance(value, dict):
        for low, high in (('lo', 'hi'), ('lower', 'upper')):
            span = [number(value.get(low)), number(value.get(high))]
            if kind != 'note' and None not in span:
                yield (path, 'bound', span[1]) if kind == 'bound' else (path, 'number', span)
                return
        for key, child in value.items():
            yield from claims(child, path + (key,), below)
    elif isinstance(value, list):
        for name, row in rows(value, kind == 'number'):
            if name[1:] and kind != 'note':
                yield path + (name,), 'flaw' if kind == 'flaw' else 'row', True
            yield from claims(row, path + (name,), below or (kind if not isinstance(row, dict) else None))
    elif kind in ('bound', 'work', 'number', 'fewer', 'count') and number(value) is not None:
        value = number(value)
        yield path, kind, value if kind != 'number' else [value - ROUNDED * abs(value) - SMALL_BOUND,
                                                          value + ROUNDED * abs(value) + SMALL_BOUND]
    else:  # A quantity in words is not one.
        yield path, 'unknown' if kind in (None, 'bound', 'work', 'number', 'fewer', 'count') else kind, value


def label(path):
    return ''.join('[]' if not isinstance(part, str) else '.' + part for part in path).lstrip('.')


def table(answer):
    """The statements by path; one path can hold several, as repeated calls do."""
    result = {}
    for path, kind, value in claims(answer):
        result.setdefault(path, (kind, []))[1].append(value)
    return result


def compare(before, after):
    """What moved between two answers.

    Returns (grade, path, cause) for each finding and the statements that
    contradict each other, which only a measurement or a person can settle.
    """
    old, new = table(before), table(after)
    held = {path[:end] for path in new for end in range(len(path) + 1)}
    found, conflicts, refused, answered, settled = [], [], [], [], set()

    def under(path, prefixes):
        return any(path[:len(prefix)] == prefix for prefix in prefixes)

    def say(name, path, cause):
        # A new answer is better as a whole; what it holds has nothing to beat.
        if name != 'better' or path in settled or not under(path, answered):
            found.append((name, path, cause))

    def word(side, path):
        return side[path][1][-1] if path in side else None

    for path in sorted((p for p in old.keys() | new.keys() if p and p[-1] == 'status'), key=len):
        a, b, where = word(old, path), word(new, path), path[:-1]
        if under(path, refused + answered) or a == b or path not in old or path not in new:
            continue
        code = [word(side, where + tail) for side in (new, old) for tail in (('refusal', 'code'), ('code',))]
        name = label(where) + ' ' if where else ''
        if b in NO_ANSWER and WORDS.get(a, 0) > 0:
            refused.append(where)
            settled.add(path)
            say('wrong' if WORDS[b] < 0 else 'worse', path, f'{name}now {b} ({code[0] or code[1] or "no code"})')
        elif a in NO_ANSWER and WORDS.get(b, 0) > 0:
            answered.append(where)
            settled.add(path)
            say('better', path, f'{name}now {b} (was {code[2] or code[3] or a})')
    for path in sorted(old.keys() | new.keys(), key=repr):
        kind, a = old.get(path, (None, []))
        kind, b = new.get(path, (kind, []))
        if a == b or path in settled or under(path, refused):
            continue
        name, fresh = label(path), under(path, answered)
        subject = ''.join(f'{part} ' for part in [name.removesuffix('status').rstrip('.')] if part)
        worst = min(b, default=None) if kind == 'bound' else None
        inside = [path[:end] for end in range(1, len(path)) if (old.get(path[:end]) or new.get(path[:end])
                                                              or ' ')[0] == 'flaw']
        if kind == 'unknown':
            say('wrong', path, f'unknown kind of claim {name}: name its kind in KINDS in tools/checks/grade.py')
        elif kind == 'verdict' and any(value not in WORDS for value in a + b):
            say('wrong', path, f'unknown word in {name}: rank it in WORDS in tools/checks/grade.py')
        elif kind == 'verdict' and any(WORDS[value] < 0 for value in b if value not in a):
            say('wrong', path, f'{name} now {b[-1]}')
        elif worst is not None and worst < 0:
            say('wrong', path, f'{name} is below zero')
        elif any((place in old) != (place in new) for place in inside):
            continue  # The mark itself came or went, and is reported as that.
        elif kind == 'flaw':
            what = f'{label(path[:-1]).removesuffix("s")} {" ".join(path[-1][1:])}' \
                if not isinstance(path[-1], str) else name
            if not a:
                say('changed' if fresh else 'worse', path, f'new {what}')
            elif not b:
                say('better', path, f'{what} gone')
        elif kind == 'bad':
            if any(b) != any(a):
                say('worse' if any(b) else 'better', path, f'{name} {"now" if any(b) else "no longer"} true')
        elif kind == 'note' or kind == 'row' and a and b or kind in ('reason', 'work') and not (a and b):
            continue
        elif len(b) < len(a) and kind not in ('bound', 'row') or not b:
            gone = next((path[:end] for end in range(1, len(path)) if path[:end] not in held), path)
            if any(a) or kind != 'good':
                say('worse', gone, f'no longer states {label(gone)}')
        elif not a:
            if kind == 'verdict' and not fresh and WORDS[b[-1]] < 1:
                say('worse', path, f'{subject}now {b[-1]}')
        elif kind == 'reason':
            slower = b[-1] in WORK_REFUSALS and a[-1] not in WORK_REFUSALS
            say('worse' if slower else 'changed', path, f'{name.removesuffix(".code")} {a[-1]} -> {b[-1]}')
        elif kind == 'verdict':
            low, high = sorted(WORDS[value] for value in a), sorted(WORDS[value] for value in b)
            if any(y < x for x, y in zip(low, high)):
                say('worse', path, f'{subject}now {min(b, key=WORDS.get)}')
            elif low != high:
                say('better', path, f'{subject}now {max(b, key=WORDS.get)}')
            elif name.endswith('location'):
                conflicts.append((path, kind))
        elif kind == 'good':
            if all(a) != all(b):
                say('better' if all(b) else 'worse', path, f'{"now" if all(b) else "no longer"} {name}')
        elif kind == 'number':
            pairs = list(zip(a, b))
            floor = [RELATIVE_WIDTH * max(abs(x[0]), abs(x[1]), 1) for x in a]
            if not all(meets(x, y) for x, y in pairs):
                conflicts.append((path, kind))
            elif any(y[1] - y[0] > max(x[1] - x[0], f) * (1 + ROUNDED) for (x, y), f in zip(pairs, floor)):
                say('worse', path, f'looser {name}')
            elif any(x[1] - x[0] > max(y[1] - y[0], f) * (1 + ROUNDED) for (x, y), f in zip(pairs, floor)):
                say('better', path, f'tighter {name}')
        elif kind in ('bound', 'fewer', 'work'):
            if kind == 'bound':
                a, b = [max(a)], [max(b)]
            floor = SMALL_BOUND if kind == 'bound' else 0
            what = {'bound': ('larger', 'smaller'), 'fewer': ('more', 'fewer'),
                    'work': ('more accepted', 'less accepted')}[kind]
            if kind == 'work':
                name = ' '.join(['work', *(f'in {part[1]}' for part in path if not isinstance(part, str))][:2])
            pairs = list(zip(sorted(a), sorted(b)))
            if any(y > max(x, floor) for x, y in pairs):
                say('worse', path, f'{what[0]} {name}')
            elif any(x > max(y, floor) for x, y in pairs):
                say('better', path, f'{what[1]} {name}')
        elif kind in ('count', 'fact'):
            conflicts.append((path, kind))

    # A name check says one loss three times: the row, the count in its summary
    # and the block's "failed". The most particular one is reported.
    def speaks_for(path, cause):
        for depth, key in enumerate(('status', 'summary')):
            if key in path and (key == 'summary' or cause.endswith('now failed')):
                return path[:path.index(key)], depth
        return path, 2

    losses = [speaks_for(path, cause) for name, path, cause in found if name == 'worse']

    def repeated(path, cause):
        block, depth = speaks_for(path, cause)
        return depth < 2 and any(other[:len(block)] == block and (len(other), below) > (len(block), depth)
                                 for other, below in losses)

    return [row for row in found if row[0] != 'worse' or not repeated(*row[1:])], conflicts


def agreed(path, before, after):
    """Whether the nearest quantities stated beside a count all still agree."""
    old, new = table(before), table(after)
    for end in range(len(path) - 1, -1, -1):
        shared = [p for p in old.keys() & new.keys() if p[:end] == path[:end] and old[p][0] == 'number']
        if shared:
            return all(meets(x, y) for p in shared for x, y in zip(old[p][1], new[p][1]))
        if end and path[end - 1] == 'edit':  # The edited part is another shape.
            break
    return False


def step_deviation(manifest):
    """How far the answer says its STEP file may lie from the part, in mm."""
    step = manifest.get('step') or {}
    keys = ['max_deviation', 'definition_deviation', 'file_to_model_bound_mm', 'file_to_definition_bound_mm']
    if step.get('approximate') or 'max_deviation' not in step:
        keys += ['requested_tolerance_mm', 'tolerance_mm']
    return max([number(step.get(key)) or Fraction(0) for key in keys])


def quantities(value):
    """The quantities in an answer's properties, or in what a file measures."""
    value = value or {}
    return {path: spans[0] for path, (kind, spans) in table(value.get('values') or value).items()
            if kind == 'number'}


def grade(before, after, files=({}, {}), shapes=(None, None), empty=False):
    """[(grade, cause)] for one answer against the one it replaces, one row a cause.

    `files` maps each side's outputs to their digests. `shapes` holds what
    raw_step.py measured in each side's STEP file, None without one. `empty`
    says the question alone proves its answer empty.
    """
    old_files, new_files = ({name: value for name, value in side.items() if value} for side in files)
    if before == after and old_files == new_files:
        return [('same', '')]
    moved, conflicts = compare(before, after)
    found = [(name, cause) for name, _, cause in moved]
    stated, measured = quantities(after.get('properties')), quantities(shapes[1])
    redrawn = old_files.get('answer.step') != new_files.get('answer.step')
    answers = [side.get('status', 'answered') not in NO_ANSWER for side in (before, after)]
    if answers[1]:
        lost, gained = sorted(old_files.keys() - new_files.keys()), sorted(new_files.keys() - old_files.keys())
        found += [('worse', 'no longer writes ' + ', '.join(lost))] if lost else []
        found += [('better', 'now writes ' + ', '.join(gained))] if gained and answers[0] else []
    if redrawn and 'answer.step' in new_files:
        if not (shapes[1] or {}).get('valid'):
            found.append(('wrong', 'answer.step is not a valid solid'))
        if after.get('exact') is True and step_deviation(after) > EXACT_STEP:
            found.append(('wrong', 'called exact with a STEP file more than 1e-7 mm away'))
    false = sorted({label(path) for path in stated.keys() & measured.keys()
                    if not meets(stated[path], measured[path])
                    and (redrawn or stated[path] != quantities(before.get('properties')).get(path))})
    if false:
        found.append(('wrong', 'answer.step contradicts the stated ' + ', '.join(false)))
    proved = empty and stated.get(('volume',)) == [0, 0]
    if (answers == [False, True] and 'answer.step' not in new_files and not proved
            and (stated or after.get('result'))):
        found.append(('wrong', 'a new answer with no STEP file and nothing to check it by'))
    # Two answers that cannot both hold. An unmoved shape settles its own
    # numbers. When the shape itself moved, its file agrees with the model it
    # was written from either way, so only a person can say which one is right.
    older = quantities(shapes[0])
    another = sorted({label(path) for path in older.keys() & measured.keys()
                      if not meets(older[path], measured[path])}) if redrawn else []
    unmoved = bool(older and measured) and not another
    if another:
        found.append(('disputed', 'answer.step holds another shape: ' + ', '.join(another)))
    for path, kind in conflicts:
        name = label(path)
        own = path[0] in ('properties', 'result', 'step')
        if own and another and kind != 'fact':
            continue
        if own and unmoved and kind != 'fact':
            found.append(('changed', f'corrected {name}: answer.step holds the new value' if kind == 'number'
                          else f'other {name} on the same shape'))
        elif kind == 'count' and agreed(path, before, after):
            found.append(('changed', f'other {name} on the same shape'))
        else:
            found.append(('disputed', f'{name} contradicts the old answer'))
    if not found:
        differing = sorted(key for key in before.keys() | after.keys() if before.get(key) != after.get(key))
        differing += sorted(key for key in old_files.keys() | new_files.keys()
                            if old_files.get(key) != new_files.get(key))
        found.append(('changed', 'differs in ' + ', '.join(differing)))
    return sorted(set(found), key=lambda row: (GRADES.index(row[0]), row[1]))


def measure(python, items):
    """What an independent reader finds in each (STEP path, stated deviation)."""
    if not items:
        return []
    if not python:
        raise ValueError('a STEP file changed: name a Python with cadquery-ocp to measure it')
    done = subprocess.run([python, '-B', str(Path(__file__).with_name('raw_step.py')), '--measure'],
                          input=json.dumps([[str(path), float(bound)] for path, bound in items]),
                          capture_output=True, text=True)
    if done.returncode:
        raise ValueError(f'the STEP files could not be measured: {done.stderr[-2000:]}')
    return json.loads(done.stdout)


def grade_answers(pairs, python):
    """Rows for (part, before, after, empty) pairs, where each side is
    (manifest, {output name: path}). Every caller's STEP files are measured here."""
    digests = [[{name: hashlib.sha256(Path(path).read_bytes()).hexdigest() for name, path in side[1].items()
                 if Path(path).exists()} for side in pair[1:3]] for pair in pairs]
    wanted = [(index, side) for index, files in enumerate(digests) for side in (0, 1)
              if 'answer.step' in files[side]
              and (files[0].get('answer.step') != files[1].get('answer.step')
                   or pairs[index][1][0].get('properties') != pairs[index][2][0].get('properties'))]
    found = measure(python, [(pairs[index][1 + side][1]['answer.step'], step_deviation(pairs[index][1 + side][0]))
                             for index, side in wanted])
    shapes = dict(zip(wanted, found))
    return [row(part, name, cause) for index, (part, before, after, empty) in enumerate(pairs)
            for name, cause in grade(before[0], after[0], digests[index],
                                     (shapes.get((index, 0)), shapes.get((index, 1))), empty)]


def row(part, grade_name, cause):
    return {'part': part, 'grade': grade_name, 'cause': cause}


def entries(text):
    """The validated entries of one trade-off file; none for a missing file."""
    if text is None:
        return []
    document = json.loads(text)
    if document.get('format') != FORMAT or not isinstance(document.get('entries'), list):
        raise ValueError(f'{TRADE_OFFS}: expected format {FORMAT} with an entries list')
    for entry in document['entries']:
        shape = ENTRIES['disputed' if isinstance(entry, dict) and 'corrected_parts' in entry else 'worse']
        if (not isinstance(entry, dict) or set(entry) != set(shape)
                or any(type(entry[key]) is not kind or kind is not int and not entry[key]
                       or kind is str and not entry[key].strip() or kind is int and entry[key] < 0
                       or kind is list and any(not isinstance(part, str) for part in entry[key])
                       for key, kind in shape.items())):
            raise ValueError(f'{TRADE_OFFS}: each entry needs {", ".join(shape)}, all filled in')
    return document['entries']


def accepted(current, base=None):
    """The (grade, cause, part) losses the entries of `current` accept beyond
    those of `base`. An entry on the base explained an earlier change: neither
    keeping it nor rewording it covers a later loss, but another entry does."""
    def named(text):
        return Counter((grade_name, entry['cause'], part) for entry in entries(text)
                       for grade_name, key in (('worse', 'lost_parts'), ('disputed', 'corrected_parts'))
                       for part in set(entry.get(key, ())))
    return [list(item) for item in sorted((named(current) - named(base)).keys())]


def at(ref, path=TRADE_OFFS):
    """A committed file's text at `ref`, or None when it did not exist there."""
    commit = subprocess.run(['git', '-C', str(ROOT), 'rev-parse', '--verify', '-q', f'{ref}^{{commit}}'],
                            capture_output=True)
    if commit.returncode:
        raise ValueError(f'unknown base commit: {ref}')
    shown = subprocess.run(['git', '-C', str(ROOT), 'show', f'{ref}:{path}'], capture_output=True, text=True)
    return shown.stdout if shown.returncode == 0 else None


def explained(current=None, base_ref=None):
    path = Path(current) if current else ROOT / TRADE_OFFS
    return accepted(path.read_text() if path.exists() else None, at(base_ref) if base_ref else None)


def judge(graded, allowed):
    """What fails: every wrong answer, and each loss or dispute no entry names."""
    errors = [f"wrong: {item['part']}: {item['cause']}" for item in graded if item['grade'] == 'wrong']
    allowed = {tuple(item) for item in allowed}
    groups = {}
    for item in graded:
        if item['grade'] in ENTRIES and (item['grade'], item['cause'], item['part']) not in allowed:
            groups.setdefault((item['grade'], item['cause']), set()).add(item['part'])
    for (name, cause), parts in sorted(groups.items()):
        parts = sorted(parts)
        skeleton = {key: cause if key == 'cause' else parts if kind is list else kind()
                    for key, kind in ENTRIES[name].items()}
        advice = ('Fix it, or say what was gained and lost' if name == 'worse' else
                  'Fix it, or, if the old answer was the wrong one, say why')
        errors.append(f'unexplained {name}: {cause}: {len(parts)} part(s). {advice} in '
                      f'{TRADE_OFFS}:\n{json.dumps(skeleton)}')
    return errors


def table_text(graded):
    groups = {}
    for item in graded:
        groups.setdefault((GRADES.index(item['grade']), item['cause']), set()).add(item['part'])
    lines = ['| Grade | Cause | Parts | Which |', '| --- | --- | ---: | --- |']
    for (order, cause), parts in sorted(groups.items()):
        if GRADES[order] == 'same':
            continue
        names = sorted(parts)
        shown = ', '.join(names[:8]) + (f' and {len(names) - 8} more' if len(names) > 8 else '')
        lines.append(f'| {GRADES[order]} | {cause} | {len(names)} | {shown} |')
    counts = ', '.join(f"{len({item['part'] for item in graded if item['grade'] == name})} {name}"
                       for name in reversed(GRADES))
    return '\n'.join([counts, '', *lines] if len(lines) > 2 else [counts]) + '\n'


def report(graded, allowed, title):
    """Print the table and return what fails."""
    text = f'### {title}\n\n{table_text(graded)}'
    print(text, flush=True)
    summary = os.environ.get('GITHUB_STEP_SUMMARY')
    if summary:
        with open(summary, 'a') as out:
            out.write(text + '\n')
    return judge(graded, allowed)
