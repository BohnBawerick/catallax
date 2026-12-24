#!/usr/bin/env python3
"""Grade changed answers and require every loss to be explained.

The rule is in docs/BUILDING.md, "Replacing older methods". Every check that
compares an answer with a recorded or base one grades it here. A changed answer
is listed, never rejected for having changed. A worse one needs an entry in
tools/checks/trade-offs.json. A wrong one always fails.
"""
from fractions import Fraction
import hashlib
import json
import os
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[2]
TRADE_OFFS = 'tools/checks/trade-offs.json'
FORMAT = 'catallax-trade-offs/1'
ENTRY_TEXT = ('cause', 'gained', 'lost', 'why')
ENTRY = frozenset((*ENTRY_TEXT, 'gained_parts', 'lost_parts'))
GRADES = ('wrong', 'worse', 'better', 'changed', 'same')
# Below these an enclosure's width or a stated error is digits, not accuracy.
# The relative figure is the verification exchange's volume accuracy
# (docs/VERIFY-INTERFACE.md); the absolute one is a distance in mm.
RELATIVE_WIDTH = Fraction(1, 10 ** 12)
SMALL_BOUND = Fraction(1, 10 ** 12)


def digest(value):
    text = json.dumps(value, sort_keys=True, separators=(',', ':'), ensure_ascii=False)
    return hashlib.sha256(text.encode()).hexdigest()


def number(text):
    try:
        return Fraction(text) if isinstance(text, str) else None
    except (ValueError, ZeroDivisionError):
        return None


def leaves(value, path):
    """Every stated enclosure and every string below `value`, by dotted path."""
    if isinstance(value, dict):
        for low, high in (('lo', 'hi'), ('lower', 'upper')):
            if number(value.get(low)) is not None and number(value.get(high)) is not None:
                yield path, [value[low], value[high]]
                return
        for key, child in value.items():
            yield from leaves(child, f'{path}.{key}')
    elif isinstance(value, list):
        for index, child in enumerate(value):
            yield from leaves(child, f'{path}[{index}]')
    elif isinstance(value, str):
        yield path, value


def facts(manifest, files):
    """What grading needs from one answer.

    `manifest` is the driver's comparable manifest and `files` maps each output
    name to its SHA-256, or None when the answer does not write it.
    """
    refusal = manifest.get('refusal') or {}
    intervals, verdicts = {}, []
    for root in ('properties', 'comparison'):
        for path, value in leaves(manifest.get(root), root):
            if isinstance(value, list):
                intervals[path] = value
            elif value in ('disagree', 'unresolved'):
                verdicts.append(value)
    bounds = {}
    step = manifest.get('step') or {}
    if number(step.get('max_deviation')) is not None:
        bounds['step.max_deviation'] = step['max_deviation']
    marks = sorted({mark['code'] for mark in manifest.get('marks') or []})
    for mark in manifest.get('marks') or []:
        if number(mark.get('bound')) is not None:
            key = f"mark {mark['code']}"
            bounds[key] = max(bounds.get(key, mark['bound']), mark['bound'], key=Fraction)
    summary = ((manifest.get('name_edit') or {}).get('brep') or {}).get('summary')
    parts = {key: digest(value) for key, value in manifest.items()}
    parts.update({name: value for name, value in files.items() if value is not None})
    return {
        'status': manifest.get('status'),
        'code': refusal.get('code'),
        'exact': manifest.get('exact'),
        'files': sorted(name for name, value in files.items() if value is not None),
        'intervals': intervals,
        'bounds': bounds,
        'marks': marks,
        'verdicts': sorted(verdicts),
        'names_lost': None if summary is None else sum(
            row.get('lost', 0) + row.get('renamed', 0) for row in summary.values()),
        'parts': parts,
    }


def grade(before, after):
    """(grade, cause) for one answer against the one it replaces."""
    if before['parts'] == after['parts']:
        return 'same', ''
    wrong, worse, better, corrected = [], [], [], []
    if after['status'] == 'internal-error':
        wrong.append('internal error')
    if after['verdicts'].count('disagree') > before['verdicts'].count('disagree'):
        wrong.append('the two kernels now disagree')
    elif after['verdicts'].count('unresolved') > before['verdicts'].count('unresolved'):
        worse.append('the comparison is now unresolved')
    answered = before['status'] == after['status'] == 'answered'
    if before['status'] == 'answered' and after['status'] != 'answered':
        worse.append(f"now refused ({after['code']})")
    elif before['status'] != 'answered' and after['status'] == 'answered':
        better.append(f"now answered (was {before['code']})")
    lost = sorted(set(before['files']) - set(after['files']))
    gained = sorted(set(after['files']) - set(before['files']))
    if lost and after['status'] == 'answered':
        worse.append('no longer writes ' + ', '.join(lost))
    if gained and answered:
        better.append('now writes ' + ', '.join(gained))
    if answered:
        if before['exact'] and not after['exact']:
            worse.append('no longer exact')
        elif after['exact'] and not before['exact']:
            better.append('now exact')
        worse += [f'new mark {code}' for code in after['marks'] if code not in before['marks']]
        better += [f'mark {code} gone' for code in before['marks'] if code not in after['marks']]
        for path, old in before['intervals'].items():
            new = after['intervals'].get(path)
            if new is None:
                worse.append(f'no longer states {path}')
                continue
            (low, high), (new_low, new_high) = (map(Fraction, old), map(Fraction, new))
            if new_high < low or high < new_low:
                # Two proved enclosures of one quantity must meet. A volume
                # beside a STEP file is settled by measuring that file.
                if path.endswith('.volume') and 'answer.step' in after['files']:
                    corrected.append(f'{path} moved outside its old enclosure; the STEP audit decides')
                else:
                    wrong.append(f'{path} contradicts the old enclosure')
                continue
            floor = RELATIVE_WIDTH * max(abs(low), abs(high), 1)
            if new_high - new_low > max(high - low, floor):
                worse.append(f'looser {path}')
            elif high - low > max(new_high - new_low, floor):
                better.append(f'tighter {path}')
        for key, old in before['bounds'].items():
            new = after['bounds'].get(key)
            if new is None:
                if not key.startswith('mark '):
                    worse.append(f'no longer states {key}')
            elif Fraction(new) > max(Fraction(old), SMALL_BOUND):
                worse.append(f'larger {key}')
            elif Fraction(old) > max(Fraction(new), SMALL_BOUND):
                better.append(f'smaller {key}')
        if before['names_lost'] is not None and after['names_lost'] is not None:
            if after['names_lost'] > before['names_lost']:
                worse.append('loses saved names')
            elif after['names_lost'] < before['names_lost']:
                better.append('keeps more saved names')
    if wrong:
        return 'wrong', '; '.join(wrong)
    if worse:
        return 'worse', '; '.join(worse)
    if better:
        return 'better', '; '.join(better + corrected)
    if corrected:
        return 'changed', '; '.join(corrected)
    if before['status'] == after['status'] == 'refused' and before['code'] != after['code']:
        return 'changed', f"refusal {before['code']} -> {after['code']}"
    differing = sorted(key for key in before['parts'].keys() | after['parts'].keys()
                       if before['parts'].get(key) != after['parts'].get(key))
    return 'changed', 'differs in ' + ', '.join(differing)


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
        if (not isinstance(entry, dict) or set(entry) != ENTRY
                or any(not isinstance(entry[key], str) or not entry[key].strip() for key in ENTRY_TEXT)
                or type(entry['gained_parts']) is not int or entry['gained_parts'] < 0
                or not isinstance(entry['lost_parts'], list) or not entry['lost_parts']
                or any(not isinstance(part, str) for part in entry['lost_parts'])):
            raise ValueError(f"{TRADE_OFFS}: each entry needs {', '.join(sorted(ENTRY))}, all filled in")
    return document['entries']


def at(ref, path=TRADE_OFFS):
    """A committed file's text at `ref`, or None when it did not exist there."""
    commit = subprocess.run(['git', '-C', str(ROOT), 'rev-parse', '--verify', '-q', f'{ref}^{{commit}}'],
                            capture_output=True)
    if commit.returncode:
        raise ValueError(f'unknown base commit: {ref}')
    shown = subprocess.run(['git', '-C', str(ROOT), 'show', f'{ref}:{path}'], capture_output=True, text=True)
    return shown.stdout if shown.returncode == 0 else None


def new_entries(current, base):
    """Entries this change adds. One already on the base explained an earlier
    change and cannot cover a later loss."""
    old = entries(base)
    return [entry for entry in entries(current) if entry not in old]


def explained(current=None, base_ref=None):
    path = Path(current) if current else ROOT / TRADE_OFFS
    text = path.read_text() if path.exists() else None
    return new_entries(text, at(base_ref) if base_ref else None)


def judge(rows, accepted):
    """What fails: every wrong answer, and each worse one no entry names."""
    errors = [f"wrong: {item['part']}: {item['cause']}" for item in rows if item['grade'] == 'wrong']
    groups = {}
    for item in rows:
        if item['grade'] == 'worse':
            groups.setdefault(item['cause'], set()).add(item['part'])
    for cause, parts in sorted(groups.items()):
        covered = {part for entry in accepted if entry['cause'] == cause for part in entry['lost_parts']}
        missing = sorted(parts - covered)
        if missing:
            skeleton = dict(cause=cause, gained='', gained_parts=0, lost='', lost_parts=missing, why='')
            errors.append(f'unexplained worse: {cause}: {len(missing)} part(s). Fix it, or add to '
                          f'{TRADE_OFFS} and fill in:\n{json.dumps(skeleton)}')
    return errors


def table(rows):
    groups = {}
    for item in rows:
        groups.setdefault((GRADES.index(item['grade']), item['cause']), set()).add(item['part'])
    lines = ['| Grade | Cause | Parts | Which |', '| --- | --- | ---: | --- |']
    for (order, cause), parts in sorted(groups.items()):
        if GRADES[order] == 'same':
            continue
        names = sorted(parts)
        shown = ', '.join(names[:8]) + (f' and {len(names) - 8} more' if len(names) > 8 else '')
        lines.append(f'| {GRADES[order]} | {cause} | {len(names)} | {shown} |')
    counts = ', '.join(f"{sum(item['grade'] == name for item in rows)} {name}" for name in reversed(GRADES))
    return '\n'.join([counts, '', *lines] if len(lines) > 2 else [counts]) + '\n'


def report(rows, accepted, title):
    """Print the table and return what fails."""
    text = f'### {title}\n\n{table(rows)}'
    print(text, flush=True)
    summary = os.environ.get('GITHUB_STEP_SUMMARY')
    if summary:
        with open(summary, 'a') as out:
            out.write(text + '\n')
    return judge(rows, accepted)
