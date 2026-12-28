#!/usr/bin/env python3
"""The check every batch runs on public parts: each step the way the app sends
it, against main's recorded answers.

  run      run the list's steps and compare them with the list
  records  fail where this branch's list expects less than the base's did
  record   propose steps for new parts and write their lines, answers included
  full     run every public source with a base probe and this one, and compare
  convert  turn a branch's edits of the old list.jsonl into the part files

The list is a folder with a file for each part and a line for each step, a blank
line between, so that branches that change different answers merge by
themselves. A part's "open" line says where its file comes from. See
docs/PART-CHECK.md.
"""
import argparse
import concurrent.futures
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.parse
import urllib.request

ROOT = Path(__file__).resolve().parents[2]
LIST = Path(__file__).resolve().parent / 'list'
# A step's work is bounded by the probe. This only stops a part that hangs.
TIMEOUT = 600
# The public census files are members of one archive and are not stored here
# (docs/archive/milestones/R8-public-step-census.md, source and licence scope).
CENSUS_ARCHIVE = 'https://archive.nyu.edu/rest/bitstreams/88598/retrieve'
# How much more a census file's first reading may take than it did.
MORE_WORK = 4 / 3


def built(answer):
    return answer['is'] in ('exact', 'approx')


# How far OpenCASCADE's own volume may be off, as a share of it.
TRUTH_SHARE = 2e-4


def agrees(answer, truth, figure='volume'):
    """Whether an answer's figure is the one an outside measure gives."""
    return (answer.get(figure) is not None
            and abs(answer[figure] - truth) <= answer['within'] + TRUTH_SHARE * abs(truth))


def misread(answer, truth=None):
    """The volume OpenCASCADE reads in the saved file, where it is not the
    volume the file should hold."""
    expected = answer['volume'] if truth is None else truth
    if 'file' not in answer or expected is None or agrees(answer, expected, 'file'):
        return None
    return answer['file'], expected


def worse(old, new, truth=None, fault=False):
    """Why `new` is a worse answer than the recorded `old`; empty if it is not.

    `truth` is the volume from outside the code. It judges every answer that
    builds, also one the record refused. `fault` says the recorded answer is
    known to be wrong, so giving it again is no news.
    """
    if new.get('code') in ('crash', 'died', 'timeout') and new.get('code') != old.get('code'):
        return [f"built -> {new['code']}" if built(old) else f"refused -> {new['code']}"]
    if 'read_work' in old:
        # A census file: the bodies that open as solids, and what reading them
        # first takes.
        found = []
        if new['solids'] < old['solids']:
            found.append(f"solids {old['solids']} -> {new['solids']}, the rest surfaces")
        if new['solids'] <= old['solids'] and new['read_work'] > old['read_work'] * MORE_WORK:
            found.append(f"first reading's work {old['read_work']} -> {new['read_work']}, "
                         'more than a third more')
        return found
    same = (built(old) and built(new) and old['volume'] is not None and new['volume'] is not None
            and abs(new['volume'] - old['volume']) <= old['within'] + min(old['within'], new['within']))
    wrong = []
    right = False
    if truth is not None and built(new) and new['volume'] is not None:
        right = agrees(new, truth)
        if not right and not (fault and same):
            wrong = [f"wrong volume {new['volume']:.9g}, outside measure gives {truth:.9g}"]
    # Its own fault: the file holds the volume and OpenCASCADE's mesh of it
    # does not, so other programs draw and weigh it wrong.
    if built(new) and 'mesh' in new and not (fault and built(old) and 'mesh' in old):
        wrong.append(f"OpenCASCADE meshes the saved file to {new['mesh']:.9g}, not {new['file']:.9g}")
    if built(new) and misread(new, truth):
        unchanged = (built(old) and 'file' in old and abs(new['file'] - old['file'])
                     <= old['within'] + TRUTH_SHARE * abs(old['file']))
        if not (fault and unchanged):
            read, expected = misread(new, truth)
            wrong.append(f'the saved file reads {read:.9g} in OpenCASCADE, not {expected:.9g}')
    if not built(old):
        return wrong
    if not built(new):
        return [f"built -> refused ({new.get('code')})"]
    found = wrong
    if old['is'] == 'exact' and new['is'] == 'approx':
        found.append('exact -> approximate')
    if old.get('read') and not new.get('read', True):
        found.append('opening leaves no work to read the solid')
    if old['solids'] != new['solids']:
        found.append(f"solids {old['solids']} -> {new['solids']}")
    if old['closed'] == 'closed' and new['closed'] != 'closed':
        found.append(f"drawing closed -> {new['closed']}")
    if old['volume'] is not None:
        if new['volume'] is None:
            found.append('volume no longer measured')
        elif not same and not right and not wrong:
            found.append(f"volume {old['volume']:.9g} -> {new['volume']:.9g}, "
                         f"stated within {old['within']:.3g}")
    saved, again = old['reopen'], new['reopen']
    if saved in ('exact', 'approx'):
        if again not in ('exact', 'approx'):
            found.append(f'saved and reopened: {saved} -> {again}')
        elif saved == 'exact' and again == 'approx':
            found.append('saved and reopened: exact -> approximate')
    return found


def read_list(text):
    lines = {}
    for number, line in enumerate(text.splitlines(), 1):
        if not line.strip():
            continue
        row = json.loads(line)
        key = (row['part'], row['step'])
        if key in lines:
            raise ValueError(f'line {number}: {key} is listed twice')
        lines[key] = row
    return lines


def list_text(path):
    """The lines of a list folder's part files, or of one file of lines."""
    path = Path(path)
    if path.is_dir():
        return ''.join(part.read_text() for part in sorted(path.glob('*.jsonl')))
    return path.read_text()


def write_list(path, rows):
    """Rows to one file of lines, or, where the path is not a `.jsonl` file, to a
    folder with a file for each part. The blank line between two steps lets
    git merge changes to both."""
    path = Path(path)
    line = lambda row: json.dumps(row, separators=(',', ':')) + '\n'
    if path.suffix == '.jsonl':
        path.write_text(''.join(line(row) for row in rows))
        return
    parts = {}
    for row in rows:
        parts.setdefault(row['part'], []).append(row)
    path.mkdir(parents=True, exist_ok=True)
    # Only the parts given are written, so new ones can be recorded in place.
    for name, lines in parts.items():
        (path / f'{name}.jsonl').write_text('\n'.join(line(row) for row in lines))


def weakened(base, head):
    """Lines the head's list expects less of than the base's, with no new reason."""
    found = []
    for key, old in base.items():
        part, step = key
        # A part that is retired, with its reason on its "open" line, may lose
        # its lines in the same change or any later one.
        if 'retired' in head.get((part, 'open'), {}) or 'retired' in base.get((part, 'open'), {}):
            continue
        new = head.get(key)
        if new is None:
            found.append(f'{part} {step}: line removed. Retire the part, or keep the line.')
            continue
        # Only what changed: whether an answer is right is the run's to judge.
        reasons = worse(old['answer'], new['answer'], fault=True)
        if 'truth' in old and old['truth'] != new.get('truth'):
            reasons.append('the outside volume changed')
        if old.get('do') != new.get('do'):
            reasons.append('the step itself changed')
        if 'fault' in new and 'fault' not in old:
            reasons.append('marked as a fault')
        if reasons and (not new.get('why') or new.get('why') == old.get('why')):
            found.append(f'{part} {step}: {"; ".join(reasons)}. Give a new "why".')
    return found


def fetch(url, sha256, cache):
    path = cache / f'{sha256}.step'
    if path.exists() and hashlib.sha256(path.read_bytes()).hexdigest() == sha256:
        return path
    for attempt in range(5):
        try:
            data = urllib.request.urlopen(
                urllib.parse.quote(url, safe=':/%?=&'), timeout=60).read()
            if hashlib.sha256(data).hexdigest() != sha256:
                raise ValueError('the file behind the address has another hash')
            temporary = path.with_suffix('.part')
            temporary.write_bytes(data)
            temporary.replace(path)
            return path
        except Exception as error:
            if attempt == 4:
                raise RuntimeError(f'{url}: {error}') from error
            time.sleep(3 * (attempt + 1))


def census_cache(cache):
    return cache.with_name(cache.name + '-census')


def fetch_census(rows, cache):
    """Puts the census files these rows name on disk: the archive is fetched
    once, and only when one of them is missing."""
    cache = census_cache(cache)
    missing = {row['census']: row['sha256'] for row in rows
               if 'census' in row and not (cache / f"{row['sha256']}.step").exists()}
    if not missing:
        return
    cache.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=cache) as folder:
        archive = Path(folder) / 'census.7z'
        for attempt in range(5):
            try:
                with urllib.request.urlopen(CENSUS_ARCHIVE, timeout=120) as response, archive.open('wb') as out:
                    shutil.copyfileobj(response, out, 1 << 20)
                subprocess.run(['7z', 'x', '-y', str(archive), f'-o{folder}/members', '-r',
                                *(f'{model}_*.step' for model in missing)], check=True, stdout=subprocess.DEVNULL)
                break
            except (OSError, subprocess.CalledProcessError) as error:
                if attempt == 4:
                    raise RuntimeError(f'{CENSUS_ARCHIVE}: {error}') from error
                time.sleep(30 * (attempt + 1))
        for model, sha256 in missing.items():
            (path,) = (Path(folder) / 'members').rglob(f'{model}_*.step')
            if hashlib.sha256(path.read_bytes()).hexdigest() != sha256:
                raise RuntimeError(f'census file {model} has another hash')
            path.replace(cache / f'{sha256}.step')


def source(row, cache, root=ROOT):
    """The part's file on disk, fetched if it is another repository's."""
    if 'census' in row:
        fetch_census([row], cache)
        return census_cache(cache) / f"{row['sha256']}.step"
    if 'file' in row:
        return root / row['file']
    return fetch(row['url'], row['sha256'], cache)


def tools_of(steps, root=ROOT):
    """The tool files that steps name by path."""
    return {step['file']['sha256']: str(root / step['file']['sha256'])
            for value in steps.values() if isinstance(value, list)
            for step in value if 'file' in step}


def probe(binary, job, timeout=TIMEOUT):
    """The probe's output lines for one job, and why it stopped if it did not end well."""
    with tempfile.NamedTemporaryFile('w', suffix='.json', delete=False) as handle:
        json.dump(job, handle)
    try:
        done = subprocess.run(
            [str(binary), handle.name], capture_output=True, timeout=timeout,
            env={**os.environ, 'CATALLAX_THREADS': '1'})
        out, stopped = done.stdout, None if done.returncode == 0 else 'died'
    except subprocess.TimeoutExpired as late:
        out, stopped = late.stdout or b'', 'timeout'
    finally:
        os.unlink(handle.name)
    lines = []
    for line in out.decode(errors='replace').splitlines():
        try:
            lines.append(json.loads(line))
        except ValueError:
            stopped = stopped or 'died'
    return lines, stopped


def run_part(binary, part, steps, cache, chord, root=ROOT):
    """Answers for a part's steps: {step: answer} and the seconds it took.
    OpenCASCADE reads each saved file."""
    import truth
    start = time.monotonic()
    path = source(part, cache, root)
    job = {'file': str(path), 'chord': chord, 'steps': steps, 'tools': tools_of(steps, root)}
    if 'work' in part:
        job['work'] = part['work']
    if 'census' in part:
        job['read'] = True
    with tempfile.TemporaryDirectory() as saves:
        job['saves'] = saves
        lines, stopped = probe(binary, job)
        found = {line['step']: line['answer'] for line in lines}
        saved = [name for answer in found.values() for name in answer.get('files', [])]
        read = truth.file_volumes(saved) if saved else {}
        for answer in found.values():
            files = answer.pop('files', None)
            if files:
                # A file that cannot be read holds nothing.
                held = [read.get(name, [0.0, 0.0]) for name in files]
                answer['file'] = float(f"{sum(v for v, _ in held):.10g}")
                if any(mesh is not None for _, mesh in held):
                    meshed = sum(v if mesh is None else mesh for v, mesh in held)
                    answer['mesh'] = float(f"{meshed:.10g}")
    for name in steps:
        if name not in found:
            # A file that does not open answers for every step on it.
            code = stopped or found.get('open', {}).get('code', 'died')
            found[name] = {'is': 'refused', 'code': code}
    return found, time.monotonic() - start


def by_part(rows):
    retired = {part for part, step in rows if 'retired' in rows[part, step] and step == 'open'}
    parts = {}
    for (part, _), row in rows.items():
        if part not in retired:
            parts.setdefault(part, []).append(row)
    return parts


def shard_of(parts, shard, shards):
    """Parts of one shard, the recorded seconds spread evenly over the shards."""
    loads = [0.0] * shards
    mine = []
    cost = {name: next((r['seconds'] for r in rows if 'seconds' in r), 1) for name, rows in parts.items()}
    census = {name for name, rows in parts.items() if any('census' in r for r in rows)}
    # The census files come out of one archive, so one shard holds them all.
    for name in sorted(parts, key=lambda n: (n not in census, -cost[n], n)):
        target = shards - 1 if name in census else loads.index(min(loads))
        loads[target] += cost[name]
        if target == shard - 1:
            mine.append(name)
    return mine


def need_judge():
    try:
        import OCP  # noqa: F401
    except ImportError:
        raise SystemExit('OpenCASCADE is needed to judge the saved files: '
                         'pip install cadquery-ocp==8.0.1.1.0')


def run(args):
    need_judge()
    rows = read_list(list_text(args.list))
    parts = by_part(rows)
    shard, shards = (int(n) for n in args.shard.split('/'))
    names = shard_of(parts, shard, shards)
    if args.parts:
        names = [name for name in names if name in args.parts.split(',')]
    args.cache.mkdir(parents=True, exist_ok=True)
    fetch_census([row for name in names for row in parts[name]], args.cache)

    def one(name):
        lines = parts[name]
        head = next(row for row in lines if row['step'] == 'open')
        steps = {row['step']: row.get('do') for row in lines}
        return name, run_part(args.probe, head, steps, args.cache, head['chord'])

    failures, better, results = [], [], []
    with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
        for name, (found, seconds) in pool.map(one, names):
            for row in parts[name]:
                step, old, new = row['step'], row['answer'], found[row['step']]
                results.append({'part': name, 'step': step, 'answer': new, 'seconds': round(seconds, 1)})
                reasons = worse(old, new, row.get('truth'), 'fault' in row)
                if reasons:
                    failures.append(f'{name} {step}: {"; ".join(reasons)}')
                elif (not built(old) and built(new)) or (built(old) and worse(new, old)):
                    better.append(f'{name} {step}')
            print(f'{name}: {seconds:.0f} s', flush=True)
    if args.out:
        write_list(args.out, results)
    report = [f'{len(names)} parts, {len(results)} steps, {len(failures)} worse than recorded.']
    report += [f'- {line}' for line in sorted(failures)]
    if better:
        report.append(f'Better than recorded, so record them: {", ".join(sorted(better))}')
    say('\n'.join(report))
    return 1 if failures else 0


def say(text):
    print(text, flush=True)
    summary = os.environ.get('GITHUB_STEP_SUMMARY')
    if summary:
        with open(summary, 'a') as out:
            out.write(text + '\n')


def list_at(commit, path, root=ROOT):
    """The lines of the list folder as a commit holds it."""
    relative = Path(path).resolve().relative_to(root).as_posix()
    git = lambda *args: subprocess.run(['git', '-C', str(root), *args], capture_output=True, check=True).stdout
    names = git('ls-tree', '-r', '-z', '--name-only', commit, '--', relative).decode().split('\0')
    return ''.join(git('show', f'{commit}:{name}').decode() + '\n' for name in names if name.endswith('.jsonl'))


def records(args):
    head = read_list(list_text(args.list))
    base = list_at(args.base, args.list)
    if not base:
        say('The base has no list.')
        return 0
    found = weakened(read_list(base), head)
    say('\n'.join([f'{len(found)} recorded answers weakened without a reason.'] + [f'- {f}' for f in found]))
    return 1 if found else 0


def propose(binary, part, cache, root=ROOT):
    """A part's chord and steps, from its own faces."""
    lines, stopped = probe(binary, {'file': str(source(part, cache, root)), 'pick': True})
    if lines and 'steps' in lines[-1]:
        return f"{lines[-1]['chord']:.6f}".rstrip('0').rstrip('.'), lines[-1]['steps']
    return '0.01', {'open': None}


def record_part(binary, part, cache, root=ROOT):
    """The list's lines for one part. A source may carry its own steps and chord."""
    chord, steps = part.get('chord'), part.get('steps')
    if 'census' in part:
        chord, steps = '0', {'open': None}
    if chord is None or steps is None:
        picked_chord, picked = propose(binary, part, cache, root)
        chord = chord or picked_chord
        steps = {**picked, **(steps or {})}
    found, seconds = run_part(binary, part, steps, cache, chord, root)
    lines = []
    # The part's "open" line first: it says where the file comes from.
    for name in sorted(steps, key=lambda name: (name != 'open', name)):
        step = steps[name]
        line = {'part': part['part'], 'step': name}
        if name == 'open':
            line.update({key: part[key] for key in ('url', 'census', 'sha256', 'file', 'work') if key in part})
            line.update(chord=chord, seconds=max(1, round(seconds)))
        else:
            line['do'] = step
        line['answer'] = {k: v for k, v in found[name].items() if k != 'work'}
        fault = part.get('faults', {}).get(name)
        if fault:
            line['fault'] = fault
        if name in part.get('truth', {}):
            line.update(truth=float(f"{part['truth'][name]:.10g}"), truth_by='formula')
        lines.append(line)
    return lines


def record(args):
    """Writes lines for the sources, in their order. Sources are one JSON part a line."""
    need_judge()
    parts = [json.loads(line) for line in args.sources.read_text().splitlines() if line.strip()]
    args.cache.mkdir(parents=True, exist_ok=True)
    shard, shards = (int(n) for n in args.shard.split('/'))
    parts = parts[shard - 1::shards]
    fetch_census(parts, args.cache)
    rows = []
    with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
        for lines in pool.map(lambda part: record_part(args.probe, part, args.cache), parts):
            rows += lines
            print(f"{lines[0]['part']}: {lines[0]['seconds']} s", flush=True)
            write_list(args.out, rows)
    return 0


def full(args):
    """Every source, with the steps the base proposes, on the base and on this probe."""
    need_judge()
    parts = [json.loads(line) for line in args.sources.read_text().splitlines() if line.strip()]
    args.cache.mkdir(parents=True, exist_ok=True)
    shard, shards = (int(n) for n in args.shard.split('/'))
    parts = parts[shard - 1::shards]

    def one(part):
        before = record_part(args.base_probe, part, args.cache)
        steps = {row['step']: row.get('do') for row in before}
        after, _ = run_part(args.probe, part, steps, args.cache, before[0]['chord'])
        if args.judge:
            import truth
            truth.add_truths({(r['part'], r['step']): r for r in before}, args.cache, 1)
        return before, after


    failures, results, total = [], [], 0
    with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
        for before, after in pool.map(one, parts):
            for row in before:
                total += 1
                new = after[row['step']]
                results.append({**row, 'head': new})
                reasons = worse(row['answer'], new, row.get('truth'))
                if reasons:
                    failures.append(f"{row['part']} {row['step']}: {'; '.join(reasons)}")
            print(before[0]['part'], flush=True)
            if args.out:
                write_list(args.out, results)
    say('\n'.join([f'{len(parts)} parts, {total} steps, {len(failures)} worse than the base.']
                  + [f'- {line}' for line in failures]))
    return 1 if failures else 0


ABSENT = object()


def three_way(base, theirs, ours, key):
    """One value changed on up to two sides: the merged value, and the names of
    what both sides changed differently (theirs is kept there)."""
    if theirs == base or theirs == ours:
        return ours, []
    if ours == base:
        return theirs, []
    return theirs, [key]


def merge_line(base, theirs, ours):
    """A list line changed by a branch (`theirs`) and since by main (`ours`),
    field by field, and inside the answer figure by figure."""
    merged, both = {}, []
    fields = [*ours, *(k for k in theirs if k not in ours)]
    for field in fields:
        b, t, o = (side.get(field, ABSENT) for side in (base, theirs, ours))
        # An answer that turned from built to refused, or back, is one thing:
        # its figures mean nothing apart.
        if field == 'answer' and isinstance(b, dict) and isinstance(o, dict) and t is not ABSENT \
                and t['is'] == b['is'] == o['is']:
            value = {}
            for name in [*o, *(k for k in t if k not in o)]:
                kept, clash = three_way(*(side.get(name, ABSENT) for side in (b, t, o)), f'answer.{name}')
                both += clash
                if kept is not ABSENT:
                    value[name] = kept
        elif field == 'seconds':
            value = o if t == b else t
        else:
            value, clash = three_way(b, t, o, field)
            both += clash
        if value is not ABSENT:
            merged[field] = value
    return merged, both


def converted(base, theirs, ours):
    """The new list's lines with a branch's edits of the old one file applied:
    the lines, the parts they touch, and what needs a look."""
    rows, touched, look = dict(ours), set(), []
    for key in [*base, *(k for k in theirs if k not in base)]:
        before, after, now = base.get(key), theirs.get(key), rows.get(key)
        if before == after or after == now:
            continue
        name = f'{key[0]} {key[1]}'
        if after is None:
            if now == before:
                del rows[key]
                touched.add(key[0])
            else:
                look.append(f'{name}: the branch removes it and main changed it. Kept.')
            continue
        if now is None:
            if before is not None:
                look.append(f'{name}: main removed it and the branch changed it. Added back.')
            rows[key] = after
        else:
            rows[key], both = merge_line(before or {}, after, now)
            if both:
                look.append(f'{name}: both changed {", ".join(both)}. The branch\'s is kept.')
        touched.add(key[0])
    return rows, touched, look


def convert(args):
    """Turns a branch's edits of the old list.jsonl into the part files, in the
    middle of merging main (docs/PART-CHECK.md)."""
    old = ROOT / 'tools' / 'guard' / 'list.jsonl'
    if not old.exists():
        print('No tools/guard/list.jsonl here: nothing to convert.')
        return 0
    git = lambda *a: subprocess.run(['git', '-C', str(ROOT), *a], capture_output=True, text=True)
    base = args.base
    if base is None:
        merging = git('rev-parse', '-q', '--verify', 'MERGE_HEAD').returncode == 0
        base = git('merge-base', 'HEAD', 'MERGE_HEAD' if merging else 'origin/main').stdout.strip()
    before = git('show', f'{base}:tools/guard/list.jsonl')
    if before.returncode:
        raise SystemExit(f'{base} has no tools/guard/list.jsonl. Give --base the last commit of main '
                         'that the branch merged and that has it.')
    rows, touched, look = converted(
        read_list(before.stdout), read_list(old.read_text()), read_list(list_text(args.list)))
    write_list(args.list, [row for row in rows.values() if row['part'] in touched])
    for part in touched - {part for part, _ in rows}:
        (args.list / f'{part}.jsonl').unlink(missing_ok=True)
    old.unlink()
    print(f'{len(touched)} part files changed; tools/guard/list.jsonl removed. Commit with git add -A tools/guard.')
    print('\n'.join(look))
    return 1 if look else 0


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest='command', required=True)
    for name, function in (('run', run), ('records', records), ('record', record), ('full', full)):
        command = commands.add_parser(name)
        command.set_defaults(function=function)
        command.add_argument('--list', type=Path, default=LIST)
        if name == 'records':
            command.add_argument('--base', required=True)
            continue
        command.add_argument('--probe', type=Path, required=True)
        command.add_argument('--cache', type=Path, default=Path.home() / '.cache' / 'catallax-guard')
        command.add_argument('--jobs', type=int, default=4)
        command.add_argument('--shard', default='1/1')
        command.add_argument('--out', type=Path, required=name == 'record')
        if name == 'run':
            command.add_argument('--parts', help='only these parts, comma separated')
        else:
            command.add_argument('--sources', type=Path, required=True)
        if name == 'full':
            command.add_argument('--base-probe', type=Path, required=True)
            command.add_argument('--judge', action='store_true',
                                 help='judge volumes by OpenCASCADE too (needs cadquery-ocp)')
    command = commands.add_parser('convert')
    command.set_defaults(function=convert)
    command.add_argument('--list', type=Path, default=LIST)
    command.add_argument('--base', help='the commit both the branch and main had the old list at')
    args = parser.parse_args()
    return args.function(args)


if __name__ == '__main__':
    sys.exit(main())
