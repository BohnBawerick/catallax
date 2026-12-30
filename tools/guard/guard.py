#!/usr/bin/env python3
"""The check every batch runs on public parts: each step the way the app sends
it, against main's recorded answers.

  run      run the list's steps and compare them with the list
  records  fail where this branch's list expects less than the base's did
  record   propose steps for new parts and write their lines, answers included
  full     run every public source with a base probe and this one, and compare
  speed    time some parts with a base probe and this one, turn by turn

The list is one line for each step of each part. A part's "open" line says where
its file comes from. See docs/PART-CHECK.md.
"""
import argparse
import concurrent.futures
import gzip
import hashlib
import json
import os
from pathlib import Path
import statistics
import subprocess
import sys
import tempfile
import threading
import time
import urllib.parse
import urllib.request

ROOT = Path(__file__).resolve().parents[2]
LIST = Path(__file__).resolve().parent / 'list.jsonl'
# A step's work is bounded by the probe. This only stops a part that hangs.
TIMEOUT = 600


def built(answer):
    return answer['is'] in ('exact', 'approx')


# How exact a body is. Opening proves what takes little, and the rest on request.
EXACT = {'approx': 0, 'request': 1, 'exact': 2}
NAMES = ('approximate', 'exact on request', 'exact')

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
    same = (built(old) and built(new) and old['volume'] is not None and new['volume'] is not None
            and abs(new['volume'] - old['volume']) <= old['within'] + min(old['within'], new['within']))
    wrong = []
    right = False
    if truth is not None and built(new) and new['volume'] is not None:
        right = agrees(new, truth)
        if not right and not (fault and same):
            wrong = [f"wrong volume {new['volume']:.9g}, outside measure gives {truth:.9g}"]
    if built(new) and misread(new, truth):
        read = new['file'] is not None
        unchanged = (read and built(old) and old.get('file') is not None and abs(new['file'] - old['file'])
                     <= old['within'] + TRUTH_SHARE * abs(old['file']))
        if not (fault and unchanged):
            wrong.append('the saved file reads {:.9g} in OpenCASCADE, not {:.9g}'.format(*misread(new, truth))
                         if read else 'OpenCASCADE does not finish reading the saved file')
    if not built(old):
        return wrong
    if not built(new):
        return [f"built -> refused ({new.get('code')})"]
    found = wrong
    was, now = (EXACT[a['is'] if a['is'] == 'exact' else 'request' if 'request' in a else 'approx']
                for a in (old, new))
    if now < was:
        found.append(f'{NAMES[was]} -> {NAMES[now]}')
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
    if saved in EXACT:
        if again not in EXACT:
            found.append(f'saved and reopened: {saved} -> {again}')
        elif EXACT[again] < EXACT[saved]:
            found.append(f'saved and reopened: {NAMES[EXACT[saved]]} -> {NAMES[EXACT[again]]}')
    return found


def better_than(old, new, truth=None):
    """Whether an answer that is not worse than the recorded one is to be recorded.

    What is wrong with the recorded answer counts only where the new one is not
    wrong the same way: a known fault given again is no gain.
    """
    if not built(old) or not built(new):
        return built(new) and not built(old)
    return bool(set(worse(new, old, truth)) - set(worse(new, new, truth)))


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


def write_list(path, rows):
    Path(path).write_text(''.join(json.dumps(row, separators=(',', ':')) + '\n' for row in rows))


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
            # The hash is that of the STEP file, packed or not.
            if url.endswith('.gz'):
                data = gzip.decompress(data)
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


def source(row, cache, root=ROOT):
    """The part's file on disk, fetched if it is another repository's."""
    if 'file' in row:
        return root / row['file']
    return fetch(row['url'], row['sha256'], cache)


def tools_of(steps, root=ROOT):
    """The tool files that steps name by path."""
    return {step['file']['sha256']: str(root / step['file']['sha256'])
            for value in steps.values() if isinstance(value, list)
            for step in value if 'file' in step}


def probe(binary, job, timeout=TIMEOUT):
    """The probe's output lines for one job, why it stopped if it did not end well, and the
    processor seconds it used."""
    late = threading.Event()
    with tempfile.NamedTemporaryFile('w', suffix='.json') as handle, tempfile.TemporaryFile() as out:
        json.dump(job, handle)
        handle.flush()
        process = subprocess.Popen([str(binary), handle.name], stdout=out, stderr=subprocess.DEVNULL,
                                   env={**os.environ, 'CATALLAX_THREADS': '1'})
        timer = threading.Timer(timeout, lambda: (late.set(), process.kill()))
        timer.start()
        _, status, used = os.wait4(process.pid, 0)
        timer.cancel()
        process.returncode = os.waitstatus_to_exitcode(status)
        out.seek(0)
        written = out.read()
    stopped = 'timeout' if late.is_set() else 'died' if process.returncode else None
    lines = []
    for line in written.decode(errors='replace').splitlines():
        try:
            lines.append(json.loads(line))
        except ValueError:
            stopped = stopped or 'died'
    return lines, stopped, used.ru_utime + used.ru_stime


def run_part(binary, part, steps, cache, chord, root=ROOT):
    """Answers for a part's steps: {step: answer}, the seconds it took and those the kernel used
    a processor. OpenCASCADE reads each saved file."""
    import truth
    start = time.monotonic()
    path = source(part, cache, root)
    job = {'file': str(path), 'chord': chord, 'steps': steps, 'tools': tools_of(steps, root)}
    if 'work' in part:
        job['work'] = part['work']
    with tempfile.TemporaryDirectory() as saves:
        job['saves'] = saves
        lines, stopped, used = probe(binary, job)
        found = {line['step']: line['answer'] for line in lines}
        saved = [name for answer in found.values() for name in answer.get('files', [])]
        read = truth.file_volumes(saved) if saved else {}
        for answer in found.values():
            files = answer.pop('files', None)
            if files:
                volumes = [read[name] for name in files]
                answer['file'] = None if None in volumes else float(f'{sum(volumes):.10g}')
    for name in steps:
        if name not in found:
            # A file that does not open answers for every step on it.
            code = stopped or found.get('open', {}).get('code', 'died')
            found[name] = {'is': 'refused', 'code': code}
    return found, time.monotonic() - start, used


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
    for name in sorted(parts, key=lambda n: (-cost[n], n)):
        target = loads.index(min(loads))
        loads[target] += cost[name]
        if target == shard - 1:
            mine.append(name)
    return mine


# A part that uses this many times the processor time of its neighbours is stuck, not unlucky.
STUCK = 3


def stuck(parts, used):
    """Parts that took the kernel far longer than recorded, measured against the machine they ran on.

    What counts is the processor time of the kernel alone. The time on the clock also holds the
    download, the outside judge and the wait for a processor that other parts have, and differs
    six times between two runs of one build."""
    recorded = {name: next((r['cpu'] for r in parts[name] if 'cpu' in r), None) for name in used}
    known = sorted(name for name in used if recorded[name])
    if not known:
        return []
    machine = statistics.median(used[name] / recorded[name] for name in known)
    return [f'{name}: {used[name]:.0f} s of processor time, about {recorded[name] * machine:.0f} s before'
            for name in known if used[name] > 20 and used[name] > STUCK * recorded[name] * machine]


def need_judge():
    try:
        import OCP  # noqa: F401
    except ImportError:
        raise SystemExit('OpenCASCADE is needed to judge the saved files: '
                         'pip install cadquery-ocp==8.0.1.2.0')


def run(args):
    need_judge()
    rows = read_list(args.list.read_text())
    parts = by_part(rows)
    shard, shards = (int(n) for n in args.shard.split('/'))
    names = shard_of(parts, shard, shards)
    if args.parts:
        names = [name for name in names if name in args.parts.split(',')]
    args.cache.mkdir(parents=True, exist_ok=True)

    def one(name):
        lines = parts[name]
        head = next(row for row in lines if row['step'] == 'open')
        steps = {row['step']: row.get('do') for row in lines}
        return name, run_part(args.probe, head, steps, args.cache, head['chord'])

    failures, better, results, times = [], [], [], {}
    with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
        for name, (found, seconds, used) in pool.map(one, names):
            if args.until_worse and failures:
                pool.shutdown(wait=False, cancel_futures=True)
                break
            times[name] = used
            for row in parts[name]:
                step, old, new = row['step'], row['answer'], found[row['step']]
                results.append({'part': name, 'step': step, 'answer': new, 'seconds': round(seconds, 1),
                                'cpu': round(used, 1)})
                reasons = worse(old, new, row.get('truth'), 'fault' in row)
                if reasons:
                    failures.append(f'{name} {step}: {"; ".join(reasons)}')
                elif better_than(old, new, row.get('truth')):
                    better.append(f'{name} {step}')
            print(f'{name}: {seconds:.0f} s', flush=True)
    failures += stuck(parts, times)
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


def records(args):
    head = read_list(args.list.read_text())
    relative = args.list.resolve().relative_to(ROOT).as_posix()
    show = subprocess.run(['git', '-C', str(ROOT), 'show', f'{args.base}:{relative}'], capture_output=True)
    if show.returncode:
        say('The base has no list.')
        return 0
    found = weakened(read_list(show.stdout.decode()), head)
    say('\n'.join([f'{len(found)} recorded answers weakened without a reason.'] + [f'- {f}' for f in found]))
    return 1 if found else 0


def propose(binary, part, cache, root=ROOT):
    """A part's chord and steps, from its own faces."""
    lines, stopped, _ = probe(binary, {'file': str(source(part, cache, root)), 'pick': True})
    if lines and 'steps' in lines[-1]:
        return f"{lines[-1]['chord']:.6f}".rstrip('0').rstrip('.'), lines[-1]['steps']
    return '0.01', {'open': None}


def record_part(binary, part, cache, root=ROOT):
    """The list's lines for one part. A source may carry its own steps and chord."""
    chord, steps = part.get('chord'), part.get('steps')
    if chord is None or steps is None:
        picked_chord, picked = propose(binary, part, cache, root)
        chord = chord or picked_chord
        steps = {**picked, **(steps or {})}
    found, seconds, used = run_part(binary, part, steps, cache, chord, root)
    lines = []
    # The part's "open" line first: it says where the file comes from.
    for name in sorted(steps, key=lambda name: (name != 'open', name)):
        step = steps[name]
        line = {'part': part['part'], 'step': name}
        if name == 'open':
            line.update({key: part[key] for key in ('url', 'sha256', 'file', 'work') if key in part})
            line.update(chord=chord, seconds=max(1, round(seconds)), cpu=max(0.1, round(used, 1)))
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
    rows = []
    with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
        for lines in pool.map(lambda part: record_part(args.probe, part, args.cache), parts):
            rows += lines
            print(f"{lines[0]['part']}: {lines[0]['seconds']} s", flush=True)
            write_list(args.out, rows)
    return 0


def against(before, after):
    """What is worse than the base's answers, and what the base has wrong in the same way."""
    failures, shared = [], []
    for row in before:
        old, new, truth = row['answer'], after[row['step']], row.get('truth')
        # The base is no record to trust: where it is wrong too, only a change is news.
        if reasons := worse(old, new, truth, fault=True):
            failures.append(f"{row['part']} {row['step']}: {'; '.join(reasons)}")
        elif worse(old, new, truth):
            shared.append(f"{row['part']} {row['step']}")
    return failures, shared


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
        after, _, _ = run_part(args.probe, part, steps, args.cache, before[0]['chord'])
        if args.judge:
            import truth
            truth.add_truths({(r['part'], r['step']): r for r in before}, args.cache, 1)
        return before, after


    failures, shared, results = [], [], []
    with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
        for before, after in pool.map(one, parts):
            results += [{**row, 'head': after[row['step']]} for row in before]
            found, known = against(before, after)
            failures += found
            shared += known
            print(before[0]['part'], flush=True)
            if args.out:
                write_list(args.out, results)
    report = [f'{len(parts)} parts, {len(results)} steps, {len(failures)} worse than the base.']
    report += [f'- {line}' for line in failures]
    if shared:
        report.append(f'{len(shared)} wrong in the same way on both: {", ".join(shared)}')
    say('\n'.join(report))
    return 1 if failures else 0


# Parts the nightly comparison times: their recorded seconds, and how many of them.
TIMED, TIMED_PARTS = range(6, 21), 16


def alike(old, new):
    """Whether two probes did the same work for a step: both answers say the same, or both refuse alike."""
    return (old['is'] == new['is'] and old.get('code') == new.get('code')
            and not worse(old, new, fault=True) and not worse(new, old, fault=True))


def least(probes, job):
    """The least processor seconds of three runs on each of two probes, and the steps left out.

    Each probe is built with its own engine, and only steps that both answer alike are timed: a step
    that one refuses and the other carries out is more work, not slower work."""
    runs = [probe(binary, job) for binary in probes]
    old, new = ({line['step']: line['answer'] for line in lines} for lines, _, _ in runs)
    both = {step: do for step, do in job['steps'].items()
            if step in old and step in new and alike(old[step], new[step])}
    left = [step for step in job['steps'] if step not in both]
    if 'open' not in both:
        return None, left
    best = [float('inf')] * 2 if left else [used for _, _, used in runs]
    for turn in range(0 if left else 1, 3):
        for side in ((0, 1), (1, 0))[turn % 2]:
            best[side] = min(best[side], probe(probes[side], {**job, 'steps': both})[2])
    return best, left


def speed(args):
    """Fails where this probe is slower than the base's: each part alone, three times on each."""
    parts = by_part(read_list(args.list.read_text()))
    args.cache.mkdir(parents=True, exist_ok=True)
    fits = [name for name, rows in sorted(parts.items()) if rows[0].get('seconds') in TIMED]
    fits = fits[::max(1, len(fits) // TIMED_PARTS)][:TIMED_PARTS]
    slower, other, total, timed = [], [], [0.0, 0.0], 0
    for name in fits:
        head = next(row for row in parts[name] if row['step'] == 'open')
        steps = {row['step']: row.get('do') for row in parts[name]}
        job = {'file': str(source(head, args.cache)), 'chord': head['chord'], 'steps': steps, 'tools': tools_of(steps)}
        best, left = least((args.base_probe, args.probe), job)
        if left:
            other.append(f"not timed, the two answer differently: {name}, {', '.join(left)}")
        if best is None:
            continue
        timed += 1
        total = [a + b for a, b in zip(total, best)]
        print(f'{name}: {best[0]:.2f} to {best[1]:.2f} s', flush=True)
        if best[1] > 1.25 * best[0] and best[1] > best[0] + 0.5:
            slower.append(f'slower: {name}, {best[0] * 1000:.0f} to {best[1] * 1000:.0f} ms')
    if total[1] > 1.1 * total[0]:
        slower.append(f'slower: all {timed} parts, {total[0] * 1000:.0f} to {total[1] * 1000:.0f} ms')
    if 2 * timed < len(fits):
        slower.append(f'only {timed} of {len(fits)} parts could be timed')
    say('\n'.join([f'{timed} parts: {total[0]:.1f} s before, {total[1]:.1f} s now.', *slower, *other]))
    return 1 if slower else 0


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest='command', required=True)
    for name, function in (('run', run), ('records', records), ('record', record), ('full', full), ('speed', speed)):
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
            command.add_argument('--until-worse', action='store_true', help='stop at the first worse answer')
        elif name != 'speed':
            command.add_argument('--sources', type=Path, required=True)
        if name in ('full', 'speed'):
            command.add_argument('--base-probe', type=Path, required=True)
        if name == 'full':
            command.add_argument('--judge', action='store_true',
                                 help='judge volumes by OpenCASCADE too (needs cadquery-ocp)')
    args = parser.parse_args()
    return args.function(args)


if __name__ == '__main__':
    sys.exit(main())
