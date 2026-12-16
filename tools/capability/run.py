#!/usr/bin/env python3
"""Run capability jobs against a Catallax build and grade them.

    run.py MANIFEST --binary catallax-verify [--ssi-runner ssi_case] --out DIR
           [--job ID ...] [--shard K/N] [--workers N] [--controls]

Writes DIR/records.jsonl (one record per job variant), DIR/run.json (timings
and identities) and keeps every kernel artifact under DIR/out. With --controls
it also runs the defect and equivalence controls on those artifacts and writes
DIR/controls.json. Replay one job by ID with --job.
"""
import argparse
import concurrent.futures
import hashlib
import json
import math
import os
import queue
import select
import subprocess
import sys
import threading
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import scorecard  # noqa: E402
import oracle  # noqa: E402
from oracle import brep, checks, solids, ssi  # noqa: E402


def sha256_file(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


# Kernel requests ------------------------------------------------------------------------

class Worker:
    """One catallax-verify stream process; a request past its deadline kills it."""

    def __init__(self, binary, env):
        self.binary, self.env, self.proc = binary, env, None

    def start(self):
        self.proc = subprocess.Popen([self.binary, 'stream'], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                     stderr=subprocess.DEVNULL, env=self.env, bufsize=0)
        self.buffer = b''

    def ask(self, line, deadline):
        if self.proc is None or self.proc.poll() is not None:
            self.start()
        try:
            self.proc.stdin.write(line.encode() + b'\n')
            self.proc.stdin.flush()
        except BrokenPipeError:
            self.stop()
            return None, 'crash: worker closed its input'
        end = time.monotonic() + deadline
        while b'\n' not in self.buffer:
            left = end - time.monotonic()
            if left <= 0:
                self.stop()
                return None, 'timeout'
            ready, _, _ = select.select([self.proc.stdout], [], [], left)
            if not ready:
                continue
            chunk = os.read(self.proc.stdout.fileno(), 1 << 20)
            if not chunk:
                code = self.proc.wait()
                self.proc = None
                return None, f'crash: worker exited {code}'
            self.buffer += chunk
        line, self.buffer = self.buffer.split(b'\n', 1)
        return json.loads(line), None

    def stop(self):
        if self.proc is not None:
            self.proc.kill()
            self.proc.wait()
            self.proc = None


def run_requests(binary, requests, workers):
    """requests: list of (key, request dict, deadline seconds). Returns {key: (response, error, wall seconds)}."""
    env = dict(os.environ, CATALLAX_THREADS=os.environ.get('CATALLAX_THREADS', '1'))
    pending = queue.Queue()
    for item in requests:
        pending.put(item)
    results = {}
    lock = threading.Lock()

    def loop():
        worker = Worker(binary, env)
        try:
            while True:
                try:
                    key, request, deadline = pending.get_nowait()
                except queue.Empty:
                    return
                Path(request['out']).mkdir(parents=True, exist_ok=True)
                start = time.monotonic()
                response, error = worker.ask(json.dumps(request, sort_keys=True), deadline)
                with lock:
                    results[key] = (response, error, time.monotonic() - start)
        finally:
            worker.stop()
            if worker.proc is None:
                pass

    threads = [threading.Thread(target=loop) for _ in range(max(1, workers))]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    return results


def outcome(response, error):
    if error == 'timeout':
        return {'outcome': 'timeout'}
    if error:
        return {'outcome': 'crash', 'code': error}
    manifest = response['manifest']
    status = manifest.get('status')
    work = response.get('work', {}).get('used')
    if status == 'answered':
        return {'outcome': 'answered', 'work': work}
    code = (manifest.get('refusal') or {}).get('code')
    if status == 'refused':
        return {'outcome': 'limit' if code == 'numbers.operation-budget' else 'refused', 'code': code, 'work': work}
    return {'outcome': 'crash', 'code': code or status, 'work': work}


def request_for(job, variant, part, out, max_work):
    req = variant['request']
    if part == 'main':
        problem = req['problem']
        if problem.get('format') == 'catallax-import-recipe/1':
            problem = dict(problem, files={h: (HERE / f['path']).read_text() for h, f in problem['files'].items()})
        return {'format': 'catallax-request/1', 'source': req['source'], 'problem': problem, 'out': str(out), 'max_work': max_work}
    if part in ('before', 'after'):
        return {'format': 'catallax-request/1', 'source': 'recipe', 'problem': req['recipe' if part == 'before' else 'edited'],
                'out': str(out), 'max_work': max_work}
    if part == 'names':
        return {'format': 'catallax-request/1', 'source': 'name-edit', 'out': str(out), 'max_work': max_work,
                'problem': {'format': 'catallax-name-edit/1', 'recipe': req['recipe'], 'edited_recipe': req['edited']}}
    if part == 'display':
        return {'format': 'catallax-request/1', 'source': 'field', 'problem': req['edited'], 'out': str(out), 'max_work': max_work}
    raise ValueError(part)


def reread_request(step_path, out, max_work):
    text = Path(step_path).read_text()
    digest = hashlib.sha256(text.encode()).hexdigest()
    problem = {'format': 'catallax-import-recipe/1',
               'recipe': {'format': 'catallax-recipe/6', 'name': 'reread', 'result': 'imp',
                          'steps': [{'id': 'imp', 'op': 'import_step', 'file': {'name': 'answer.step', 'sha256': digest},
                                     'pose': {'rotation': ['1', '0', '0', '0'], 'translation': ['0', '0', '0']}, 'decisions': {}}]},
               'files': {digest: text}}
    return {'format': 'catallax-request/1', 'source': 'recipe', 'problem': problem, 'out': str(out), 'max_work': max_work}


# Grading ----------------------------------------------------------------------------------

def read_step(directory):
    path = Path(directory) / 'answer.step'
    return path.read_text() if path.exists() else None


def units(name):
    return 'count' if name in ('step-structure', 'kernel-topology', 'names', 'self-reread') else 'mm'


def geometry_checks(names, truth, budgets, manifest, step_text, seed):
    out = {}
    if 'kernel-topology' in names:
        out['kernel-topology'] = checks.kernel_topology(manifest, truth['topology'])
    if 'kernel-properties' in names:
        out['kernel-properties'] = checks.kernel_properties(manifest, truth['properties'], budgets)
    file_checks = [n for n in names if n.startswith('step-')]
    if not file_checks:
        return out
    if step_text is None:
        for n in file_checks:
            out[n] = checks.record(n, 'fail', units(n), 'file-structure', True,
                                   detail='the kernel answered without writing answer.step')
        return out
    model, error = checks.load(step_text)
    if model is None:
        verdict, detail = error
        for n in file_checks:
            out[n] = checks.record(n, verdict, units(n), 'file-structure', False, detail=detail)
        return out
    shape = solids.shape_from_json(truth['shape'])
    L = truth['scale_mm']
    for n in file_checks:
        try:
            if n == 'step-structure':
                out[n] = checks.step_structure(model, truth['structure'])
            elif n == 'step-mass':
                out[n] = checks.step_mass(model, truth['properties'], budgets)
            elif n == 'step-closure':
                out[n] = checks.step_closure(model, L)
            elif n == 'step-orientation':
                out[n] = checks.step_orientation(model, shape, L)
            elif n == 'step-containment':
                out[n] = checks.step_containment(model, truth['witnesses'], shape, L, seed)
        except brep.Unsupported as exc:
            out[n] = checks.indeterminate(n, units(n), 'file', str(exc))
        except (brep.StepError, ValueError, ZeroDivisionError, KeyError, IndexError) as exc:
            out[n] = checks.record(n, 'fail', units(n), 'file', False,
                                   detail=f'{type(exc).__name__}: {exc}')
    return out


def stage_refused(name, units, result):
    return checks.record(name, 'refused', units, 'kernel-stage', False, code=result.get('code'), outcome=result['outcome'])


def reread_check(name, result, truth, budgets, directory):
    if result is None:
        return checks.indeterminate(name, 'count', 'self-reread', 'the reread did not run')
    if result['outcome'] != 'answered':
        return stage_refused(name, 'count', result)
    text = read_step(directory)
    if text is None:
        return checks.record(name, 'fail', 'count', 'self-reread', False, detail='reread answered without a STEP file')
    model, error = checks.load(text)
    if model is None:
        return checks.record(name, error[0], 'count', 'self-reread', False, detail=error[1])
    mass = checks.step_mass(model, truth['properties'], budgets)
    return dict(mass, name=name, units='count', method='self-reread-then-boundary-quadrature')


def display_check(result, truth, directory):
    """The display mesh must lie within its proven deviation of the true solid.

    Two consequences of that bound are checked independently: the enclosed
    mesh volume is within the bound times the true area of the true volume,
    and every sampled mesh vertex has true material within 1.5 times the
    bound on one side and empty space on the other.
    """
    if result['outcome'] != 'answered':
        return stage_refused('display-mesh', 'mm', result)
    path = Path(directory) / 'display.obj'
    if not path.exists():
        return checks.record('display-mesh', 'fail', 'mm', 'mesh', False, detail='no display.obj')
    vertices, faces, bound = [], [], None
    for line in path.read_text().splitlines():
        if line.startswith('# proven_two_sided_deviation'):
            bound = float(solids.num(line.split()[-1]))
        elif line.startswith('v '):
            vertices.append(tuple(float(x) for x in line.split()[1:4]))
        elif line.startswith('f '):
            faces.append([int(tok.split('/')[0]) - 1 for tok in line.split()[1:]])
    if bound is None:
        return checks.record('display-mesh', 'fail', 'mm', 'mesh', False, detail='the mesh states no proven deviation')
    volume = 0.0
    for f in faces:
        for i in range(1, len(f) - 1):
            a, b, c = vertices[f[0]], vertices[f[i]], vertices[f[i + 1]]
            volume += brep.dot(a, brep.cross(b, c)) / 6
    expected = truth['properties']['volume']
    area = truth['properties'].get('area', 6 * truth['scale_mm'] ** 2)
    allowed = bound * area * 1.01 + 1e-9 * abs(expected)
    shape = solids.shape_from_json(truth['shape'])
    step = max(1, len(vertices) // 400)
    stray = []
    reach = 1.5 * bound
    probes = [(dx, dy, dz) for dx in (-1, 0, 1) for dy in (-1, 0, 1) for dz in (-1, 0, 1) if (dx, dy, dz) != (0, 0, 0)]
    probes = [tuple(x * reach / math.sqrt(dx * dx + dy * dy + dz * dz) for x in (dx, dy, dz)) for dx, dy, dz in probes]
    for v in vertices[::step]:
        states = {shape.contains((v[0] + dx, v[1] + dy, v[2] + dz)) for dx, dy, dz in probes}
        if len(states) < 2:
            stray.append(list(v))
    ok = abs(volume - expected) <= allowed and not stray
    return checks.record('display-mesh', 'pass' if ok else 'fail', 'mm', 'mesh-within-proven-deviation', False,
                         mesh_volume=volume, expected=expected, allowed=allowed, bound=bound,
                         vertices_tested=len(vertices[::step]), stray_vertices=stray[:5])


def names_check(result, directory):
    if result['outcome'] != 'answered' and not (Path(directory) / 'manifest.json').exists():
        return stage_refused('names', 'count', result)
    manifest = json.loads((Path(directory) / 'manifest.json').read_text())
    status = ((manifest.get('name_edit') or {}).get('brep') or {}).get('status') or (manifest.get('name_edit') or {}).get('status')
    if status == 'passed':
        return checks.record('names', 'pass', 'count', 'name-resolution', True, status=status)
    if status in ('waiting', None):
        return checks.record('names', 'refused', 'count', 'name-resolution', True, status=status, outcome=result['outcome'])
    return checks.record('names', 'fail', 'count', 'name-resolution', True, status=status,
                         summary=((manifest.get('name_edit') or {}).get('brep') or {}).get('summary'))


def grade(task):
    """Grade one job variant from its saved kernel artifacts. Runs in a worker process."""
    job, variant, results, root = task
    names = [c['name'] for c in job['checks']]
    base = Path(root) / 'out' / job['id'] / variant['name']
    seed = int(hashlib.sha256((job['id'] + variant['name']).encode()).hexdigest()[:8], 16)
    kind = job['kind']
    if kind == 'ssi':
        return grade_ssi(job, variant, results, base)
    first = 'before' if kind == 'chain' else 'main'
    main = results.get(first)
    kernel = dict(main) if main else {'outcome': 'not-run'}
    if kind == 'import':
        kernel['stage'] = 'admission'
    if kernel['outcome'] != 'answered':
        return kernel, []
    got = {}
    if kind in ('geometry', 'import'):
        manifest = json.loads((base / 'main' / 'manifest.json').read_text())
        got = geometry_checks(names, variant['truth'], variant['budgets'], manifest, read_step(base / 'main'), seed)
        if 'self-reread' in names:
            got['self-reread'] = reread_check('self-reread', results.get('reread'), variant['truth'], variant['budgets'], base / 'reread')
    elif kind == 'chain':
        before = geometry_checks(['step-mass'], variant['truth_before'], variant['budgets_before'], {}, read_step(base / 'before'), seed)
        got['build-mass'] = dict(before['step-mass'], name='build-mass')
        after = results.get('after')
        if after['outcome'] != 'answered':
            for n, u in (('edit-mass', 'mm'), ('edit-orientation', 'mm'), ('step-structure', 'count'), ('self-reread', 'count')):
                got[n] = stage_refused(n, u, after)
        else:
            later = geometry_checks(['step-mass', 'step-orientation', 'step-structure'], variant['truth'], variant['budgets'], {},
                                    read_step(base / 'after'), seed)
            got['edit-mass'] = dict(later['step-mass'], name='edit-mass')
            got['edit-orientation'] = dict(later['step-orientation'], name='edit-orientation')
            got['step-structure'] = later['step-structure']
            got['self-reread'] = reread_check('self-reread', results.get('reread'), variant['truth'], variant['budgets'], base / 'reread')
        got['names'] = names_check(results['names'], base / 'names')
        got['display-mesh'] = display_check(results['display'], variant['truth'], base / 'display')
    return kernel, [got[n] for n in names if n in got]


def grade_ssi(job, variant, results, base):
    result = results.get('ssi')
    if result is None:
        return {'outcome': 'not-run'}, []
    if result.get('error'):
        return {'outcome': 'timeout' if result['error'] == 'timeout' else 'crash', 'code': result['error']}, []
    out = result['output']
    extra = out.get('catallax', {})
    kernel = {'outcome': 'answered', 'work': extra.get('work'), 'wall_ms': out.get('time_ms')}
    status = out.get('status')
    if status == 2:
        detail = out.get('status_name', '')
        return {'outcome': 'limit' if detail.startswith('work-limit') else 'refused', 'code': detail, 'work': extra.get('work')}, []
    if status != 1000:
        detail = f"{out.get('status_name', '')}: {out.get('detail', '')}"
        return kernel, [checks.indeterminate(c['name'], 'mm', 'runner', detail) for c in job['checks']]
    case = json.loads(case_path(variant['request']).read_text())
    return kernel, ssi.judge(case, out, variant['request'].get('dispute'))


SSI_CORPUS = None  # set from --ssi-corpus, in this process and in each grading process


def use_corpus(path):
    global SSI_CORPUS
    SSI_CORPUS = path


def case_path(request):
    """A vendored case under this folder, or a case of the fetched corpus, checked against its pinned hash."""
    case = request['case']
    if not case.startswith('ssi-corpus:'):
        return HERE / case
    if SSI_CORPUS is None:
        sys.exit('this manifest needs --ssi-corpus, a checkout of the SSI corpus at the pinned commit')
    path = Path(SSI_CORPUS) / case.split(':', 1)[1]
    if sha256_file(path) != request['case_sha256']:
        sys.exit(f'{path}: not the pinned case')
    return path


def run_ssi(runner, job, variant, base, deadline):
    case = case_path(variant['request'])
    out = base / 'ssi.json'
    base.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, CATALLAX_SSI_POSE=variant['request']['pose'])
    start = time.monotonic()
    try:
        proc = subprocess.run([runner, str(case), 'gsi', '1e-6', str(out)], env=env, timeout=deadline,
                              stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    except subprocess.TimeoutExpired:
        return {'error': 'timeout', 'wall': time.monotonic() - start}
    if proc.returncode != 0:
        return {'error': f'runner exit {proc.returncode}', 'wall': time.monotonic() - start}
    return {'output': json.loads(out.read_text()), 'wall': time.monotonic() - start}


# Main ---------------------------------------------------------------------------------------

def select_jobs(manifest, wanted, shard):
    jobs = manifest['jobs']
    if wanted:
        known = {j['id'] for j in jobs}
        missing = [w for w in wanted if w not in known]
        if missing:
            sys.exit(f'unknown job ids: {missing}')
        jobs = [j for j in jobs if j['id'] in wanted]
    if shard:
        k, n = map(int, shard.split('/'))
        jobs = [j for j in jobs if int(j['sha256'][:8], 16) % n == k - 1]
    return jobs


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter, allow_abbrev=False)
    p.add_argument('manifest')
    p.add_argument('--binary', help='the catallax-verify binary under test; not needed with --regrade')
    p.add_argument('--ssi-runner')
    p.add_argument('--ssi-corpus', help='SSI corpus checkout at the commit the manifest pins (deep tier)')
    p.add_argument('--out', required=True)
    p.add_argument('--job', action='append', default=[])
    p.add_argument('--shard')
    p.add_argument('--workers', type=int, default=2)
    p.add_argument('--controls', action='store_true')
    p.add_argument('--regrade', action='store_true', help='grade the artifacts already in --out without running the kernel')
    a = p.parse_args(argv)
    use_corpus(a.ssi_corpus)
    t0 = time.monotonic()
    register = scorecard.load_register()
    manifest = scorecard.read_json(a.manifest)
    scorecard.validate_manifest(manifest, register)
    jobs = select_jobs(manifest, a.job, a.shard)
    root = Path(a.out)
    root.mkdir(parents=True, exist_ok=True)
    if a.regrade:
        # The kernel's saved answers keep the actor that produced them; only the oracle is this one.
        saved = json.loads((root / 'kernel.json').read_text())
        actor = dict(saved['actor'], oracle=oracle.VERSION)
        setup = time.monotonic() - t0
        raw = {tuple(item['key']): (item['response'], item['error'], item['wall']) for item in saved['raw']}
        ssi_results = {tuple(item['key']): item['result'] for item in saved['ssi']}
        kernel_time = saved['seconds']
        return finish(a, manifest, jobs, root, actor, raw, ssi_results, setup, kernel_time, t0)
    if not a.binary:
        sys.exit('a kernel run needs --binary')
    binary = str(Path(a.binary).resolve())
    about = json.loads(subprocess.run([binary, 'about'], capture_output=True, text=True, check=True).stdout)
    actor = {'name': 'catallax-verify', 'binary_sha256': sha256_file(binary),
             'kernel': json.loads(about['kernel']) if isinstance(about.get('kernel'), str) else about.get('kernel'),
             'oracle': oracle.VERSION}
    if a.ssi_runner:
        actor['ssi_runner_sha256'] = sha256_file(a.ssi_runner)
    setup = time.monotonic() - t0
    # Wave one: every first request.
    t1 = time.monotonic()
    first, ssi_tasks = [], []
    for job in jobs:
        deadline, max_work = job['budget']['deadline_s'], job['budget']['max_work']
        for v in job['variants']:
            base = root / 'out' / job['id'] / v['name']
            if job['kind'] == 'ssi':
                ssi_tasks.append((job, v, base, deadline))
            elif job['kind'] == 'chain':
                for part in ('before', 'after', 'names', 'display'):
                    first.append(((job['id'], v['name'], part), request_for(job, v, part, base / part, max_work), deadline))
            else:
                first.append(((job['id'], v['name'], 'main'), request_for(job, v, 'main', base / 'main', max_work), deadline))
    raw = run_requests(binary, first, a.workers)
    ssi_results = {}
    if ssi_tasks:
        if not a.ssi_runner:
            sys.exit('SSI jobs need --ssi-runner')
        with concurrent.futures.ThreadPoolExecutor(a.workers) as pool:
            futures = {pool.submit(run_ssi, a.ssi_runner, j, v, b, d): (j['id'], v['name']) for j, v, b, d in ssi_tasks}
            for f, key in futures.items():
                ssi_results[key] = f.result()
    # Wave two: rereads of exported files.
    second = []
    for job in jobs:
        for v in job['variants']:
            base = root / 'out' / job['id'] / v['name']
            part = 'after' if job['kind'] == 'chain' else 'main'
            needs = job['kind'] == 'chain' or v.get('reimport')
            got = raw.get((job['id'], v['name'], part))
            if needs and got and not got[1] and got[0]['manifest'].get('status') == 'answered' and (base / part / 'answer.step').exists():
                second.append(((job['id'], v['name'], 'reread'), reread_request(base / part / 'answer.step', base / 'reread', job['budget']['max_work']),
                               job['budget']['deadline_s']))
    raw.update(run_requests(binary, second, a.workers))
    kernel_time = time.monotonic() - t1
    (root / 'kernel.json').write_text(json.dumps({
        'seconds': kernel_time, 'actor': {k: v for k, v in actor.items() if k != 'oracle'},
        'raw': [{'key': list(k), 'response': r, 'error': e, 'wall': w} for k, (r, e, w) in sorted(raw.items())],
        'ssi': [{'key': list(k), 'result': v} for k, v in sorted(ssi_results.items())]}) + '\n')
    return finish(a, manifest, jobs, root, actor, raw, ssi_results, setup, kernel_time, t0)


def finish(a, manifest, jobs, root, actor, raw, ssi_results, setup, kernel_time, t0):
    # Grading.
    t2 = time.monotonic()
    tasks = []
    for job in jobs:
        for v in job['variants']:
            results = {}
            for (jid, vname, part), (response, error, wall) in raw.items():
                if jid == job['id'] and vname == v['name']:
                    results[part] = dict(outcome(response, error), wall_ms=round(wall * 1000, 3))
            if job['kind'] == 'ssi' and (job['id'], v['name']) in ssi_results:
                results['ssi'] = ssi_results[(job['id'], v['name'])]
            tasks.append((job, v, results, str(root)))
    records = []
    with concurrent.futures.ProcessPoolExecutor(max(1, a.workers), initializer=use_corpus, initargs=(a.ssi_corpus,)) as pool:
        for (job, v, results, _), (kernel, graded) in zip(tasks, pool.map(grade, tasks)):
            if 'wall_ms' not in kernel and results:
                kernel['wall_ms'] = round(sum(r.get('wall_ms', 0) or (r.get('wall', 0) * 1000) for r in results.values()), 3)
            records.append({'format': scorecard.RECORD_FORMAT, 'manifest_sha256': manifest['sha256'], 'job': job['id'],
                            'job_sha256': job['sha256'], 'variant': v['name'], 'actor': actor, 'kernel': kernel, 'checks': graded})
    grade_time = time.monotonic() - t2
    records.sort(key=lambda r: (r['job'], r['variant']))
    with (root / 'records.jsonl').open('w') as stream:
        for r in records:
            stream.write(json.dumps(r, sort_keys=True) + '\n')
    summary = {'manifest': manifest['sha256'], 'jobs': len(jobs), 'variants': len(records), 'actor': actor,
               'seconds': {'setup': round(setup, 3), 'kernel': round(kernel_time, 3), 'grading': round(grade_time, 3),
                           'total': round(time.monotonic() - t0, 3)}, 'workers': a.workers}
    if a.controls:
        import controls as control_module
        summary['controls'] = run_controls(manifest, root, control_module)
    (root / 'run.json').write_text(json.dumps(summary, indent=1, sort_keys=True) + '\n')
    print(json.dumps(summary['seconds'], sort_keys=True))
    if a.controls:
        failed = [c['id'] for c in summary['controls'] if not c['ok']]
        for c in summary['controls']:
            print(f"{c['id']}: {'ok' if c['ok'] else 'FAILED'} {c.get('caught_by') or c.get('rejected_by') or ''}")
        return 1 if failed else 0
    return 0


def run_controls(manifest, root, control_module):
    jobs = {j['id']: j for j in manifest['jobs']}
    out = []
    for control in manifest.get('controls', []):
        job = jobs[control['job']]
        variant = next(v for v in job['variants'] if v['name'] == control['variant'])
        base = root / 'out' / job['id'] / variant['name'] / 'main'
        text = read_step(base)
        if text is None:
            out.append({'id': control['id'], 'ok': False, 'detail': 'the source job left no STEP file'})
            continue
        kernel_manifest = json.loads((base / 'manifest.json').read_text())
        try:
            mutated, mutated_manifest = control_module.mutate(control, text, kernel_manifest)
        except (StopIteration, KeyError, ValueError, IndexError) as exc:
            out.append({'id': control['id'], 'ok': False, 'detail': f'mutation did not apply: {type(exc).__name__} {exc}'})
            continue
        names = [c['name'] for c in job['checks']]
        got = geometry_checks(names, variant['truth'], variant['budgets'], mutated_manifest, mutated, 7)
        failing = sorted(n for n, c in got.items() if c['verdict'] != 'pass')
        if control['kind'] == 'defect':
            caught = [n for n in failing if n in control['catch']]
            stages = sorted({c['stage'] for c in job['checks'] if c['name'] in caught})
            out.append({'id': control['id'], 'kind': 'defect', 'ok': bool(caught), 'caught_by': caught, 'stage': stages,
                        'other_failures': [n for n in failing if n not in caught]})
        else:
            out.append({'id': control['id'], 'kind': 'equivalent', 'ok': not failing, 'rejected_by': failing,
                        'details': {n: got[n] for n in failing}})
    return out


if __name__ == '__main__':
    sys.exit(main())
