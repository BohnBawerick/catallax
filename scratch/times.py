"""Runs probes over files, one process each, and writes a line per drawing."""
import argparse, concurrent.futures, hashlib, json, os, subprocess, time, urllib.parse, urllib.request
from pathlib import Path
a = argparse.ArgumentParser()
a.add_argument('--probe', action='append', help='NAME=PATH')
a.add_argument('--files', nargs='*', default=[])
a.add_argument('--public')
a.add_argument('--shard', default='1/1')
a.add_argument('--chords', default='0.01')
a.add_argument('--repeats', default='3')
a.add_argument('--limit', default='100000000')
a.add_argument('--timeout', type=float, default=60)
a.add_argument('--jobs', type=int, default=1)
a.add_argument('--out')
a = a.parse_args()
n, of = map(int, a.shard.split('/'))
files = [(Path(f).name, f, None) for f in a.files]
if a.public:
    rows = [json.loads(l) for l in open(a.public) if l.strip()]
    for r in rows:
        files.append((r['part'], r['url'], r['sha256']))
files = files[n - 1::of]
cache = Path('/tmp/parts'); cache.mkdir(exist_ok=True)
def local(name, at, sha):
    if sha is None: return at
    to = cache / (sha + '.step')
    if not to.exists():
        for wait in (0, 3, 10, 30):
            time.sleep(wait)
            try:
                data = urllib.request.urlopen(urllib.parse.quote(at, safe=':/%?=&'), timeout=60).read()
                break
            except OSError as e: err = e
        else: raise err
        assert hashlib.sha256(data).hexdigest() == sha, name
        to.write_bytes(data)
    return str(to)
def one(job):
    name, at, sha = job
    out = []
    path = local(name, at, sha)
    for chord in a.chords.split(','):
        # Each version in turn on the same file, so that a slow minute hits all.
        for probe in a.probe:
            which, exe = probe.split('=', 1)
            start = time.time()
            with open('/tmp/err-%s-%s' % (which, name.replace('/', '_')), 'w') as err:
                p = subprocess.Popen([exe, path, chord, a.repeats, a.limit], stdout=subprocess.PIPE, stderr=err, text=True)
                try: text, _ = p.communicate(timeout=a.timeout); end = None if p.returncode == 0 else 'died %s' % p.returncode
                except subprocess.TimeoutExpired:
                    p.kill(); text, _ = p.communicate(); end = 'timeout'
            for line in (text or '').splitlines():
                out.append({'file': name, 'chord': chord, 'probe': which, **json.loads(line)})
            if end: out.append({'file': name, 'chord': chord, 'probe': which, 'body': 'END', 'error': end, 'seconds': time.time() - start})
    return out
with open(a.out, 'w') as out, concurrent.futures.ThreadPoolExecutor(a.jobs) as pool:
    for rows in pool.map(one, files):
        for r in rows:
            out.write(json.dumps(r) + '\n')
        out.flush()
