#!/usr/bin/env python3
"""The P1 STEP census as a versioned profile, run only on request.

    p1.py select --members DIR --out SOURCES
    p1.py run --sources SOURCES --observer BINARY --out ROWS [--observers 4] [--shard K/N]
    p1.py merge --rows ROWS --out results.csv
    p1.py compare BEFORE.csv AFTER.csv

The profile (p1.json) records every parameter the Phase 6 run set by editing
scratch copies: the work limit, the deadline that covers opening, export and
the independent check, one kernel thread, the 6,144 MiB memory guard and the
fresh OpenCASCADE reference probe. The collector's edits are applied to an
in-memory copy, never to the file. Each file also gets the file-exchange check
(exchange.py), written to exchange.csv; results.csv keeps the published
columns, so the D1 series and its raw-builder column are unchanged. Each file's row is written atomically, so a
stopped run resumes where it left off. merge refuses anything but the exact
3,000 model IDs and source hashes of the frozen manifest.

The sources are private: run this on a private host and publish only model
IDs, hashes and counts. The Python that runs it needs OCP 8.0.1.1 for the
reference probe. No schedule or release rule starts it.
"""
import argparse
import csv
import hashlib
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
PROFILE = HERE / 'p1.json'
sys.path.insert(0, str(ROOT / 'tools' / 'research'))
sys.path.insert(0, str(HERE.parent))


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def profile():
    p = json.loads(PROFILE.read_text())
    if p['format'] != 'catallax-census-profile/1':
        raise SystemExit('not a census profile')
    return p


def manifest(p):
    path = ROOT / p['inputs']['source_hashes']
    if sha(path) != p['inputs']['source_hashes_sha256']:
        raise SystemExit('the source-hash manifest does not match the profile')
    hashes = json.loads(path.read_text())
    if len(hashes) != p['inputs']['denominator']:
        raise SystemExit('the source-hash manifest does not hold the profile denominator')
    return hashes


def select(args):
    """Recover the selection from extracted archive members and verify every hash."""
    p = profile()
    hashes = manifest(p)
    root = Path(args.members)
    members = {}
    for path in sorted(root.rglob('*')):
        key = path.name[:8]
        if path.is_file() and path.suffix.lower() in ('.step', '.stp') and key.isdigit() and key in hashes:
            members.setdefault(key, []).append(path)
    if set(members) != set(hashes) or any(len(v) != 1 for v in members.values()):
        raise SystemExit('expected exactly one STEP member per model ID')
    # The pinned selection lists (model ID, archive member name); accept the
    # member names as paths inside the archive or as basenames, whichever
    # reproduces the pinned hash.
    for name in (lambda q: q.relative_to(root).as_posix(), lambda q: q.name):
        pairs = sorted((key, name(members[key][0])) for key in hashes)
        text = json.dumps(pairs, indent=2, sort_keys=True) + '\n'
        if hashlib.sha256(text.encode()).hexdigest() == p['inputs']['selection_sha256']:
            break
    else:
        raise SystemExit('the recovered selection does not match the pinned selection hash')
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    for key, _ in pairs:
        source = members[key][0]
        if sha(source) != hashes[key]:
            raise SystemExit(f'{key}: source hash mismatch')
        target = out / f'{key}.step'
        if not target.exists():
            target.write_bytes(source.read_bytes())
    print(json.dumps({'selected': len(pairs)}))


def prior_rows(p):
    import csv as _csv
    _csv.field_size_limit(64 * 1024 * 1024)
    with (ROOT / p['inputs']['prior_rows']).open() as stream:
        return {row['model_id']: row for row in _csv.DictReader(stream)}


def atomic_write(path, value):
    path = Path(path)
    temporary = path.with_name(path.name + '.tmp')
    temporary.write_text(json.dumps(value, sort_keys=True) + '\n')
    temporary.replace(path)


def first_blocker(row):
    """One blocker per nonqualifying file, as the Phase 6 README defines it."""
    if checked(row):
        return ''
    outcome = row.get('outcome')
    if outcome in ('timeout', 'out_of_memory'):
        return f"{outcome}:{row.get('timeout_stage') or 'open'}"
    if outcome != 'full':
        return row.get('first_refusal') or outcome or 'process_error'
    validity = row.get('export_validity') or 'process_error'
    if validity in ('timeout', 'out_of_memory'):
        return f"{validity}:{row.get('timeout_stage') or 'export'}"
    return validity


def checked(row):
    return row.get('outcome') == 'full' and row.get('export_validity') == 'all_solids_valid_after_builder'


def occt_blocker(probe):
    outcome = probe.get('outcome')
    if outcome == 'healed_valid_solid':
        return ''
    if outcome == 'timeout':
        return f"timeout:{probe.get('stage', 'unknown')}"
    if outcome == 'failed':
        return probe.get('stage') or 'failed'
    return outcome or 'failed'


def csv_row(key, digest, observed, probe, catallax_seconds, occt_seconds):
    return {
        'catallax_checked_solid': str(checked(observed)),
        'catallax_export_outcome': observed.get('export_validity', ''),
        'catallax_export_work': observed.get('export_work_used', ''),
        'catallax_first_blocker': first_blocker(observed),
        'catallax_open_outcome': observed.get('outcome', ''),
        'catallax_open_work': observed.get('open_work_used', ''),
        'catallax_seconds': f'{catallax_seconds:.6f}',
        'model_id': key,
        'occt_first_blocker': occt_blocker(probe),
        'occt_outcome': probe.get('outcome', 'failed'),
        'occt_seconds': f'{occt_seconds:.6f}',
        'occt_work': '',
        'source_sha256': digest,
    }


COLLECTOR = ROOT / 'tools' / 'research' / 'opened_import_census.py'
# The Phase 6 edits to the frozen collector, applied to an in-memory copy: each
# must match exactly once, so a changed collector stops the run instead of
# silently running with other parameters.
COLLECTOR_EDITS = [
    ('expected, str(capture)] + (', 'expected, str(capture), f"--work-limit={WORK}"] + ('),
    ('                timeout=60,\n', '                timeout=DEADLINE,\n'),
    ('    remaining = 60 - (time.monotonic() - start)', '    remaining = DEADLINE - (time.monotonic() - start)'),
]


def collector(p):
    """The frozen census collector with the profile's work limit and deadline, as Phase 6 ran it."""
    import importlib.util
    text = COLLECTOR.read_text()
    for old, new in COLLECTOR_EDITS:
        if text.count(old) != 1:
            raise SystemExit(f'the collector no longer has exactly one {old.strip()!r}; review the profile')
        text = text.replace(old, new)
    spec = importlib.util.spec_from_loader('p1_collector', loader=None)
    module = importlib.util.module_from_spec(spec)
    # The original path, so ROOT resolves and the raw-reader subprocess runs the unedited file.
    module.__file__ = str(COLLECTOR)
    exec(compile(text, str(COLLECTOR), 'exec'), module.__dict__)
    module.WORK = int(p['catallax']['work_limit'])
    module.DEADLINE = p['catallax']['deadline_seconds']
    return module


def exchange(p, source, row, work):
    """The file-exchange measurement in a fresh process, or None when its deadline passed."""
    capture = sorted(work.glob('attempt-*/capture'))
    document = capture[-1] / 'document.step' if capture else None
    export = document if document is not None and document.is_file() and row.get('source_document_exported') else None
    output = work / 'exchange.json'
    try:
        subprocess.run([sys.executable, '-B', str(HERE / 'exchange.py'), str(source), str(export) if export else '-',
                        str(output), '--work', str(work / 'exchange')], timeout=p['exchange']['deadline_seconds'],
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    except subprocess.TimeoutExpired:
        return {'error': 'timeout'}
    return json.loads(output.read_text()) if output.exists() else None


def exchange_row(p, key, digest, observed, record):
    import exchange as rule
    verdict, blocker = rule.exchange_verdict(observed, record, p['exchange']['budget'])
    record = record or {}
    f = record.get('fidelity') or {}
    ok = lambda side: ('' if side not in record else str(rule.transfer_ok(record[side])))
    pair = lambda name: '/'.join(str(x) for x in f[name]) if name in f else ''
    return {'model_id': key, 'source_sha256': digest, 'exchange_verdict': verdict, 'exchange_blocker': blocker,
            'source_transfer': ok('source'), 'export_transfer': ok('export'), 'self_export_transfer': ok('self_export'),
            'solids': pair('solids'), 'cavities': pair('cavities'),
            'volume_error_mm3': f'{f["volume"][1] - f["volume"][0]:.6g}' if 'volume' in f else '',
            'area_error_mm2': f'{f["area"][1] - f["area"][0]:.6g}' if 'area' in f else '',
            'boundary_deviation_mm': f'{f["deviation_mm"]:.6g}' if 'deviation_mm' in f else '',
            'length_budget_mm': f'{f["budget"]["length_mm"]:.6g}' if 'budget' in f else '',
            'witness_disagreements': str(f.get('witness_disagreements', '')),
            'source_healing': json.dumps(record.get('source_healing', ''), sort_keys=True),
            'export_healing': json.dumps(record.get('export_healing', ''), sort_keys=True),
            'raw_builder_stress': str(checked(observed))}


def run_one(p, observer, sources, rows, prior, key, digest, census):
    target = rows / f'{key}.json'
    if target.exists():
        return 'skipped'
    source = sources / f'{key}.step'
    if sha(source) != digest:
        raise SystemExit(f'{key}: source hash mismatch before observing')
    work = rows / 'work' / key
    c = p['catallax']
    start = time.monotonic()
    observed = census.observe(observer, source, prior[key], work, False, max_rss_mb=c['max_rss_mib'])
    catallax_seconds = time.monotonic() - start
    exchanged = exchange(p, source, observed, work)
    output = work / 'occt.json'
    start = time.monotonic()
    try:
        process = subprocess.run([sys.executable, '-B', str(ROOT / 'tools/research/occt_census.py'), 'probe', str(source), str(output)],
                                 timeout=p['reference']['deadline_seconds'], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        probe = json.loads(output.read_text()) if output.exists() else {}
        if process.returncode:
            probe['outcome'] = 'failed'
    except subprocess.TimeoutExpired:
        probe = json.loads(output.read_text()) if output.exists() else {}
        probe['outcome'] = 'timeout'
    occt_seconds = time.monotonic() - start
    if sha(source) != digest:
        raise SystemExit(f'{key}: source changed during the run')
    atomic_write(target, {'profile_sha256': sha(PROFILE), 'csv': csv_row(key, digest, observed, probe, catallax_seconds, occt_seconds),
                          'exchange': exchange_row(p, key, digest, observed, exchanged),
                          'observed': observed, 'reference': {k: probe.get(k) for k in ('outcome', 'stage', 'ocp_version', 'failure')}})
    return 'done'


def run(args):
    p = profile()
    hashes = manifest(p)
    keys = sorted(hashes)
    if args.shard:
        k, n = map(int, args.shard.split('/'))
        keys = keys[k - 1::n]
    rows = Path(args.out)
    (rows / 'work').mkdir(parents=True, exist_ok=True)
    prior = prior_rows(p)
    observer = Path(args.observer).resolve()
    os.environ['CATALLAX_THREADS'] = str(p['catallax']['kernel_threads'])
    census = collector(p)
    with ThreadPoolExecutor(args.observers) as pool:
        futures = [pool.submit(run_one, p, observer, Path(args.sources), rows, prior, key, hashes[key], census) for key in keys]
        done = 0
        for future in futures:
            future.result()
            done += 1
            if done % 100 == 0:
                print(json.dumps({'completed': done, 'of': len(keys)}), flush=True)


def merge(args):
    p = profile()
    hashes = manifest(p)
    rows, exchanges = [], []
    for path in sorted(Path(args.rows).glob('*.json')):
        record = json.loads(path.read_text())
        if record['profile_sha256'] != sha(PROFILE):
            raise SystemExit(f'{path.name}: written under another profile version')
        rows.append(record['csv'])
        exchanges.append(record['exchange'])
    seen = {(r['model_id'], r['source_sha256']) for r in rows}
    if len(rows) != len(seen) or seen != set(hashes.items()):
        raise SystemExit(f'expected exactly the {len(hashes)} model IDs and source hashes of the manifest, found {len(rows)} rows')
    rows.sort(key=lambda r: r['model_id'])
    exchanges.sort(key=lambda r: r['model_id'])
    with open(args.out, 'w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=p['columns'], lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    exchange_csv = Path(args.out).with_name('exchange.csv')
    with exchange_csv.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=p['exchange']['columns'], lineterminator='\n')
        writer.writeheader()
        writer.writerows(exchanges)
    verdicts = {}
    for row in exchanges:
        verdicts[row['exchange_verdict']] = verdicts.get(row['exchange_verdict'], 0) + 1
    print(json.dumps({'rows': len(rows), 'sha256': sha(args.out), 'exchange_sha256': sha(exchange_csv),
                      'exchange_verdicts': verdicts, 'profile_sha256': sha(PROFILE)}))


def compare(args):
    import historical
    print(json.dumps(historical.paired_census(Path(args.before), Path(args.after))['summary'], indent=1, sort_keys=True))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter, allow_abbrev=False)
    sub = parser.add_subparsers(dest='command', required=True)
    s = sub.add_parser('select')
    s.add_argument('--members', required=True)
    s.add_argument('--out', required=True)
    s.set_defaults(go=select)
    r = sub.add_parser('run')
    r.add_argument('--sources', required=True)
    r.add_argument('--observer', required=True)
    r.add_argument('--out', required=True)
    r.add_argument('--observers', type=int, default=4)
    r.add_argument('--shard')
    r.set_defaults(go=run)
    m = sub.add_parser('merge')
    m.add_argument('--rows', required=True)
    m.add_argument('--out', required=True)
    m.set_defaults(go=merge)
    c = sub.add_parser('compare')
    c.add_argument('before')
    c.add_argument('after')
    c.set_defaults(go=compare)
    args = parser.parse_args(argv)
    args.go(args)


if __name__ == '__main__':
    main()
