#!/usr/bin/env python3
"""SolidCraft's STEP reading on the P1 census selection, beside Catallax's P1 profile.

    solidcraft.py run --sources SOURCES --reference SOLIDCRAFT_CLI --out ROWS [--workers 8] [--shard K/N]
    solidcraft.py raw EXPORT.step OUT.json
    solidcraft.py merge --rows ROWS --out solidcraft-p1.csv

Each file runs in fresh processes, as the P1 profile runs Catallax:

1. SolidCraft opens the source and writes it back as STEP, with the CLI's own
   `run --in SOURCE --out EXPORT`, one kernel thread, the 6,144 MiB memory guard
   and a 600 s deadline that also covers step 2.
2. The strict raw builder check on SolidCraft's export: every manifold solid
   root built with raw StepToTopoDS at the tolerance the file states, with no
   ShapeFix or SameParameter, then the default occurrence transfer. This is the
   generic form of the collector's check, which reads each Catallax body's own
   stated tolerance from its capture.
3. The P1 file-exchange check (exchange.py) on the source and SolidCraft's
   export, with its own 600 s deadline. It gives the OpenCASCADE normal read of
   the export and the exchange verdict.
4. The same strict raw check on OpenCASCADE's own re-export of the healed source,
   which exchange.py writes, so the raw figure has a same-method reference.

A complete open needs exit 0, at least one body, every body closed and
measured, and as many closed bodies as OpenCASCADE's default transfer finds
solids in the source (when it finds any). Import warnings are counted, not
judged. The sources are private: publish only model IDs, hashes and counts.
Warning and error text is kept without file paths.
"""
import argparse
import csv
import hashlib
import json
import os
import re
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SCRIPTS = ROOT / '.claude/skills/verify-catallax/scripts'
sys.path.insert(0, str(ROOT / 'tools' / 'research'))
sys.path.insert(0, str(HERE))
DEADLINE = 600
MAX_RSS_MIB = 6144
COLUMNS = ['model_id', 'source_sha256', 'solidcraft_outcome', 'solidcraft_exit', 'solidcraft_seconds',
           'bodies', 'closed_bodies', 'source_solids', 'warnings', 'export_written', 'normal_read',
           'exchange_verdict', 'exchange_blocker', 'raw_stress', 'occt_self_export_raw', 'first_error']


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def manifest():
    p = json.loads((HERE / 'p1.json').read_text())
    path = ROOT / p['inputs']['source_hashes']
    if sha(path) != p['inputs']['source_hashes_sha256']:
        raise SystemExit('the source-hash manifest does not match the profile')
    return p, json.loads(path.read_text())


def atomic_write(path, value):
    path = Path(path)
    temporary = path.with_name(path.name + '.tmp')
    temporary.write_text(json.dumps(value, sort_keys=True) + '\n')
    temporary.replace(path)


def public_text(text, *paths):
    """A warning or error line without the private source and work paths."""
    for path in paths:
        text = text.replace(str(path), '<file>')
    return re.sub(r'(/[^\s:]+)+', '<path>', text).strip()


# Strict raw builder check ------------------------------------------------------------

def stated_tolerance(data):
    values = [float(v) for v in re.findall(rb'UNCERTAINTY_MEASURE_WITH_UNIT\(\s*LENGTH_MEASURE\(\s*([0-9.Ee+-]+)\s*\)', data)]
    return max(values) if values else None


def raw(path, out):
    """Every manifold solid root at the file's stated tolerance, then the default occurrence transfer."""
    import OCP
    from OCP.BRepCheck import BRepCheck_Analyzer
    from OCP.IFSelect import IFSelect_RetDone
    from OCP.Interface import Interface_Static
    from OCP.STEPControl import STEPControl_Reader
    from OCP.StepData import StepData_Factors
    from OCP.StepShape import StepShape_ManifoldSolidBrep
    from OCP.Transfer import Transfer_TransientProcess
    sys.path.insert(0, str(ROOT / 'tools' / 'step-regressions'))
    from opened_import_census import raw_root
    from check_numerical_step import topology

    data = Path(path).read_bytes()
    row = {'ocp_version': OCP.__version__, 'outcome': 'reader_refused', 'roots': 0, 'valid_roots': 0}
    tolerance = stated_tolerance(data)
    row['stated_tolerance_mm'] = tolerance
    if b'SI_UNIT(.MILLI.,.METRE.)' not in b''.join(data.split()):
        row['detail'] = 'length unit is not millimetre'
        return atomic_write(out, row)
    if tolerance is None or not tolerance > 0:
        row['detail'] = 'no stated length uncertainty'
        return atomic_write(out, row)
    reader = STEPControl_Reader()
    settings = {'read.stdsameparameter.mode': 0, 'read.maxprecision.mode': 0}
    previous = {key: Interface_Static.IVal_s(key) for key in settings}
    try:
        for key, value in settings.items():
            assert Interface_Static.SetIVal_s(key, value), key
        if reader.ReadFile(str(path)) != IFSelect_RetDone:
            row['detail'] = 'read failed'
            return atomic_write(out, row)
        model = reader.StepModel()
        roots = [model.Value(i) for i in range(1, model.NbEntities() + 1)
                 if isinstance(model.Value(i), StepShape_ManifoldSolidBrep)]
        row['roots'] = len(roots)
        factors = StepData_Factors()
        factors.InitializeFactors(1.0, 1.0, 1.0)
        valid = bool(roots)
        for index, entity in enumerate(roots):
            process = Transfer_TransientProcess()
            process.SetModel(model)
            try:
                shape = raw_root(entity, process, factors, tolerance, f'root {index}')
                ok = topology(shape)['solids'] == 1 and BRepCheck_Analyzer(shape).IsValid()
            except Exception as error:
                ok = False
                row.setdefault('detail', f'{type(error).__name__}: {error}')
            row['valid_roots'] += int(ok)
            valid &= ok
    finally:
        for key, value in previous.items():
            Interface_Static.SetIVal_s(key, value)
    occurrence = 'reader_refused'
    try:
        expected = reader.NbRootsForTransfer()
        assert expected > 0 and reader.TransferRoots() == expected
        shape = reader.OneShape()
        assert not shape.IsNull() and topology(shape)['solids'] > 0
        occurrence = 'valid_after_builder' if BRepCheck_Analyzer(shape).IsValid() else 'invalid_after_builder'
    except Exception as error:
        row.setdefault('detail', f'occurrence transfer: {type(error).__name__}: {error}')
    row['occurrence_outcome'] = occurrence
    row['outcome'] = 'valid_after_builder' if valid and occurrence == 'valid_after_builder' else 'invalid_after_builder'
    atomic_write(out, row)


def raw_in_process(export, out, timeout):
    if timeout <= 0:
        return 'timeout'
    try:
        subprocess.run([sys.executable, '-B', str(Path(__file__).resolve()), 'raw', str(export), str(out)],
                       timeout=timeout, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    except subprocess.TimeoutExpired:
        return 'timeout'
    if not out.exists():
        return 'process_error'
    return json.loads(out.read_text())['outcome']


# One file ----------------------------------------------------------------------------

def environment(work):
    home = work / 'home'
    for name in ('config', 'data', 'cache'):
        (home / name).mkdir(parents=True, exist_ok=True)
    return dict(os.environ, SOLIDCRAFT_NO_TELEMETRY='1', RAYON_NUM_THREADS='1', HOME=str(home),
                XDG_CONFIG_HOME=str(home / 'config'), XDG_DATA_HOME=str(home / 'data'),
                XDG_CACHE_HOME=str(home / 'cache'))


def open_one(reference, source, work):
    import rss_guard
    export, report = work / 'export.step', work / 'open.json'
    command = [str(reference), 'run', '--in', str(source), '--out', str(export), '--json-out', str(report), '--quiet']
    started = time.monotonic()
    with (work / 'stdout').open('w') as stdout, (work / 'stderr').open('w') as stderr:
        try:
            done = rss_guard.run(command, stdout=stdout, stderr=stderr, timeout=DEADLINE,
                                 env=environment(work), max_rss_mb=MAX_RSS_MIB)
            termination, code = None, done.returncode
        except subprocess.TimeoutExpired:
            termination, code = 'timeout', None
        except rss_guard.MemoryExceeded:
            termination, code = 'out_of_memory', None
    seconds = time.monotonic() - started
    lines = (work / 'stderr').read_text(errors='replace').splitlines()
    warnings = [public_text(l.split('warning:', 1)[1], source, work) for l in lines if 'warning:' in l]
    errors = [public_text(l, source, work) for l in lines if 'warning:' not in l and l.strip()]
    opened = json.loads(report.read_text()) if code == 0 and report.exists() else None
    return {'termination': termination, 'exit': code, 'seconds': seconds, 'report': opened,
            'warnings': warnings, 'errors': errors[:5], 'export_written': export.is_file() and code == 0}


def classify(opened, source_solids):
    if opened['termination']:
        return opened['termination']
    if opened['exit'] != 0 or opened['report'] is None:
        return 'failed'
    bodies = opened['report'].get('bodies') or []
    closed = [b for b in bodies if b.get('closed') and b.get('volume_mm3') is not None]
    if not bodies or len(closed) != len(bodies) or opened['report'].get('unmeasured_bodies'):
        return 'partial'
    if source_solids and len(closed) != source_solids:
        return 'body_count_differs'
    return 'complete'


def run_one(reference, sources, rows, key, digest):
    target = rows / f'{key}.json'
    if target.exists():
        return 'skipped'
    source = sources / f'{key}.step'
    if sha(source) != digest:
        raise SystemExit(f'{key}: source hash mismatch before observing')
    work = rows / 'work' / key
    work.mkdir(parents=True, exist_ok=True)
    opened = open_one(reference, source, work)
    export = work / 'export.step'
    raw_outcome = None
    if opened['export_written'] and export.is_file():
        raw_outcome = raw_in_process(export, work / 'raw.json', DEADLINE - opened['seconds'])
    exchanged_path = work / 'exchange.json'
    try:
        subprocess.run([sys.executable, '-B', str(HERE / 'exchange.py'), str(source),
                        str(export) if opened['export_written'] else '-', str(exchanged_path),
                        '--work', str(work / 'exchange')], timeout=DEADLINE,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        exchanged = json.loads(exchanged_path.read_text()) if exchanged_path.exists() else None
    except subprocess.TimeoutExpired:
        exchanged = {'error': 'timeout'}
    import exchange as rule
    p, _ = manifest()
    source_record = (exchanged or {}).get('source') or {}
    source_solids = source_record.get('solid_count') if source_record.get('transferred') else None
    outcome = classify(opened, source_solids)
    observed = {'outcome': 'full' if outcome == 'complete' else outcome,
                'source_document_exported': opened['export_written']}
    verdict, blocker = rule.exchange_verdict(observed, exchanged, p['exchange']['budget'])
    self_export = work / 'exchange' / 'occt-self-export.step'
    self_raw = raw_in_process(self_export, work / 'self-raw.json', DEADLINE) if self_export.is_file() else None
    if sha(source) != digest:
        raise SystemExit(f'{key}: source changed during the run')
    bodies = (opened['report'] or {}).get('bodies') or []
    row = {'model_id': key, 'source_sha256': digest, 'solidcraft_outcome': outcome,
           'solidcraft_exit': '' if opened['exit'] is None else str(opened['exit']),
           'solidcraft_seconds': f"{opened['seconds']:.6f}", 'bodies': str(len(bodies)),
           'closed_bodies': str(sum(bool(b.get('closed')) for b in bodies)),
           'source_solids': '' if source_solids is None else str(source_solids),
           'warnings': str(len(opened['warnings'])), 'export_written': str(opened['export_written']),
           'normal_read': '' if not opened['export_written'] or not exchanged or 'export' not in exchanged
                          else str(rule.transfer_ok(exchanged['export'])),
           'exchange_verdict': verdict, 'exchange_blocker': blocker,
           'raw_stress': raw_outcome or '', 'occt_self_export_raw': self_raw or '',
           'first_error': (opened['errors'][:1] or [''])[0][:300]}
    atomic_write(target, {'csv': row, 'warnings': opened['warnings'][:20], 'errors': opened['errors'],
                          'exchange': {k: (exchanged or {}).get(k) for k in ('source', 'export', 'self_export', 'fidelity', 'error')}})
    return outcome


def check_reference(reference):
    sys.path.insert(0, str(SCRIPTS))
    from head_to_head import DATA, check_reference as check
    pin = json.loads((DATA / 'reference.json').read_text())
    check(reference, pin)
    return pin


def run(args):
    pin = check_reference(args.reference)
    _, hashes = manifest()
    keys = sorted(hashes)
    if args.shard:
        k, n = map(int, args.shard.split('/'))
        keys = keys[k - 1::n]
    rows = Path(args.out)
    (rows / 'work').mkdir(parents=True, exist_ok=True)
    atomic_write(rows / 'run.json', {'reference': pin, 'deadline_seconds': DEADLINE, 'max_rss_mib': MAX_RSS_MIB,
                                     'kernel_threads': 1, 'workers': args.workers})
    reference, sources = Path(args.reference).resolve(), Path(args.sources)
    with ThreadPoolExecutor(args.workers) as pool:
        futures = [pool.submit(run_one, reference, sources, rows, key, hashes[key]) for key in keys]
        for done, future in enumerate(futures, 1):
            future.result()
            if done % 100 == 0:
                print(json.dumps({'completed': done, 'of': len(keys)}), flush=True)


def merge(args):
    _, hashes = manifest()
    rows = [json.loads(p.read_text())['csv'] for p in sorted(Path(args.rows).glob('*.json')) if p.name != 'run.json']
    seen = {(r['model_id'], r['source_sha256']) for r in rows}
    if len(rows) != len(seen) or seen != set(hashes.items()):
        raise SystemExit(f'expected exactly the {len(hashes)} model IDs and source hashes, found {len(rows)} rows')
    rows.sort(key=lambda r: r['model_id'])
    with open(args.out, 'w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=COLUMNS, lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    count = lambda column: {v: sum(r[column] == v for r in rows) for v in sorted({r[column] for r in rows})}
    print(json.dumps({'rows': len(rows), 'sha256': sha(args.out), 'outcomes': count('solidcraft_outcome'),
                      'normal_read': count('normal_read'), 'exchange': count('exchange_verdict'),
                      'raw_stress': count('raw_stress'), 'occt_self_export_raw': count('occt_self_export_raw')}, sort_keys=True))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter, allow_abbrev=False)
    sub = parser.add_subparsers(dest='command', required=True)
    r = sub.add_parser('run')
    r.add_argument('--sources', required=True)
    r.add_argument('--reference', required=True)
    r.add_argument('--out', required=True)
    r.add_argument('--workers', type=int, default=8)
    r.add_argument('--shard')
    r.set_defaults(go=run)
    w = sub.add_parser('raw')
    w.add_argument('export')
    w.add_argument('out')
    w.set_defaults(go=lambda a: raw(a.export, a.out))
    m = sub.add_parser('merge')
    m.add_argument('--rows', required=True)
    m.add_argument('--out', required=True)
    m.set_defaults(go=merge)
    args = parser.parse_args(argv)
    args.go(args)


if __name__ == '__main__':
    main()
