#!/usr/bin/env python3
"""Catallax capability suite.

    capability.py historical --out DIR
    capability.py reduce MANIFEST RECORDS --out DIR [--label TEXT] [--historical FILE] [--partial]
    capability.py diff BEFORE.json AFTER.json [--out DIR]
    capability.py freeze MANIFEST

See docs/CAPABILITY-SCORECARD.md for the scoring rules and README.md in this
folder for the tiers. Exit status 1 means the run is incomplete, a job is
blocking (wrong or crash), or a comparison blocks promotion (a new wrong answer
or crash, or a loss that tools/checks/trade-offs.json does not explain).
"""
import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import historical  # noqa: E402
import scorecard  # noqa: E402


def write_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + '.tmp')
    temporary.write_text(json.dumps(value, indent=1, sort_keys=True) + '\n')
    temporary.replace(path)


def cmd_historical(args):
    out = Path(args.out)
    result = historical.ingest()
    write_json(out / 'historical.json', result)
    (out / 'historical.md').write_text('\n'.join(scorecard.render_historical(result)) + '\n')
    print(json.dumps({series['id']: series['summary'] for series in result['series']}, indent=1, sort_keys=True))
    return 0


def cmd_reduce(args):
    register = scorecard.load_register()
    manifest = scorecard.read_json(args.manifest)
    records = []
    for path in args.records:
        records += scorecard.read_records(path)
    card, errors = scorecard.reduce(manifest, records, register, label=args.label, partial=args.partial)
    hist = scorecard.read_json(args.historical) if args.historical else None
    out = Path(args.out)
    write_json(out / 'scorecard.json', card)
    (out / 'scorecard.md').write_text(scorecard.render(card, hist))
    for error in errors:
        print(f'incomplete: {error}', file=sys.stderr)
    for job in card['blocking']:
        print(f'blocking: {job}', file=sys.stderr)
    print(json.dumps({'totals': card['totals'], 'complete': card['complete'], 'blocking': card['blocking']}, sort_keys=True))
    return 1 if errors or card['blocking'] else 0


def cmd_diff(args):
    accepted = scorecard.grade.explained(base_ref=args.base)
    result = scorecard.compare(scorecard.read_json(args.before), scorecard.read_json(args.after), accepted)
    if args.out:
        out = Path(args.out)
        write_json(out / 'diff.json', result)
        (out / 'diff.md').write_text(scorecard.render_diff(result))
    print(scorecard.render_diff(result), end='')
    return 1 if result['blocks_promotion'] else 0


def cmd_freeze(args):
    path = Path(args.manifest)
    manifest = scorecard.freeze(scorecard.read_json(path))
    scorecard.validate_manifest(manifest, scorecard.load_register())
    write_json(path, manifest)
    print(manifest['sha256'])
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter, allow_abbrev=False)
    sub = parser.add_subparsers(dest='command', required=True)
    p = sub.add_parser('historical', help='ingest published receipts as historical series')
    p.add_argument('--out', required=True)
    p.set_defaults(run=cmd_historical)
    p = sub.add_parser('reduce', help='score job records against a frozen manifest')
    p.add_argument('manifest')
    p.add_argument('records', nargs='+')
    p.add_argument('--out', required=True)
    p.add_argument('--label')
    p.add_argument('--historical', help='historical.json to append, clearly labelled')
    p.add_argument('--partial', action='store_true', help='score a shard: missing jobs are not-run but do not fail the run')
    p.set_defaults(run=cmd_reduce)
    p = sub.add_parser('diff', help='pair two scorecards job by job')
    p.add_argument('before')
    p.add_argument('after')
    p.add_argument('--out')
    p.add_argument('--base', help='commit whose trade-off entries already explained earlier changes')
    p.set_defaults(run=cmd_diff)
    p = sub.add_parser('freeze', help='write job and manifest digests into a manifest')
    p.add_argument('manifest')
    p.set_defaults(run=cmd_freeze)
    args = parser.parse_args(argv)
    try:
        return args.run(args)
    except scorecard.ContractError as error:
        print(f'contract: {error}', file=sys.stderr)
        return 2


if __name__ == '__main__':
    sys.exit(main())
