#!/usr/bin/env python3
"""Keep the released application source that the edits job builds.

The edits job builds SolidDraft at one released commit against a pull request's
base and head. This repository keeps that commit as a git pack: the commit, its
trees and the files the job reads. Git names every object by its content, so a
checkout of COMMIT from the pack is the released source or it fails.
"""
import argparse
from pathlib import Path
import shutil
import subprocess

COMMIT = '04f45bf40c119d5387836173727a3905db094e4a'
PACK = Path(__file__).resolve().parent / 'edit-app' / f'soliddraft-{COMMIT[:12]}.pack'
# The workspace, the released scenario runner and comparator with the listing
# the runner loads, and the three scenarios whose edits the job pairs.
FILES = frozenset((
    'Cargo.toml', 'Cargo.lock', 'LICENSE', 'NOTICE',
    'ci/run-scenarios.py', 'ci/compare-scenario-bundles.py', 'ci/known-over-budget.json',
    'ci/scenarios/bracket.json', 'ci/scenarios/drawing.json', 'ci/scenarios/references.json'))


def kept(path):
    """Whether the job reads this released file: a listed file, or crate source outside its tests."""
    parts = path.split('/')
    return path in FILES or (parts[0] == 'crates' and len(parts) > 2 and parts[2] != 'tests')


def git(root, *args, **options):
    return subprocess.run(['git', '-C', str(root), *args], check=True, **options)


def released(root, commit=COMMIT):
    """Every object the commit names, and the files of it that the job reads."""
    rows = git(root, 'ls-tree', '-r', '-t', '-z', commit, capture_output=True,
               text=True).stdout.split('\0')
    tree = git(root, 'rev-parse', '--verify', f'{commit}^{{tree}}', capture_output=True,
               text=True).stdout.strip()
    objects, files = {commit, tree}, []
    for row in filter(None, rows):
        (_, kind, name), path = row.split('\t', 1)[0].split(), row.split('\t', 1)[1]
        if kind == 'tree':
            objects.add(name)
        elif kept(path):
            objects.add(name)
            files.append(path)
    return objects, files


def unpack(out, pack=PACK, commit=COMMIT, replace=False):
    """Check out the released files from the pack, with HEAD at the released commit.

    An existing output folder is an error, unless replace removes it first.
    """
    if replace and out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True)
    git(out, '-c', 'init.defaultBranch=main', 'init', '--quiet')
    with pack.open('rb') as data:
        # index-pack names each object by the hash of its own content.
        git(out, 'index-pack', '--stdin', stdin=data, stdout=subprocess.DEVNULL)
    # A pack of any other commit has no object of this name, so this fails.
    git(out, 'update-ref', '--no-deref', 'HEAD', commit)
    _, files = released(out, commit)
    git(out, '--literal-pathspecs', 'checkout', '--quiet', 'HEAD', '--', *files)
    return files


def pack(source, pack=PACK, commit=COMMIT):
    """Write the pack from a SolidDraft checkout that has the released commit."""
    objects, _ = released(source, commit)
    pack.parent.mkdir(parents=True, exist_ok=True)
    with pack.open('wb') as data:
        git(source, 'pack-objects', '--stdout', '--threads=1', '--quiet',
            input=''.join(f'{name}\n' for name in sorted(objects)).encode(), stdout=data)
    return objects


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)
    unpacking = commands.add_parser('unpack', help='check the released source out of the pack')
    unpacking.add_argument('--out', type=Path, required=True)
    unpacking.add_argument('--replace', action='store_true',
                           help='delete an existing output folder first')
    commands.add_parser('pack', help='write the pack from a SolidDraft checkout') \
        .add_argument('--source', type=Path, required=True)
    arguments = parser.parse_args()
    if arguments.command == 'unpack':
        print(f'{len(unpack(arguments.out.resolve(), replace=arguments.replace))} released files at {COMMIT}')
    else:
        print(f'{len(pack(arguments.source.resolve()))} objects in {PACK}')
