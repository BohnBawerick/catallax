#!/usr/bin/env python3
"""Checks a downloaded artifact file against the digest its builder stated and
fetches it again when it differs: a download can break off and still report
success, and a short test archive then reads as a broken test."""
import argparse
import hashlib
from pathlib import Path
import shutil
import subprocess
import sys

ATTEMPTS = 3


def digest(path):
    if not path.is_file():
        return None
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def verify(path, expected, fetch, attempts=ATTEMPTS):
    """Whether `path` holds the file, fetching it again up to `attempts` times."""
    for attempt in range(attempts + 1):
        found = digest(path)
        if found == expected:
            return True
        size = path.stat().st_size if path.is_file() else 0
        print(f'{path.name}: {size} bytes with digest {found}, expected {expected}', flush=True)
        for line in shutil.disk_usage(path.parent)._asdict().items():
            print(f'disk {line[0]}: {line[1]}', flush=True)
        if attempt < attempts:
            path.unlink(missing_ok=True)
            fetch()
    return False


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--file', type=Path, required=True)
    parser.add_argument('--sha256', required=True)
    parser.add_argument('--run-id', required=True)
    parser.add_argument('--name', required=True, help='the artifact that holds the file')
    args = parser.parse_args()

    def fetch():
        # A failed fetch leaves a file that fails the next check.
        subprocess.run(['gh', 'run', 'download', args.run_id, '--name', args.name,
                        '--dir', str(args.file.parent)])

    return 0 if verify(args.file, args.sha256, fetch) else 1


if __name__ == '__main__':
    sys.exit(main())
