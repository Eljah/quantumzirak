#!/usr/bin/env python3
"""Download the specified public CURBy-Q files. Run audit_curby.py separately."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

ROUNDS = (*range(11), 123, *range(28286, 28298))
BASE = 'https://random.colorado.edu/api/curbyq/round/'


def fetch(directory, rid):
    for suffix, endpoint in [('', ''), ('.data', '/data')]:
        file = directory / f'rx{rid}{suffix}'
        if file.exists():
            continue
        with TemporaryDirectory(dir=directory) as temp:
            part = Path(temp) / 'body'
            subprocess.run(['curl', '--fail', '--silent', '--show-error', '--location',
                            '--compressed', '--max-time', '180', '--retry', '2', '--output',
                            str(part), f'{BASE}{rid}{endpoint}'], check=True)
            part.replace(file)
    print('Fetched or cached', rid, flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory', type=Path)
    args = p.parse_args()
    args.directory.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(max_workers=2) as pool:
        list(pool.map(lambda rid: fetch(args.directory, rid), ROUNDS))


if __name__ == '__main__':
    main()
