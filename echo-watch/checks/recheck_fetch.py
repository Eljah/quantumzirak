"""python checks/recheck_fetch.py target/slices target/qnl_follow.h5

Retrieve pinned public QNL files. Existing complete files are verified
and reused. The three extracts contain opaque bytes, never deserialize them.
"""
import csv
import hashlib
from pathlib import Path
import sys
import time
from urllib.request import Request, urlopen


def fetch_piece(url, a, b, size):
    request = Request(url,headers={'Range':f'bytes={a}-{b}'})
    for trial in range(5):
        try:
            with urlopen(request,timeout=90) as r:
                if r.status!=206 or r.headers.get('Content-Range')!=f'bytes {a}-{b}/{size}':
                    raise IOError('Unexpected Content-Range')
                data = r.read()
                if len(data)!=b-a+1:
                    raise IOError('Truncated response')
                return data
        except OSError:
            if trial==4:
                raise
            time.sleep(2+trial)


def fetch(dest, file_id, size, first, last, expected):
    url = 'https://drive.usercontent.google.com/download?id='+file_id+'&export=download&confirm=t'
    dest.parent.mkdir(parents=True,exist_ok=True)
    tmp = dest.with_name(dest.name+'.part')
    existing = dest.exists()
    if not existing:
        stride = 32*1024*1024
        with tmp.open('wb') as out:
            for a in range(first,last+1,stride):
                out.write(fetch_piece(url,a,min(a+stride-1,last),size))
    sha = hashlib.sha256()
    with (dest if existing else tmp).open('rb') as src:
        while block:=src.read(1<<20):
            sha.update(block)
    if sha.hexdigest()!=expected:
        raise IOError(f'SHA-256 mismatch for {dest}')
    if not existing:
        tmp.replace(dest)
    print(dest,expected,flush=True)


if __name__=='__main__':
    if len(sys.argv)!=3:
        raise SystemExit(__doc__)
    root, h5 = map(Path,sys.argv[1:])
    fetch(h5, '11mLqJvBHLyPPusfg2Lsn9aarPPYK-iKv', 1101001976, 0, 1101001975,
          '02269249f88bf8f0bb7e27cc697b542f1067bfe2c9e2ef86cf042bd0beff4573')
    with open('data/recheck_sources.csv') as manifest:
        for r in csv.DictReader(manifest):
            fetch(root/(r['axis']+'.bin'),r['file_id'],int(r['size_bytes']),
                  int(r['first_byte']),int(r['last_byte_inclusive']),r['slice_sha256'])
