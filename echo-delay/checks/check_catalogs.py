"""Audit six original GPS intervals against public metadata. No strain is read.

Usage: python checks/check_catalogs.py data/files.csv ../cache28 --centres centres.csv > catalog.csv
The cache directory may be new. Requires curl and Python 3.10+.
"""
import argparse
import csv
import hashlib
import json
import re
import subprocess
import sys
from decimal import Decimal
from pathlib import Path

CATALOGS = ('GWTC-2', 'GWTC-2.1-confident', 'GWTC-2.1-marginal',
            'GWTC-2.1-auxiliary', 'IAS-O3a', 'O3_IMBH_marginal',
            'O3_Discovery_Papers', 'GWTC')
DCC = 'https://dcc.ligo.org/public/0175/T2100153/001/'
ROOT = 'https://gwosc.org/'
NOTCH_HZ = (1083.1, 1083.7, 1153.1, 1220.435, 1390.807)


def fetch(directory, name, url):
    path = directory / name
    if not path.exists():
        part = directory / (name + '.part')
        subprocess.run(['curl', '-fsSL', '--compressed', '--retry', '2',
                        '--max-time', '90', '-o', str(part), url], check=True)
        part.replace(path)
    content = path.read_bytes()
    return content.decode('utf-8-sig'), hashlib.sha256(content).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('manifest', type=Path)
    parser.add_argument('cache', type=Path)
    parser.add_argument('--centres', type=Path, help='Optional CSV with all C01 centers in band')
    args = parser.parse_args()
    args.cache.mkdir(exist_ok=True, parents=True)
    with args.manifest.open() as f:
        files = list(csv.DictReader(f))
    starts = sorted({int(row['gps']) for row in files})
    assert len(starts) > 0 and len(files) == 3*len(starts)
    for t in starts:
        assert {r['site'] for r in files if int(r['gps']) == t} == {'H1', 'L1', 'V1'}

    def matches(items):
        return '|'.join(f'{t}:{label}@{gps}'
                        for gps, label in sorted(items)
                        for t in starts if t <= gps < t + 4096)

    output = csv.writer(sys.stdout, lineterminator='\n')
    output.writerow(['source', 'records', 'interval_matches', 'centers_in_band',
                     'centers_after_mask', 'calibration_or_cw_hz', 'url', 'sha256'])
    for key in CATALOGS:
        url = ROOT + f'eventapi/json/{key}/'
        text, digest = fetch(args.cache, key + '.json', url)
        events = json.loads(text)['events']
        assert events
        hits = matches([(float(row['GPS']), name) for name, row in events.items()])
        output.writerow([key, len(events), hits, '', '', '', url, digest])

    for site in ('H1', 'L1'):
        url = ROOT + f'static/injections/o3a/{site}_detchar_inj.txt'
        text, digest = fetch(args.cache, site + '.txt', url)
        rows = list(csv.reader(text.splitlines()[2:], skipinitialspace=True))
        assert rows
        hits = matches([(float(r[1]), r[0]) for r in rows])
        output.writerow([site + '_DETCHAR', len(rows), hits, '', '', '', url, digest])

    expanded = []
    for site in ('H1', 'L1'):
        url = DCC + f'O3a{site}lines_gated_v1_3.csv'
        text, digest = fetch(args.cache, site + 'lines.csv', url)
        rows = list(csv.reader(text.splitlines()[1:], skipinitialspace=True))
        centers, calibration = [], []
        for number, r in enumerate(rows, 2):
            for k in range(int(r[3]), int(r[4]) + 1):
                freq = Decimal(r[0])*k + Decimal(r[2])
                if 1024 <= freq < 1408:
                    expanded.append((site, freq, number, k, int(r[1])))
                    centers.append(float(freq))
                    if r[1] == '0' and r[7].startswith('Calibration line'):
                        calibration.append(freq)
        assert calibration
        left = sum(all(abs(f - ref) > 2 for ref in NOTCH_HZ) for f in centers)
        output.writerow([site + '_C01', len(rows), '', len(centers), left,
                         '|'.join(map(str, sorted(calibration))), url, digest])

    if args.centres:
        with args.centres.open('w', newline='') as f:
            writer = csv.writer(f, lineterminator='\n')
            writer.writerow(['site', 'hz', 'source_row', 'harmonic', 'source_type'])
            writer.writerows(sorted(expanded))

    url = ROOT + 'O3/O3April1_injection_parameters/'
    text, digest = fetch(args.cache, 'pulsar.html', url)
    rows = re.findall(r'<tr>(.*?)</tr>', text, re.S)[1:]
    assert len(rows) == 18
    freqs = sorted(float(re.findall(r'<td>(.*?)</td>', r, re.S)[4]) for r in rows)
    band = [f for f in freqs if 1024 <= f < 1408]
    left = sum(all(abs(f - ref) > 2 for ref in NOTCH_HZ) for f in band)
    output.writerow(['CW_epoch_start', len(rows), '', len(band), left,
                     '|'.join(f'{f:.3f}' for f in band), url, digest])


if __name__ == '__main__':
    main()
