"""Select first four coincident 64-second GWOSC AUX_AR1 frames in each file interior."""
from pathlib import Path
import csv, json, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import urlparse

def frames(task):
    month, t0, site = task
    start, stop = t0 + 32, t0 + 4096 - 32
    url = f'https://datafind.gwosc.org/api/v1/gwf/{site[0]}/{site}_AUX_AR1/{start},{stop}/osdf.json'
    paths = json.loads(subprocess.check_output(['curl', '-fsSL', '--retry', '3', '--max-time', '35', url]))
    found = {}
    for p in paths:
        assert urlparse(p).scheme == 'osdf'
        detector, key, gps, duration = Path(p).stem.split('-')
        assert detector == site[0] and key == site + '_AUX_AR1'
        gps, duration = int(gps), int(duration)
        if start <= gps and gps + duration <= stop and duration == 64:
            assert gps not in found
            found[gps] = p
    print(month, t0, site, len(paths), len(found), flush=True)
    return (month, t0, site), found

def catalog(files):
    times = [('2019-04', int(t)) for t in Path('april_gps.txt').read_text().split()]
    with open(files) as f:
        times.extend((r['month'], int(r['gps'])) for r in csv.DictReader(f)
                     if r['site'] == 'H1' and r['run'] != 'O2')
    assert len(set(times)) == len(times)
    with ThreadPoolExecutor(7) as pool:
        data = dict(pool.map(frames, [(m,t,s) for m,t in times for s in ('H1','L1')]))
    with open('frames.csv','w', newline='') as f:
        out = csv.writer(f, lineterminator='\n')
        out.writerow(['month','file_gps','rank','frame_gps','site','osdf'])
        for m,t in times:
            h,l = data[m,t,'H1'], data[m,t,'L1']
            common = sorted(set(h) & set(l))
            assert len(common)>=4
            for rank,g in enumerate(common[:4], 1):
                out.writerow([m,t,rank,g,'H1',h[g]])
                out.writerow([m,t,rank,g,'L1',l[g]])
if __name__ == '__main__':
    catalog(sys.argv[1] if len(sys.argv)>1 else '../data/files.csv')
