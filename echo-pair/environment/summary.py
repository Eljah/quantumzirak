"""Auxiliary-only checks. Aggregate the per-file pairwise Spearman coefficients descriptively."""
import csv, sys
from pathlib import Path
import numpy as np

def ranks(a):
    _,i,n = np.unique(a,return_inverse=True,return_counts=True)
    return (np.cumsum(n)-(n-1)/2)[i]

def read(folder, name):
    with (folder/name).open() as f:
        return list(csv.DictReader(f))

def audit(folder):
    manifest = read(folder,'inventory.csv')
    plan = read(Path('.'),'frames.csv')
    assert len({r['osdf'] for r in manifest})==len(manifest)
    urls = {r['osdf']:r for r in plan}
    assert len(manifest)==len(plan)
    expected = set()
    for r in manifest:
        assert all(r[k]==v for k,v in urls[r['osdf']].items())
        assert int(r['frame_gps'])==int(r['file_gps'])+64*int(r['rank'])
        if r['sha256']:
            assert len(r['sha256'])==64 and int(r['bytes'])>0
            expected.update((int(r['frame_gps'])+d,r['site']) for d in (0,32))
    rows = read(folder,'monitor.csv')
    data = {(int(r['gps']),r['site']):r for r in rows}
    assert len(rows)==len(data) and data.keys()==expected
    visits = {}
    for gps,s in sorted(data):
        r = data[gps,s]
        if s=='H1' and (gps,'L1') in data:
            assert r['file_gps']==data[gps,'L1']['file_gps']
            visits.setdefault(r['month'],{}).setdefault(r['file_gps'],[]).append(gps)
    print(len(expected),'records at one site,',sum(len(ts) for v in visits.values() for ts in v.values()),'matched pairs')
    print('GWF bytes',sum(int(r['bytes'] or 0) for r in manifest))
    for s in ('H1','L1'):
        p = [float(r['mains_peak_hz']) for r in rows if r['site']==s]
        print(s, 'maxima in 59-61 Hz band', min(p), max(p))
    return data,visits

def tabulate(folder):
    data,visits = audit(folder)
    with (folder/'summary.csv').open('w',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(['month','channel','paired_blocks','paired_files','files_with_rho','median_H1','median_L1','mean_file_rho'])
        for month,window in sorted(visits.items()):
            variables = ['mains59_61']
            variables += ['mag8_50','mag128_512'] if month<'2021' else ['mains1024_1408']
            for var in variables:
                rho, pairs = [],[]
                for times in window.values():
                    v=np.array([[float(data[g,s][var]) for s in ('H1','L1')] for g in times])
                    assert np.isfinite(v).all() and (v>=0).all()
                    pairs.extend(v)
                    if len(times)>=3 and np.all(np.ptp(v,axis=0)>0):
                        a,b=map(ranks,v.T)
                        rho.append(np.corrcoef(a,b)[0,1])
                med=np.median(pairs,axis=0)
                out.writerow([month,var,len(pairs),len(window),len(rho),
                              *[f'{x:.8g}' for x in med],f'{np.mean(rho):.8f}' if rho else ''])

if __name__=='__main__':
    tabulate(Path(sys.argv[1] if len(sys.argv)>1 else '.'))
