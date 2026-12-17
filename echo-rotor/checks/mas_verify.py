"""Reproduce all contrasts with arrays. Optional cache path rechecks local means from the seven Dataverse downloads."""
import csv,sys,gzip,hashlib
from pathlib import Path
from collections import defaultdict
import numpy as np

def read(name):
    with open(name+'.csv') as f:return list(csv.DictReader(f))
def close(x,y):np.testing.assert_allclose(x,y,rtol=0,atol=2e-8)
def verify_source(root,r,p):
    raw=(root/r['file_id']).read_bytes()
    assert hashlib.sha256(raw).hexdigest()==r['sha256']
    # Reverse order to increasing ppm. Read rows independently of the importer.
    ppm,y=np.loadtxt(raw.splitlines()[1:],delimiter=';',comments=None,converters=lambda v:float(v.strip('"')))[::-1].T
    assert len(y)==int(p['n_points'])==524288
    center=ppm[np.argmax(y)]
    close(center,float(p['center_ppm']))
    x=(ppm-center)*500.87
    for n,col in [(-2,'minus2_ppm'),(2,'plus2_ppm')]:
        ix=np.nonzero(abs(x-n*int(p['kHz'])*1000)<10)[0]
        close(ppm[ix[np.argmax(y[ix])]],float(p[col]))
    return x,y

peaks={int(r['kHz']):r for r in read('data/mas_peaks')}
freq={}
for r in read('results/mas_pair'):
    v=int(r['kHz'])
    p=peaks[v]
    x=(np.array([float(p[c]) for c in ('minus2_ppm','plus2_ppm')])-float(p['center_ppm']))*500.87
    freq[v]=(x[1]-x[0])/4
    close([float(r[t]) for t in ('minus2_delta_Hz','plus2_delta_Hz','pair_Hz','pair_minus_nominal_Hz')],[x[0]+2000*v,x[1]-2000*v,freq[v],freq[v]-1000*v])
sources={int(r['speed_kHz']):r for r in read('data/mas_sources')}
profile=defaultdict(dict)
last=None
with gzip.open('data/mas_windows.csv.gz','rt') as f:
    for r in csv.DictReader(f):
        v,h,n,t=[int(r[k]) for k in ['kHz','h_Hz','n','offset_Hz']]
        mode=r['scale']
        a=np.array([float(r[k]) for k in ('left','mid','right')])
        if len(sys.argv)>1:
            if last!=v:
                x,y=verify_source(Path(sys.argv[1]),sources[v],peaks[v])
                last=v
            c=n*(freq[v] if mode=='pair' else 1000*v)+t
            k=np.searchsorted(x,c)
            d=x[k-150:k+151]-c
            vals=y[k-150:k+151]
            raw=[vals[(d>z-h)&(d<=z+h)].mean() for z in (-3*h,0,3*h)]
            close(raw,a)
        profile[v,mode,h,n][t]=a@[ -.5,1.,-.5 ]
assert len(profile)==294 and sum(map(len,profile.values()))==10374
rows={}
for k,p in profile.items():
    v,m,h,n=k
    if not n:continue
    assert sorted(p)==list(range(-800,801,40))
    rows[k]=np.array([p[j] for j in sorted(p)])*1e6/profile[v,m,h,0][0]
def validate(r,a):
    y=abs(a)
    close(a[20],float(r['contrast_per_million'] if 'kHz' in r else r['mean_per_million']))
    close(np.delete(y,20).max(),float(r['max_control_abs']))
    assert int(r['rank_abs'])==np.sum(y>=y[20])

scan=read('results/mas_scan')
assert len(scan)==252
for r in scan:
    v,m,h,n=int(r['kHz']),r['scale'],int(r['h_Hz']),int(r['order'])
    close(float(r['position_Hz']),n*(freq[v] if m=='pair' else 1000*v))
    validate(r,rows[v,m,h,n])
summary=read('results/mas_summary')
assert len(summary)==144
for r in summary:
    a=np.array([row for (v,m,h,n),row in rows.items() if m==r['scale'] and h==int(r['h_Hz']) and abs(n)==int(r['order']) and v!=int(r['omit_kHz'])])
    assert int(r['count'])==len(a) and int(r['positive'])==np.sum(a[:,20]>0)
    validate(r,a.mean(axis=0))
print('Harvard MAS: 10374 local filters, 252 contrasts and 144 pooled comparisons verified.' + (' All 3670016 input pairs read.' if len(sys.argv)>1 else ''))
