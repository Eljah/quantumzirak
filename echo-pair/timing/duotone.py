"""Separate instrumental cross-check, using both strain channels before band selection."""
from pathlib import Path
import argparse
import csv
import sys
import numpy as np

# Hann window periodic over 32 s. The coefficients of interest are exact FFT bins.
WIDTH=32
N=4096*WIDTH
TAPER=np.sin(np.pi*np.arange(N)/N)**2
LINES=np.array([960,961])
BINS=(WIDTH*LINES[:,None]+np.arange(-12,13,4)).reshape(-1)
CENTER=np.isin(BINS,LINES*WIDTH)
assert CENTER.sum()==2 and len(set(BINS))==14

def site(args,row):
    x,valid=extract.load(args.raw,row,args.wait)
    bins=np.zeros((128,len(BINS)),dtype=np.complex128)
    for i in np.flatnonzero(valid):
        bins[i]=np.fft.rfft(TAPER*x[i])[BINS]
    return bins,valid

def measure(args,h,l):
    assert h['site']=='H1' and l['site']=='L1' and h['gps']==l['gps']
    a,ha=site(args,h)
    b,lb=site(args,l)
    ok=ha & lb
    assert ok.sum()>1
    return a[ok],b[ok]

def coherence(h,l):
    cp=np.sum(np.conj(h)*l,axis=0)
    power=np.sum(abs(h)**2,axis=0)*np.sum(abs(l)**2,axis=0)
    result=abs(cp)**2/power
    assert np.isfinite(result).all() and np.all((result>=0)&(result<=1+1e-12))
    return result

def process(args):
    manifest=extract.rows(args.module/'data'/'files.csv')
    assert len(manifest)==60
    groups={}
    for h,l in zip(manifest[::2],manifest[1::2]):
        a,b=measure(args,h,l)
        print(h['start_utc'],len(a),flush=True)
        for key in [('run',h['run']),('month',h['month']),('date',h['start_utc'][:10])]:
            groups.setdefault(key,[]).append((a,b))
    with args.output.open('w') as dest:
        w=csv.writer(dest,lineterminator='\n')
        w.writerow(['group','label','blocks','msc960','msc961','median_adjacent','max_adjacent']+
                   [f'msc{bin_index/WIDTH:g}' for bin_index in BINS[~CENTER]])
        for (kind,label),parts in groups.items():
            h,l=(np.concatenate([p[i] for p in parts]) for i in (0,1))
            c=coherence(h,l)
            adj=c[~CENTER]
            vals=[*c[CENTER],np.median(adj),np.max(adj),*adj]
            w.writerow([kind,label,len(h),*(f'{s:.12g}' for s in vals)])
            if kind=='run':
                print(kind,label,len(h),vals[:4])

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('raw',type=Path)
    ap.add_argument('output',type=Path)
    ap.add_argument('--module',type=Path,default=Path(__file__).resolve().parents[1])
    ap.add_argument('--wait',type=int,default=0)
    args=ap.parse_args()
    sys.path.insert(0,str(args.module/'checks'))
    sys.dont_write_bytecode=True
    import extract
    process(args)
