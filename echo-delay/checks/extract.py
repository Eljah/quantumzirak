"""Regenerate short-delay profiles from the 18 GWOSC HDF5 files (Python 3.11+)."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import csv, sys, hashlib
import h5py
import numpy as np
import lal

SITES=('H1','L1','V1')
PAIRS=((0,1),(0,2),(1,2))
FS=1024
N=30*FS
CENTERS=(1083.1,1083.7,1153.1,1220.435,1390.807)
EXCLUDE={1238303680,1238303712,1238303744}
SHIFTS=(np.arange(30)[:,None]*FS+np.arange(-60,61))%N

def quality(f,group,key,names):
    x=f['quality/'+group]
    bits=list(x[key+'Shortnames'][:].astype(str))
    mask=sum(1<<bits.index(s) for s in names.split())
    return (x[key+'mask'][:]&mask)==mask

def load(folder,row):
    path=folder/Path(row['url']).name
    with path.open('rb') as file:
        algorithm='sha256' if 'sha256' in row else 'md5'
        assert hashlib.file_digest(file,algorithm).hexdigest()==row[algorithm]
    with h5py.File(path) as f:
        series=f['strain/Strain']
        assert f['meta/Detector'][()].decode()==row['site']
        assert series.attrs['Xstart']==int(row['gps']) and series.attrs['Xspacing']==1/4096
        valid=quality(f,'simple','DQ','DATA CBC_CAT1 CBC_CAT2 BURST_CAT1 BURST_CAT2')
        valid &= quality(f,'injections','Inj','NO_CBC_HW_INJ NO_BURST_HW_INJ NO_DETCHAR_HW_INJ NO_STOCH_HW_INJ')
        x=series[:].reshape(128,32*4096)
    ok=valid.reshape(128,32).all(1)&np.isfinite(x).all(1)
    ok[[0,-1]]=False
    if 'blocks_ok' in row: assert ok.sum()==int(row['blocks_ok'])
    return x,ok

def powers(spectrum):
    # Band starts at 1024 Hz. Translating it to baseband at 1024 samples/s
    # leaves the magnitude unchanged and avoids computing unused FFT samples.
    z=np.fft.ifft(spectrum,n=32*FS,axis=1)[:,FS:-FS]
    p=abs(z)**2
    return p/np.median(p,axis=1,keepdims=True)

def standard(p):
    x=np.log1p(p)
    med=np.median(x,axis=1,keepdims=True)
    span=4*1.4826*np.median(abs(x-med),axis=1,keepdims=True)
    x=np.clip(x,med-span,med+span).reshape(3,30,FS)
    x=x-x.mean(2,keepdims=True)-x.mean(1,keepdims=True)+x.mean((1,2),keepdims=True)
    x=x.reshape(3,N)
    return x/np.sqrt(np.sum(x*x,axis=1,keepdims=True))

def profile(p,full=False):
    ft=np.fft.rfft(standard(p))
    # lag t means the second site is later: sum_i A[i] B[i+t].
    v=np.fft.irfft(ft[[0,0,1]].conj()*ft[[1,2,2]],axis=1)
    assert np.isfinite(v).all()
    if full:
        result=v[:,SHIFTS]
        assert abs(result.sum(axis=1)).max()<1e-9
        return result
    return v[:,SHIFTS[0]]

def field(gps,earth=False):
    # Generate common smooth random modulation on the 30 s circle.
    u=np.random.default_rng(280000+gps).standard_normal(N)
    f=np.fft.rfftfreq(N,d=1/FS)
    spec=np.fft.rfft(u)*np.exp(-.5*(2*np.pi*f*.0015)**2)
    spec[[0,-1]]=0
    gmst=lal.GreenwichMeanSiderealTime(lal.LIGOTimeGPS(gps+16))
    angle=np.radians(120.)-(0.0 if earth else gmst)
    vec=[np.cos(angle)*np.sqrt(.75),np.sin(angle)*np.sqrt(.75),.5]
    sites={k.frDetector.prefix:k.location for k in lal.CachedDetectors}
    t=np.array([np.dot(sites[s],vec) for s in SITES])/299792458.
    y=np.fft.irfft(spec*np.exp(-2j*np.pi*f*t[:,None]),axis=1)
    return y/y.std(axis=1,keepdims=True)

def triple(task):
    folder,rows=task
    assert [r['site'] for r in rows]==list(SITES)
    start=int(rows[0]['gps'])
    pieces=[load(folder,r) for r in rows]
    valid=np.logical_and.reduce([ok for x,ok in pieces])
    fresh='common_blocks' not in rows[0]
    if not fresh: assert valid.sum()==int(rows[0]['common_blocks'])
    wide=list(CENTERS)+[float(r['hz']) for r in csv.DictReader(open('data/centres.csv'))]
    freq=np.arange(1024*32,1408*32)/32
    masks=[np.logical_and.reduce([abs(freq-f)>2 for f in fs]) for fs in (CENTERS,wide)]
    taper=np.ones(32*4096)
    taper[:4096]=np.sin(np.pi*np.arange(4096)/8192)**2
    taper[-4096:]=taper[:4096][::-1]
    out={}
    for b in np.flatnonzero(valid):
        gps=int(start+32*b)
        if gps in EXCLUDE: continue
        epoch=gps//256*256
        if epoch not in out:
            out[epoch]=[[],np.zeros((3,30,121)),np.zeros((1 if fresh else 5,3,121))]
        included,real,controls=out[epoch]
        included.append(gps)
        s=np.fft.rfft(np.array([x[b] for x,ok in pieces])*taper,axis=1)[:,1024*32:1408*32]
        p=powers(s*masks[0])
        if fresh:
            real+=profile(powers(s*masks[1]),True)
            controls[0]+=profile(p)
            continue
        real+=profile(p,True)
        controls[0]+=profile(powers(s))
        controls[1]+=profile(powers(s*masks[1]))
        sky=field(gps)
        controls[2]+=profile(p*np.exp(.15*sky))
        controls[3]+=profile(p*np.exp(.05*sky))
        controls[4]+=profile(p*np.exp(.15*field(gps,True)))
    print(start,valid.sum(),sum(len(q[0]) for q in out.values()),[int(m.sum()) for m in masks],flush=True)
    return rows[0]['start_utc'][:10],out

if __name__=='__main__':
    repeat='--repeat' in sys.argv
    fresh=repeat or '--fresh' in sys.argv
    source='recheck.csv' if fresh else 'files.csv'
    prefix='fresh_' if fresh else ''
    if repeat:source,prefix='repeat.csv','repeat_'
    rows=list(csv.DictReader(open('data/'+source)))
    assert len(rows)==(12 if fresh else 18)
    with ProcessPoolExecutor(3) as pool:
        combined=list(pool.map(triple,[(Path(sys.argv[1]),rows[i:i+3]) for i in range(0,len(rows),3)]))
    root='data/'+prefix
    with open(root+'epochs.csv','w') as dest,open(root+'controls.bin','wb') as controls,open(root+'lag.tmp','wb') as lag:
        print('gps,date,blocks,included',file=dest)
        for day,out in combined:
            for epoch,(included,sums,aux) in sorted(out.items()):
                print(epoch,day,len(included),'|'.join(map(str,included)),sep=',',file=dest)
                if repeat:
                    # Only the two neighbouring samples for each frozen terrestrial lag.
                    first=(58,81,82)
                    sums=np.stack([sums[j,:,i:i+2] for j,i in enumerate(first)])
                    aux=np.stack([aux[0,j,i:i+2] for j,i in enumerate(first)])
                lag.write(sums.astype('>f4').tobytes())
                controls.write(aux.astype('>f4').tobytes())
    Path(root+'lag.tmp').replace(root+'lag.bin')
