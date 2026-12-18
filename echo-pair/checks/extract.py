"""Rebuild release 29 block correlations from 4 kHz GWOSC HDF5, Python 3.11+.
From echo-pair: python checks/extract.py RAW OUT [--jobs 2] [--wait 0]
For old data only use --history ../echo-delay/data and RAW containing April's H1, L1.
"""
import argparse, csv, time, hashlib
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import h5py

FS=1024
LAG=-1.701156376*FS/1000
SAMPLES=30*FS
FREQ=np.arange(1024*32,1408*32)/32
FIVE=[1083.1,1083.7,1153.1,1220.435,1390.807]
WINDOW=np.ones(32*4096)
WINDOW[:4096]=np.sin(np.pi*np.arange(4096)/8192)**2
WINDOW[-4096:]=WINDOW[:4096][::-1]
DISPLACEMENTS=FS*np.arange(30)[:,None]+np.array([LAG,0.,-LAG])[None,:]
# Interpolate with a fixed fraction for each signed offset at every integer shift.
BASE=np.floor(DISPLACEMENTS).astype(int)
FRAC=DISPLACEMENTS[0]-BASE[0]

def rows(path):
    with open(path) as f:
        return list(csv.DictReader(f))

def good(handle,group,prefix,required):
    group=handle['quality/'+group]
    names=group[prefix+'Shortnames'][:].astype(str).tolist()
    mask=sum(1<<names.index(k) for k in required.split())
    return ((group[prefix+'mask'][:]&mask)==mask).reshape(128,32).all(axis=1)

def load(root,row,wait):
    file=root/Path(row['url']).name
    deadline=time.monotonic()+wait
    while not file.exists() and time.monotonic()<deadline:
        time.sleep(2)
    with file.open('rb') as f:
        if hashlib.file_digest(f,'md5').hexdigest()!=row['md5']:
            raise ValueError(file)
    with h5py.File(file) as f:
        assert f['meta/Detector'][()].decode()==row['site']
        channel=f['strain/Strain']
        assert channel.attrs['Xstart']==int(row['gps']) and channel.attrs['Xspacing']==1/4096
        x=channel[:].reshape(128,32*4096)
        ok=good(f,'simple','DQ','DATA CBC_CAT1 CBC_CAT2 BURST_CAT1 BURST_CAT2')
        ok &= good(f,'injections','Inj','NO_CBC_HW_INJ NO_BURST_HW_INJ NO_DETCHAR_HW_INJ NO_STOCH_HW_INJ')
    ok &= np.isfinite(x).all(axis=1)
    ok[[0,-1]]=False
    return x,ok

def filters():
    narrow=np.logical_and.reduce([abs(FREQ-f)>2 for f in FIVE])
    wide=narrow & np.logical_and.reduce([abs(FREQ-float(r['hz']))>2 for r in rows('data/centres.csv')])
    return wide,narrow,wide & (FREQ<1216),wide & (FREQ>=1216),wide & (abs(FREQ-1387.40)>2)

def lags(signal,mask):
    two=np.fft.ifft(signal*mask,n=32*FS,axis=1)[:,FS:-FS]
    power=abs(two)**2
    y=np.log1p(power/np.median(power,axis=1,keepdims=True))
    med=np.median(y,axis=1,keepdims=True)
    radius=4*1.4826*np.median(abs(y-med),axis=1,keepdims=True)
    y=np.clip(y,med-radius,med+radius).reshape(2,30,FS)
    y=y-y.mean(2,keepdims=True)-y.mean(1,keepdims=True)+y.mean((1,2),keepdims=True)
    y=y.reshape(2,SAMPLES)
    h,l=np.fft.rfft(y/np.sqrt(np.sum(y*y,axis=1,keepdims=True)))
    correlation=np.fft.irfft(h.conj()*l)
    values=correlation[BASE]*(1-FRAC)+correlation[BASE+1]*FRAC
    assert np.isfinite(values).all() and np.max(abs(values.sum(0)))<1e-10
    return values

def pair(task):
    a,b,root,wait,old=task
    start=int(a['gps'])
    assert start%4096==0 and (a['site'],b['site'])==('H1','L1') and a['gps']==b['gps']
    h,x=load(root,a,wait)
    l,y=load(root,b,wait)
    valid=x&y
    masks=filters()
    blocks=[]
    for i in np.flatnonzero(valid):
        gps=int(start+32*i)
        if old is not None and gps not in old: continue
        spec=np.fft.rfft(np.stack((h[i],l[i]))*WINDOW,axis=1)[:,1024*32:1408*32]
        profile=lags(spec,masks[0])
        control=[lags(spec,f)[0,0] for f in masks[1:4]]
        # Descriptive O4a control for the drifting CW hardware injection.
        cw=lags(spec,masks[4])[0,0] if a['run']=='O4a' else profile[0,0]
        blocks.append((gps,profile,[*profile[0],*control,cw]))
    print(a['run'],start,len(blocks),flush=True)
    return [a['run'],a['month'],start,int(x.sum()),int(y.sum()),int(valid.sum()),len(blocks)],blocks

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('root',type=Path)
    ap.add_argument('dest',type=Path)
    ap.add_argument('--history',type=Path)
    ap.add_argument('--jobs',type=int,default=2)
    ap.add_argument('--wait',type=int,default=0)
    opt=ap.parse_args()
    source=rows('data/files.csv')
    old=None
    if opt.history:
        source=[dict(r,run='O3a',month='2019-04') for name in ['recheck','repeat']
                for r in rows(opt.history/(name+'.csv')) if r['site'] in ('H1','L1')]
        old={int(t) for tag in ['fresh','repeat'] for e in rows(opt.history/(tag+'_epochs.csv'))
             for t in e['included'].split('|')}
        assert len(old)==909 and len(source)==16
    else:
        assert len(source)==60 and all(r['month']!='2019-04' for r in source)
    dest=opt.dest
    dest.mkdir(exist_ok=True,parents=True)
    print('Kept bins',*[int(a.sum()) for a in filters()],flush=True)
    tasks=[(a,b,opt.root,opt.wait,old) for a,b in zip(source[::2],source[1::2])]
    with ProcessPoolExecutor(opt.jobs) as pool:
        records=list(pool.map(pair,tasks))
    epochs={}
    allgps=set()
    prefix='april_' if old else ''
    with open(dest/(prefix+'blocks.csv'),'w') as f,open(dest/(prefix+'quality.csv'),'w') as q:
        print('run,month,file_gps,gps,lag,zero,reverse,narrow,low,high,cw',file=f)
        print('run,month,file_gps,h_ok,l_ok,both_ok,used',file=q)
        for keys,blocks in records:
            print(*keys,file=q,sep=',')
            for gps,v,values in blocks:
                assert gps not in allgps
                allgps.add(gps)
                print(*keys[:3],gps,*(f'{x:.15g}' for x in values),file=f,sep=',')
                start=gps//256*256
                record=epochs.setdefault(start,[0,np.zeros((30,3))])
                record[0]+=1
                record[1]+=v
    if old: assert allgps==old
    with open(dest/(prefix+'epochs.csv'),'w') as f,open(dest/(prefix+'slides.bin'),'wb') as output:
        print('gps,blocks',file=f)
        for start,(n,v) in sorted(epochs.items()):
            print(start,n,file=f,sep=',')
            output.write(v.astype('>f8').tobytes())
if __name__=='__main__':
    main()
