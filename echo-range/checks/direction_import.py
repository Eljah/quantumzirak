"""Compute the integer numerator of D for each pair in each of eight d5 series."""
import os, sys, hashlib, csv, subprocess
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['MKL_NUM_THREADS']='1'
import numpy as np
import pyarrow.parquet as pq
import stim

root=Path(sys.argv[1])
root.mkdir(exist_ok=True,parents=True)
source=Path('data/direction_files.csv')
known={v['file']:v['sha256'] for v in csv.DictReader(source.open())} if source.exists() else {}
manifest=[]
rows=[]

def fetch(name):
    p=root/Path(name).name
    if not p.exists():
        url='https://huggingface.co/datasets/ShayManor/willow-surface-code-detection-events/resolve/'
        for rev in ['79ea4cbbc278047c9ce5d4d74d79a0f38aa28c7c','main']:
            temp=p.with_suffix('.part')
            if not subprocess.run(['curl','-fsSL','--retry','2',url+rev+'/'+name,'-o',str(temp)]).returncode:
                temp.rename(p)
                break
    h=hashlib.sha256(p.read_bytes()).hexdigest()
    if known: assert h==known[name]
    manifest.append([name,h,p.stat().st_size])
    return p

for patch in ['q4_7','q6_5','q6_9','q8_7']:
    for basis in 'XZ':
        key=f'd5_at_{patch}__{basis}__r250'
        c=stim.Circuit.from_file(fetch('circuits/'+key+'.stim'))
        assert c.num_detectors==6000
        coords=c.get_detector_coordinates()
        u=np.array([coords[i] for i in range(12,5988)]).reshape(249,24,6)
        xy=u[0,:,:2].astype(int)
        assert (u[:,:,:2]==xy).all() and (u[:,:,3:5]==xy).all()
        assert (u[:,:,2]==np.arange(1,250)[:,None]).all() and (u[:,:,5]==u[:,:,2]-1).all()
        s=0
        g=np.zeros((24,24),dtype=np.int64)
        for b in pq.ParquetFile(fetch('data/'+key+'.parquet')).iter_batches(batch_size=500):
            n=b.num_rows
            assert n%2==0 and np.array_equal(b['shot'].to_numpy(),np.arange(s,s+n))
            for name,v in [('distance',5),('basis',basis),('rounds',250),('orientation',patch)]:
                assert b[name].unique().to_pylist()==[v]
            p=b['detectors']
            assert not p.null_count and not p.values.null_count and (np.diff(p.offsets.to_numpy())==6000).all()
            x=p.flatten().to_numpy(zero_copy_only=False).reshape(n,6000)[:,12:-12].reshape(n,249,24).astype(np.int8)
            diff=np.diff(x[::2]-x[1::2],axis=1).reshape(-1,24).astype(np.float64)
            m=diff.T@diff
            assert np.array_equal(m,m.round())
            g+=m.astype(np.int64)
            s+=n
        assert s==50000
        for i in range(24):
            for j in range(i+1,24):
                rows.append([patch,basis,i,j,*xy[i],*xy[j],g[i,j],2*s*248])
        print(key,s,flush=True)
for path,header,values in [(source,'file,sha256,bytes',manifest),('data/direction_pairs.csv',
        'patch,basis,i,j,xi,yi,xj,yj,numerator,denom',rows)]:
    with open(path,'w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(header.split(','))
        w.writerows(values)
