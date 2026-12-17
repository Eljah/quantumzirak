"""Recreate centered cross products from original voltages. Run from echo-update."""
import sys
sys.dont_write_bytecode=True
import csv,math,hashlib,struct
from pathlib import Path
import h5py
import numpy as np
from qnl_download import sources

raw=Path(sys.argv[1])
sources=sorted(sources,key=lambda s:['slow','middle','fast'].index(s[0]))
steps=[(160,''),(480,''),(160,'_filtered')]
def put(buf,n,gram):
    # Upper triangle, including endpoints. 64 voltage columns + real, shifted and synthetic labels.
    u=np.rint(gram[np.triu_indices(67)]*1e5)
    assert np.max(np.abs(u))<2**31 and np.all(np.isfinite(u))
    buf.write(struct.pack('>i',n))
    buf.write(u.astype('>i4').tobytes())
rng=np.random.Generator(np.random.PCG64(240172))
out=Path('data')
with (out/'qnl_gram.bin').open('wb') as buf, (out/'qnl_groups.csv').open('w',newline='') as f:
    tab=csv.writer(f,lineterminator='\n')
    tab.writerow('file,axis,t_ns,src_dt_ns,n_train,n_test,ones_train,ones_test'.split(','))
    buf.write(b'QNL1')
    for name,_,size,digest in sources:
        path=raw/(name+'.h5')
        assert path.stat().st_size==size
        h=hashlib.sha256()
        with path.open('rb') as stream:
            for part in iter(lambda:stream.read(1<<20),b''):h.update(part)
        assert h.hexdigest()==digest
        with h5py.File(path) as src:
            for axis in 'XYZ':
                total=0
                sums=np.zeros((len(steps),2,67,67))
                root=src['prep_g/meas_'+axis]
                for t in range(2000,(8000 if name=='slow' else 5000)+1,200):
                    g=root['t_'+str(t//(200 if name=='slow' else 100))]
                    dt=round(1e9*float(g['dt_binned'][()]))
                    assert dt==(20 if name=='fast' else 40)
                    y=g['final_ro_results'][:].reshape(-1)
                    assert np.isin(y,[0,1]).all()
                    n=len(y);k=n//2
                    assert k>=500
                    total+=n
                    s=np.r_[np.roll(y[:k],k//2),np.roll(y[k:],(n-k)//2)]
                    tab.writerow([name,axis,t,dt,k,n-k,int(y[:k].sum()),int(y[k:].sum())])
                    for j,(guard,suffix) in enumerate(steps):
                        # Filtered archives can change both spacing and timestamp origin.
                        interval=round(g['dt'+(suffix or '_binned')][()]*1e9)
                        assert interval in (20,40)
                        axis_ns=g['time_axis'+(suffix or '_binned')][:]*1e9
                        start,end=np.searchsorted(axis_ns,[t-guard-1280-.01,t-guard-.01])
                        assert np.max(abs(axis_ns[start:end]-np.arange(t-guard-1280,t-guard,interval)))<.01
                        x=np.hstack([g[q+'_binned'+suffix][:,start:end].reshape(n,32,-1).mean(2) for q in 'IQ'])/100.
                        # Artificial positive control, fixed step in the response every 320 ns.
                        if j==0:
                            z=x[:,:32].reshape(n,4,8).sum(2)@np.array([1.,-1.,1.,-1.])
                            synth=rng.random(n)<.5+.35*np.tanh(.09*z)
                        a=np.column_stack((x,y,s,synth))
                        a-=a[:k].mean(axis=0)
                        for h1,sub in enumerate([a[:k],a[k:]]):
                            m=sub.T@sub
                            if j==0:put(buf,len(sub),m)
                            else:sums[j,h1]+=m
                # Aggregate sensitivity tests, per file and axis only. Scale down large sums.
                for j in (1,2):
                    for h1 in (0,1):put(buf,total,sums[j,h1]/64.)
                print(name,axis,total,flush=True)
