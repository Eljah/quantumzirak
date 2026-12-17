"""Build compact unfiltered statistics from QNL HDF5. Run in the module root."""
import csv, hashlib, struct, sys
from pathlib import Path
sys.dont_write_bytecode=True
import h5py
import numpy as np
from download import sources

if not __debug__ or len(sys.argv)!=2:raise SystemExit('python checks/extract.py path-to-files')
folder=Path(sys.argv[1])
out=Path('data')
out.mkdir(exist_ok=True)
def emit(stream,count,m,divisor):
    vals=np.rint(m[np.triu_indices(66)]*(1e5/divisor))
    assert np.all(np.abs(vals)<2**31)
    stream.write(struct.pack('>i',count))
    stream.write(vals.astype('>i4').tobytes())

def group(g,t,dt):
    y=g['final_ro_results'][:].reshape(-1)
    assert np.isin(y,[0,1]).all()
    assert dt==round(float(g['dt_binned'][()])*1e9)
    n=len(y)
    k=n//2
    assert k>500
    axis=g['time_axis_binned'][:]*1e9
    i,j=np.searchsorted(axis,[t-1440-.01,t-160-.01])
    offset=int(round(axis[i]))-(t-1440)
    assert offset==(20 if t%200 and dt==40 else 0)
    assert np.max(np.abs(axis[i:j]-np.arange(t-1440+offset,t-160,dt)))<.01
    v=[g[z+'_binned'][:,i:j].reshape(n,32,40//dt).mean(2)/100. for z in 'IQ']
    shifted=np.r_[np.roll(y[:k],k//2),np.roll(y[k:],(n-k)//2)]
    x=np.column_stack((*v,y,shifted))
    x-=x[:k].mean(axis=0)
    return n,k,offset,x[:k].T@x[:k],x[k:].T@x[k:]

with (out/'means.csv').open('w',newline='') as a,(out/'groups.csv').open('w',newline='') as b:
    means=csv.writer(a,lineterminator='\n')
    rows=csv.writer(b,lineterminator='\n')
    means.writerow('file,axis,t_ns,n_train,ones_train'.split(','))
    rows.writerow('file,axis,t_ns,sample,offset_ns,n_train,n_test'.split(','))
    for mode,_,size,digest in sorted(sources):
        source=folder/(mode+'.h5')
        with source.open('rb') as f:
            assert source.stat().st_size==size and hashlib.file_digest(f,'sha256').hexdigest()==digest
        step,end=(100,5000) if mode in ('0.0103','0.0171') else (200,8000)
        dt=20 if mode=='0.0171' else 40
        with h5py.File(source) as h,(out/(mode+'.bin')).open('wb') as stream:
            stream.write(b'R25A')
            for axis in 'XYZ':
                base=h['prep_g/meas_'+axis]
                sum_train=np.zeros((66,66))
                trains=0
                for t in range(0,end+1,step):
                    g=base['t_'+str(t//step)]
                    if axis!='X':
                        k=len(g['final_ro_results'])//2
                        y=g['final_ro_results'][:k]
                        assert np.isin(y,[0,1]).all()
                        means.writerow([mode,axis,t,k,int(y.sum())])
                    if t<2000:continue
                    n,k,offset,tr,te=group(g,t,dt)
                    if t%200==0:
                        sum_train+=tr
                        trains+=k
                    rows.writerow([mode,axis,t,'odd' if t%200 else 'main',offset,k,n-k])
                    emit(stream,n-k,te,1)
                emit(stream,trains,sum_train,64)
        print(mode,'OK',flush=True)
