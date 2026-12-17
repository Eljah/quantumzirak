"""Compare the 20 ns series with subsampling and pair averages in the same trials."""
from pathlib import Path
import sys, hashlib,csv
sys.dont_write_bytecode=True
import h5py
import numpy as np
from download import sources

def collect(folder):
    name,_,size,digest=next(r for r in sources if r[0]=='0.0171')
    path=folder/(name+'.h5')
    with path.open('rb') as b:
        assert path.stat().st_size==size and hashlib.file_digest(b,'sha256').hexdigest()==digest
    out={}
    count=0
    with h5py.File(path) as src:
        for t in range(3200,5001,200):
            for a in 'XYZ':
                g=src[f'prep_g/meas_{a}/t_{t//100}']
                n=len(g['final_ro_results']);l=n//3;r=2*n//3
                count+=r-l
                ix=np.searchsorted(g['time_axis_binned'][:]*1e9,[t-2880-.01,t-320-.01])
                x=np.stack([g[q+'_binned'][l:r,ix[0]:ix[1]] for q in 'IQ'])
                assert x.shape==(2,r-l,128)
                x-=x.mean(axis=1,keepdims=True)
                for label,z in [('native',x),('even',x[:,:,::2]),('odd',x[:,:,1::2]),('pair',x.reshape(2,r-l,64,2).mean(3))]:
                    u,v=np.fft.rfft(z,axis=-1)
                    c=(u*v.conj()).sum(axis=0)
                    data=np.stack([(abs(u)**2).sum(0),(abs(v)**2).sum(0),c.real,c.imag])
                    out[label]=out.get(label,0)+data*(r-l)/(x*x).sum()
    with open('data/native.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('method,k,n,i,q,re,im'.split(','))
        for label,s in out.items():
            for k,row in enumerate(s.T/count):
                w.writerow([label,k,count,*[f'{v:.11f}' for v in row]])
if __name__=='__main__':
    if not __debug__ or len(sys.argv)!=2:raise SystemExit('python checks/native_import.py path-to-h5')
    collect(Path(sys.argv[1]))
