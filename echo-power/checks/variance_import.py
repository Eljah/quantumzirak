"""Compact lag summaries for the variance-modulation diagnostic. Python 3.11+."""
import csv, hashlib, sys
from pathlib import Path
sys.dont_write_bytecode = True
import h5py
import numpy as np
from download import sources


def moments(x):
    """x is a centered (shot, quadrature, time) array."""
    n = len(x)
    u = (x*x).sum(axis=1)
    e = u.mean(axis=0)
    fourth = u.T @ u / n
    pairs = np.outer(e,e)
    c = x.reshape(n,128)
    c = (c.T @ c / n).reshape(2,64,2,64)
    gauss = pairs + 2*(c*c).sum(axis=(0,2))
    # Sum of unbiased multivariate k-statistics k22 over the four channel pairs.
    k = n*n*((n+1)*fourth - (n-1)*gauss)/((n-1)*(n-2)*(n-3))
    return e.mean(), fourth-pairs, k


def lags(m):
    """Upper diagonals, averaged over the full window including missing pairs as 0."""
    return np.array([m.trace(offset=j) if j<len(m) else 0. for j in range(64)])/len(m)


def extract(folder):
    rng = np.random.Generator(np.random.PCG64(26041))
    pi = 2*np.pi
    with open('data/variance.csv','w',newline='') as f:
        out = csv.writer(f,lineterminator='\n')
        out.writerow(['file','sample','t_ns','n','mean_energy','variant']+['lag_'+str(i) for i in range(64)])
        for mode,_,size,digest in sorted(sources):
            source = folder/(mode+'.h5')
            with source.open('rb') as b:
                assert source.stat().st_size==size and hashlib.file_digest(b,'sha256').hexdigest()==digest
            step,stop = (100,5000) if mode in ('0.0103','0.0171') else (200,8000)
            dt = 20 if mode=='0.0171' else 40
            with h5py.File(source) as h:
                for t in range(3200,stop+1,200):
                    counts = [0,0]
                    energy = np.zeros(2)
                    accum = np.zeros((2,4,64))
                    for axis in 'XYZ':
                        g = h[f'prep_g/meas_{axis}/t_{t//step}']
                        assert abs(g['dt_binned'][()]*1e9-dt)<.01
                        ts = g['time_axis_binned'][:]*1e9
                        i,j = np.searchsorted(ts,[t-2880-.01,t-320-.01])
                        assert np.max(abs(ts[i:j]-np.arange(t-2880,t-320,dt)))<.01
                        v = np.stack([g[q+'_binned'][:,i:j].astype(np.float64) for q in 'IQ'],axis=1)
                        v = v.reshape(len(v),2,64,40//dt).mean(axis=-1)/100.
                        a = len(v)//2
                        for part,x in enumerate((v[:a],v[a:])):
                            n = len(x)
                            assert n>500
                            counts[part]+=n
                            x = x-x.mean(axis=0)
                            e,raw,clean = moments(x)
                            energy[part]+=n*e
                            phases = pi*rng.random((n,1))
                            factor = np.sqrt(1+.05*np.cos(pi*.25*np.arange(64)+phases))
                            z = x*factor[:,None,:]
                            _,_,art = moments(z-z.mean(axis=0))
                            for vindex,m in enumerate([raw,clean,clean[8:56,8:56],art]):
                                accum[part,vindex]+=n*lags(m)
                    for part,label in enumerate(('train','test')):
                        n=counts[part]
                        for j,variant in enumerate(('raw','connected','middle','injected')):
                            out.writerow([mode,label,t,n,format(energy[part]/n,'.10g'),variant]+
                                         [format(r,'.9g') for r in accum[part,j]/n])
            print('Variance moments',mode,flush=True)

if __name__=='__main__':
    if len(sys.argv)!=2 or not __debug__:raise SystemExit('python checks/variance_import.py path-to-files')
    extract(Path(sys.argv[1]))
