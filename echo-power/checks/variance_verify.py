"""Run in the module from compact moments; optional HDF5 folder for k22 cross-checks."""
import csv
from math import comb
from pathlib import Path
import sys
import numpy as np


def load(path):
    with open(path) as f:
        return list(csv.DictReader(f))


rows = load('data/variance.csv')
modes = sorted(set(x['file'] for x in rows))
variants = ['raw','connected','far','middle','injected']
assert len(rows)==960 and len(modes)==6
bins = np.arange(8,30)
values = {}
for mode in modes:
    train = [r for r in rows if r['file']==mode and r['sample']=='train' and r['variant']=='connected']
    scale = np.average([float(x['mean_energy']) for x in train],weights=[int(x['n']) for x in train])**2
    for variant in variants:
        source = 'connected' if variant=='far' else variant
        for part in ('train','test'):
            subset = [r for r in rows if (r['variant'],r['file'],r['sample'])==(source,mode,part)]
            lags = np.array([[float(r[f'lag_{j}']) for j in range(64)] for r in subset])
            if variant=='far':
                lags[:,:5] = 0
            # Two-sided lag array, then complex FFT. Frequencies align with 64 times.
            spectra = np.fft.rfft(lags+np.roll(lags[:,::-1],1,axis=1),axis=1).real
            spectra = (spectra-lags[:,0:1])/scale
            diff = -.5*np.diff(spectra,n=2,axis=1)[:,bins-1]
            n = np.array([int(x['n']) for x in subset])
            B = len(n)
            w = n/n.sum()
            c = w@diff
            se = np.sqrt(B/(B-1))*np.linalg.norm((diff-c)*w[:,None],axis=0)
            pos = (diff>0).sum(axis=0)
            for k,p,g,s,b in zip(bins,w@spectra[:,bins],c,se,pos):
                tail = sum(comb(B,j) for j in range(b,B+1))/2**B
                values[variant,mode,part,k]=(p,g,s,n.sum(),B,b,tail)

best={}
for v in ('connected','injected'):
    gains = np.array([[values[v,m,'train',k][1] for k in bins] for m in modes])
    best[v] = bins[gains.min(axis=0).argmax()]

for tag,count in [('scan',660),('test',30)]:
    tab = load('results/variance_'+tag+'.csv')
    seen = set()
    for r in tab:
        v,m,k = r['variant'],r['file'],int(r['k'])
        seen.add((v,m,k))
        p,g,s,n,B,b,tail = values[v,m,'test',k]
        result = dict(f_mhz=k*25/64, train_contrast=values[v,m,'train',k][1],
                      test_contrast=g, test_se=s)
        if tag=='test':
            assert k==best.get(v,best['connected'])
            result.update(test_power=p, n=n, blocks=B, positive=b, p_sign=tail)
        for key,z in result.items():
            assert abs(z-float(r[key]))<8e-12,(v,m,k,key,z,r[key])
    assert len(tab)==len(seen)==count
print('Variance: 660 contrasts and 30 test rows verified via lag FFT')

def k4(x):
    """Scalar fourth k-statistic for already centered columns."""
    n = len(x)
    u = x*x
    return n*n*((n+1)*(u*u).mean(axis=0)-3*(n-1)*u.mean(axis=0)**2)/((n-1)*(n-2)*(n-3))


def verify_raw(folder):
    """Recover four lag diagonals via polarization, independent of the k22 importer."""
    import h5py
    checked=0
    for m in modes:
        with h5py.File(folder/(m+'.h5')) as h:
            step=100 if m in ('0.0103','0.0171') else 200
            test=np.zeros((2,4))
            points=(0,4,16,63)
            counts=np.zeros(2,dtype=int)
            for axis in 'XYZ':
                g=h['prep_g/meas_'+axis+'/t_'+str(3200//step)]
                ts=np.rint(1e9*g['time_axis_binned'][:]).astype(int)
                take=(ts>=320)&(ts<2880)
                iq=np.stack([g[q+'_binned'][:].astype(float)[:,take] for q in 'IQ'])
                iq=iq.reshape(2,iq.shape[1],64,-1).mean(axis=3)/100
                for j,part in enumerate(np.split(iq,[iq.shape[1]//2],axis=1)):
                    x=part-part.mean(axis=1,keepdims=True)
                    n=x.shape[1]
                    counts[j]+=n
                    for ix,d in enumerate(points):
                        for left in x:
                            for right in x:
                                u=left[:,:64-d]
                                v=right[:,d:]
                                z=(k4(u+v)+k4(u-v)-2*k4(u)-2*k4(v))/12
                                test[j,ix]+=n*z.sum()/64
            for j,s in enumerate(('train','test')):
                r=next(r for r in rows if (r['file'],r['sample'],r['variant'],r['t_ns'])==(m,s,'connected','3200'))
                assert counts[j]==int(r['n'])
                np.testing.assert_allclose(test[j]/counts[j],[float(r['lag_'+str(d)]) for d in points],
                                           rtol=1e-8,atol=2e-13)
                checked+=len(points)
    print('Variance: HDF5 and scalar k4 polarization agree for',checked,'lag sums')

if len(sys.argv)==2:
    verify_raw(Path(sys.argv[1]))
