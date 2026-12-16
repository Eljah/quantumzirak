"""Independent check of phase-locked variation. python check_voltage.py qnl.h5 qnl20.h5
The two files are the Berkeley QNL HDF5 sets with 40 ns and 20 ns bins respectively.
Uses only NumPy and h5py. Never use python -O.
"""
from pathlib import Path
import sys, h5py, numpy as np

if not __debug__ or len(sys.argv)!=3:
    raise SystemExit(__doc__)

def check(path,dt_ns,filtered=False,coarse=False):
    assert not (filtered and coarse)
    step_ns=dt_ns*(2 if coarse else 1)
    i0=800//step_ns-int(filtered)
    i1=4000//step_ns-int(filtered)
    suffix='_binned_filtered' if filtered else '_binned'
    rows=0
    values=[]
    with h5py.File(path,'r') as f:
        for a in 'XYZ':
            axis=f['prep_g/meas_'+a]
            for j in range(len(axis)):
                if j*5*dt_ns<4400: continue
                g=axis['t_'+str(j)]
                assert np.isclose(g['dt_binned'][()]*1e9,dt_ns)
                n,m=g['I'+suffix].shape
                rows+=n
                total=np.zeros(i1-i0)
                for q in 'IQ':
                    v=g[q+suffix][:]
                    if coarse:
                        v=v[:,:2*(m//2)].reshape(n,m//2,2).mean(axis=2)
                    total+=np.diff(v[:,i0:i1+1],axis=1).var(axis=0)
                values.append(total/total.mean()-1)
    series=np.asarray(values);w=series.shape[1]
    amplitudes=np.fft.rfft(series,axis=1)*(2./w)
    if w%2==0: amplitudes[:,-1]*=.5
    harmonics=amplitudes[:,4:41]
    spectrum=np.abs(harmonics.mean(axis=0))
    peak=4+spectrum.argmax()
    print('dt_ns',dt_ns,'filtered',filtered,'coarse',coarse,'rows',rows,'groups',len(values),'N',w,'k',peak,'f_MHz',peak/3.2,'amplitude',spectrum.max())
    print('Spectrum, k=4 to 40',' '.join('%.12g'%v for v in spectrum),flush=True)

for path,dt_ns in zip(sys.argv[1:],[40,20]):
    check(path,dt_ns)
    check(path,dt_ns,filtered=True)
    if dt_ns==20:check(path,dt_ns,coarse=True)
