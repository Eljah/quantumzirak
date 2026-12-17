"""Read training means and voltage-bit covariances from Koolstra et al. HDF5."""
import csv
import sys
import hashlib
from pathlib import Path

import h5py
import numpy as np

hashes = dict(
    slow="12ed593dc613826883c019739b63be020efac6dcfcf5d8b5cc808fe5ac905a51",
    middle="02269249f88bf8f0bb7e27cc697b542f1067bfe2c9e2ef86cf042bd0beff4573",
    fast="b1cf537ff11a7223642d8b4cf9c4ec66164f4a831daeec8f757cd55a1ba5cb92",
)
if not __debug__ or len(sys.argv)!=2:
    raise SystemExit('python checks/rabi_import.py folder_of_h5')
with open('data/rabi_means.csv','w',newline='') as means, open('data/rabi_cov.csv','w',newline='') as cov:
    a=csv.writer(means,lineterminator='\n')
    b=csv.writer(cov,lineterminator='\n')
    a.writerow(('file','axis','duration_ns','n_train','ones_train'))
    b.writerow(('file','axis','lag_ns','n_train','cov_I','cov_Q'))
    for mode,expected in hashes.items():
        step,span=(200,8000) if mode=='slow' else (100,5000)
        file=Path(sys.argv[1])/(mode+'.h5')
        sha=hashlib.sha256()
        with file.open('rb') as f:
            for block in iter(lambda:f.read(1<<20),b''):
                sha.update(block)
        assert sha.hexdigest()==expected
        with h5py.File(file) as f:
            for axis in 'YZ':
                S=np.zeros((32,2))
                rows=0
                for t in range(0,span+1,step):
                    g=f[f'prep_g/meas_{axis}/t_{t//step}']
                    n=len(g['final_ro_results'])//2
                    y=g['final_ro_results'][:n].astype(float)
                    assert np.isin(y,[0,1]).all()
                    a.writerow([mode,axis,t,n,int(y.sum())])
                    if t<2000 or t%200:continue
                    time=g['time_axis_binned'][:]*1e9
                    lag=t-np.rint(time).astype(int)
                    i=np.flatnonzero((lag>160)&(lag<=1440))
                    assert np.array_equal(lag[i][::len(i)//32],np.arange(1440,160,-40))
                    for j,ch in enumerate('IQ'):
                        x=g[ch+'_binned'][:n,i[0]:i[-1]+1].reshape(n,32,-1).mean(axis=-1)
                        S[:,j]+=np.sum((x-x.mean(axis=0))*(y-y.mean())[:,None],axis=0)
                    rows+=n
                for lag,(I,Q) in zip(range(1440,160,-40),S/rows):
                    b.writerow([mode,axis,lag,rows,f'{I:.10f}',f'{Q:.10f}'])
print("Rabi: all training fractions on native duration grids and 32 lags per Y/Z axis")
