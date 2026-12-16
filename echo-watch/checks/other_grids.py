"""Check the actual dt of each channel in the third Berkeley HDF5 file.
Run in echo-watch with python checks/other_grids.py /path/to/qnl_follow.h5
"""
import sys, hashlib
from pathlib import Path
import numpy as np
import h5py

path = Path(sys.argv[1])
with path.open('rb') as src:
    sha = hashlib.sha256()
    for chunk in iter(lambda: src.read(1024*1024), b''):
        sha.update(chunk)
if not __debug__ or sha.hexdigest() != '02269249f88bf8f0bb7e27cc697b542f1067bfe2c9e2ef86cf042bd0beff4573':
    raise ValueError('unexpected source or disabled assertions')
with h5py.File(path, 'r') as f, open('data/other_steps.txt','w',newline='') as out, open('data/recheck_layout.csv','w',newline='') as log:
    print('axis,t,duration_ns,mode,step_ns,start_ns,n,m,cutoff_Hz',file=log)
    for a in 'XYZ':
        for j in range(44,51):
            g=f[f'prep_g/meas_{a}/t_{j}']
            for mode,step,shift in [('binned',40,0),('filtered',20,1)]:
                suffix='_binned' if shift==0 else '_binned_filtered'
                n,m=g['I'+suffix].shape
                assert g['Q'+suffix].shape==(n,m) and g['final_ro_results'].shape==(n,)
                assert np.isclose(g['dt_'+mode][()]*1e9,step)
                assert np.allclose(g['time_axis_'+mode][:]*1e9,step*(np.arange(m)+shift))
                assert g['cutoff_freq'][()]==7500000
                print(a,j,100*j,mode,step,step*shift,n,m,7500000 if shift else '',sep=',',file=log)
                l,r=800//step-shift,4000//step-shift
                d=sum(np.diff(g[q+suffix][:,l:r+1],axis=1).var(axis=0) for q in 'IQ')
                assert np.all(d>0) and len(d)*step==3200
                print(step,a,100*j,mode,step,n,*('%.12g'%v for v in d),sep=',',file=out)
