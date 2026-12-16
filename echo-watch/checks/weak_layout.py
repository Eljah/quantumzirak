"""Usage: python layout.py qnl.h5 qnl20.h5 > layout.csv"""
from pathlib import Path
import sys,h5py,numpy as np
print('file,axis,t,n,m,I_binned,Q_binned,I_binned_filtered,Q_binned_filtered,final_ro_results,dt_binned_ns,dt_filtered_ns,cutoff_freq_hz,start_binned_ns,start_filtered_ns')
for name in sys.argv[1:]:
 with h5py.File(name,'r') as f:
  g=f["prep_g"]
  for a in 'XYZ':
   group=g['meas_'+a]
   for j in range(len(group)):
    r=group['t_'+str(j)];n,m=r['I_binned'].shape
    v=[r[k] for k in ('I_binned','Q_binned','I_binned_filtered','Q_binned_filtered','final_ro_results')]
    assert all(x.chunks is None and x.compression is None for x in v)
    assert all(x.shape==(n,m) and x.dtype=='<f8' for x in v[:-1])
    assert v[-1].shape==(n,) and v[-1].dtype=='<i8'
    assert np.isin(v[-1][:],[0,1]).all()
    for s in ['binned','filtered']:
     t=r['time_axis_'+s][:]
     assert t.shape==(m,) and np.allclose(np.diff(t),r['dt_'+s][()],atol=1e-14)
    print(Path(name).name,a,j,n,m,*[x.id.get_offset() for x in v],*[round(r['dt_'+s][()]*1e9,6) for s in ('binned','filtered')],r['cutoff_freq'][()],*[round(r['time_axis_'+s][0]*1e9,6) for s in ('binned','filtered')],sep=',')
