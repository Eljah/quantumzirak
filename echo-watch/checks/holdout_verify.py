"""Verify the shorter-record test from raw HDF5 using NumPy and a different RNG.
Usage from echo-watch: python checks/holdout_verify.py target/qnl20.h5
"""
import numpy as np, h5py, sys, csv
from pathlib import Path

if not __debug__: raise ValueError('do not disable assertions')
def results(name):
    with Path('results/'+name+'.csv').open() as f: return list(csv.DictReader(f))
def read(f, first, end, samples):
    v=[];count=0
    for a in 'XYZ':
        for j in range(first,end):
            g=f[f'prep_g/meas_{a}/t_{j}']
            assert np.isclose(1e9*g['dt_binned'][()],20)
            d=sum(np.diff(g[q+'_binned'][:,40:41+samples],axis=1).var(axis=0) for q in 'IQ')
            v.append(d)
            count+=g['final_ro_results'].size
    d=np.array(v)
    c=np.fft.rfft(d/d.mean(axis=1)[:,None]-1,axis=1)[:,samples*9//40]*(2/samples)
    return c,count
with h5py.File(sys.argv[1],'r') as f:
    ref,_=read(f,44,51,160)
    new,n=read(f,28,44,80)
u=ref.mean()/abs(ref.mean());q=np.real(new/u)
row=results('holdout')[0];s=results('holdout_sensitivity')[0]
assert n==int(row['records'])
np.testing.assert_allclose([new.real.mean(),new.imag.mean(),q.mean()],
    [float(row[k]) for k in ['real','imag','projection']],atol=1e-12,rtol=0)
targets=np.array([0.,float(s['lower95']),float(s['upper95']),abs(ref.mean())])
# Independently count tails for shifted observations.
rng=np.random.default_rng(572014);count=np.zeros(4);nmc=1000000
for _ in range(nmc//5000):
    signs=rng.integers(0,2,size=(5000,len(q)),dtype='int8')*2-1
    values=(signs@(q[:,None]-targets))/len(q)
    count[0]+=np.sum(values[:,0]>=q.mean())
    count[1:]+=np.sum(abs(values[:,1:])>=abs(q.mean()-targets[1:]),axis=0)
p=count/nmc
print(n,new.mean(),q.mean(),p)
assert np.all(abs(p-[float(row['p_positive']),.05,.05,float(s['p_reference'])])<[.004,.002,.002,.0007])
