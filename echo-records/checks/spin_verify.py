"""Run after Java from the module root, Python 3.9+ and NumPy.
Reconstruct the bounds via antichains of minimal sets. Check the pure-state
predictions with direct diagonalization of density matrices and measurements.
"""
import csv
from itertools import combinations
from pathlib import Path
import numpy as np

if not __debug__: raise ValueError("assertions are required")
def read(key, folder="results"):
    with Path(folder,"spin_"+key+".csv").open(newline="") as f:
        return list(csv.DictReader(f))
def bits(row,*names): return tuple(int(row[n]) for n in names)
def powerset(xs):
    for r in range(len(xs)+1):
        yield from combinations(xs,r)
universe=frozenset(range(4))
subsets=[frozenset(s) for s in powerset(universe) if s]
def families(prefix=(),rest=subsets):
    yield prefix
    for i,s in enumerate(rest):
        yield from families(prefix+(s,),[x for x in rest[i+1:] if not x>=s])
def props(m):
    hits=[s for s in subsets if any(t<=s for t in m)]
    packing=max(len(p) for p in powerset(m)
                if len(frozenset().union(*p))==sum(map(len,p)))
    return [sum(len(s)==i for s in hits) for i in range(1,5)]+[packing]
matrix=np.array([props(m) for m in families()])
assert matrix.shape==(167,5)
n=matrix[:,:4]; total=np.array([4,6,4,1])
observed={}
for row in read('fragments','data'):
    key=(row['correction'],float(row['time_us']))
    value=np.mean([float(x) for x in (row['chi_bit'],row['chi_duplicate_bit']) if x])
    k=int(row['size'])-1
    arr=observed.setdefault(key,np.zeros(4))
    if arr[k]: assert abs(arr[k]-value)<.0001
    else: arr[k]=value
for row in read('bounds'):
    chi=observed[(row['correction'],float(row['time_us']))]
    r=float(row['radius_bit'])
    q=float(row['threshold_bit'])
    cap=min(1,chi[-1]+r)
    keep=(n*q<=(chi+r)*total+1e-11)&(n*cap+(total-n)*min(q,cap)>=(chi-r)*total-1e-11)
    opts=matrix[keep.all(axis=1)]
    assert (opts[:,0].min(),opts[:,0].max(),opts[:,4].min(),opts[:,4].max(),len(opts))==bits(row,
           'singles_lo','singles_hi','packing_lo','packing_hi','retained_families')
for row in read('timeline'):
    p=float(row['error_floor_full'])
    H=-p*np.log2(p)-(1-p)*np.log2(1-p)
    assert abs(1-H-float(row['chi4']))<2e-7
freq=[float(row['A_parallel_over_2pi_kHz']) for row in read('couplings','data')]
for row in read('model'):
    t=float(row['time_us']); mask=int(row['mask'])
    s1=s2=np.array([1])
    for i,f in enumerate(freq):
        if mask & (1<<i):
            s1=np.kron(s1,np.array([1.,1.])/np.sqrt(2))
            s2=np.kron(s2,np.array([1.,np.exp(2j*np.pi*t*f/1000)])/np.sqrt(2))
    a,b=(np.outer(z,z.conj()) for z in (s1,s2))
    eig=np.linalg.eigvalsh(.5*(a+b))
    eig=eig[eig>1e-15]
    chi=-np.sum(eig*np.log2(eig))
    err=.5-.25*np.abs(np.linalg.eigvalsh(a-b)).sum()
    assert abs(chi-float(row['chi_bit']))<1e-8
    assert abs(err-float(row['helstrom_error']))<1e-8
print("Validated",len(read('bounds')),"bounds,",len(read('model')),"states and",len(read('timeline')),"entropy bounds")
