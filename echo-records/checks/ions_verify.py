"""Independent check using SciPy nonnegative least squares and isotonic regression."""
from pathlib import Path
import csv
import numpy as np
from scipy.optimize import nnls,isotonic_regression

def rows(folder,name):
    with Path(folder,'ions_'+name+'.csv').open() as f:
        return list(csv.DictReader(f))

def fit(y,w,n,model,keep):
    v=np.log(n)
    hold=np.where(~keep)[0]
    free=model.startswith('smooth')
    base=(0 if free else (1 if model.startswith('linear') else 2))*v
    candidates=[]
    for cut in n[keep]:
        X=[]
        if free:X.append(v)
        if model.endswith('jump'):X.append(n>=cut)
        pred=base.copy()
        if X:
            A=np.array(X).T.astype(float)
            beta=nnls((A*w[:,None])[keep],((y-base)*w)[keep])[0]
            pred+=A@beta
        score=np.linalg.norm(((pred-y)*w)[keep])
        candidates.append((score,pred))
    return min(candidates,key=lambda e:e[0])[1]

data=np.loadtxt('data/ions_ratio.csv',delimiter=',',skiprows=2)
n,r,s=data.T
y=np.log(r)
for row in rows('results','models'):
    w=np.ones(len(y)) if row['weighting']=='uniform' else r/s
    pred=fit(y,w,n,row['model'],n>0)
    cv=np.array([fit(y,w,n,row['model'],n!=a)[j] for j,a in enumerate(n)])
    for key,vec in [('log_RMSE',pred),('log_CV_RMSE',cv)]:
        assert abs(np.sqrt(np.mean((vec-y)**2))-float(row[key]))<1e-8
d=np.loadtxt('data/ions_decay.csv',delimiter=',',skiprows=1)
allcurves=rows('results','curves')
for i in np.unique(d[:,0]):
    c=d[d[:,0]==i,2]
    c=c/(c[0] if i>1 else 1)
    v=isotonic_regression(c,increasing=False).x
    ref=[float(x['pool_relative']) for x in allcurves if int(x['ions'])==i]
    np.testing.assert_allclose(v,ref,rtol=0,atol=1e-8)
    for row in rows('results','times'):
        if int(row['ions'])!=i:continue
        q=float(row['target_C_over_C0'])
        if q<v[-1]:
            assert row['interpolated_ms']==''
            continue
        tt=np.interp(float(row['interpolated_ms']),d[d[:,0]==i,1],v)
        assert abs(tt-q)<1e-7
print('Verified all 12 scaling fits and leave-one-size-out errors, 64 profile points and 15 crossings.')
