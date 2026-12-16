"""Independent POVM simulation and linear programs. Requires scipy, numpy."""
import csv
import numpy as np
from scipy.optimize import linprog
def read(path):
    with open(path+'.csv') as f:
        return list(csv.DictReader(f))
I=np.eye(2)
S=dict(X=np.array([[0,1],[1,0]]),Y=np.array([[0,-1j],[1j,0]]),Z=np.diag([1,-1]))
for row in read('bounds'):
    route=row['route']
    data=[r for r in read('data/hayden_pairs') if r['route']==route]
    p,q=map(float,(row['P'],row['constructive_upper']))
    effects=[]
    for r in read('models'):
        if (r['route'],r['mode'])!=(route,row['mode']): continue
        w,v,t,c=[float(r[k]) for k in 'wvtc']
        a=S[r['axis']]
        for sign in (1,-1):
            effects.append((p/2*((w+sign*t)*I+(v+sign*(c-q))*a),(I+sign*a)/2))
    for m in [e for e,_ in effects]+[I-p*q*I-sum(e for e,_ in effects)]:
        assert np.linalg.eigvalsh(m).min()>-1e-10
    for r in data:
        a,b=r['state']
        rho=(I+(-1)**int(b)*S[a])/2
        y=p*q*rho+sum(np.trace(e@rho)*z for e,z in effects)
        prob=np.trace(y).real
        assert float(r['P_low'])-1e-10<=prob<=float(r['P_high'])+1e-10
        assert abs(np.trace(y@rho)/prob-float(r['F' if row['mode']=='adjusted' else 'F_low']))<1e-10
    if row['mode']!='edge': continue
    # x_i=P_i/(2P), last variable 1/(2P)
    lo,hi,f=[np.array([float(r[k]) for r in data]) for k in ('P_low','P_high','F_low')]
    A=np.repeat(np.eye(3),2,axis=1)
    res=linprog(np.r_[f,0],np.vstack([np.c_[np.eye(6),-hi],np.c_[-np.eye(6),lo]]),np.zeros(12),np.c_[A,np.zeros(3)],np.ones(3))
    assert res.success and abs(max(0,res.fun-2)-float(row['lower']))<1e-9
    res=linprog(f/2-1/3,A_eq=A[1:]-A[0],b_eq=[0,0],bounds=list(zip(lo,hi)))
    assert res.success and abs(max(0,res.fun)-float(row['box_yield_lower']))<1e-9
print('8 models, 48 inputs, 8 LPs OK')
