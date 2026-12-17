"""Independent Python reconstruction of the conditional updates and ensemble fits."""
from functools import lru_cache
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize_scalar

def read(table):
    return np.genfromtxt('results/sound_'+table+'.csv',delimiter=',',names=True,dtype=None,encoding='utf8')

a=np.loadtxt('data/sound.csv',delimiter=',',skiprows=1)
assert a.shape==(294,7) and set(np.unique(a[:,2:5]))=={0,1}
index=a[:,0]
y=a[:,-1]
t=np.arange(294)*11.624
rows=read('grid')
stats=[]
for first in range(1000,15001,200):
    m=np.arange(first,min(15001,first+200))
    v=m[:,None]*y
    err=v-np.round(v)
    stats.extend(np.sqrt(np.mean(err**2,axis=1)))
    for r in rows:
        if r['denominator'] in m:
            u=err[m==r['denominator']]
            np.testing.assert_allclose([np.sqrt(np.mean(u**2)),np.max(abs(u))],[r['rmse_count'],r['max_abs_count']],atol=1e-10)
assert np.argmin(stats)+1000==12231

jumps,paths=read('jumps'),read('paths')
for r in jumps:
    q=a[:,2+'ADG'.index(r['panel'])].astype(int)
    M=expm(np.array([[-.0128,1.0128],[.0128,-1.0128]])*11.728/r['tau_us'])
    p=base=np.array([.15,.85])
    likelihood=np.array([[.704,.347],[.296,.653]])
    f=[]; nohist=[]; pred=[]
    for bit in q:
        p=M@p
        base=M@base
        nohist.append(likelihood[1]@base)
        pred.append(likelihood[1]@p)
        p=p*likelihood[bit]
        p/=p.sum()
        f.append(p)
    f=np.array(f)
    b=np.ones_like(f)
    for j in range(292,-1,-1):
        b[j]=M.T@(likelihood[q[j+1]]*b[j+1])
        b[j]/=b[j].sum()
    smooth=f*b
    smooth/=smooth.sum(axis=1)[:,None]
    for name,x in [('forward',f[:,1]),('smoothed',smooth[:,1])]:
        v=np.diff((x>=.5).astype(int))
        assert np.count_nonzero(v)==r[name+'_crossings']
        assert np.where(v<0)[0][-1]+1==r[name+'_index']
    np.testing.assert_allclose([np.mean((q-pred)**2),np.mean((q-nohist)**2)],[r['brier'],r['brier_without_history']],atol=1e-10)
    if r['tau_us']==649:
        keep=paths[paths['panel']==r['panel']]
        for name,x in [('predict_e',pred),('forward_1',f[:,1]),('smoothed_1',smooth[:,1])]:
            np.testing.assert_allclose(keep[name],x,rtol=0,atol=1e-10)

@lru_cache(None)
def fit(skip,k,block,h):
    train=(index>=skip)&((index//block)%2!=h)
    best=None
    for phase in range(k):
        tx=((index+phase)//k*k)*11.624
        def objective(tau,full=False):
            X=np.column_stack((np.ones_like(tx),np.exp(-tx/tau)))
            u=np.linalg.lstsq(X[train],y[train],rcond=None)[0]
            if full:return X@u
            return np.sum(((X@u-y)[train])**2)
        tau=minimize_scalar(objective,method='bounded',bounds=(100,3000)).x
        score=objective(tau)
        if best is None or score<best[0]:
            best=(score,tau,phase,objective(tau,True))
    return best

curves=read('curve')
steps=read('steps')
for r in steps:
    block=r['block'];skip=r['skip'];k=r['k']
    s,tau,p,v=fit(skip,k,29,-1)
    assert p==r['phase'] and abs(tau-r['tau_us'])<.01
    np.testing.assert_allclose(np.sqrt(s/(294-skip)),r['train_rmse'],atol=2e-10)
    if skip==0 and k in [1,2,8,16]:
        np.testing.assert_allclose(curves['exp' if k==1 else 'hold'+str(k)],v,rtol=0,atol=2e-6)
    test=0
    for h in [0,1]:
        chosen=(index>=skip)&((index//block)%2==h)
        ss,uu,phase,pred=fit(skip,k,block,h)
        assert phase==r['phase_hold'+str(h)]
        test+=np.sum(((pred-y)[chosen])**2)
    np.testing.assert_allclose(np.sqrt(test/(294-skip)),r['test_rmse'],rtol=0,atol=2e-6)
print('Sound: 882 bits, 294 ensemble points, denominators 1000-15000, 9 trajectory analyses, 156 blocked comparisons checked')
