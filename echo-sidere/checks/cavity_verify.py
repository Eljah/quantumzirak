"""Recompute both CSVs with numpy.linalg.lstsq and complex design; run at module root."""
import csv
from pathlib import Path
import numpy as np

def table(s):
    return list(csv.DictReader(Path(f'results/cavity_{s}.csv').open()))

d = np.loadtxt('data/cavity.csv',skiprows=1,delimiter=',')
t,y,e = d[:,1],d[:,2::2],d[:,3::2]
assert d.shape==(191,18) and np.argmin(-np.diff(t))==91 and (e>0).all()
tags='CC1 CS1 CC2 CS2 SC1 SS1 SC2 SS2'.split()
for row in table('means'):
    key=row['channel']
    idx = slice(None) if key=='pooled' else tags.index(key)
    duration=slice(int(row['first_window'])-1,int(row['last_window']))
    a=y[duration,idx].ravel()
    sig=e[duration,idx].ravel()
    assert len(a)==int(row['n'])
    m=np.average(a,weights=1/sig**2)
    val=m,1/np.linalg.norm(1/sig),np.mean(a),np.linalg.norm((a-m)/sig)/np.sqrt(a.size-1)
    np.testing.assert_allclose(val,list(map(float,list(row.values())[4:])),atol=5.2e-6,rtol=0)

def evaluate(pair,n,ref,weights,fit,obs=y,err=e):
    k=int(pair[1])
    p=['C1','C2','S1','S2'].index(pair)
    j=slice(2*p,2*p+2)
    w=1/err[:,j].ravel() if weights=='invvar' else np.ones(t.size*2)
    a=obs[:,j].ravel()*w
    sky=86400/86164.0905
    freq=sky if ref=='sidereal' else 7.3e-5*86400/(2*np.pi)
    mode={'zero':[],'star':[sky],'sun':[1],'both':[sky,1]}[fit]
    x=np.exp(2j*np.pi*k*t[:,None]*(freq-np.array(mode)))
    design=np.c_[x,1j*x]
    X=np.stack([design.real,design.imag],axis=1).reshape(len(a),2*len(mode))*w[:,None]
    fold=np.repeat(np.searchsorted(np.linspace(0,t[-1],n+1)[1:-1],t,side='right'),2)
    res=a.copy()
    for block in np.unique(fold):
        test=fold==block
        if not mode:continue
        beta=np.linalg.lstsq(X[~test],a[~test],rcond=None)[0]
        res[test]-=X[test]@beta
    return np.array([res@res,w@w])

scores={}
def rms(q):
    return np.sqrt(q[0]/q[1])
for row in table('cv'):
    pair=row['pair']
    key=int(row['time_blocks']),row['reference'],row['weights'],row['fit']
    if pair=='all':
        score=sum(scores[p,key] for p in ['C1','C2','S1','S2'])
    else:
        score=evaluate(pair,*key)
    assert abs(rms(score)-float(row['heldout_rms_nHz'])) < 5.2e-6
    scores[pair,key]=score

assert len(scores)==240 and len(table('means'))==27
print('Cavities: 27 summaries and 240 out-of-block errors agree with an independent SVD.')
# One published error bar is clipped. Test the result without that whole window.
e2=e.copy()
e2[188,:]=np.inf
for fit in ['zero','star','sun','both']:
    print('Without window 189', fit, '%.3f nHz'%rms(sum(
        evaluate(p,2,'sidereal','invvar',fit,err=e2) for p in ['C1','C2','S1','S2'])))
