"""Independent WLS via SVD, leave one UTC date out. Run in echo-sidere with NumPy."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
import csv
from datetime import date,timedelta
from pathlib import Path

def read(name):
    with Path(name+'.csv').open() as f:
        return list(csv.DictReader(f))

ion=read('data/ion_runs')
a=np.loadtxt('data/servo_aux.csv',delimiter=',',skiprows=1)
t=np.array([int(r['unix_s']) for r in ion])
assert len(ion)==11998 and np.all(a[:,0]==t) and (np.diff(t)>0).all()
d=(t-1643241600)//86400
n=np.array([int(r['valid']) for r in ion])
y=np.array([int(r['bright']) for r in ion])/np.maximum(1,n)
source=np.array([r['source'] for r in ion])
lost=1-n/np.where(source=='20220127-02',20,50)
prev_ok=np.r_[False,(np.diff(t)<=300)&(source[1:]==source[:-1])&(np.diff(d)==0)]
prev=np.where(prev_ok,np.roll(lost,1),0)
nmin=a[:,3::2].min(axis=1)
mean_pop=a[:,2::2].mean(axis=1)
e3=np.where(nmin,mean_pop-.65,0)
mag=(a[:,1]-2.213)*1000
waves=np.column_stack([func(m*2*np.pi*(t-1643241600)/period)
                       for period in (86400,86164.0905) for m in range(1,5)
                       for func in (np.cos,np.sin)])
cv=read('results/servo_cv')
fits=read('results/servo_fit')
assert len(cv)==418 and len(fits)==11
for row in fits:
    num=int(row['min_n'])
    tag=row['model']
    keep=(n>0)&(nmin>=num)
    w=n[keep]
    days=d[keep]
    assert len(days)==int(row['runs']) and sum(w)==int(row['cycles'])
    assert len(np.unique(days))==int(row['days'])==38
    if num==1 and tag=='none':
        yy,xx=[np.array([x[keep & (d==j)].mean() for j in np.unique(days)]) for x in [y,mean_pop]]
        cor=np.corrcoef(xx,yy)[0,1]
        print('Unweighted UTC daily correlation with raw mean servo populations:',cor)
        assert abs(cor+.810109697)<1e-8
    extra=[]
    if tag in ('E3','joint','joint_previous'):
        extra.append(e3)
        if num==0:extra.append(nmin==0)
    if tag in ('field','joint','joint_previous'):extra.append(mag)
    if tag in ('loss','joint'):extra.append(lost)
    if tag in ('previous','joint_previous'):extra.extend([prev,~prev_ok])
    X=np.column_stack([y,*extra,waves])[keep,:]
    for j in np.unique(days):
        m=days==j
        X[m]-=np.average(X[m],axis=0,weights=w[m])
    X*=np.sqrt(w[:,None])
    out=X[:,0]
    fitted=[]
    per_day=[]
    for width in [X.shape[1]-4,X.shape[1]]:
        Z=X[:,1:width]
        def estimate(cond):return np.linalg.lstsq(Z[cond],out[cond],rcond=None)[0]
        b=estimate(slice(None))
        fitted.append(np.linalg.norm(out-Z@b)**2)
        errors=[]
        for j in np.unique(days):
            keep_day=days!=j
            x=estimate(keep_day)
            errors.append(np.linalg.norm(out[~keep_day]-Z[~keep_day]@x)**2)
        per_day.append(np.array(errors))
    check=[r for r in cv if int(r['min_n'])==num and r['model']==tag]
    for j,r,e0,e1 in zip(np.unique(days),check,*per_day,strict=True):
        assert r['utc']==str(date(2022,1,27)+timedelta(days=int(j)))
        assert int(r['cycles'])==w[days==j].sum() and int(r['runs'])==(days==j).sum()
        np.testing.assert_allclose([e0,e1],[float(r['rss_without']),float(r['rss_with'])],rtol=0,atol=1e-8)
    expect=[*b[-4:],np.linalg.norm(b[-4:-2]),np.linalg.norm(b[-2:]),fitted[0]-fitted[1],
            *np.sqrt(np.sum(per_day,axis=1)/w.sum()),(per_day[1]<per_day[0]).sum()]
    np.testing.assert_allclose(expect,np.array(list(row.values())[5:],float),rtol=0,atol=1e-8)
print('Servo: 11 fits, 418 paired leave-date-out results checked, previous row available:',prev_ok[n>0].sum())
