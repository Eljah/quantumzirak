"""Independent binned staircase integral and weighted least squares from data/huard.csv."""
import csv
from collections import defaultdict
import numpy as np

def read(file):
    with open(file, newline='') as f:
        return list(csv.DictReader(f))

raw=read('data/huard.csv')
data=defaultdict(list)
for r in raw:
    if not r['halfbar']:
        assert r['series']=='F18' and not r['mean']
        continue
    k=r['series']+'_'+r['axis']
    x,d,y,e,m=map(float,(r['prediction'],r['bin_width'],r['mean'],r['halfbar'],r['marker']))
    j=int(r['bin'])
    assert abs((j+.5)*d-1-x)<1e-12 and abs(y-m)<.005 and e>0
    data[k].append([j,(1+x)*.5,d/2,(1+y)*.5,e*.5])
assert len(raw)==368 and len(data)==9 and sum(map(len,data.values()))==349

scores={(r['mode'],r['curve'],int(r['bits'])):r for r in read('results/huard_cv.csv')}
pred={(r['curve'],int(r['bits']),int(r['bin'])):r for r in read('results/huard_predictions.csv')}
bounds={(r['curve'],int(r['bits'])):r for r in read('results/huard_bounds.csv')}
def model(v,w,y,t):
    A=np.stack([np.ones_like(v),v],axis=1)
    if np.ptp(v[t])<1e-10:
        return np.full_like(y,np.average(y[t],weights=w[t]))
    a=np.linalg.lstsq(A[t]*np.sqrt(w[t,None]),y[t]*np.sqrt(w[t]),rcond=None)[0]
    return A@a

def err(y,p,w):
    return np.sqrt(np.average((p-y)**2,weights=w))*100

def check(key,n,value):
    r=scores.pop(key)
    assert n==int(r['n']) and abs(float(r['rmse_pp'])-value)<1e-7

for mode in ['bars','pairs','equal']:
    for b in [0,*range(2,11)]:
        vals=[]
        for curve,rows in data.items():
            j,x,d,y,e=np.array(rows).T
            w=np.ones_like(y) if mode=='equal' else 1/e**2
            mask=(j//(2 if mode=='pairs' else 1))%5
            if b==0:
                z=x
            else:
                grid=np.linspace(0,1,2**b+1)
                step=2**(-b)
                l=x-d/2
                u=x+d/2
                overlap=np.maximum(0,np.minimum(grid+step/2,u[:,None])-np.maximum(grid-step/2,l[:,None]))
                z=(overlap@grid)/d
            p=np.zeros_like(y)
            for fold in range(5):
                v=mask==fold
                p[v]=model(z,w,y,~v)[v]
            error=err(y,p,w)
            check((mode,curve,b),len(j),error)
            vals.append(error)
            if mode!='bars':
                continue
            for i,idx in enumerate(j):
                r=pred.pop((curve,b,int(idx)))
                assert int(r['fold'])==mask[i]
                assert abs(2*z[i]-1-float(r['quantized_mean']))<1e-8
                assert abs(2*p[i]-1-float(r['heldout_prediction']))<1e-8
            if b==0:
                continue
            q=y.copy()
            ties=groups=0
            for pos in grid:
                hit=(np.abs(x-pos)+.5*d)<step*.5-1e-12
                if hit.sum()>1:
                    q[hit]=np.average(y[hit],weights=w[hit])
                    groups+=1
                    ties+=hit.sum()
            r=bounds.pop((curve,b))
            assert ties==int(r['n_tied']) and groups==int(r['n_groups'])
            ideal=model(x,w,y,j>=0)
            assert abs(err(y,q,w)-float(r['lower_rmse_pp']))<1e-8
            assert abs(err(y,ideal,w)-float(r['smooth_training_rmse_pp']))<1e-8
            if b<=4:
                assert err(y,q,w)>err(y,ideal,w)
        check((mode,'all',b),349,np.sqrt(np.mean(np.square(vals))))
assert not scores and not pred and not bounds
print('Huard: 349 bins, 3490 predictions, 300 scores and 81 lower bounds verified')
