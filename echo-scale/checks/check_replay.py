"""Cross-check both Willow sampling plans and prospective fits with NumPy."""
import numpy as np
import hashlib,csv
from collections import defaultdict
def load(name):
    with open(name+'.csv') as f:return list(csv.DictReader(f))
def close(a,b):
    np.testing.assert_allclose(float(a),b,atol=1.e-8,rtol=1.e-10)
if not __debug__:raise RuntimeError('Run with assertions enabled')
methods=['MWPM','Corr','Mix']
totals=load("results/cost_totals")
robust=load("results/cost_robust")
used={}
for run,name in enumerate(['willow','repeat'],1):
    timers=load('data/time_'+name)
    assert len(timers)==480 and all(int(r['mismatches'])==0 and int(r['sample'])==2048 for r in timers)
    series=defaultdict(list)
    for r in timers:series[r['key'],r['method']].append(int(r['cpu_ns'])/2048000)
    assert len(series)==96 and all(len(v)==5 for v in series.values())
    rec=[r for r in load('results/cost_replay') if int(r['run'])==run]
    assert len(rec)==32
    groups=defaultdict(list)
    for r in rec:
        k=r['key'];g=k[:2]+k[-3:]
        for m in methods:close(r[m+'_us'],np.median(series[k,m]))
        rng=np.random.default_rng(16122025+run+int(hashlib.sha256(k.encode()).hexdigest()[:8],16))
        if run==1:
            used[k]=rng.choice(100000,2048,replace=False)+100000
        else:
            selected=rng.choice(np.setdiff1d(np.arange(100000,200000),used[k]),2048,replace=False)
            assert not np.intersect1d(selected,used[k]).size
        groups[g].append((int(next(t['detectors'] for t in timers if t['key']==k)),k))
    samples=np.array([[np.median(series[r['key'],m]) for m in methods] for r in rec])
    mean=samples.mean(axis=0)
    for m,v in zip(methods,mean):close(totals[run-1][m+'_us'],v)
    close(totals[run-1]['savings_pct'],100*(1-mean[2]/mean[1]))
    close(totals[run-1]['mean_saving_pct'],100*(1-np.mean(samples[:,2]/samples[:,1])))
    for row in robust:
        if int(row['run'])!=run:continue
        mode=row['model'];err=[]
        for v in groups.values():
            x,keys=zip(*sorted(v));x=np.array(x,dtype=float)
            y=np.array([np.median(series[k,row['method']]) for k in keys])
            tx=np.log(x) if mode=='power' else x
            ty=y if mode in ('linear','origin') else np.log(y/x if mode=='L_times_exp' else y)
            if mode=='origin':
                yh=x*(x[:6]@y[:6])/(x[:6]@x[:6])
            else:
                yh=np.polyval(np.polyfit(tx[:6],ty[:6],1),tx)
                if mode!='linear':yh=np.exp(yh)
                if mode=='L_times_exp':yh*=x
            err.extend(abs(np.log(yh[-2:]/y[-2:])))
        close(row['mae_log'],np.mean(err));close(row['error_factor'],np.exp(np.mean(err)))
print('Willow two disjoint samples, 960 timings, all 30 prediction comparisons OK')
