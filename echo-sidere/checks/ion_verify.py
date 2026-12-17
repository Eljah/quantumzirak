"""Independent WLS by SVD of full design including nuisance columns. NumPy only."""
import csv
from datetime import date, timedelta
import numpy as np

def read(name):
    with open(name, newline='') as f: return list(csv.DictReader(f))

def java_signs(shape):
    # Same signs, independent implementation of java.util.Random.nextBoolean().
    x=210172 ^ 0x5DEECE66D
    v=np.empty(np.prod(shape))
    for i in range(v.size):
        x=(0x5DEECE66D*x+11)%(1<<48)
        v[i]=1 if x>>47 else -1
    return v.reshape(shape)

def close(x,y): np.testing.assert_allclose(x,y,atol=2e-10,rtol=1e-10)

rows=read("data/ion_runs.csv")
assert len(rows)==11998
rows=[r for r in rows if int(r['valid'])>0]
seconds=np.array([int(r['unix_s'])-1643241600 for r in rows])
valid=np.array([int(r['valid']) for r in rows])
bright=np.array([int(r['bright']) for r in rows])
assert len(rows)==11840 and valid.sum()==341141 and bright.sum()==143013
day=seconds//86400
assert np.all(np.diff(seconds)>0)
daily=read('results/ion_days.csv')
assert len(daily)==len(np.unique(day))==38
for d,r in zip(np.unique(day),daily):
    assert r['utc_date']==str(date(2022,1,27)+timedelta(days=int(d)))
    i=day==d
    close([i.sum(),valid[i].sum(),bright[i].sum(),bright[i].sum()/valid[i].sum()],
          [float(r[k]) for k in ('rows','valid','bright','fraction')])

tests=read("results/ion_test.csv")
coef=read("results/ion_fit.csv")
exhaust=read("results/ion_offsets.csv")
assert len(tests)==9 and len(exhaust)==5
for tag in ('main','no_solar','drift','day_slope','early','late','omit_runs_feb3_4'):
    take=np.ones(day.size,dtype=bool)
    if tag=='early': take=day<19
    if tag=='late': take=day>=19
    if tag=='omit_runs_feb3_4': take=np.array([not r['source'].startswith(('20220203','20220204')) for r in rows])
    d,t=day[take],seconds[take]
    a=(d[:,None]==np.unique(d)[None,:]).astype(float)
    design=[a]
    if tag=='day_slope': design.append(a*(t/86400-d-.5)[:,None])
    for h in ('solar','solar_trend','sidereal'):
        if h=='solar' and tag=='no_solar': continue
        if h=='solar_trend' and tag!='drift': continue
        for m in range(1,5):
            angle=2*np.pi*t*m/(86164.0905 if h=='sidereal' else 86400)
            scale=(t/86400-19)/19 if h=='solar_trend' else 1
            design.append(np.column_stack((scale*np.cos(angle),scale*np.sin(angle))))
    w=np.sqrt(valid[take])
    x=w[:,None]*np.column_stack(design)
    y=bright[take]/w
    inv=np.linalg.pinv(x)
    b=inv@y
    e=y-x@b
    u=x[:,:-4]
    residual=y-u@np.linalg.lstsq(u,y,rcond=None)[0]
    gain=residual@residual-e@e
    z=x[:,-4:]-u@np.linalg.lstsq(u,x[:,-4:],rcond=None)[0]
    # Test projection uses the inverse of the residualized 4 x 4 Gram matrix.
    metric=np.linalg.inv(z.T@z)
    sd=np.linalg.norm((inv*e)@a,axis=1)
    cf=[r for r in coef if r['case']==tag]
    start=x.shape[1]-2*len(cf)
    for j,r in enumerate(cf):
        k=start+2*j
        close([b[k],b[k+1],np.linalg.norm(b[k:k+2]),sd[k],sd[k+1]],
              [float(r[m]) for m in ('cos','sin','amplitude','cr0_se_cos','cr0_se_sin')])
    def scores(days,offset):
        blocks=(d-offset)//days
        return (blocks[:,None]==np.unique(blocks)).T@(residual[:,None]*z)
    for r in [r for r in tests if r['case']==tag]:
        g=scores(int(r['block_days']),0)
        assert len(g)==int(r['blocks']) and len(y)==int(r['rows'])
        v=java_signs((9999,len(g)))@g
        sims=((v@metric)*v).sum(axis=1)
        hits=(sims>=gain-1e-10).sum()
        close([residual@residual,e@e,gain,np.sort(sims)[9499],hits,(hits+1)/10000],
            [float(r[k]) for k in ('rss_null','rss_full','delta','boot_q95','hits','p')])
        if tag=='main' and int(r['block_days'])==1:
            # Directly refit artificial data for a few sign patterns.
            for s,stat in zip(java_signs((4,len(g))),sims[:4]):
                ysim=y-residual+residual*(a@s)
                e0=ysim-u@np.linalg.lstsq(u,ysim,rcond=None)[0]
                e1=ysim-x@np.linalg.lstsq(x,ysim,rcond=None)[0]
                close(stat,e0@e0-e1@e1)
    if tag=='main':
        for r in exhaust:
            g=scores(int(r['block_days']),int(r['offset_days']))
            size=2**(len(g)-1)
            assert size==int(r['patterns'])
            hits=0
            for start in range(0,size,8192):
                grid=np.arange(start,min(start+8192,size))[:,None]
                v=(1-2*((grid>>np.arange(len(g)))&1))@g
                hits+=(((v@metric)*v).sum(axis=1)>=gain-1e-10).sum()
            close([hits,hits/size],[int(r['hits']),float(r['p'])])
print("Ion: all fits, day totals, sign tests, exhaustive offsets and four explicit refits verified")
