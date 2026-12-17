"""Cross-check relative times with UTC. Refit WLS by SVD with explicit UTC-date indicators."""
import csv
import numpy as np

def read(path):
    with open(path,newline='') as f:return list(csv.DictReader(f))

def close(a,b):
    np.testing.assert_allclose(np.asarray(a,float),np.asarray(b,float),rtol=0,atol=3e-9)

def java_signs(n):
    state=210172 ^ 0x5DEECE66D
    v=np.empty((9999,n))
    for i in range(v.size):
        state=(state*0x5DEECE66D+11)%(1<<48)
        v.flat[i]=1 if state>>47 else -1
    return v

a=read('data/ion_runs.csv')
h={r['source']:r for r in read('data/header.csv')}
s=read('results/header_timing.csv')
files=list(dict.fromkeys(r['source'] for r in a))
assert len(h)==77 and set(files)==set(h) and '20220203_01-01' in files
assert [r['source'] for r in s]==files
regular={f for f in files if float(h[f]['t_RFtotal_us'])==1235977.45}
zero={f for f in files if float(h[f]['t_RFtotal_us'])==0}
short=set(files)-zero-regular
assert len(regular)==66 and len(zero)==9 and short=={'20220202-11','20220204-03'}
count=0
for j,k in enumerate(files):
    b=h[k]
    r=s[j]
    t=np.array([[v['unix_s'],v['run'],v['valid']] for v in a if v['source']==k],int)
    d=np.diff(t[:,0])[np.diff(t[:,1])==1]
    count+=len(d)
    med=np.median(d)
    assert abs(float(b['rel_median_s'])-med)<1 and abs(float(b['rel_min_s'])-d.min())<1
    close([b['n_rep'],b['pi_us'],b['wait_us'],b['consecutive_intervals']],[575,14.95,100,len(d)])
    n=20 if k=='20220127-02' else 50
    rf=float(b['t_RFtotal_us'])
    values=[t[0,0],t[-1,0],len(t),t[:,2].sum(),n,575,1235977.45,rf,
            k in regular,n*(rf-1235977.45)/1e6,len(d),med,b['rel_min_s'],b['rel_median_s']]
    close(values,[r[u] for u in list(r)[1:9]+list(r)[10:16]])
    if k in zero:assert not r['implied_n']
    else:close(r['implied_n'],(rf-14.95)/2149.5)
    if k in regular:assert not any(list(r.values())[-3:])
    else:
        left=next(z for z in reversed(files[:j]) if z in regular)
        right=next(z for z in files[j+1:] if z in regular)
        assert [left,right]==[r['prev_matched'],r['next_matched']]
        close(r['observed_change_s'],float(b['rel_median_s'])-np.mean([float(h[z]['rel_median_s']) for z in (left,right)]))
assert count==11920

samples={'all':set(files),'matched':regular,'omit_zero':regular|short,'omit_short':regular|zero}
for row in read('results/header_fit.csv'):
    subset=samples.pop(row['sample'])
    t,b,w=np.array([[v['unix_s'],v['bright'],v['valid']] for v in a if v['source'] in subset and int(v['valid'])],float).T
    t-=1643241600
    d,day=np.unique(np.floor(t/86400),return_inverse=True)
    phase=np.outer(t,2*np.pi*np.r_[np.arange(1,5)/86400,np.arange(1,5)/86164.0905])
    x=np.c_[np.eye(len(d))[day],np.stack((np.cos(phase),np.sin(phase)),axis=2).reshape(len(t),16)]*np.sqrt(w[:,None])
    y=b/np.sqrt(w)
    def refit(z):
        v=np.linalg.lstsq(z,y,rcond=None)[0]
        e=y-z@v
        return v,e,e@e
    beta,_,rss=refit(x)
    u=x[:,:-4]
    _,error,rss0=refit(u)
    z=x[:,-4:]-u@np.linalg.lstsq(u,x[:,-4:],rcond=None)[0]
    score=np.stack([np.bincount(day,weights=error*col) for col in z.T],axis=1)
    trial=java_signs(len(d))@score
    gains=np.sum(trial*(trial@np.linalg.inv(z.T@z)),axis=1)
    hits=np.count_nonzero(gains>=rss0-rss-1e-10)
    vals=[len(subset),len(y),w.sum(),b.sum(),*beta[-4:-2],np.linalg.norm(beta[-4:-2]),*beta[-2:],np.linalg.norm(beta[-2:]),
          len(d),rss0,rss,rss0-rss,9999,hits,(hits+1)/10000]
    close(list(row.values())[1:],vals)
assert not samples
print('Headers: all 77 metadata rows, 11920 intervals by UTC, four fits and sign bootstraps OK')
