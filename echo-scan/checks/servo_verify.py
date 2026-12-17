"""Independently verify the inferred cuts and all nine fits with explicit date indicators."""
import csv
import numpy as np

def read(path):
    with open(path,newline='') as f:
        return list(csv.DictReader(f))

def java_signs(n):
    state=210172 ^ 0x5DEECE66D
    v=np.empty((9999,n))
    for i in range(v.size):
        state=(state*0x5DEECE66D+11)%(1<<48)
        v.flat[i]=1 if state>>47 else -1
    return v

def check(row,vals):
    np.testing.assert_allclose(np.array(list(row.values())[1:],float),vals,rtol=0,atol=3e-9)

rows=read('data/servo.csv')
utc,bright,count,nom,e3,plotted=np.array([[s or 'nan' for s in r.values()] for r in rows],float).T
assert len(utc)==11840 and (np.diff(utc)>0).all()
assert np.isin(nom,[20,50]).all() and np.isin(plotted,[0,1]).all()
shown=plotted==1
gap=(utc>=1644026496)&(utc<=1644065224)
complete=np.isfinite(e3)
adequate=complete&(count/nom>.2)
higher=adequate&(e3>.20)
inband=higher&(e3<.65)
assert np.array_equal(shown,inband&~gap)
assert np.count_nonzero(shown)==11068 and np.count_nonzero(gap)==207
assert e3[shown].min()>.20 and e3[shown].max()==.61
assert e3[higher&~inband].min()>.68
groups={'missing_e3':~complete,'few_cycles':complete&~adequate,'low_e3':adequate&~higher,
        'high_e3':higher&~inband,'interval_remaining':gap&inband,'plotted':shown,
        'whole_interval':gap,'all_omitted':~shown}
for r in read('results/servo_selection.csv'):
    g=groups.pop(r['group'])
    nb=bright[g].sum()
    n=count[g].sum()
    check(r,[g.sum(),n,nb,nb/n])
assert not groups

masks={'all':count>0,'complete':complete,'over_20pct':adequate,'e3_above_20pct':higher,
       'in_band':inband,'plotted':shown,'omit_interval_only':~gap,
       'complete_adjust_e3':complete,'plotted_adjust_e3':shown}
signs=java_signs(38)
for r in read('results/servo_fit.csv'):
    key=r['sample']
    g=masks.pop(key)
    t=utc[g]-1643241600
    b=bright[g]
    w=count[g]
    d,day=np.unique(np.floor(t/86400),return_inverse=True)
    assert len(d)==38
    phase=np.outer(t,2*np.pi*np.r_[np.arange(1,5)/86400,np.arange(1,5)/86164.0905])
    x=np.c_[np.eye(len(d))[day],np.stack((np.cos(phase),np.sin(phase)),axis=2).reshape(len(t),16)]
    if key.endswith('_adjust_e3'):
        x=np.c_[e3[g],x]
    x*=np.sqrt(w[:,None])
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
    trial=signs@score
    gains=np.sum(trial*(trial@np.linalg.inv(z.T@z)),axis=1)
    hits=np.count_nonzero(gains>=rss0-rss-1e-10)
    check(r,[g.sum(),w.sum(),b.sum(),*beta[-4:-2],np.linalg.norm(beta[-4:-2]),*beta[-2:],
             np.linalg.norm(beta[-2:]),len(d),rss0,rss,rss0-rss,9999,hits,(hits+1)/10000])
assert not masks
print('Servo: 11068 matches, cuts, nine fits and 9999 date sign vectors checked')

deletions=read('results/servo_days.csv')
assert len(deletions)==76
for r in deletions:
    date=np.datetime64(r['excluded_utc'],'D').astype(int)
    g=(utc//86400!=date)&((r['sample']=='all')|shown)
    d,idx=np.unique(utc[g]//86400,return_inverse=True)
    assert len(d)==37
    t=utc[g]-1643241600
    phase=np.outer(t,2*np.pi*np.r_[np.arange(1,5)/86400,np.arange(1,5)/86164.0905])
    x=np.c_[np.eye(len(d))[idx],np.stack((np.cos(phase),np.sin(phase)),axis=2).reshape(len(t),16)]
    w=np.sqrt(count[g])
    a,b,c,e=np.linalg.lstsq(x*w[:,None],bright[g]/w,rcond=None)[0][-4:]
    np.testing.assert_allclose(np.array(list(r.values())[2:],float),
                           [a,b,np.hypot(a,b),c,e,np.hypot(c,e)],rtol=0,atol=3e-9)
print("Servo: 76 day deletions verified")
