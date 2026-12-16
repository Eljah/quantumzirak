"""Check BIPM transfer results independently. Run from echo-sky, with NumPy and SciPy."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key] = '1'

from collections import defaultdict
import csv
from decimal import Decimal
import gzip
import hashlib
from pathlib import Path
import re
import sys

import numpy as np
from scipy.stats import t as student

YEAR = 365.2422
ROUTES = ('opptb','nplptb','nistptb')
FREQUENCIES = np.array([1, 1+1/YEAR, 1-1/YEAR, 2, 2+1/YEAR, 2-1/YEAR,
                        2+2/YEAR, 2-2/YEAR, 28.9841042/15, 13.9430356/15])
CHANNELS = ('tw','ppp','delta')
LINES = ('S1','K1','P1','S2','S2plus','S2minus','K2','S2minus2','M2','O1')

def audit(cache, manifest, packed):
    """Check raw BIPM headers, hashes, nominal times, jumps and reduced units."""
    seen = 0
    for entry in manifest:
        route, issue, name = [entry[k] for k in ('route','issue','file')]
        if not entry['sha256']:
            assert int(entry['rows'])==0
            continue
        assert name==(max if 'other_' in entry.get('origin','') else min)(entry['variants'].split('|'))
        file = cache / f'{route}_{issue}_{name}'
        raw = file.read_bytes()
        assert hashlib.sha256(raw).hexdigest()==entry['sha256']
        original=[]
        for line in raw.decode('latin1').splitlines():
            match = re.match(r'\s*(\d+)\s+(\d{5}\.\d+)\s+(.+)',line)
            if not match:
                continue
            idx, stamp, cols = match.groups()
            assert int(idx)==len(original)+1
            values=[Decimal(v)*1000 for v in cols.split()[:6]]
            assert len(values)==6
            tw,ppp,d,j1,j2,z = values
            assert abs(tw-ppp-d)<=2 and abs(tw+j1-ppp-j2-z)<=2
            original.append((Decimal(stamp)*10000,tw,ppp,j1,j2,z))
        assert original==packed[route,issue],(route,issue,len(original))
        seen+=len(original)
    print(f'Checked {seen} rows against raw files.')

def records(cache,other=False):
    tag="other_" if other else ""
    with open('data/link_'+tag+'sources.csv',encoding='utf-8') as f:
        manifest=list(csv.DictReader(f))
    with gzip.open('data/link_'+tag+'data.csv.gz','rt',encoding='utf-8') as f:
        reader=csv.reader(f)
        next(reader)
        packed=defaultdict(list)
        for route,issue,*values in reader:
            packed[route,issue].append(tuple(map(int,values)))
    assert len(manifest)==(20 if other else 216)
    for r in manifest:r['origin']=tag
    assert all(len(packed[r['route'],r['issue']])==int(r['rows']) for r in manifest)
    assert sum(map(len,packed.values()))==sum(int(r['rows']) for r in manifest)
    if cache:
        audit(cache,manifest,packed)
    if other:return packed
    if prefix:
        extra=records(cache,True)
        assert set(extra)=={(r['route'], r['issue']) for r in manifest if '|' in r['variants']}
        packed.update(extra)
    by_time=defaultdict(dict)
    for (route,issue),rows in sorted(packed.items()):
        for tm,a,b,j1,j2,last in rows:
            assert abs(a+j1-b-j2-last)<=2
            by_time[route].setdefault(tm,(int(issue),a+j1,b+j2,last))
    return by_time

def daily_blocks(points):
    """Remove daily constant and slope by projecting both design and data."""
    by_day=defaultdict(list)
    for tm,v in sorted(points.items()):
        by_day[tm//10000].append([tm,*v])
    blocks=[]
    mixed=0
    for day,rows in by_day.items():
        if len(rows)<8 or rows[-1][0]-rows[0][0]<6500:
            continue
        tm,issues,tw,ppp,delta=np.array(rows,dtype=float).T
        mixed += int(np.unique(issues).size>1)
        z=2*np.pi*np.outer(tm/10000-51544.5,FREQUENCIES)
        x=np.stack((np.cos(z),np.sin(z)),axis=2).reshape(len(rows),-1)
        m=np.column_stack((x,tw,ppp,delta))
        q,_=np.linalg.qr(np.column_stack((np.ones(len(tm)),tm%10000)))
        blocks.append((int(issues[0]), m-q@(q.T@m)))
    return blocks,mixed

def solve(blocks):
    all_rows=np.vstack([m for _,m in blocks])
    labels=np.concatenate([np.full(len(m),i) for i,m in blocks])
    issues=np.unique(labels)
    x,y=all_rows[:,:-3],all_rows[:,-3:]
    assert np.linalg.matrix_rank(x)==len(FREQUENCIES)*2
    pinv=np.linalg.pinv(x)
    coeff=pinv@y
    residual=y-x@coeff
    score=np.stack([pinv[:,labels==j] @ residual[labels==j] for j in issues])
    g=len(issues)
    assert np.max(abs(score.sum(axis=0)))<1e-6
    cov=np.einsum('gic,gjc->cij',score,score)*(g/(g-1))
    return dict(beta=coeff,cov=cov,months=g,n=len(y),days=len(blocks),
                condition=np.linalg.cond(x),scores=score,issues=issues)

def transfer(train,test,freq,channel):
    sel=slice(2*freq,2*freq+2)
    a=train['beta'][sel,channel]
    b=test['beta'][sel,channel]
    m=test['months']
    unit=a/np.linalg.norm(a)
    proj=b@unit
    se=np.sqrt(unit @ test['cov'][channel,sel,sel] @ unit)
    crit=student.isf(.05/3,m-1)
    low=proj-crit*se
    p=student.sf(proj/se,m-1)
    return dict(train=np.linalg.norm(a),test=np.linalg.norm(b),cosine=proj/np.linalg.norm(b),
                proj=proj,se=se,low=low,critical=crit,p=p,adj=min(1,3*p),
                pass_test=(min(train['months'],m)>=24 and low>0))

def test_alias():
    """A seasonal amplitude envelope creates *both* sidebands with no extra oscillator."""
    points={}
    for issue in range(12):
        for d in range(30):
            day=59000+issue*30+d
            for j in range(12):
                stamp=day*10000+round(10000*j/12)
                t=stamp/10000-51544.5
                tw=(150+28*np.cos(2*np.pi*t/YEAR))*np.cos(2*np.pi*t)
                drift=(100+8*d)+5*(stamp%10000)/10000
                points[stamp]=(2001+issue,tw+drift,drift,tw)
    blocks,_=daily_blocks(points)
    fit=solve(blocks)
    expected=np.zeros(20)
    expected[[0,2,4]]=[150,14,14]
    assert np.max(abs(fit['beta']-np.column_stack((expected,expected*0,expected))))<1e-6
    print('Alias check passed: 150 ps at the solar frequency, seasonal swing 28 ps, both sidebands 14 ps.')

def recount(cache):
    observed={}
    points=records(cache)
    for r in ROUTES:
        blocks,mixed=daily_blocks(points[r])
        with open('results/link_'+prefix+'audit.csv') as f:
            a=next(z for z in csv.DictReader(f) if z['route']==r)
        assert int(a['mixed_days'])==mixed and int(a['accepted_days'])==len(blocks)
        assert int(a['accepted_times'])==sum(len(m) for _,m in blocks)
        a=solve([v for v in blocks if v[0]<2301])
        b=solve([v for v in blocks if v[0]>=2301])
        fits={'train':a,'test':b,'all':solve(blocks)}
        for year in range(20,26):
            subset=[v for v in blocks if v[0]//100==year]
            if len(set(d for d,_ in subset))>=9:
                fits[str(2000+year)]=solve(subset)
        observed[r]=fits
        print(r, 'retained rows',a['n'],b['n'],'days',a['days'],b['days'],
              'months',a['months'],b['months'],'mixed days',mixed,'condition',a['condition'],b['condition'])
        for k in range(3):
            d=transfer(a,b,k,2)
            print(r, 'delta',FREQUENCIES[k], 'train,test,projection,se,lower,p',
                  *[f'{d[x]:.10g}' for x in ('train','test','proj','se','low','p')],flush=True)
    return observed

def verify(observed):
    seen=set()
    with open('results/link_'+prefix+'test.csv',encoding='utf-8') as f:
        for row in csv.DictReader(f):
            route,channel=row['route'],row['channel']
            seen.add((route,channel))
            j=CHANNELS.index(channel)
            a,b=observed[route]['train'],observed[route]['test']
            u=transfer(a,b,1,j)
            target=dict(train_months=a['months'],test_months=b['months'],
                        train_cos=a['beta'][2,j],train_sin=a['beta'][3,j],
                        test_cos=b['beta'][2,j],test_sin=b['beta'][3,j],
                        train_amp=u['train'],test_amp=u['test'],projection=u['proj'],
                        se=u['se'],tcrit=u['critical'],lower=u['low'])
            for k,val in target.items():
                assert abs(float(row[k])-val)<2e-6,(route,channel,k,val,row[k])
            passed=row['pass'].lower()
            assert passed in ('0','1','false','true','no','yes')
            assert (passed in ('1','true','yes'))==u['pass_test']
    assert seen=={(r,c) for r in ROUTES for c in CHANNELS}
    print('Transfer estimates independently checked across all 9 route/channel combinations.')

def extra_checks(observed):
    def rows(name):
        with open('results/link_'+prefix+name+'.csv',encoding='utf8') as f:
            return list(csv.DictReader(f))

    def check(row,values):
        for k,v in values.items():
            assert abs(float(row[k])-v)<2e-6,(row,k,v)

    fits=rows('fit')
    for row in fits:
        f=observed[row['route']][row['window']]
        k=LINES.index(row['line'])
        i=CHANNELS.index(row['channel'])
        c,s=f['beta'][2*k:2*k+2,i]
        u,v=np.sqrt(np.diag(f['cov'][i])[2*k:2*k+2])
        check(row,dict(cycles_per_day=FREQUENCIES[k],months=f['months'],days=f['days'],n=f['n'],
                       cos_ps=c,sin_ps=s,amp_ps=np.hypot(c,s),se_cos_ps=u,se_sin_ps=v))
    assert len(fits)==sum(map(len,observed.values()))*len(LINES)*len(CHANNELS)
    for tag in ('common_axis','sensitivity'):
        for row in rows(tag):
            item=observed[row['route']]
            a,b=item['train'],item['test']
            k=LINES.index(row.get('line','K1'))
            i=CHANNELS.index(row['channel'])
            index=slice(2*k,2*k+2)
            u=a['beta'][index,CHANNELS.index('delta') if tag=='common_axis' else i]
            v=b['beta'][index,i]
            axis=u/np.linalg.norm(u)
            p=axis@v
            h=np.array([-axis[1],axis[0]])@v
            values=dict(projection_ps=p,perpendicular_ps=h)
            if tag=='sensitivity':
                values.update(train_ps=np.linalg.norm(u),test_ps=np.linalg.norm(v),
                              phase_change_deg=np.rad2deg(np.arctan2(h,p)))
            for block,label in [(1,'se_month'),(3,'se_quarter'),(6,'se_half_year')]:
                if label not in row:
                    continue
                label_months=b['issues']//100*12+b['issues']%100-1
                score=b['scores'][:,index,i]@axis
                _,ids=np.unique(label_months//block,return_inverse=True)
                agg=np.bincount(ids,weights=score)
                values[label]=np.std(agg,ddof=1)*np.sqrt(len(agg))
            check(row,values)
    print(f'Checked {len(fits)} harmonic estimates, phase projections and alternate block lengths.')

if __name__=='__main__':
    test_alias()
    for prefix in ('','other_'):
        estimates=recount(Path(sys.argv[1]) if len(sys.argv)>1 else None)
        verify(estimates)
        extra_checks(estimates)
