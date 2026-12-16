"""Independent check of interval extraction, pair counts, lags and null means.
Run inside the module folder. Requires Python and NumPy.
"""
from pathlib import Path
import csv
import numpy as np
from collections import defaultdict
def rows(f):
    with Path(f+'.csv').open() as src:
        return list(csv.DictReader(src))
raw=rows('data/atom_dips')
info=rows('data/atom_movies')
audit=rows('results/atom_audit')
out=rows('results/atom_bands')
lag=rows('results/atom_lags')
tests=rows('results/atom_tests')
names=['all','near','mid','far']
assert len(raw)==sum(int(r['sites']) for r in info)
assert len(info)==3 and len(audit)==9 and len(out)==144 and len(lag)==36 and len(tests)==7
for cut in (25,35,45):
    events=[]
    seen=defaultdict(int)
    for r in raw:
        m=int(r['movie'])
        intervals=[tuple(map(int,q.split('-'))) for q in r['below_0'+str(cut)].split()]
        t=next((s for s,e in intervals if e-s>=3),999)
        end=sum(max(0,e-max(s,991)) for s,e in intervals)
        if 16<=t<991 and end>=8:
            events.append([m,t,int(r['y_px']),int(r['x_px'])])
            seen[m]+=1
    for a in audit:
        if int(a['cut_percent'])==cut:assert int(a['losses'])==seen[int(a['movie'])]
    m,t,y,x=np.array(events).T
    i,j=np.triu_indices(len(events),1)
    for width in (13,25,75):
        gid=m*1000+(t-16)//width
        ok=gid[i]==gid[j]
        u,v=i[ok],j[ok]
        r=np.hypot(y[u]-y[v],x[u]-x[v])
        band=np.searchsorted([128,512],r,side='right')+1
        dt=np.abs(t[u]-t[v])
        blocks=gid[u]
        exp=np.bincount(blocks,weights=(dt==0))[blocks]/np.bincount(blocks)[blocks]
        if width==25:
            for a in rows('results/atom_profile'):
                if int(a['cut_percent'])!=cut:continue
                mask=(r>=int(a['lower_px'])) & (r<int(a['upper_px']))
                if a['movie']=='skip_first_windows':mask &= t[u]>=41
                elif a['movie']!='all':mask &= m[u]==int(a['movie'])
                assert int(a['pair_trials'])==mask.sum()
                assert int(a['same_frame'])==(dt[mask]==0).sum()
                assert int(a['lag1'])==(dt[mask]==1).sum()
                assert abs(float(a['shuffle_expected'])-exp[mask].sum())<1.e-7
        for a in out:
            if int(a['cut_percent'])!=cut or int(a['width'])!=width:continue
            mask=dt>=0
            if a['band']!='all':mask &= band==names.index(a['band'])
            if a['movie']!='all':mask &= m[u]==int(a['movie'])
            assert mask.sum()==int(a['pair_trials'])
            assert (dt[mask]==0).sum()==int(a['same_frame'])
            assert abs(mask.sum()/width-float(a['uniform_expected']))<1.e-7
            assert abs(exp[mask].sum()-float(a['shuffle_expected']))<1.e-7
            if cut==35 and width==25 and a['movie']=='all':
                for l in lag:
                    if l['band']!=a['band']:continue
                    k=int(l['abs_lag'])
                    assert int(l['observed'])==(dt[mask]==k).sum()
                    p=(width-k)*(1+(k>0))/width**2
                    assert abs(mask.sum()*p-float(l['uniform_expected']))<1.e-7
                for test in tests:
                    if test['band']!=a['band']:continue
                    mu=float(a[test['null_model']+'_expected'])
                    assert float(test['expected'])==mu and test['observed']==a['same_frame']
                    assert abs(float(test['sim_mean'])-mu)<5*float(test['sim_sd'])/np.sqrt(int(test['draws']))
print('Cs camera check passed for 3 films, 3 thresholds, 3 windows, 36 lag counts, 7 randomization tests (means).')
