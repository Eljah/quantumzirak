"""Verify fixed terrestrial prediction from the four new GPS intervals."""
from pathlib import Path
import csv
import numpy as np

import sys
repeat='--repeat' in sys.argv
name='repeat' if repeat else 'fresh'
rows=list(csv.DictReader(open(f'data/{name}_epochs.csv')))
assert {e['date'] for e in rows}==({'2019-04-07','2019-04-08'} if repeat else {'2019-04-05','2019-04-06'})
n=sum(int(e['blocks']) for e in rows)
a=np.fromfile(f'data/{name}_lag.bin',dtype='>f4').reshape(len(rows),3,30,2 if repeat else 121)
# The three lags below were published before examining the new profiles.
times=np.array([-1.701156376,20.713451843,22.414608219])*1.024
profiles=np.array([[[np.interp(times[j],(np.arange(2)+np.floor(times[j]) if repeat else np.arange(-60,61)),curve)
                     for curve in site] for j,site in enumerate(r)] for r in a])
pairs=profiles[:,:,0].sum(axis=0)/n
score=pairs.mean()
expected=next(r for r in csv.DictReader(open('results/repeat.csv' if repeat else 'results/recheck.csv'))
              if r['mask']=='wide' and r['frame']=='earth' and r['split']==name)
np.testing.assert_allclose(np.r_[pairs,score],[float(expected[k]) for k in ('hl','hv','lv','score')],
                           atol=1e-10,rtol=0)
rng=np.random.default_rng(281207 if repeat else 281205)
totals=np.zeros(19999)
for hl,hv,lv in profiles:
    u,v=rng.integers(0,30,(2,len(totals)))
    totals+=hl[u]+hv[v]+lv[(v-u)%30]
p=(1+np.sum(totals>=score*3*n))/(1+len(totals))
print(name,n,pairs,'score',score,'independent p',p)
