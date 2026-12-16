"""Independent checks from compressed pair statistics (no source downloads)."""
import csv, gzip
from pathlib import Path
from collections import defaultdict, Counter
import numpy as np
from scipy.stats import t,sem

def rows(p):
    op=gzip.open if p.endswith('.gz') else open
    with op(p,'rt',encoding='utf8') as f: return list(csv.DictReader(f))
def test(row,v,alpha):
    m=np.mean(v)
    d=t.ppf(1-alpha/2,len(v)-1)*sem(v)
    assert np.max(abs(np.array([m,m-d,m+d])-[float(row[k]) for k in ('ppm','lo','hi')]))<1e-6
    assert sum(x>0 for x in v)==int(row['positive'])

pos=[(int(r['x']),int(r['y'])) for r in rows('data/near_positions.csv')]
pairs=defaultdict(dict)
for r in rows('data/near_pairs.csv.gz'):
    rr=int(r['rounds'])
    key=('q6_7',r['basis'],rr)
    p=tuple(sorted(pos[int(r[k])] for k in ['i','j']))
    pairs[key][p]=sum(int(r[k])*s for k,s in zip(['same','shifted','crossSame','crossShifted'],[1,-1,-1,1]))*10/(rr-2)
for r in rows('data/direction_pairs.csv'):
    key=(r['patch'],r['basis'],250)
    p=tuple(sorted((int(r['x'+k]),int(r['y'+k])) for k in ('i','j')))
    pairs[key][p]=1e6*int(r['numerator'])/int(r['denom'])
assert len(pairs)==32
diags=defaultdict(lambda:defaultdict(list))
far=defaultdict(list)
for (patch,b,rr),pp in pairs.items():
    is5=patch!='q6_7'
    assert len(pp)==(276 if is5 else 1128)
    group='d5' if is5 else ('repeat' if rr<150 else 'long')
    unit=patch if is5 else (b,rr)
    if not is5 and b=='X' and rr==250:continue
    if not is5:
        far[group,'far'].append(np.mean([v for ((x,y),(u,w)),v in pp.items() if (x-u)**2+(y-w)**2>=64]))
        far[group,'selected'].append(pp[((4,12),(10,6))])
    for k in range(3,5 if is5 else 7):
        a=[v for ((x,y),(u,w)),v in pp.items() if u-x==k and y-w==k]
        c=[v for ((x,y),(u,w)),v in pp.items() if u-x==k and w-y==k]
        diags[group,k][unit].append(np.mean(a)-np.mean(c))
for r in rows('results/near_summary.csv'):
    if r['group']=='all' and r['lag']=='1' and r['band'] in ['far','selected']:
        test(r,far[r['set'],r['band']],.025 if r['set']=='repeat' else .05)
for r in rows('results/direction_summary.csv'):
    v=[np.mean(a) for a in diags[r['set'],int(r['k'])].values()]
    test(dict(r,ppm=r['delta_ppm']),v,.05)
diam=defaultdict(lambda:defaultdict(list))
for r in rows('results/diamonds.csv'):
    rr,k,x,y=map(int,(r['rounds'],r['k'],r['origin_x'],r['origin_y']))
    pp=pairs[r['patch'],r['basis'],rr]
    a,b,c,d=(x,y),(x+k,y-k),(x+k,y+k),(x+2*k,y)
    delta=(pp[a,b]+pp[c,d]-pp[a,c]-pp[b,d])/2
    assert abs(delta-float(r['delta_ppm']))<1.e-7
    unit=r['patch'] if r['set']=='d5' else (r['basis'],rr)
    diam[r['set'],k][unit].append(delta)
for r in rows('results/diamonds_summary.csv'):
    test(r,[np.mean(a) for a in diam[r['set'],int(r['k'])].values()],.05)
sites={}
for (patch,b,rr),pp in pairs.items():
    if patch=='q6_7' or b=='Z':continue
    sites[patch]=set(z for p in pp for z in p)
assert set.union(*sites.values())==set(pos)
sizes=[len(sites[q]&sites[p]) for q in sites for p in sites if q<p]
print('32 datasets, two tests of replication, orientation and matched-qubit checks passed. Patch overlaps',sizes)
