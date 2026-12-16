"""Offline integrity checks. With optional cache, independently verify one DEM via direct XOR."""
import csv
import gzip
import hashlib
import math
from pathlib import Path
import re
import sys
from itertools import combinations
from statistics import mean

def read(tag):
    with open(f'data/model_{tag}.csv',encoding='utf-8') as f:
        return list(csv.DictReader(f))

rows = read('contrast')
table = {(r['basis'], int(r['rounds']), r['model'], r['group'], int(r['lag'])):r for r in rows}
sizes = {'nearest':72,'2to4':258,'4to6':380,'6to8':242,'far':176}
assert len(table) == len(rows) == 600
assert sum(sizes.values()) == 48*47//2
assert len(read('sources'))==24
audit = read('support')
assert len(audit) == 12
for model in ('shipped','rebuilt'):
    assert sum(int(a['faults_'+model]) for a in audit)==2122272
    for a in audit:
        assert (int(a[model+'_max_d2']),int(a[model+'_max_lag']),int(a[model+'_far_pairs']))==(10,1,0)
        assert a['support_symmetric_difference']=='0'
        for group,n in sizes.items():
            for k in (1,2,4,8,16):
                r = table[a['basis'],int(a['rounds']),model,group,k]
                assert int(r['pairs']) == n
                same,lag,d = [float(r[u]) for u in ('same_cov','lag_cov','D')]
                assert abs(same-lag-d)<1.01e-12
                if k>1:
                    assert lag==0
                if group not in ('nearest','2to4'):
                    assert same==lag==d==0
    for g in ('nearest','2to4','far'):
        checks = [1e6*float(v['D']) for (b,r,m,h,k),v in table.items()
                  if (m,h,k)==(model,g,1) and (b,r)!=('X',250)]
        assert len(checks)==11
        print(model,g,round(mean(checks),3))
if len(sys.argv)==1:
    sys.exit(0)
cache = Path(sys.argv[1])
for r in read('sources'):
    path = cache/Path(r['path']).name
    assert hashlib.sha256(path.read_bytes()).hexdigest()==r['sha256']

# Raw text parser and direct products, no Stim or sparse matrix operations.
path = cache/'d7_at_q6_7__X__r250.si1000.dem.gz'
coords = {}
events = [set() for _ in range(12000)]
terms = []
with gzip.open(path,'rt') as f:
    for raw in f:
        s = raw.strip()
        if s.startswith('error('):
            e=len(terms)
            terms.append(1-2*float(s[6:s.index(')')]))
            for d in re.findall(r'D(\d+)',s):
                events[int(d)].symmetric_difference_update((e,))
        elif s.startswith('detector('):
            coords[int(s.split(' D')[-1])] = tuple(map(int,s[9:s.index(')')].split(', ')[:3]))
        else:
            assert not s
assert len(terms)==221257
assert len(coords)==12000
def product(indices):
    return math.prod(terms[h] for h in indices)
single=[product(g) for g in events]
def cov(i,j):
    return (product(events[i]^events[j])-single[i]*single[j])/4
pairs=[(i,j) for i,j in combinations(range(24,72),2)
       if sum((x-y)**2 for x,y in zip(coords[i][:2],coords[j][:2]))==2]
assert len(pairs)==72
total=0.0
for i,j in pairs:
    for t in range(248):
        a,b = i+48*t,j+48*t
        total += (cov(a,b)+cov(a+48,b+48)-cov(a+48,b)-cov(a,b+48))/2
d=total/(248*72)
assert abs(d-float(table['X',250,'shipped','nearest',1]['D']))<5.1e-13
print('X250 direct XOR check:', d)
