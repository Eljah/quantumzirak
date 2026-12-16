"""Independent table checks. Standard Python 3 only, no external archive."""
from itertools import product
from math import log2,sqrt
import csv
from pathlib import Path

if not __debug__: raise RuntimeError('Please run without -O.')
def read(stem,source=False):
    with Path('data' if source else 'results','photon_'+stem+'.csv').open() as src:
        return list(csv.DictReader(src))
def same(x,y):
    assert abs(float(x)-float(y))<1.1e-7,(x,y)
raw={(r['state'],r['fragment']):r for r in read('fragments',True)}
states={r['state']:r for r in read('summary',True)}
def q(s,key,mode='central'):
    r=raw[s,key]
    return {'central':float(r['qmi_bits']),'low':float(r['whisker_low'])-.005,
            'high':float(r['whisker_high'])+.005}[mode]
# Search all ordered assignments even with unused photons, independently of the Java recursion.
for row in read('partitions'):
    n=int(row['parts'])
    best=0.
    for assignment in product(range(n+1),repeat=5):
        if not all(k in assignment for k in range(1,n+1)):continue
        keys=[''.join(str(i+2) for i,t in enumerate(assignment) if t==k) for k in range(1,n+1)]
        best=max(best,min(q(row['state'],k,row['mode']) for k in keys))
    same(best,row['max_min_qmi_bits'])
for r in read('records'):
    v=states[r['state']];F=float(v['F'])-float(r['sd_down'])*float(v['sd_F'])
    g=F**(1+(r['definition']=='root'))
    same(g,r['all_match_lower'])
    same(max(0,2*g-1),r['two_abs_cross_lower'])
    same(min(1,2-2*g),r['separable_weight_upper_from_F'])
    c=min(1,sqrt(g/2)+sqrt((1-g)/2)) if g>.5 else 1
    z=-2*log2(c)
    same(z,r['z_info_affinity_lower'])
    if v['state']!='Star':
        pf=min(.5,1-g)
        a=max(0,q(v['state'],'23456','low' if int(r['sd_down']) else 'central')/2+
            pf*log2(pf)+(1-pf)*log2(1-pf))
        same(a,r['z_info_fano_lower'])
        z=max(a,z)
    same(z,r['z_info_lower'])
paths=read('paths',True)
diff=max(abs(q(r['state'],r['fragment'])-float(r['qmi_bits'])) for r in paths)
closure=max(abs(float(r['qmi_bits'])-float(r['holevo_bits'])-float(r['discord_bits'])) for r in paths)
for r in read('entropy'):
    i=q(r['state'],'23456',r['mode'])
    same(i-1,r['global_dephasing_gain_lower'])
    same(2-i,r['separable_weight_upper'])
print('All checks passed. Maximum figure difference and decomposition residual:',diff,closure)
