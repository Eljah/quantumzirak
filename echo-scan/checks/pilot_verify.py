"""Check January counts, optical weights and transfer independently of Java."""
import csv
from pathlib import Path
import numpy as np
from scipy.linalg import expm

def table(name):
    with open(Path(name+'.csv'),newline='') as stream:
        return list(csv.DictReader(stream))

obs=table('data/pilot')
hdr=table('results/pilot_headers')
assert len(hdr)==7
ref='20220127-02'

def sum_field(s,key):
    return sum(float(r[key]) for r in s)

for row in hdr:
    label=row['series']
    sub=[r for r in obs if r['series']==label]
    filled=[r for r in sub if int(r['e3_bin40'])>=0]
    for key in ['bright','valid','rows']:
        assert sum_field(sub,key)==int(row[key])
    assert sum_field(filled,'valid')==int(row['valid_with_e3'])
    assert abs(
        float(row['p_return'])-sum_field(sub,'bright')/sum_field(sub,'valid'))<1e-9
    assert abs(float(row['e3'])-sum_field(filled,'e3_times_valid')/sum_field(filled,'valid'))<1e-9
    assert int(row['nominal'])==int(row['rows'])*(50 if label.endswith('-03') else 20)
    t=1.15 if label.startswith('20220127') else 1.
    assert abs(t*1e6+(t*5e3+1)*14.95-float(row['expected_us']))<1e-6
    assert (row['expected_us']!=row['recorded_us'])==(label=='20220124-14')

def bins(source,width):
    pick=[p for p in obs if source==p['series'] or p['series'][6:8] in source.split('_')]
    if not width:
        return np.array([sum_field(pick,'bright')]),np.array([sum_field(pick,'valid')])
    groups=np.arange(10,21,round(width*40))
    keys=np.array([int(p['e3_bin40']) for p in pick])
    mask=keys<20
    return [np.histogram(keys[mask],bins=groups,weights=np.array([int(p[k]) for p in pick])[mask])[0]
            for k in ['bright','valid']]

ret={}
for m in table('results/pilot_match'):
    w=float(m['bin_width'])
    s=m['source']
    b,v=bins(s,w)
    assert v.sum()==int(m['valid_used'])
    val=np.average(b/v,weights=bins(ref,w)[1])
    assert abs(val-float(m['p_return']))<1e-9
    ret[w,s]=val

m=np.arange(-3.5,4)
up=np.diag(np.sqrt((3.5-m[:-1])*(4.5+m[:-1])),1)
psi=expm(-1j*np.pi*(up+up.T)/4)[:,3]
def transfer(k):
    def probability(t):
        return abs(psi.conj()@(np.exp(-1j*t*k*m**2)*psi))**2
    return probability(1.15)/probability(1.)

scores=table('results/pilot_transfer')
assert len(scores)==54
for row in scores:
    w,k=float(row['bin_width']),float(row['kappa'])
    a,b=ret[w,row['source']],ret[w,row['target']]
    ratio=transfer(k)
    assert abs(a*ratio-float(row['p_115_model']))<1e-9
    assert abs(b/a-float(row['ratio_observed']))<1e-9
    assert abs(100*(b-a*ratio)-float(row['obs_minus_model_pp']))<1e-7
print('January control: 7 files, 21 optical comparisons, 54 ideal transfers verified')
