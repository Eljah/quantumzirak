"""Independent SciPy fits and one-sided simultaneous bounds."""
from pathlib import Path
import csv, numpy as np
from scipy.optimize import least_squares,brentq
from scipy.special import rel_entr
def rows(file):
    with open(file+'.csv') as f:return list(csv.DictReader(f))
def unit(r):
    return tuple(int(r[t]) for t in ('config','ancilla','qubit'))
raw=rows('data/ibm')
grid={(unit(r),r['N']):r for r in rows('results/ibm_grid')}
assert len(grid)==510 and len(raw)==1530
residuals=[]
for r in raw:
    z=float(r['p0'])*40960
    residuals.append(abs(z-float(grid[unit(r),r['N']][r['mode']+'_zeros'])))
assert max(residuals)<.023
fitted={}
for f in rows('results/ibm_fit'):
    key=unit(f)
    subset=[r for r in raw if unit(r)==key and r['mode']==f['mode']]
    x=np.array([int(r['N']) for r in subset])
    y=np.round(np.array([float(r['p0']) for r in subset])*40960)/40960
    assert len(x)==15
    fit=least_squares(lambda c:c[0]*(1-2*c[1])**x+c[2]-y,[.45,.007,.5],
        bounds=([0,0,0],[1,.2,1]),gtol=1e-14,xtol=1e-14,ftol=1e-14)
    assert abs(fit.x[1]-float(f['epc']))<2e-8
    fitted[key,f['mode']]=fit.x[1]
assert len(fitted)==48
for e in rows('results/ibm_effects'):
    key=unit(e)
    ratio=(1-2*fitted[key,'read'])/(1-2*fitted[key,'idle'])
    assert abs(1.5*(1-ratio)-float(e['lambda_eq']))<1e-7
s=rows('results/ibm_paired')
assert len(s)==360
for r in s:
    n=int(r['N'])
    if n==0:continue
    p=float(r['read'])
    def root(q):
        return 40*(rel_entr(p,q)+rel_entr(1-p,1-q))-np.log(336/.05)
    lo=brentq(root,1e-10,p)
    assert abs(lo-float(r['simul_low']))<1.e-8
    for bias,label in [(0,'lambda_upper'),(.02,'lambda_upper_bias02')]:
        h=float(r[label])
        predicted=.5+bias+.5*(1-2*h/3)**n
        assert abs(predicted-lo)<1e-8 or h==1 and lo<=predicted
print('Verified 1530 vector markers, 48 fits, 24 effects, 336 simultaneous lower bounds.')
for row in rows('results/ibm_blocks'):
    blocks=int(row['independent_blocks'])
    b=float(row['bias'])
    assert blocks*int(row['sequences_per_block'])==40
    values=[1.]
    for r in s:
        n=int(r['N'])
        if n==0:continue
        p=float(r['read'])
        lo=brentq(lambda q: blocks*(rel_entr(p,q)+rel_entr(1-p,1-q))-np.log(336/.05),1.e-12,p)
        if lo>.5+b:
            values.append(1.5*(1-(2*(lo-.5-b))**(1/n)))
    assert abs(min(values)-float(row['lambda_upper']))<1.e-8
print('Checked upper bounds at 32 block and bias settings.')
