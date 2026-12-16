"""Paired exact binomial test; rows are design calculations, not observed counts."""
import numpy as np
import csv
from scipy.stats import binom

def power(n,x,y):
    discord=x*(1-y)+(1-x)*y
    cond=x*(1-y)/discord
    lo=int(binom.ppf(1e-13,n,discord))
    hi=int(binom.isf(1e-13,n,discord))
    d=np.arange(lo,hi+1)
    prob=binom.pmf(d,n,discord)
    # Two equal tails with no randomization at the boundary.
    h=binom.isf(.025,d,.5).astype(int)+1
    assert (binom.sf(h-1,d,.5)<=.025+1e-12).all()
    assert (binom.sf(h-2,d,.5)>.025-1e-12).all()
    assert abs(prob.sum()-1)<1e-10
    def reject(p):
        return prob@(binom.sf(h-1,d,p)+binom.cdf(d-h,d,p))
    return reject(.5),reject(cond)

with open('results/witness.csv') as f:
    rows=list(csv.DictReader(f))
with open('data/power.csv','w') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('Q,lambda,pairs,trials,no_read,read,size_at_null,power'.split(','))
    for r in rows:
        if int(r['wire'])!=14:continue
        x=float(r['usual'])
        for lam in [1.,.5,.25,.1]:
            y=x+(float(r['extra'])-x)*lam
            for n in [5000,10000,12000,16000,20000,40000,60000,80000,120000,160000,200000,300000,500000,1000000,1500000,2000000]:
                size=power(n,x,x)[0]
                p=power(n,x,y)[1]
                w.writerow([r['Q'],lam,n,n*2,'%.13f'%x,'%.13f'%y,'%.10f'%size,'%.10f'%p])
