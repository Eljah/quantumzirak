"""Independent check of the power fit with and without a constant asymptote.
Run as python checks/check_floor.py from echo-scale. Needs NumPy and SciPy.
"""
import csv, math, itertools
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares

if not __debug__: raise RuntimeError('Do not disable checks')
TARGET = 1.e-4
def rows(name):
    with Path('results',name+'.csv').open() as f:
        return list(csv.DictReader(f))

def refit(x,y,method):
    if method=='log':
        b,a=np.polyfit(np.log(x),np.log(y),1)
        return math.exp(a),-b,0.
    z=y/y[0]
    def residual(v):
        a,p=v[:2]
        return a*x**(-p)+(v[2] if len(v)>2 else 0.)-z
    def jac(v):
        e=x**(-v[1])
        return np.stack([e,-v[0]*e*np.log(x),np.ones(len(x))][:len(v)],axis=1)
    def run(seed,with_floor):
        m=3 if with_floor else 2
        fit=least_squares(residual,seed[:m],bounds=([0,.001,0][:m],[np.inf,8,np.inf][:m]),
                          xtol=1e-14,ftol=1e-14,gtol=1e-14,jac=jac,max_nfev=800)
        assert fit.success
        return fit
    opts=[run([1.,.6],False)]
    if method=='floor':
        for p in (.2,1.,4.):
            opts.append(run([.9,p,.1],True))
    best=min(opts,key=lambda s:s.cost)
    if opts[0].cost <= best.cost + 1e-16:best=opts[0]
    a,p=best.x[:2]
    return a*y[0],p,0. if len(best.x)==2 else best.x[2]*y[0]

def reference():
    grid=defaultdict(list)
    for r in rows('sizes_grid'):
        grid[(int(r['L']),int(r['hidden']))].append((int(r['budget']),float(r['mse'])))
    assert len(grid)==20
    for (l,h),group in sorted(grid.items()):
        budgets,y=np.array(sorted(group)).T
        x=budgets/2500
        assert list(x)==[1,2,4,8,16]
        for m,n in itertools.product(('log','raw','floor'),(3,4,5)):
            a,p,c=refit(x[:n],y[:n],m)
            S=2500*(a/(TARGET-c))**(1/p) if c<TARGET else None
            nextval=c+a*x[n]**(-p) if n<5 else None
            actual=y[n] if n<5 else None
            err=abs(math.log(nextval/actual)) if n<5 else None
            yield (l,h,m,n),(a,p,c,nextval,actual,err,S)

def check():
    reference_rows=dict(reference())
    assert len(reference_rows)==180
    summaries=rows('cost_learning')
    assert len(summaries)==9
    keys=set()
    for t in summaries:
        k=t['model'],int(t['train_n'])
        assert k not in keys
        keys.add(k)
        block=[v for (_,_,m,n),v in reference_rows.items() if (m,n)==k]
        assert len(block)==int(t['curves'])==20
        assert sum(v[6] is None for v in block)==int(t['unreachable'])
        if k[1]==5:
            assert t['mae_log']==t['error_factor']=='NA'
        else:
            mae=np.mean([v[5] for v in block])
            assert abs(float(t['mae_log'])-mae)<1e-7
            assert abs(float(t['error_factor'])-math.exp(mae))<1e-7
    names='A p c next_mse observed_next abs_log_error target_samples'.split()
    for r in rows('cost_floor'):
        k=(int(r['L']),int(r['hidden']),r['model'],int(r['train_n']))
        expected=reference_rows.pop(k)
        for col,v in zip(names,expected):
            if v is None:
                assert r[col]=='NA',(k,col,r[col])
                continue
            w=float(r[col])
            if col=='abs_log_error':
                assert math.isclose(v,w,rel_tol=2e-5,abs_tol=2e-7),(k,col,w,v)
            else:
                assert math.isclose(v,w,rel_tol=1e-5 if col=='target_samples' else 1e-6,abs_tol=1e-10),(k,col,w,v)
    assert not reference_rows
    print('Verified 180 fits including held-out predictions, target budgets, asymptotes and nine summaries.')
if __name__=='__main__':check()
