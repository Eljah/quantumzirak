"""Rebuild UR10 with SciPy expm. Recheck angular signs, discrete zero crossings and all sampled times."""
import csv
from functools import lru_cache
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize_scalar

def table(name):
    with open(name+'.csv') as f:
        return list(csv.DictReader(f))

m=np.arange(-3.5,4)
up=np.diag(np.sqrt(3.5*4.5-m[:-1]*(m[:-1]+1)),-1)
jx=(up+up.T)/2
jy=(up-up.T)/2j
d=(35*m**4-(30*15.75-25)*m**2+3*15.75**2-6*15.75)/1320

@lru_cache(maxsize=512)
def seq(us,k,l,deg):
    h=np.diag(k*m*m+l*d)
    free=expm(1j*h*.0001)
    def pulse(p,a):
        return expm(1j*a*(us*1e-6*h+np.pi*(jx*np.cos(p)-jy*np.sin(p))))
    block=np.eye(8)
    for ph in [0,4,2,4,0,0,4,2,4,0]:
        block=free@pulse(ph*np.pi/5,1)@free@block
    return pulse(np.pi,deg/180),block,pulse(0,deg/180)

def calc(us,k,l,n,deg=90):
    left,b,right=seq(us,k,l,deg)
    di=np.diag(left@np.linalg.matrix_power(b,n)@right)
    return np.mean(abs(di[3:5])**2)

def vals(us,k,n,deg=90):
    dk,dl=.000025,.00025
    return np.array([calc(us,k,0,n,deg),
      (calc(us,k+dk,0,n,deg)-calc(us,k-dk,0,n,deg))/(2*dk),
      (calc(us,k,dl,n,deg)-calc(us,k,-dl,n,deg))/(2*dl)])

obs=table('data/yeh')
windows=table('results/yb_window')
assert len(windows)==12
for v in windows:
    mode=v['fit']
    us,k,c=map(float,[v['us'],v['k237'],v['scale']])
    sub=[r for r in obs if mode in ('both','nominal',r['series'])]
    def score(u):
        model=np.array([calc(us,u*(int(r['series'])/237)**2,0,round(float(r['t_s'])*500)) for r in sub])
        p,e=np.array([[float(r['p']),float(r['err'])] for r in sub]).T
        s=(p/e)@(model/e)/sum((model/e)**2)
        return sum(((p-s*model)/e)**2),s
    if mode!='nominal':
        opt=minimize_scalar(lambda u:score(u)[0],bounds=(.07,.17),method='bounded',options={'xatol':1e-10})
        assert abs(opt.x-k)<2e-7
    np.testing.assert_allclose(score(k),[float(v['sse']),c],atol=2e-7)
    for deg in [90,35]:
        np.testing.assert_allclose(vals(us,k,575,deg)[1:]*c,[float(v['dk_'+str(deg)]),float(v['dl_'+str(deg)])],atol=4e-6)
    for j,name in enumerate(['first_positive_k_s','first_positive_l_s'],1):
        n=round(float(v[name])*500)
        assert vals(us,k,n-1)[j]<0<vals(us,k,n)[j]
times=table('results/yb_time')
assert len(times)==1806
for row in times:
    v=next(r for r in windows if (r['fit'],r['us'])==(row['fit'],row['us']))
    result=vals(float(v['us']),float(v['k237']),round(float(row['t_s'])*500))*float(v['scale'])
    np.testing.assert_allclose(result,[float(row[name]) for name in ['p','dk','dl']],rtol=3e-6,atol=7e-6)
print("12 Yb settings, 24 sign changes and 1806 time samples checked")
