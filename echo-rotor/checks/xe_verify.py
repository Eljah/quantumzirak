"""NumPy SVD and integrated complex phase. Run in echo-rotor."""
import csv
import numpy as np
def read(name):
    with open('results/xe_'+name+'.csv') as f:return list(csv.DictReader(f))
def near(a,b,tol=1e-11):np.testing.assert_allclose(a,b,atol=tol,rtol=1e-10)
def rank(a):return sum(np.linalg.svd(a,compute_uv=False)>1e-10)
with open('data/xe_protocol.csv') as f:meta=next(csv.DictReader(f))
fr=float(meta['spin_Hz'])
j=np.arange(int(meta['t1_points']))
base=float(meta['step_us'])*1e-6
assert (len(j),base,fr)==(32,.001,2000.)
m=np.arange(1,5)
def columns(t,s):
    # 2 pi * integral exp(i m 2 pi f t) dt, per Hz
    expo=2j*np.pi*s*fr*t[:,None]*m
    x=np.expm1(expo)/(1j*m*s*fr)
    return np.stack([x.real,x.imag],axis=-1).reshape(len(t),8)
def profile(D,t,w,terminal=False):
    Z=np.column_stack((np.ones(len(t)),t/base,D[:,:4]*fr))
    if terminal:
        phases=np.exp(2j*np.pi*fr*t[:,None]*np.array([3,4]))
        Z=np.column_stack([Z,phases.real,phases.imag])
    Z=Z*w[:,None]
    Y=D[:,4:]*w[:,None]
    Y-=Z@np.linalg.lstsq(Z,Y,rcond=1e-11)[0]
    s=np.linalg.svd(Y,compute_uv=False)
    return rank(Z),rank(Y),s[-1],s[0]
steps=read('steps')
assert len(steps)==85
for r in steps:
    k,wd=int(r['k']),float(r['width_Hz'])
    t=j*float(r['step_us'])*1e-6
    near(t,j*base*(1+k/64))
    w=np.exp(-np.pi*wd*t)
    D=columns(t,1)
    n,b,low,high=profile(D,t,w)
    assert n==int(r['rank_nuisance']) and b==int(r['rank34'])
    near([low,high],[float(r[v]) for v in ('smin_rad_Hz','smax_rad_Hz')])
    assert profile(D,t,w,True)[1]==int(r['rank34_free_end'])==0
for r in read('optima'):
    top=max((u for u in steps if u['width_Hz']==r['width_Hz']),key=lambda u:float(u['smin_rad_Hz']))
    assert top['k']==r['k']
    near(1e-3/float(top['smin_rad_Hz']),float(r['sd_Hz_per_mrad']))
for r in read('basis'):
    t=float(r['time_us'])*1e-6
    u=columns(np.array([t]),1)[0,4:]
    near(u,[float(r[z+'_rad_Hz']) for z in ['cos3','sin3','cos4','sin4']])
    near(np.exp(2j*np.pi*fr*t),np.exp(1j*np.deg2rad(float(r['end_deg']))))
rng=np.random.default_rng(18001)
for r in read('reverse'):
    wd=float(r['width_Hz'])
    t,v=(j*float(r[q])*1e-6 for q in ['forward_us','reverse_us'])
    near(t+v,j*base*2)
    near(np.exp(2j*np.pi*fr*t),np.exp(-2j*np.pi*fr*v))
    A=columns(t,1);B=columns(v,-1)
    near(A,-B)
    delta=A-B
    w=1/np.hypot(np.exp(np.pi*wd*t),np.exp(np.pi*wd*v))
    n,b,g,_=profile(delta,t,w)
    assert b==int(r['rank34'])
    near(g,float(r['smin_rad_Hz']))
    if b==4:
        near(.001/g,float(r['sd_Hz_per_mrad']))
        # Inject arbitrary identical phase errors for both repetitions, plus independent affine terms.
        bias=rng.normal(size=len(j))
        beta=rng.normal(size=8)*5
        observed1=bias+.3+1.5*t+A@beta
        observed2=bias-.1-2.1*v+B@beta
        X=np.column_stack((np.ones(len(j)),j,delta))
        fit=np.linalg.lstsq(X*w[:,None],(observed1-observed2)*w,rcond=None)[0]
        near(fit[-4:],beta[-4:],1e-7)
print('129Xe: 85 grids, 45 reversal pairs, 64 phase rows and injection checks verified.')
