"""Verify all six tables using independent NumPy/SciPy fits and numerical integration."""
import csv
from datetime import date
from itertools import product
from pathlib import Path
import numpy as np
from scipy.linalg import eigvalsh
from scipy.special import roots_legendre
from scipy.stats import chi2

def load(name, directory='results'):
    with Path(directory,name+'.csv').open() as f:
        return list(csv.DictReader(f))
def check(row,names,values):
    np.testing.assert_allclose([float(row[j]) for j in names.split()], values,atol=1.e-8,rtol=2.e-10)

obs=load('spin','data')
days=np.array([(date.fromisoformat(p['mean_date'])-date(2000,3,20)).days for p in obs])
z=np.exp(-2j*np.pi*days/365.2422)
y=np.array([[p['x_nhz'],p['y_nhz']] for p in obs],float).ravel()
s=np.array([[p['x_se_nhz'],p['y_se_nhz']] for p in obs],float).ravel()
Z={'K':np.ones_like(z),'S':z,'M':z.conj()}
summary=load('spin_models')
coefs=load('spin_fit')
loo=load('spin_holdout')
tests=load('spin_tests')
assert (len(summary),len(coefs),len(loo),len(tests))==(8,12,32,7)
q={}
signs={}
for r in summary:
    model=r['model']
    B=np.column_stack([(f*Z[k]).view(float) for k in model if k!='0' for f in (1,1j)]) if model!='0' else np.empty((8,0))
    A=B/s[:,None]
    b=y/s
    a=np.linalg.pinv(A)
    p=a@b
    se=np.linalg.norm(a,axis=1)
    q[model]=np.sum((A@p-b)**2)
    probs=[]
    for h in product([-1,1],repeat=4):
        d=b*np.repeat(h,2)
        probs.append(np.sum((A@(a@d)-d)**2)<=q[model]+1e-8)
    signs[model]=np.mean(probs)
    for t in coefs:
        if t['model']!=model: continue
        j=2*model.index(t['term'])
        check(t,'x_nhz se_x_nhz y_nhz se_y_nhz',[p[j],se[j],p[j+1],se[j+1]])
    errs=[]
    for j,o in enumerate(obs):
        ii=(np.arange(8)//2==j)
        forecast=B[ii]@np.linalg.lstsq(A[~ii],b[~ii],rcond=None)[0]
        err=np.sum(((y[ii]-forecast)/s[ii])**2)
        t,=[t for t in loo if t['model']==model and t['excluded']==o['mean_date']]
        check(t,'phase_degrees predicted_x_nhz predicted_y_nhz normalized_sse',[days[j]*360/365.2422,*forecast,err])
        errs.append(err)
    check(r,'dof chi2 loo_rms_normalized',[8-len(p),q[model],np.sqrt(sum(errs)/8)])
for t in tests:
    base,full=t['base'],t['full']
    df=2*(len(full)-len(base.replace('0','')))
    d=q[base]-q[full]
    pv=chi2.sf(d,df)
    check(t,'delta_chi2 added_df p_gaussian',[d,df,pv])
    if base=='0':
        check(t,'p_bonferroni_three p_sign_flip',[min(1,3*pv),signs[full]])

data=load('spin_ill','data')
out=load('spin_ill')
assert len(data)==63 and len(out)==80
for v in ('bars','equal','drawn','drop_clipped'):
    for m in range(1,5):
        r={}
        for channel,sign in [('plus',1),('minus',-1),('zero',0)]:
            rows=[p for p in data if int(p['electric_sign'])==sign and not (v=='drop_clipped' and int(p['clipped_end']))]
            hour=[float(p['hour_drawn' if v=='drawn' else 'hour_center']) for p in rows]
            sigma=np.array([1 if v=='equal' else float(p['bar_ppm']) for p in rows])
            f=np.array([float(p['ratio_axis_ppm']) for p in rows])
            phi=np.exp(2j*np.pi*m*np.array(hour)/24)
            A=np.column_stack([phi.real,phi.imag,np.ones(len(phi))])/sigma[:,None]
            r[channel]=np.linalg.lstsq(A,f/sigma,rcond=None)[0][:2]
            np.testing.assert_allclose(np.linalg.lstsq(A,(f+12)/sigma,rcond=None)[0][:2],r[channel],atol=1e-12)
        r['even']=(r['plus']+r['minus'])/2
        r['odd']=(r['plus']-r['minus'])/2
        for channel,u in r.items():
            t,=[t for t in out if t['variant']==v and t['channel']==channel and int(t['harmonic'])==m]
            check(t,'cos_ppm sin_ppm amplitude_ppm',[*u,np.linalg.norm(u)])
nodes,weight=roots_legendre(320)
hours=(nodes+1)*5.6/2
window=load('spin_window')
assert len(window)==4
for r in window:
    m=int(r['harmonic'])
    def columns(f):
        v=np.exp(2j*np.pi*m*f*hours)
        A=np.column_stack((v.real,v.imag))
        return np.sqrt(weight[:,None])*(A-np.average(A,axis=0,weights=weight))
    sun=columns(1)
    sky=columns(1+1/365.2422)
    resid=sky-sun@np.linalg.lstsq(sun,sky,rcond=None)[0]
    v=np.sqrt(eigvalsh(resid.T@resid,sky.T@sky))
    check(r,'duration_days phase_slip_degrees fraction_min fraction_max max_noise_factor',[5.6,360*m*5.6/365.2422,*v,1/v[0]])
print('Verified 4 maser pairs, 63 ILL bins, six results tables')
