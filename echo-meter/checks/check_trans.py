"""Independent numerical checks for all Heinsoo Fig. 7 outputs."""
import csv
from pathlib import Path
import numpy as np
from scipy.optimize import curve_fit

def read(name, path='data'):
    with Path(path, 'trans_'+name+'.csv').open() as f:
        return list(csv.DictReader(f))

def check(x,y,atol=1e-7):
    np.testing.assert_allclose(np.asarray(x,float),np.asarray(y,float),rtol=1.e-8,atol=atol)

axis=read('axes')[0]
pts=read('points')
assert len(pts)==51
x=np.array([float(r['amplitude_pct'])/100 for r in pts])
y=np.array([float(r['y']) for r in pts])
cal=[float(axis[k]) for k in ['c100','c97','c94']]
check(cal[1],(cal[0]+cal[-1])/2,1.e-6)
c=np.interp(y,[cal[0]-100,cal[0],cal[2],cal[2]+100],
            [1+6/(cal[2]-cal[0]),1,.94,.94-6/(cal[2]-cal[0])])
curves=read('curves','results')
check(c,[p['contrast'] for p in curves])
check(c/c[0],[p['normalized_to_zero'] for p in curves])

def fit(keep):
    return curve_fit(lambda x,a,k:a*np.exp(-k*x*x),x[keep],c[keep],
                     p0=[1,.02],jac=lambda x,a,k:np.stack((np.exp(-k*x*x),-a*x*x*np.exp(-k*x*x)),axis=1))
(a,k),cov=fit(x>=0)
model=a*np.exp(-k*x*x)
check(model,[p['model'] for p in curves])
check(c-model,[p['residual'] for p in curves])
summary=read('summary','results')[0]
check([c[25]/c[0]*100,a,k,np.sqrt(cov[1,1]),100*np.exp(-k)],
      [summary[m] for m in ('raw_retained_pct','fit_c0','fit_k','fit_k_se_local','fit_retained_pct')],3e-6)
conv=2*np.pi*80*1e-6
check(k/conv,summary['fit_rate_khz'],1.e-4)

def regress(name,keep):
    z=x[keep]
    ls=np.log(c[keep])
    s=-(z>=1).astype(float)
    design=np.column_stack([np.ones_like(z)]+{
      'constant':[], 'abrupt':[s], 'linear':[-z], 'quadratic':[-z**2],
      'quartic':[-z**2,-z**4], 'quadratic_step':[-z**2,s],
      'quartic_step':[-z**2,-z**4,s]}[name])
    coeff=np.linalg.lstsq(design,ls,rcond=None)[0]
    res=ls-design@coeff
    errors=[]
    for j in range(len(ls)):
        use=np.arange(len(ls))!=j
        fitted=np.linalg.lstsq(design[use],ls[use],rcond=None)[0]
        errors.append(ls[j]-design[j]@fitted)
    se=np.sqrt(np.sum((np.linalg.pinv(design)*errors)**2,axis=1))
    return coeff,se,np.sqrt(np.mean(np.square(errors))),res@res
for r in read('fits','results'):
    beta,se,loo,rss=regress(r['log_model'],x>=0)
    keys=['intercept','beta1','beta2'][:len(beta)]
    check(beta,[r[m] for m in keys])
    check(se,[r['hc3_se_'+m] for m in keys])
    check([loo,rss],[r['loo_rmse_log'],r['rss_log']])
for r in read('sensitivity','results'):
    keep=x!=int(r['omitted_pct'])/100
    if r['fit']=='nls':
        (_,k),cov=fit(keep)
        check([k,100*(1-np.exp(-k))],[r['k'],r['loss_pct']],3.e-6)
    else:
        beta,se,_,_=regress(r['fit'],keep)
        check(100*(1-np.exp(-beta[-1]+np.array([0,1,-1])*1.96*se[-1])),
              [r['step_pct'],r['step_lo_pct'],r['step_hi_pct']])
def rate(h):
    return 10**(6*(float(axis['khz_1'])-float(h))/(float(axis['khz_0p001'])-float(axis['khz_1000'])))
rates=[]
matrix=read('matrix','results')
assert len(matrix)==25
for b,o in zip(read('bars'),matrix,strict=True):
    assert b['drive']==o['drive'] and b['spectator']==o['spectator']
    r=rate(b['bar_y'])
    retention=100*np.exp(-conv*r)
    check([r,rate(b['fit_model_y']),retention,100-retention,(100-retention)/2],
          [o[m] for m in ['rate_over_2pi_khz','model_over_2pi_khz','retained_pct','loss_pct','phase_flip_pct']])
    if o['status']=='core':
        rates.append([100-retention,100*(1-np.exp(-conv*rate(b['whisker_top_y'])))])
assert len(rates)==12
check([min(r[0] for r in rates),max(r[0] for r in rates),min(r[1] for r in rates)],
    [summary[k] for k in ['min_loss_pct','max_loss_pct','min_upper_whisker_loss_pct']])
print("Trans: 51 points, 25 pairs, 6 regression models with direct leave-one-out, 12 sensitivity fits OK")
