"""Independent matrix reconstruction of all latency fits from Fig. 4d. Requires NumPy."""
import csv
import numpy as np
from pathlib import Path
if not __debug__: raise RuntimeError('Run without -O')
def rows(name):
    with open('results/realtime_'+name+'.csv') as f:
        return list(csv.DictReader(f))
def close(a,b,tol=1e-8):
    np.testing.assert_allclose(np.asarray(a,float),b,rtol=1e-10,atol=tol)
v=np.loadtxt('data/realtime_markers.csv',delimiter=',',skiprows=1)
assert v.shape==(100,9)
close(v[:,0],np.repeat(np.arange(10),10))
close(v[:,1],np.tile(np.arange(1,11),10))
# Invert log axes by interpolation in page coordinates.
def inv(y):
    return 10.0**np.interp(y,[v[0,8],v[0,7]],np.log10([300,20]))
x=10.0**np.interp(v[:,2],[v[0,5],v[0,6]],[3,6])
z=inv(v[:,3]).reshape(10,10)
assert np.all(np.diff(z,axis=1)>=0)
cycles=np.geomspace(1000,1e6,num=10)
assert np.max(abs(x/np.repeat(cycles,10)-1))<.00025
points=rows('points')
close([a['latency_us'] for a in points],z.ravel())
close([a['cycles_graph'] for a in points],x,.01) # clip to calibrated endpoints
close(np.median(z,axis=1),inv(v[::10,4]),.011)
dur=rows('durations')
for k,col in {'mean_us':z.mean(1),'median_us':np.median(z,axis=1),'sd_us':z.std(1,ddof=1),
              'min_us':z.min(1),'max_us':z.max(1),'bar_us':inv(v[::10,4]),
              'post_over_run_pct':100*z.mean(1)/(cycles*1.1)}.items():
    close([a[k] for a in dur],col)
close([a['nominal_run_us'] for a in dur],cycles*1.1,1e-6)
close([a['cycles_nominal'] for a in dur],cycles,1e-6)
info=rows('models');forecasts=rows('forecasts')
assert len(info)==8 and len(forecasts)==80
for row in info:
    target=row['target'];model=row['model'];group=[r for r in forecasts if (r['target'],r['model'])==(target,model)]
    data=z.mean(1) if target=='mean' else np.median(z,axis=1)
    predictor=np.log(cycles/1e3) if model=='POWER' else cycles/1e6
    X=np.column_stack([np.ones(10),predictor])
    if model=='FLAT':X=X[:,:1]
    y=data if model=='ADDITIVE' else np.log(data)
    def fit(ix):
        p=np.linalg.lstsq(X[ix],y[ix],rcond=None)[0]
        hyp=X@p
        return (p[1] if len(p)>1 else 0),hyp if model=='ADDITIVE' else np.exp(hyp)
    b,full=fit(slice(None));_,early=fit(slice(7))
    held=[];slopes=[]
    for i in range(10):
        m,arr=fit(np.arange(10)!=i)
        held.append(arr[i]);slopes.append(m)
    for k,col in {'observed_us':data,'fitted_us':full,'leave_length_out_us':held,
                  'from_first7_us':early,'leave_length_out_b':slopes}.items():
        close([a[k] for a in group],col)
    err=lambda a:np.mean(np.square((data-a)))**.5
    A=np.linalg.pinv(X)
    ci=bound=0
    if model!='FLAT':
        se=np.linalg.norm(y-X@(A@y))*np.linalg.norm(A[1])/np.sqrt(8)
        ci=2.306004135204166*se
        step=.1*np.log(15)/(v[0,7]-v[0,8])
        bound=np.abs(A[1])@(data*np.expm1(step) if model=='ADDITIVE' else np.full(10,step))
    close([row[k] for k in ['a','b','b_low','b_high','loo_b_min','loo_b_max','max_b_shift_0p1pt',
                             'fit_ratio_1m_1k','rmse_us','loo_rmse_us','last3_rmse_us']],
          [(A@y)[0],b,b-ci,b+ci,min(slopes),max(slopes),bound,full[-1]/full[0],
           err(full),err(held),np.linalg.norm(data[7:]-early[7:])/np.sqrt(3)])
print('Latency: 100 markers, 10 duration summaries, 8 models and 80 sets of predictions verified')
