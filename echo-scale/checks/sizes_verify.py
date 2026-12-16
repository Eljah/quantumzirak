"""Independent check of the ion overhead, neural training grid and extrapolation metrics. Requires NumPy."""
import csv, itertools as it, math
import numpy as np
from pathlib import Path
def rows(name):
    with open(name,newline='') as f:return list(csv.DictReader(f))
def inp(k):return rows('data/sizes_'+k+'.csv')
def out(k):return rows('results/sizes_'+k+'.csv')
def match(a,b):
    assert math.isclose(float(a),float(b),abs_tol=2e-9,rel_tol=5e-9),(a,b)
for r,p in zip(out('ions'),[.855,.613,.335],strict=True):
    l=int(r['L'])
    match(r['attempts_per_retained'],1/p)
    match(r['readouts_per_retained'],l*l/(2*p))
    assert float(r['cluster_min_margin_4px_pct'])>90
    match(r['attempts_per_correct_ceiling_90pct'],1/(.90*p))
assert len(inp('grid'))==len(out('grid'))==100
for v,t in zip(inp('grid'),out('grid'),strict=True):
    y,h,z=map(float,[v['y_pt'],v['y_1e3_neg'],v['y_1e4_neg']])
    match(t['mse'],1e-3*10**((h-y)/(z-h)))
    match(100*math.sqrt(float(t['mse'])),t['rmse_pp'])
for r in out('direct'):
    a=[int(v['budget']) for v in out('grid') if v['L']==r['L'] and float(v['mse'])<=float(r['target'])]
    assert str(min(a,default='not_reached'))==r['smallest_shown']
for r in out('fit'):
    a=[v for v in inp('training') if v['target']==r['target']]
    x=np.array([float(v['L']) for v in a])
    y=np.array([float(v['y_pt']) for v in a])
    d,u=float(a[0]['y_1e3']),float(a[0]['y_1e9'])
    log_s=9+6*(u-y)/(d-u)
    t=[v for v in out('predictions') if v['target']==r['target']]
    assert len(t)==7
    if r['model']=='power':x=np.log10(x)
    def err(q,idx):
        fit=np.polyfit(x[idx],q[idx],1)
        return np.polyval(fit,x)-q
    def rms(w):return np.mean(w**2)**.5
    def next3(w):return np.array([err(w,slice(0,i))[i] for i in [4,5,6]])
    for j,step in enumerate(next3(log_s)):
        match(t[j+4][r['model']+'_forward'],10**(log_s[j+4]+step))
    match(r['rolling_rmse_log10'],rms(next3(log_s)))
    match(r['fit_rmse_log10'],rms(err(log_s,slice(None))))
    match(r['fit_drop6_rmse_log10'],rms(err(log_s,slice(1,None))[1:]))
    match(r['first5_last2_rmse_log10'],rms(err(log_s,slice(5))[5:]))
    sweep=[rms(next3(log_s+np.array(v)*6/(d-u))) for v in it.product([.2,-.2],repeat=7)]
    match(r['rolling_min_corner_log10'],min(sweep))
    match(r['rolling_max_corner_log10'],max(sweep))
print('Ion retention, 100 simulated grid points, 28 inferred requirements and 8 growth fits OK')
