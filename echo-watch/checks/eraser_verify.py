"""Independent NumPy / SciPy verification of every derived eraser row.
From module root run python checks/eraser_verify.py after the Java computation.
"""
import csv
import numpy as np
from scipy.stats import chi2
from scipy.optimize import minimize_scalar

def read(name):
    with open(name, newline='') as f:
        return list(csv.DictReader(f))

def close(a,b):
    np.testing.assert_allclose(a,b,rtol=3e-8,atol=1e-9)

source=read('data/eraser_kim.csv')
def profile(k,field='value'):
    return np.array([float(d[field]) for d in source if d['coincidence']==k])

def fit(y,t,p,omit=None):
    x=np.arange(len(y))*(.2 if len(y)==15 else .1)
    a=np.column_stack([(x-1.35)**j for j in range(p+1)]+[np.cos(x*2*np.pi/t),np.sin(x*2*np.pi/t)])
    if omit is not None:
        a,y=np.delete(a,omit,0),np.delete(y,omit)
    r=np.linalg.lstsq(a,y,rcond=None)[0]
    return r[-2]+1j*r[-1],np.sum((y-a@r)**2)

for row in read('results/eraser_fringes.csv'):
    method=row['method']
    a,b,c=[profile(n,'value_digitized' if method=='unrounded_y' else 'value') for n in ['R01','R02','R03']]
    t=float(row['period_mm'])
    k=int(row['degree'])
    w=float(row['weight_R02'])
    j=int(row['drop_index'])
    drop=None if j<0 else j
    if method in ('period_R01','period_R02','unrounded_y'):
        v=b if method=='period_R02' else a
        r=minimize_scalar(lambda p:fit(v,p,k)[1],bounds=(.64,.78),method='bounded',options={'xatol':1e-10})
        if abs(r.x-t)>.000051:raise ValueError((r.x,t))
    za,zb,zs=[fit(y,t,k,drop)[0] for y in (a,b,a+w*b)]
    zc=fit(c,t,k)[0]
    np.testing.assert_allclose([abs(za),abs(zb),abs(zs),abs(zc),abs(np.angle(za/zb,deg=True)),1-abs(zs)/(abs(za)+w*abs(zb))],
      [float(row[n]) for n in ('amp_R01','amp_R02','amp_sum','amp_R03','phase_gap_deg','suppression')],rtol=1e-8,atol=1e-7)

data=read('data/eraser_ma.csv')
for row in read('results/eraser_timing.csv'):
    k=row['metric']
    x,s=np.array([[float(d[k]),float(d['s'+k])] for d in data if d['experiment']==row['site']]).T
    w=1/(s**2+float(row['tau'])**2)
    m=np.average(x,weights=w)
    q=np.dot(w,(x-m)**2)
    close(m,float(row['mean']))
    close(q,float(row['Q']))
    np.testing.assert_allclose(chi2.sf(q,len(x)-1),float(row['p_nominal']),rtol=5e-8,atol=0)
for row in read('results/eraser_contrasts.csv'):
    k=row['metric']
    site={d['scenario']:d for d in data if d['experiment']==row['site']}
    a,b=site[row['scenario_a']],site[row['scenario_b']]
    delta=float(a[k])-float(b[k])
    s=np.sqrt(float(a['s'+k])**2+float(b['s'+k])**2+2*float(row['tau'])**2)
    close([delta,s,delta-1.96*s,delta+1.96*s],[float(row[n]) for n in ('a_minus_b','se_if_independent','lo95','hi95')])
kyiv=read("data/eraser_kyiv.csv")
def amp(y):
    theta=np.arange(21)*np.pi/10
    basis=np.column_stack((np.ones_like(theta),np.cos(theta),np.sin(theta)))
    est=np.linalg.lstsq(basis,y,rcond=None)[0]
    return np.linalg.norm(est[1:])
for r in read('results/eraser_kyiv.csv'):
    k='p0' if r['extraction']=='bar_center' else 'p0_marker'
    v=np.array([float(z[k]) for z in kyiv if (r['delay_dt'],r['phi_when_activated'])==(z['delay_dt'],z['phi_when_activated'])]).reshape(2,3,21)
    a,b=v
    vals=[amp(t) for t in (a[0],b[0],b[0]-a[0],(a[1]-a[2])/2,(b[1]-b[2])/2,b[1],b[2])]
    gap=np.abs(v[:,0]-np.clip(v[:,0],v[:,1:].min(1),v[:,1:].max(1)))
    close(vals,[float(r[j]) for j in list(r)[3:-2]])
    close([np.sum(gap>.01),gap.max()],[float(r['outside_by_gt_0p01']),float(r['max_gap'])])
print('Verified optical fringes, timing statistics, contrasts and Kyiv harmonic fits')
