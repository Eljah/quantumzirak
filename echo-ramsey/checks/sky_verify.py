"""Independent direct-time cube predictions and fits using SVD and differential evolution."""
import csv
from pathlib import Path
import numpy as np
from scipy.optimize import differential_evolution, minimize
from scipy.spatial.transform import Rotation

def read(path):
    with open(path) as f:
        return list(csv.DictReader(f))

def check(a,b,tol=2e-8):
    np.testing.assert_allclose(np.array(a,float),np.array(b,float),atol=tol,rtol=1e-10)

raw=read('data/ion_runs.csv')
t,b,n=np.array([(int(a['unix_s']),int(a['bright']),int(a['valid'])) for a in raw if int(a['valid'])],float).T
t-=1643241600
area=np.deg2rad(102.1)
def sphere(theta):
    return np.array([np.sin(area)*np.cos(theta),np.sin(area)*np.sin(theta),np.cos(area)*np.ones_like(theta)])

def waves(theta):
    return np.array([f(theta*j) for j in range(1,5) for f in [np.cos,np.sin]]).T

def transform(matrix,theta):
    return np.sum((matrix@sphere(theta))**4,axis=-2)-0.6

def energy(x):
    return (x*x).sum()

split=(t<19*86400)
idmap={'all':np.ones(t.shape,bool),'early':split,'late':~split}
def build(label):
    flag=idmap[label]
    u=t[flag]
    d,idx=np.unique(u//86400,return_inverse=True)
    idx=idx.ravel()
    w=n[flag]**.5
    b0=np.c_[np.eye(len(d))[idx],waves(2*np.pi*u/86400)]*w[:,None]
    a0=2*np.pi*u/86164.0905
    z=waves(a0)*w[:,None]
    y=b[flag]/w
    return len(d),w,b0,a0,z,y

def proj(des,v):
    return v-des@np.linalg.lstsq(des,v,rcond=None)[0]

ang=np.arange(32)*2*np.pi/32
def coeff(matrix):
    return transform(matrix,ang)@waves(ang)/16

def best(g,h):
    def loss(x):
        # Extrinsic XYZ angles, independent of the Java Euler chart
        v=coeff(Rotation.from_euler('xyz',np.atleast_2d(x).T if x.ndim>1 else x).as_matrix())
        return -(v@h)**2/np.sum((v@g)*v,axis=-1)
    ans=[]
    for seed in (771,1402):
        sol=differential_evolution(loss,[(-np.pi,np.pi)]*3,seed=seed,tol=1e-9,
              popsize=20,maxiter=125,updating='deferred',vectorized=True,polish=False)
        ans.append(minimize(loss,sol.x,method='BFGS',tol=1e-9).fun)
    return -min(ans)

fits=read('results/sky_fit.csv')
assert [(f['train'],f['test']) for f in fits]==[('all','all'),('early','late'),('late','early')]
all_waves=read('results/sky_waves.csv')
grids=read('results/sky_search.csv')
assert len(all_waves)==12 and len(grids)==6
for row in fits:
    train=row['train']
    rot=Rotation.from_euler('ZYZ',[float(row[k+'_rad']) for k in ['alpha','beta','gamma']]).as_matrix()
    days,w,base,u,z,y=build(train)
    check([days,len(y),sum(w*w)],[row['train_dates'],row['train_rows'],row['train_cycles']])
    v=transform(rot,u)*w
    coeffs=coeff(rot)
    check(v-z@coeffs,(v-z@coeffs)[0]*w/w[0],1e-9)
    scale=np.linalg.lstsq(np.c_[base,v],y,rcond=None)[0][-1]
    free=np.linalg.lstsq(np.c_[base,z],y,rcond=None)[0][-8:]
    check(scale,row['scale'])
    err=proj(base,y)
    gain=energy(err)-energy(proj(base,y-v*scale))
    check([gain,energy(err)-energy(proj(base,y-z@free))],[row['fit_drop_cube'],row['fit_drop_free']])
    stripped=proj(base,z)
    g,h=stripped.T@stripped,stripped.T@err
    independent=best(g,h)
    check(gain,independent,1e-6)
    searches=[a for a in grids if a['train']==train]
    assert len(searches)==2 and all(float(x['grid_best'])<=gain+1e-9 for x in searches)
    check([x['refined_best'] for x in searches],gain)
    wc=[r for r in all_waves if r['train']==train]
    assert len(wc)==4
    for tag,a in [('free',free),('cube',scale*coeffs)]:
        v2=a.reshape(4,2)
        check([[q[tag+'_'+k] for k in ['cos','sin','amplitude']] for q in wc],np.c_[v2,np.linalg.norm(v2,axis=1)])
    # Use actual observation times, not reconstructed Fourier coefficients, for prediction.
    days,w,base,u,z,y=build(row['test'])
    check([days,len(w),sum(w*w)],[row['test_dates'],row['test_rows'],row['test_cycles']])
    for tag,v in [('null',0),('free',z@free),('cube',w*transform(rot,u)*scale)]:
        ss=energy(proj(base,y-v))
        check([ss,np.sqrt(ss/(w@w))],[row['rss_'+tag],row['rmse_'+tag]])
    print(f'Sky: {train} drop {gain:.8f}, independent {independent:.8f}, forecasts OK')
