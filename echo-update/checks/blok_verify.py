"""Validate Blok with direct quantum instruments and independent bounded fits."""
import csv
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares


def read(p):
    with Path(p + '.csv').open() as f:
        return list(csv.DictReader(f))


def array(rows, fields):
    return np.array([[float(r[k]) for k in fields.split()] for r in rows])


def verify(x, y, tol=1e-7):
    np.testing.assert_allclose(x,y,rtol=0.,atol=tol)


# All three instruments have identical effects on an arbitrary state.
I=np.eye(2)
Z=np.diag([1.,-1.])
X=np.array([[0.,1.],[1.,0.]])
rho=(I+X)/2
for deg in [5,16,45]:
    s=np.sin(np.deg2rad(deg))
    maps=[]
    for label,v in [('partial',np.cos(np.deg2rad(deg))),('random_projective',1-s),('erased',0)]:
        cond=[]
        for b in [1,-1]:
            proj=(I+b*Z)/2
            effect=(I+b*s*Z)/2
            if label=='partial':
                kraus=[np.sqrt(effect)]
            elif label=='random_projective':
                kraus=[np.sqrt(s)*proj, np.sqrt((1-s)/2)*I]
            else:
                kraus=[np.sqrt((1+b*s*t)/2)*(I+t*Z)/2 for t in [1,-1]]
            verify(sum(K.T@K for K in kraus),effect)
            cond.append(sum(K@rho@K.T for K in kraus))
        for phi in np.linspace(0,np.pi,65):
            q=(I+Z*np.cos(phi)-X*np.sin(phi))/2
            plus,minus=[np.trace(q@m) for m in cond]
            verify((plus-minus)/((plus+minus)*s),np.cos(phi)/(1-v*np.sin(phi)))


theta,idx,phi,y,e=array(read('data/blok_weak'),'theta_deg index phi_deg weak bar').T
idx=idx.astype(int)
group=np.searchsorted([5,16,45],theta)
fit=read('results/blok_fit')
assert len(fit)==45
replay=read('results/blok_pred')
assert len(replay)==234
for r in fit:
    weights=1/e if r['weights']=='bar' else np.ones(len(y))
    L=int(r['limit_deg'])
    gfree=r['damping']=='free' and r['model']!='erased'
    m=r['model']
    vis={'erased':0., 'random_projective':1-np.sin(np.deg2rad(theta)),
         'partial':np.cos(np.deg2rad(theta))}[m]
    tr=np.ones(len(y),dtype=bool) if r['train']=='all' else idx%2==(1 if r['train']=='odd' else 0)
    te=tr if tr.all() else ~tr
    def pred(delta,g):
        ang=np.deg2rad(phi+delta)
        b=np.cos(ang)/(1-vis*g*np.sin(ang))
        A=(np.eye(3)[group,:,None]*np.stack([b,np.ones_like(b)],1)[:,None,:]).reshape(len(y),6)
        c=np.linalg.lstsq((weights[:,None]*A)[tr],(y*weights)[tr],rcond=None)[0]
        return A@c,c
    p,c=pred(float(r['delta_deg']),float(r['g']))
    verify(c,array([r],'scale5 bias5 scale16 bias16 scale45 bias45')[0],2e-7)
    loss=((y-p)*weights)**2
    verify([loss[tr].sum(),tr.sum(),loss[te].sum(),te.sum(),np.mean((y-p)[te]**2)**.5],
        array([r],'sse_train n_train sse_test n_test rmse_test')[0],2e-5)
    if r['weights']=='bar' and L==10 and r['damping']=='free':
        out=array([v for v in replay if v['model']==m],'theta_deg index phi_deg weak bar main holdout')
        verify(out[:,:5],np.stack([theta,idx,phi,y,e],1))
        verify(out[te,5 if tr.all() else 6],p[te],2e-6)

    # Multi-start SciPy profile least squares, using independent SVD for nuisance coefficients.
    def residual(z):
        p,_=pred(z[0] if L else 0,z[-1] if gfree else 1)
        return (weights*(y-p))[tr]
    starts=[([] if L==0 else [d])+([g] if gfree else [])
            for d in ([-.65*L,0,.5*L] if L else [0]) for g in ([.95,.999] if gfree else [1])]
    lo=([-L] if L else [])+([0.] if gfree else [])
    hi=([ L] if L else [])+([1.] if gfree else [])
    if lo:
        opt=min(2*least_squares(residual,z,bounds=(lo,hi),ftol=1e-12,xtol=1e-12,gtol=1e-12).cost for z in starts)
        verify(opt,loss[tr].sum(),.0001)

readout=read("data/blok_readout")
fb=read('results/blok_feedback')
stop=read('results/blok_stop')
assert len(fb)==len(stop)==10
def obs(chan):
    return array([r for r in readout if r['channel']==chan],'time_us p').T
t,p=obs('single')
a=obs('adaptive')[1]
f=obs('fidelity')[1]
s=np.sin(np.deg2rad(20))
u=1-(1-p)**2
verify(array(fb,'time_us single adaptive fidelity gain pred_independent pred_correlated pred_39deg pred_perfectbit').T,
       [t,p,a,f,a-p,u,u-2*p*p*s*s/(1+s*s),u-p*p*s*np.sin(np.deg2rad(39)),2*p*(1-p)])
tt,cc=obs('conventional')
dd=obs('dynamic')[1]
verify(array(stop,'time_us conventional dynamic gain').T,[tt,cc,dd,dd-cc])
print("Blok: instruments, 45 fits, 234 held-out predictions, readout and feedback verified")
