"""Independent NumPy/SciPy checks of the Ca+ harmonic estimates. Start in the module root."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from scipy.stats import f as fisher
import csv
def read(filename):
    with open(filename+'.csv', encoding='utf-8') as stream:return list(csv.DictReader(stream))
def eq(a,b):
    np.testing.assert_allclose(a,b,atol=2e-8,rtol=5e-9)
markers=read('data/ion_markers')
ticks=read('data/ion_ticks')
def calibration(ends=False):
    def axis(key,measure):
        rows=[r for r in ticks if r['axis']==key]
        if ends:rows=[rows[0],rows[-1]]
        slope,offset=np.polyfit([float(r['value']) for r in rows],[float(r['point']) for r in rows],1)
        px=np.array([float(r[measure]) for r in markers])
        return (px-offset)/slope,abs(.15/slope)
    angles,da=axis('deg','x_pt')
    freqs,df=axis('Hz','y_pt')
    return angles,freqs,da,df
x,y,dx,dy=calibration()
n=len(x)
assert n==7 and len(ticks)==13
def basis(a):
    p=np.deg2rad(2*a)
    return np.stack((np.ones_like(a),np.cos(p),np.sin(p),np.cos(2*p),np.sin(2*p)),axis=-1)
def fit(x,y):
    v=basis(x)
    def compute(k):
        m=v[:,:k]
        b=np.linalg.lstsq(m,y,rcond=None)[0]
        res=y-m@b
        return b,res,res@res
    u,r,l=compute(3)
    b,s,h=compute(5)
    d=len(y)-5
    F=(l-h)*d/(2*h)
    p=fisher.sf(F,2,d)
    pinv=np.linalg.pinv(v)[3:]
    cov=pinv@pinv.T*h/d
    rad=np.sqrt(np.linalg.eigvalsh(cov)[1]*2*fisher.ppf(.95,2,d))
    amp=np.linalg.norm(b[3:])
    stats=[len(y),d,*u,np.linalg.norm(u[1:]),np.degrees(np.arctan2(u[2],u[1]))/2,*b,amp,l,h,F,p,
           cov[0,0],cov[0,1],cov[1,1],rad,rad+amp]
    return stats,b,r,s
_,b,r,s=fit(x,y)
# Solve directly for the coefficients of a first-order perturbation in angle.
mat=np.array([[b[1],b[2]],[b[2],-b[1]]])
distortion=np.linalg.solve(mat,b[3:])
deltas=np.rad2deg(basis(x)[:,[2,1]]@distortion)
for i,row in enumerate(read('results/ion_scan')):
    eq([float(a) for a in row.values()],[int(markers[i]['path']),x[i],y[i],y[i]-r[i],y[i]-s[i],r[i],s[i],deltas[i]])
scenarios={'main':(x,y),'common_3deg':(x+3,y),'end_ticks':calibration(True)[:2],'calibration_example':(x+deltas,y)}
for i,row in enumerate(markers):scenarios['drop_'+row['path']]=np.delete(x,i),np.delete(y,i)
for r0 in read('results/ion_fit'):
    stat,*_=fit(*scenarios.pop(r0.pop('case')))
    eq([float(a) for a in r0.values()],stat)
assert not scenarios
def batch_eval(a,f):
    z=basis(a)
    def regression(k):
        m=z[:,:,:k]
        b=(np.linalg.pinv(m)@f[:,:,None])
        rss=np.sum((m@b-f[:,:,None])**2,axis=(1,2))
        return b[:,:,0],rss
    _,rss0=regression(3)
    bet,rss1=regression(5)
    amp=np.linalg.norm(bet[:,3:],axis=1)
    p=fisher.sf((rss0-rss1)/rss1,2,2)
    return len(amp),amp.min(),amp.max(),p.min(),p.max(),int(np.sum(p<.05))
total=0
rows=read('results/ion_corners')
assert len(rows)==7
for row,(a,f) in zip(rows,[(dx,dy)]+[(a,0.) for a in [.01,.05,.1,.25,.5,1.]]):
    mode=row.pop('mode')
    assert mode==('plot_grid' if f else 'angle')
    width=n if not f else 2*n
    bits=np.arange(1<<width)[:,None]
    signs=2*((bits>>np.arange(width))&1)-1
    result=batch_eval(x+signs[:,:n]*a,y+signs[:,-n:]*f)
    total+=result[0]
    eq([float(v) for v in row.values()],[a,f,*result])
print(f'Roos: seven points, 11 models, {total} perturbation patterns verified. Distortion example {np.linalg.norm(np.rad2deg(distortion)):.7f} deg.')

# Independently enumerate candidate multisets and use Schur complements of the information matrix.
import itertools
def risk(G):
    a=G[..., :3, :3]
    c=G[..., :3, 3:]
    d=G[..., 3:, 3:]
    s=d-c.swapaxes(-1,-2)@np.linalg.solve(a,c)
    return 1/np.sqrt(np.linalg.eigvalsh(s)[...,0])
def select(pool,k):
    iterator=itertools.combinations_with_replacement(range(len(pool)),k)
    z=basis(pool)
    increments=z[:,:,None]*z[:,None,:]
    G=basis(x).T@basis(x)
    best=np.inf
    count=0
    while batch:=list(itertools.islice(iterator,16384)):
        count+=len(batch)
        v=G+np.sum(increments[np.array(batch)],axis=1)
        se=risk(v)
        i=int(np.argmin(se))
        if se[i]<best-1e-12:
            choice=pool[np.asarray(batch[i])]
            best=se[i]
    return count,choice,risk(G),best
grids={'repeat':x,'arc_117':np.arange(118.),'plane':np.arange(180.)}
reps={}
rows=read('results/ion_design')
assert len(rows)==9
total=0
for row in rows:
    pool=row.pop('pool')
    k=int(row.pop('added'))
    count,choice,base,best=select(grids[pool],k)
    if pool=='repeat':reps[k]=best
    eq([float(a) for a in row.values() if a],[count,*choice,base,best,base/best,reps[k]/best])
    total+=count
print('Roos: checked',total,'candidate designs in three search domains by direct information matrices.')
