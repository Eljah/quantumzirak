"""Independent D2O grouped fits by least squares, held-out groups and P4 controls."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import csv,itertools
import numpy as np
from scipy.special import eval_legendre
from scipy.stats import f
def read(s):
    with open(s+'.csv') as stream:return list(csv.DictReader(stream))
def check(row,**vals):
    for k,v in vals.items():
        assert np.isclose(float(row[k]),v,rtol=2e-7,atol=1e-9),(k,row[k],v)
def axis(key):
    a=np.array([[float(row[k]) for k in ('x_px','y_px','level')] for row in read('data/vas_ticks') if row['axis']==key])
    return np.linalg.lstsq(np.c_[np.ones(len(a)),a[:,:2]],a[:,2],rcond=None)[0]
def P(n,ang):return eval_legendre(n,np.cos(np.deg2rad(ang)))
T=axis('angle');R=axis('ratio')
raw=read('data/vas_marks')
U=np.array([[1,float(r['x_px']),.5*(float(r['y_top_px'])+float(r['y_bottom_px']))] for r in raw])
dy=np.array([.5*(float(r['y_bottom_px'])-float(r['y_top_px'])) for r in raw])
scale=np.array([dict(B=1.,D=-1.,C=-2.,F=np.nan)[r['branch']] for r in raw])
group=np.array([float(r['group']) for r in raw])
for r,t,v,m in zip(read('results/vas_points'),U@T,U@R,scale):
    check(r,angle_deg=t,ratio=v,p2=P(2,t),p4=P(4,t))
    if np.isfinite(m):check(r,scale=m,normalized_ratio=v/m)
def calc(X,y):
    n=len(X);a=np.linalg.lstsq(X[:,:2],y,rcond=None)[0];b=np.linalg.lstsq(X,y,rcond=None)[0]
    s2=np.sum((X[:,:2]@a-y)**2);s4=np.sum((X@b-y)**2)
    stat=(s2/s4-1)*(n-3)
    return dict(c4=b[2],F=stat,p_nominal=f.sf(stat,1,n-3),intercept2=a[0],b2=a[1],intercept24=b[0],b24=b[1],rmse2=np.sqrt(s2/n),rmse24=np.sqrt(s4/n))
for row in read('results/vas_models'):
    mode,which=row['model'].split('_')
    ix=[r['branch'] in which for r in raw]
    t=U[ix]@T;y=U[ix]@R;g=group[ix]
    X=np.c_[np.ones(len(t)),P(2,t),P(4,t)]
    if mode=='normalized':y=y/scale[ix]
    if mode=='physical':X=X*scale[ix,None]
    values=calc(X,y)
    mods=[]
    e2=e4=0
    for k in np.unique(g):
        tr=g!=k;z=calc(X[tr],y[tr]);mods.append(z)
        e2+=np.sum((X[~tr,:2]@[z['intercept2'],z['b2']]-y[~tr])**2)
        e4+=np.sum((X[~tr]@[z['intercept24'],z['b24'],z['c4']]-y[~tr])**2)
    for k,m in [('p','p_nominal'),('c4','c4')]:
        for name,fn in [('min',min),('max',max)]:values[f'{name}_{k}_drop']=fn(z[m] for z in mods)
    check(row,**values,cv2=np.sqrt(e2/len(y)),cv24=np.sqrt(e4/len(y)),angles=len(mods),n=len(y))
for row,inc in zip(read('results/vas_corners'),[3,dy[:11],dy[:11]+3]):
    u=U[None,:11,:]+np.array(list(itertools.product([-1.,1.],repeat=11)))[:,:,None]*np.array([0,0,1])*np.broadcast_to(inc,(11,))[:,None]
    t=u@T;y=u@R
    x=np.stack([np.ones_like(t),P(2,t),P(4,t)],axis=-1)
    def rss(z):
        b=np.linalg.pinv(z)@y[:,:,None]
        return np.sum((z@b-y[:,:,None])**2,axis=1),b[:, -1,0]
    s2,_=rss(x[:,:,:2]);s4,c=rss(x)
    p=f.sf(8*(s2/s4-1),1,8)
    check(row,p_min=p.min(),p_max=p.max(),c4_min=c.min(),c4_max=c.max(),nominal_below_005=int((p<.05).sum()))
for r,v in zip(read('results/vas_das'),read('data/vas_das')):
    ang=np.array([float(v[x]) for x in ['first_deg','second_deg']])
    check(r,p2_mean=np.mean(P(2,ang)),p4_mean=np.mean(P(4,ang)))
print('VAS: 25 digitized groups, 8 angular models, grouped deletion, 6144 sensitivity cases and 3 DAS geometries checked.')
