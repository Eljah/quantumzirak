"""Reproduce the exploratory scan with explicit date indicators and Gram matrices."""
import csv
import numpy as np

def rows(tag):
    with open("results/bands_"+tag+".csv") as f:return list(csv.DictReader(f))
def close(x,y): np.testing.assert_allclose(np.asarray(x,float),np.asarray(y,float),atol=8e-9,rtol=1e-10)
a=np.loadtxt('data/ion_runs.csv',delimiter=',',skiprows=1,usecols=[0,1,2])
t,b,w=a[a[:,2]>0].T
t=(t-1643241600)/86400
d=np.unique(np.floor(t),return_inverse=True)[1].ravel()
n=d.max()+1
sw=np.sqrt(w)[:,None]
r=86400./86164.0905
def wave(f):
    h=2*np.pi*np.outer(t,f)
    return sw*np.c_[np.cos(h),np.sin(h)]
def pair(k):return wave(np.array([3,4])*(1+k*(r-1)))
def orth(a):return np.linalg.qr(a)[0]
def residual(q,x):return x-q@(q.T@x)
days=orth(sw*np.eye(n)[d])
base=orth(np.c_[days,wave([1,2,3,4,r,2*r])])
err=residual(base,b/sw[:,0])
target=orth(residual(days,pair(1)))
star=residual(base,target)
mirror=orth(residual(base,pair(-1)))
drift=orth(residual(base,wave([1,2,3,4])*(t[:,None]-19)))
for row,z in zip(rows('window'),[star,residual(mirror,star),residual(drift,star),residual(mirror,orth(star))],strict=True):
    s=np.linalg.svd(z,compute_uv=False)
    close([s[-1],s[0],1/s[-1]],[row[k] for k in ('min_norm','max_norm','max_error_factor')])
seed=210172 ^ 0x5DEECE66D
signs=np.ones((10000,n))
for j in range(n,signs.size):
    seed=(0x5DEECE66D*seed+11)%(1<<48)
    signs.flat[j]=1 if seed>>47 else -1
mx=np.zeros(len(signs))
for rec,k in zip(rows('scan'),[x/4 for x in range(-48,49) if x],strict=True):
    z=residual(base,pair(k))
    score=np.stack([np.bincount(d,v*err) for v in z.T],axis=1)
    u=signs@score
    v=np.sum((u@np.linalg.inv(z.T@z))*u,axis=1)
    h=(v[1:]>=v[0]).sum()
    mx=np.maximum(mx,v)
    close([k,86400/(1+k*(r-1)),v[0],h,(h+1)/10000],[rec[j] for j in ('offset','period_s','delta_rss','local_hits','local_p')])
    if k==1:fixed=v[0]
for row,s in zip(rows('max'),[mx[0],fixed],strict=True):
    h=(mx[1:]>=s).sum()
    close([s,h,(h+1)/10000],[row[k] for k in ('delta_rss','hits','p_scan')])
for row,j in zip(rows('schedule'),range(1,366),strict=True):
    a=(r-1)*np.array([3,4])*j
    g=np.abs(1-np.exp(2j*np.pi*a))
    close(list(row.values()),[j,*((a%1)*360),*g,g.min(),g.min()/np.sqrt(2),g.min()**2/np.sqrt(6)])
print('Bands: 96 periods, all sign draws, singular values and 365 dates OK')
