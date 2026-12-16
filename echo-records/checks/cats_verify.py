"""Numerical cross-check of records.Cats against stored sufficient statistics."""
import numpy as np
from scipy.optimize import brentq
from scipy.special import entr,rel_entr

if not __debug__:
    raise RuntimeError("Enable Python assertions")

def data(name):
    return np.loadtxt("data/cats_"+name+".csv",delimiter=",",skiprows=1,dtype=int)
def table(name):
    return np.loadtxt("results/cats_"+name+".csv",delimiter=",",skiprows=1,ndmin=2)
def close(x,y):
    np.testing.assert_allclose(x,y,rtol=0,atol=8e-10)
def h(x):
    return (entr(x)+entr(1-x))/np.log(2.)
def limits(p):
    def f(q):
        return rel_entr(p,q)+rel_entr(1-p,1-q)-np.log(2*5050/.025)/40000
    return brentq(f,1e-11,p),brentq(f,p,1-1e-11)

b=np.zeros(100)
info=np.zeros((100,100))
error=np.zeros((100,100))
for i,j,*v in data("pairs"):
    p=np.asarray(v).reshape(2,2)/40000
    x=p.sum(axis=1);y=p.sum(axis=0)
    b[i],b[j]=x[1],y[1]
    info[i,j]=info[j,i]=rel_entr(p,np.outer(x,y)).sum()/np.log(2)
    error[i,j]=error[j,i]=p[0,1]+p[1,0]
lo,hi=np.zeros_like(error),np.zeros_like(error)
for i,j in zip(*np.triu_indices(100,1)):
    lo[i,j],hi[i,j]=limits(error[i,j])
lo+=lo.T;hi+=hi.T
l,u=np.array([limits(p)for p in b]).T
lower=np.maximum(0,np.minimum(h(l),h(u))[:,None]-h(hi))
np.fill_diagonal(lower,0)
close(table("left"),np.stack([np.arange(1,100),error[0,1:],lo[0,1:],hi[0,1:],info[0,1:],lower[0,1:]],axis=1))
r=[np.arange(100),b,l,u,h(b)]
for cut in (.1,.2,.25):
    r.extend([(a<=cut).sum(1)-1 for a in (error,hi,lo)])
r.extend([(a>.5).sum(1) for a in (info,lower)])
close(table("references"),np.stack(r,axis=1))
raw=data("plus")[:,1:]/5000-1
f=np.fft.rfft(raw,axis=0)/101
f[[0,-1]]/=2
a=f.mean(axis=1)
close(table("harmonics"),np.stack([np.arange(102),a.real,a.imag,abs(a)],axis=1))
close(table("masks"),np.stack([np.arange(30),f[100].real,f[100].imag,abs(f[100])],axis=1))
r=np.sqrt(np.log(160)*4/60600000)
z=np.abs([a[100].real,a[100].imag])
w=data("weight")[:,1]
pop=(w[0]+w[-1])/40000
close(table("global")[0],[40000,60600000,w[0],w[-1],pop,abs(a[100]),r,
      np.linalg.norm(z-r),np.linalg.norm(z+r),min(abs(f[100])),max(abs(f[100])),(pop+abs(a[100]))/2])
assert np.all(z>r)
print("Kingston OK. Maximum number of records with >0.5 bit by simultaneous Fano bound:",max((lower>.5).sum(1)))
