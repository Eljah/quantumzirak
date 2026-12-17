"""Least squares with independent design matrices, block extrapolation and phase alias checks."""
import numpy as np

def load(file,base='results'):
    return np.loadtxt(f'{base}/geo_{file}.csv',delimiter=',',skiprows=1,ndmin=2)

def close(x,y):np.testing.assert_allclose(x,y,atol=1e-7,rtol=1e-8)
def rms(v):return np.mean(v*v)**.5
def fit(x,y):return np.linalg.lstsq(x,y,rcond=None)[0]
def line(t):return np.column_stack((np.ones(len(t)),t))
def cv(x,y,n=1):
    errs=np.zeros_like(y); slopes=[]
    for k in range(0,len(y),n):
        h=np.arange(len(y))//n==k//n
        b=fit(x[~h],y[~h]);errs[h]=y[h]-x[h]@b
        slopes.append(b[-1])
    return np.sqrt(np.mean(errs**2,axis=0)),np.array(slopes)

nv=load('nv','data').reshape(7,5,4)
for series,row in zip(nv,load('nv_fit')):
    delta,t,y,ref=series.T
    t=t/1e3;c,b=fit(line(t),y)
    r,s=cv(line(t),y)
    close([delta[0],c,b/360,ref[0],cv(line(t)[:,:1],y)[0],r,cv(line(1/t),y)[0],
           cv(t[:,None],y)[0],min(s)/360,max(s)/360],row)
assert len(nv)==7 and np.all(abs(np.diff(nv[:,:,2],axis=1))<180)
for j,row in enumerate(load('stark')):
    sel=np.arange(7)!=j-1
    x=line(nv[sel,0,0]);y=load('nv_fit')[sel,2]
    b=fit(x,y);close([j,*b,rms(y-x@b)],row)
p=load('echo','data').reshape(40,36,4)
t=p[:,0,0];g=np.pi*(.2-2.4*(p[:,:,2]+.5)/247)
assert (p[:,:,2]==246).sum()==25 and (p[:,:35,2]<246).all()
assert abs(np.diff(g,axis=0)).max()<np.pi
J,mp,pm=load('marks','data').T
sel=J<35
J,pm=J[sel].astype(int),pm[sel]*np.pi
S=2*np.pi*(1-np.cos(np.arange(35)*np.pi/100))
for i,row in enumerate(load('slices')):
    c,b=fit(line(S),g[i,:35])
    close([t[i],1000/t[i],rms(g[i,J]-pm),-b,c,np.mean(g[i,:35]+2*S)],row)
assert t[load('slices')[:,2].argmin()]==30
by=load('angles')
for a,b,k,nt,r0,ri,rf,win in load('blocks'):
    y=g[:,int(a):int(b)+1]
    e=np.array([cv(x,y,int(k))[0] for x in (line(t)[:,:1],line(t),line(1000/t))])*1000
    close([y.size,*map(rms,e),(e[0]>e[1]).sum()],[nt,r0,ri,rf,win])
    if b==34:
        q=by[by[:,3]==k];close(q[:,4:].T,e)
        close(q[:,2],1000*fit(line(t),y)[1])
# With a uniform 200 ns interval a 5 MHz difference adds an integer number of cycles.
close(np.exp(2j*np.pi*5*nv[:,:,1]*1e-3),np.ones((7,5)))
print('GEO: 35 NV phases, 1,440 STA cells, 29 unsaturated same-section markers, 12 blocked predictions checked')
