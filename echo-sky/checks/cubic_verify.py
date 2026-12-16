"""Independent least-squares, covariance and geometric checks of sky.Cubic."""
import os
for n in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[n]='1'

import csv
import numpy as np
from scipy.stats import chi2

def raw(path):
    with open(path,encoding='utf-8') as f:
        return list(csv.DictReader(f))

def read(name):
    return raw('results/cubic_'+name+'.csv')

def close(u,v):
    np.testing.assert_allclose(u,v,atol=3e-8,rtol=1e-9)

def scale(label,points):
    ticks=[r for r in raw('data/optical_ticks.csv') if r['axis']==label]
    slope,start=np.polyfit([float(v['value']) for v in ticks],
                           [float(v['coordinate_pt']) for v in ticks],1)
    return (np.asarray(points)-start)/slope

r=raw('data/optical_bins.csv')
t=scale('h',[float(v['x_pt']) for v in r])
y=scale('mHz',[float(v['y_pt']) for v in r])
assert len(y)==2426 and (np.diff(t)>0).all()
day=86164.0905/3600
a=[np.ones(len(t)),t/5000]
for period in (24,day):
    for h in range(1,5):
        angle=t*(2*np.pi*h/period)
        a.extend((np.cos(angle),np.sin(angle)))
X=np.column_stack(a)
n,k=X.shape
assert k==18
P=np.linalg.pinv(X)
beta=P@y
R=X[:,:-4]
null=y-R@np.linalg.lstsq(R,y,rcond=None)[0]

# Recover quartic coefficients from direct unit-vector projections, independently of
# the spherical polynomial factorisation used to calibrate the coupling bound.
omega=np.arange(128)*2*np.pi/128
u,v,d=np.deg2rad([108.5,74.2,71.1])

def coord(theta,phi):
    return np.column_stack([np.sin(theta)*np.cos(phi),np.sin(theta)*np.sin(phi),
                            np.full(len(phi),np.cos(theta))])
first=coord(u,omega+d);second=coord(v,omega)
rng=np.random.default_rng(341260)
z_list=[[1,1,1],[1,1,0],[1,0,0]]+rng.normal(size=(2048,3)).tolist()

for row in read('gain'):
    width=float(row['averaging_h'])
    A=float(row['A']);B=float(row['B'])
    gains=[]
    for z in z_list:
        z=z/np.linalg.norm(z)
        e=np.cross(z,[0.,0.,1.]);e=e/np.linalg.norm(e)
        mat=np.array([e,np.cross(z,e),z])
        f=np.sum((first@mat)**4-(second@mat)**4,axis=1)
        coeff=np.abs(np.fft.rfft(f)*2/len(f))
        assert max(coeff[5:])<4e-14
        g3,g4=coeff[3:5]*np.sinc(np.array([3,4])*width/day)
        p=z*z
        s=p[0]*p[1]+p[0]*p[2]+p[1]*p[2];p0=p.prod()
        assert abs(A*(s-4*s*s+27*p0)-g3*g3)<1.e-12
        assert abs(B*(4-8*s+4*s*s-48*p0)-g4*g4)<1.e-12
        gains.append(np.hypot(g3,g4))
    close(gains[:3],[float(row[key]) for key in ('gain_111','gain_110','gain_100')])
    assert min(gains)==gains[0] and max(gains)==gains[2]
    if width==0:minimum=gains[0]
    elif width==.5:minimum_box=gains[0]
    else:minimum_hour=gains[0]

def bits(n,g):
    a=np.arange(1,n*g+1,dtype=np.uint64).reshape(n,g)*np.uint64(0x9e3779b97f4a7c15)+np.uint64(160404)
    a=(a^(a>>30))*np.uint64(0xbf58476d1ce4e5b9)
    a=(a^(a>>27))*np.uint64(0x94d049bb133111eb)
    return np.where((a^(a>>31))>>63,-1.,1.)

def check(row):
    def value(k):return float(row[k])
    def matches(r):return all(r[k]==row[k] for k in ('hours','shift'))
    ids=(t+value('shift'))//value('hours')
    groups=[np.flatnonzero(ids==g) for g in np.unique(ids)]
    G=len(groups)
    assert G==value('clusters') and value('n')==n
    corr=G/(G-1)*(n-1)/(n-k)
    err=y-X@beta
    scores=np.array([P[-4:,ix]@err[ix] for ix in groups])
    V=corr*scores.T@scores
    close(V,[[float(z[q]) for q in ['C3','S3','C4','S4']] for z in read('cov') if matches(z)])
    W=beta[-4:]@np.linalg.solve(V,beta[-4:])
    close(W,value('W'))
    for z in filter(matches,read('fit')):
        j=2*(int(z['harmonic'])-3)
        p=beta[14+j:16+j]
        sd=np.diag(V)[j:j+2]**.5
        close([float(z[q]) for q in ['cos_mHz','sin_mHz','se_cos','se_sin','amplitude_mHz','fractional_1e18']],
              [*p,*sd,np.linalg.norm(p),np.linalg.norm(p)/.642121])
    length=np.linalg.norm(beta[-4:])
    radius=np.sqrt(chi2.ppf(.95,4)*np.linalg.eigvalsh(V)[-1])
    upper=length+radius
    close([value(q) for q in ['norm_mHz','radius95_mHz','upper95_mHz','g95_mHz','g95_box30_mHz','g95_fractional_1e18','g95_box60_mHz']],
          [length,radius,upper,upper/minimum,upper/minimum_box,upper/minimum/.642121,upper/minimum_hour])
    G0=np.array([P[:,ix]@null[ix] for ix in groups])
    Pg=np.array([P[-4:,ix]@X[ix] for ix in groups])
    B=int(value('B')); assert B==9999
    signs=bits(B,G)
    exceed=0
    for j in range(0,B,256):
        s=signs[j:j+256];delta=s@G0
        sco=s[:,:,None]*G0[None,:,-4:]-np.einsum('gij,bj->bgi',Pg,delta,optimize=True)
        Vb=np.swapaxes(sco,1,2)@sco*corr
        Wald=np.einsum('bi,bij,bj->b',delta[:,-4:],np.linalg.inv(Vb),delta[:,-4:])
        exceed+=np.count_nonzero(Wald>=W)
    assert exceed==value('exceed')
    close((exceed+1)/(B+1),value('p'))

tests=read('test');assert len(tests)==8
for test in tests:check(test)
print('Cubic: 2426 bins, eight cluster choices and 79992 wild null fits reproduced. Fourier projections verified for 2051 axes and three averaging windows.')

