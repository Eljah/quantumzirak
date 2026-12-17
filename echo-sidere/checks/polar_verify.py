"""Direct rotations in cubic axes, repeated at equal terrestrial times. No sensitivity formula for the FFT."""
import csv
from itertools import chain
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.spatial.transform import Rotation
rng=np.random.default_rng(82353)
pole=np.array([[1.,0,0],[1,1,0],[1,1,1]])
z=pole/np.linalg.norm(pole,axis=1)[:,None]
e=np.cross(z,[0,0,1]);e/=np.linalg.norm(e,axis=1)[:,None]
frames=np.concatenate([np.stack((e,np.cross(z,e),z),axis=1),
                       Rotation.random(256,random_state=rng).as_matrix()])
u=np.arange(16)*2*np.pi/16
dphi=2*np.pi*(86400/86164.0905-1)
def direct(beta,day,order):
    all_f=[]
    for h in range(order+1):
        v=u+day*h*dphi+.213
        axis=np.array([np.cos(v)*np.sin(beta),np.sin(v)*np.sin(beta),np.full_like(v,np.cos(beta))])
        n=frames.transpose(0,2,1)@axis
        all_f.append(np.sum(n**4,axis=1)-.6)
    signal=np.diff(all_f,n=order,axis=0)[0]
    coeff=np.fft.rfft(signal,axis=1)[:,3:5]/8
    return np.linalg.norm(coeff/[3,4],axis=1)
with open('results/polar.csv') as f: data=list(csv.DictReader(f))
for row,(j,d) in zip(data,chain([(0,0)],((j,d) for j in [1,2] for d in range(1,183))),strict=True):
    b=np.deg2rad(float(row['theta_deg']))
    gain=direct(b,d,j)
    np.testing.assert_allclose([j,d,*gain[:3],min(gain),min(gain)/np.sqrt([1,2,6][j])],
      [float(row[k]) for k in row if k!='theta_deg'],rtol=0,atol=5e-10)
    def loss(x):
        s=np.sin(x)
        return -min(np.sqrt(8/9)*s**3*np.cos(x)*abs(1-np.exp(3j*dphi*d))**j/3,
                    1.5*s**4*abs(1-np.exp(4j*dphi*d))**j/32)
    opt=minimize_scalar(loss,method='bounded',bounds=[0,np.pi/2],options={'xatol':1e-12})
    assert abs(opt.fun+min(gain))<1.e-7
    assert 0<b<np.pi/2
print('Polar: 365 configurations x 259 directions, Fourier response and optimization OK')
