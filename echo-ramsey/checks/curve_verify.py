"""Rebuild the ideal eight-state Ramsey response via a spin rotation.
Refit the PDF curves by nonlinear least squares and check both Java tables.
"""
import csv
from pathlib import Path
import numpy as np
from scipy.linalg import expm
from scipy.optimize import least_squares, minimize_scalar

def read(path):
    with Path(path).open() as f:
        return list(csv.DictReader(f))

m=np.arange(-3.5,4.)
jp=np.diag(np.sqrt((3.5-m[:-1])*(4.5+m[:-1])),-1)
R=expm(-1j*np.pi/4*(jp+jp.T))
J2=m*m
w=abs(R[:,3])**2
np.testing.assert_allclose(w,abs(R[:,4])**2)
np.testing.assert_allclose(128*w,[35,5,15,9,9,15,5,35])

def model(x,t=1.15,a=.77,b=0):
    amp=np.exp(-1j*np.asarray(x)[...,None]*J2*t)*w
    z=amp.sum(-1)
    deriv=(amp*(-1j*t*J2)).sum(-1)
    return a*abs(z)**2+b, 2*a*(z.conj()*deriv).real

v=read('data/curve_graph.csv')
x=np.array([float(r['kappa_rad_s']) for r in v])
y=np.array([float(r['ordinate']) for r in v])
d=np.array([r['panel']=='d' for r in v])
assert d.sum()==355 and (~d).sum()==434
def trace(t,a,b):
    p,der=model(x,t,a,b)
    return np.where(d,der,p)
def resid(u):
    return (trace(*u)-y)/np.where(d,8.,1.)

opt={'xtol':1.e-13,'gtol':1.e-13,'ftol':1.e-13}
fit=least_squares(resid,[1.1,.8,.01],**opt).x
fitp=least_squares(lambda u:resid(u)[~d],[1.1,.8,.01],**opt).x
fitd=least_squares(lambda u:resid((*u,0))[d],[1.1,.8],**opt).x
minu=minimize_scalar(lambda k:model(k,1.15,1,0)[0],bounds=(.20,.40),method='bounded',
                     options={'xatol':1e-14}).fun
a=.77*2*.77/(1+.77)/(1-minu)
params={'efficiency':[1.15,.77,0], 'fit_P':fitp,'fit_D':[*fitd,0],'fit_PD':fit,
        'unit':[1.15,1,0],'phase_as_axis':[1,.77,0],'elapsed':[1.236265,.77,0],
        'balanced':[1.15,.77,.115],'literal_visibility':[1.15,a,.77-a]}
fits=read('results/curve_fit.csv')
assert set(params)=={r['model'] for r in fits}
for row in fits:
    u=params[row['model']]
    p,der=model(.13,*u)
    k=minimize_scalar(lambda h:model(h,*u)[0],bounds=(0,.5),method='bounded',
                      options={'xatol':1e-14}).x
    l,h=model(np.array([k,0]),*u)[0]
    err=trace(*u)-y
    rms=lambda z:np.mean(z*z)**.5
    expected=[*u,p,der,k,l,h,(h-l)/(h+l),rms(err[~d]),rms(err[d]),max(abs(err[~d])),max(abs(err[d]))]
    np.testing.assert_allclose([float(b) for b in list(row.values())[1:]],expected,atol=1.e-8,rtol=1e-9)
z=read('results/curve_residuals.csv')
assert len(z)==len(v)
assert [(r['panel'],r['vertex']) for r in v]==[(r['panel'],r['vertex']) for r in z]
ref=trace(*params['efficiency'])
np.testing.assert_allclose(np.array([list(row.values())[2:] for row in z],float),
    np.column_stack((x,y,ref,trace(*fit),y-ref)),atol=1e-8,rtol=1e-9)
print('Curve: full spin rotation, 789 published theory vertices and 9 calibration models verified')
