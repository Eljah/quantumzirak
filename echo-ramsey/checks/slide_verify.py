"""Construct Jx directly, use SciPy expm and local refinements on all candidate minima."""
import csv
from pathlib import Path
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize_scalar

def rows(file):
    with Path(file+'.csv').open() as f: return list(csv.DictReader(f))
def compare(a,b,tol=4e-8):
    np.testing.assert_allclose(np.asarray(a,float),np.asarray(b,float),atol=tol,rtol=0)

j=3.5
m=np.arange(-j,j+1)
raising=np.diag(np.sqrt(j*(j+1)-m[:-1]*m[1:]),k=-1)
U=expm(-1j*np.pi/4*(raising+raising.T))
p=abs(U[:,4])**2
compare(p@(m**4)-(p@(m**2))**2,26.25,1e-10)

raw=rows('data/slide')
results=rows('results/slide_fit')
points=rows('results/slide_points')
assert len(results)==54 and len(points)==15
for r in results:
    data=[v for v in raw if v['threshold']==r['threshold'] and v['part']==r['part'] and v['index']!=r['omit']]
    assert len(data)==int(r['n'])
    t,y=np.array([[v['time_s'],v['retrieval']] for v in data],float).T
    a=-1j*np.outer(t,m**2)
    def model(k):
        f=abs(np.exp(a*k)@p)**2
        scale=.75 if r['scale_model']=='0.75' else np.clip(np.linalg.lstsq(f[:,None],y,rcond=None)[0][0],0,1)
        return np.mean((y-scale*f)**2)**.5,scale,f*scale
    if r['k_model']=='free':
        x=np.linspace(0,.25,101)
        err=np.array([model(q)[0] for q in x])
        idx=np.where((err[1:-1]<err[:-2])&(err[1:-1]<err[2:]))[0]+1
        choices=[minimize_scalar(lambda t:model(t)[0],bounds=(x[i-1],x[i+1]),method='bounded',
                                 options={'xatol':1e-13}).x for i in idx]
        k=min([0,.25]+choices,key=lambda q:model(q)[0])
    else:
        k={'article':.13,'formula':.03289}[r['k_model']]
    rms,c,z=model(k)
    compare([r['abs_k_rad_s'],r['scale'],r['rmse']],[k,c,rms])
    if r['threshold']=='150' and r['omit']=='0' and r['scale_model']=='free':
        for i,v in enumerate(p for p in points if p['k_model']==r['k_model']):
            compare([v['id'],v['time_s'],v['retrieval'],v['prediction'],v['residual']],[i+1,t[i],y[i],z[i],y[i]-z[i]])
print('Slide: 54 models, 15 predictions and small-phase variance verified with J=7/2 matrices')
